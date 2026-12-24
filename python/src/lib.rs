//! The native module `pipegrid._native`: the crate behind a typed Python layer.
//!
//! Elements arrive as pipegrid JSON objects and go through the crate's own reader
//! ([`pipegrid::Network::add_json`]), so fields, defaults and units have one implementation.
//! Tables cross as little-endian bytes that the Python layer wraps with `numpy.frombuffer`.
//! Parsing and solving run with the GIL released.
#![forbid(unsafe_code)]

use pipegrid::prelude::{KelvinDelta, Pascals};
use pipegrid::units::celsius;
use pipegrid::{
    Batch, BatchSolution as RsBatchSolution, ElementRef, Error as RsError, Group, Kind, Limits,
    Network as RsNetwork, Options, PlantId, Quantity, Score, Sensor, SetBy, Solution as RsSolution, Summary,
    SupplyCurve as RsSupplyCurve, SupplySearch, Values,
};
use std::time::Duration;

use pyo3::exceptions::{PyIndexError, PyKeyError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyDict, PyList};

pyo3::create_exception!(pipegrid, Error, PyValueError, "A network that cannot be loaded or solved.");
pyo3::create_exception!(
    pipegrid,
    ParseError,
    Error,
    "The input is not well-formed: JSON syntax, a wrong type, a missing or unknown field."
);
pyo3::create_exception!(
    pipegrid,
    LimitError,
    Error,
    "The input is larger than a size limit (`max_bytes`, `max_elements`)."
);
pyo3::create_exception!(
    pipegrid,
    UnsupportedError,
    Error,
    "The input uses something pipegrid does not model."
);
pyo3::create_exception!(
    pipegrid,
    InvalidNetworkError,
    Error,
    "The network has problems; `problems` lists all of them."
);
pyo3::create_exception!(
    pipegrid,
    NotConvergedError,
    Error,
    "A stage of the solve did not reach its tolerance."
);
pyo3::create_exception!(
    pipegrid,
    UnsuppliedError,
    Error,
    "Parts of the network carry demand but have no feed or plant."
);
pyo3::create_exception!(pipegrid, InfeasibleError, Error, "The network cannot work as specified.");

pyo3::create_exception!(
    pipegrid,
    InterruptedSeriesError,
    Error,
    "An earlier step of a series with a time step failed; `step` names it."
);

fn kind(name: &str) -> PyResult<Kind> {
    Ok(match name {
        "junction" => Kind::Junction,
        "pipe" => Kind::Pipe,
        "valve" => Kind::Valve,
        "pump" => Kind::Pump,
        "plant" => Kind::Plant,
        "feed" => Kind::Feed,
        "sink" => Kind::Sink,
        "source" => Kind::Source,
        "consumer" => Kind::Consumer,
        other => return Err(PyValueError::new_err(format!("no element kind {other:?}"))),
    })
}

fn table_kind(name: &str) -> PyResult<Kind> {
    pipegrid::TABLE_KINDS.into_iter().find(|k| table_name(*k) == name).ok_or_else(|| {
        let names: Vec<&str> = pipegrid::TABLE_KINDS.into_iter().map(table_name).collect();
        PyValueError::new_err(format!("no table {name:?}; use one of {}", names.join(", ")))
    })
}

/// A table name, or `network` for the network's own fields.
fn profile_kind(name: &str) -> PyResult<Kind> {
    if name == "network" { Ok(Kind::Network) } else { table_kind(name) }
}

const fn table_name(k: Kind) -> &'static str {
    match k {
        Kind::Junction => "junctions",
        Kind::Pipe => "pipes",
        Kind::Valve => "valves",
        Kind::Pump => "pumps",
        Kind::Plant => "plants",
        Kind::Feed => "feeds",
        Kind::Sink => "sinks",
        Kind::Source => "sources",
        _ => "consumers",
    }
}

fn element<'py>(py: Python<'py>, e: &ElementRef) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("element", e.kind.as_str())?;
    d.set_item("index", e.index)?;
    d.set_item("name", e.name.as_deref())?;
    Ok(d)
}

fn attributes(py: Python<'_>, value: &Bound<'_, PyAny>, e: &RsError) -> PyResult<()> {
    value.setattr("kind", e.kind())?;
    let problems = PyList::empty(py);
    for p in e.problems() {
        let d = element(py, &p.element)?;
        d.set_item("field", p.field)?;
        d.set_item("rule", &p.rule)?;
        d.set_item("fix", &p.fix)?;
        problems.append(d)?;
    }
    value.setattr("problems", problems)?;
    match e {
        RsError::Limit { what, limit, actual } => {
            value.setattr("what", *what)?;
            value.setattr("limit", *limit)?;
            value.setattr("actual", *actual)?;
        }
        RsError::NotConverged(nc) => {
            value.setattr("stage", nc.stage.as_str())?;
            value.setattr("iterations", nc.iterations)?;
            value.setattr("residual", nc.residual)?;
            value.setattr("tolerance", nc.tolerance)?;
            value.setattr("unit", nc.unit)?;
            let worst = nc.worst.as_ref().map(|w| element(py, w)).transpose()?;
            value.setattr("worst", worst)?;
        }
        RsError::Unsupplied { junctions, demand_kg_per_s } => {
            value.setattr("junctions", junctions.iter().map(|j| j.index).collect::<Vec<_>>())?;
            value.setattr("demand_kg_per_s", *demand_kg_per_s)?;
        }
        RsError::Interrupted { step } => value.setattr("step", *step)?,
        RsError::Infeasible { element: at, fix, .. } => {
            value.setattr("element", element(py, at)?)?;
            value.setattr("fix", fix)?;
        }
        _ => {}
    }
    Ok(())
}

/// Convert a crate error into the `pipegrid.Error` subclass of its kind, with its details as
/// attributes.
fn to_py(py: Python<'_>, e: &RsError) -> PyErr {
    let message = e.to_string();
    let err = match e {
        RsError::Parse { .. } => ParseError::new_err(message),
        RsError::Limit { .. } => LimitError::new_err(message),
        RsError::Unsupported { .. } => UnsupportedError::new_err(message),
        RsError::Invalid(_) => InvalidNetworkError::new_err(message),
        RsError::NotConverged(_) => NotConvergedError::new_err(message),
        RsError::Unsupplied { .. } => UnsuppliedError::new_err(message),
        RsError::Infeasible { .. } => InfeasibleError::new_err(message),
        RsError::Interrupted { .. } => InterruptedSeriesError::new_err(message),
        _ => Error::new_err(message),
    };
    match attributes(py, err.value(py).as_any(), e) {
        Ok(()) => err,
        Err(other) => other,
    }
}

fn options(
    pressure_tolerance_pa: Option<f64>,
    temperature_tolerance_k: Option<f64>,
    max_iterations: Option<u32>,
    max_coupling_iterations: Option<u32>,
) -> Options {
    let d = Options::default();
    Options {
        pressure_tolerance: pressure_tolerance_pa.map_or(d.pressure_tolerance, Pascals),
        temperature_tolerance: temperature_tolerance_k.map_or(d.temperature_tolerance, KelvinDelta),
        max_iterations: max_iterations.unwrap_or(d.max_iterations),
        max_coupling_iterations: max_coupling_iterations.unwrap_or(d.max_coupling_iterations),
    }
}

fn f64_bytes<'py>(py: Python<'py>, values: impl IntoIterator<Item = f64>) -> Bound<'py, PyBytes> {
    PyBytes::new(py, &values.into_iter().flat_map(f64::to_le_bytes).collect::<Vec<u8>>())
}

fn i64_bytes<'py>(py: Python<'py>, values: impl IntoIterator<Item = i64>) -> Bound<'py, PyBytes> {
    PyBytes::new(py, &values.into_iter().flat_map(i64::to_le_bytes).collect::<Vec<u8>>())
}

/// An element id as a table value; -1 for none.
fn id(i: Option<usize>) -> i64 {
    i.and_then(|i| i64::try_from(i).ok()).unwrap_or(-1)
}

/// A profile as it crosses: (kind, field, ids or `None` for every element, shared flag, scenario-major
/// little-endian f64 values).
type RawProfile<'a> = (String, String, Option<Vec<usize>>, bool, Bound<'a, PyBytes>);

/// A batch of `scenarios` from raw profiles.
fn batch(
    net: &RsNetwork,
    scenarios: usize,
    profiles: Vec<RawProfile<'_>>,
    threads: Option<usize>,
    independent: bool,
    time_step_s: Option<f64>,
    max_scenarios: Option<u64>,
) -> PyResult<Batch> {
    let mut batch = Batch::new(scenarios);
    for (kind_name, field, ids, shared, bytes) in profiles {
        let k = profile_kind(&kind_name)?;
        let ids = ids.unwrap_or_else(|| (0..net.count(k)).collect());
        let values = floats(&bytes, "profile values")?;
        batch = if shared {
            batch.broadcast(k, &field, &ids, values)
        } else {
            batch.set(k, &field, &ids, values)
        };
    }
    if independent {
        batch = batch.independent();
    }
    if let Some(s) = time_step_s {
        let step = Duration::try_from_secs_f64(s)
            .map_err(|_| PyValueError::new_err("time_step_s must be a positive number of seconds"))?;
        batch = batch.time_step(step);
    }
    if let Some(n) = threads {
        batch = batch.threads(n);
    }
    if let Some(n) = max_scenarios {
        batch = batch.limits(Limits { scenarios: n, ..Limits::default() });
    }
    Ok(batch)
}

/// Little-endian f64 values.
fn floats(bytes: &Bound<'_, PyBytes>, what: &str) -> PyResult<Vec<f64>> {
    let bytes = bytes.as_bytes();
    if bytes.len() % 8 != 0 {
        return Err(PyValueError::new_err(format!("{what} must be float64 bytes")));
    }
    Ok(bytes.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap_or([0; 8]))).collect())
}

/// A sensor as it crosses: (table, column, element id, readings, sigma).
type RawSensor<'a> = (String, String, usize, Bound<'a, PyBytes>, f64);

fn read_sensors(raw: Vec<RawSensor<'_>>) -> PyResult<Vec<Sensor>> {
    raw.into_iter()
        .map(|(table, column, id, readings, sigma)| {
            Ok(Sensor::new(table_kind(&table)?, &column, id, floats(&readings, "readings")?, sigma))
        })
        .collect()
}

/// A score as it crosses: readings, bias, mae, rmse, the worst scenario and its error.
type RawScore = (usize, f64, f64, f64, usize, f64);

fn raw_score(s: &Score) -> RawScore {
    (s.readings, s.bias, s.mae, s.rmse, s.worst.0, s.worst.1)
}

type Selection = Vec<(String, String)>;

fn output(mut batch: Batch, keep: Option<Vec<String>>, columns: Option<Selection>) -> PyResult<Batch> {
    if let Some(keep) = keep {
        let kinds = keep.iter().map(|n| table_kind(n)).collect::<PyResult<Vec<_>>>()?;
        batch = batch.keep(&kinds);
    }
    if let Some(columns) = columns {
        let fields =
            columns.iter().map(|(k, n)| Ok((table_kind(k)?, n.as_str()))).collect::<PyResult<Vec<_>>>()?;
        batch = batch.columns(&fields);
    }
    Ok(batch)
}

/// A column as it crosses: (name, dtype, payload).
type RawColumn<'py> = (&'static str, &'static str, Bound<'py, PyAny>);

/// Validate before allocating any result columns or slicing a scenario list.
fn scenario_range(len: usize, k: Option<usize>) -> PyResult<std::ops::Range<usize>> {
    match k {
        None => Ok(0..len),
        Some(i) if i < len => Ok(i..i + 1),
        Some(_) => Err(PyIndexError::new_err("scenario out of range")),
    }
}

/// The summary columns of `summaries`; NaN and -1 where a scenario has none.
fn summary_columns<'py>(py: Python<'py>, summaries: &[Option<&Summary>]) -> Vec<RawColumn<'py>> {
    let f = |g: &dyn Fn(&Summary) -> Option<f64>| {
        f64_bytes(py, summaries.iter().map(|x| x.and_then(g).unwrap_or(f64::NAN))).into_any()
    };
    let i = |g: &dyn Fn(&Summary) -> Option<usize>| {
        i64_bytes(py, summaries.iter().map(|x| id(x.and_then(g)))).into_any()
    };
    vec![
        ("plant_heat_kw", "f8", f(&|s| Some(s.plant_heat.kw()))),
        ("consumer_heat_kw", "f8", f(&|s| Some(s.consumer_heat.kw()))),
        ("heat_loss_kw", "f8", f(&|s| Some(s.heat_loss.kw()))),
        ("stored_heat_kw", "f8", f(&|s| Some(s.stored_heat.kw()))),
        ("unmet_heat_kw", "f8", f(&|s| Some(s.unmet_heat.kw()))),
        ("boundary_heat_kw", "f8", f(&|s| s.boundary_heat.map(pipegrid::units::Watts::kw))),
        ("heat_residual_kw", "f8", f(&|s| s.heat_residual().map(pipegrid::units::Watts::kw))),
        ("pump_power_kw", "f8", f(&|s| Some(s.pump_power.kw()))),
        ("worst_consumer", "i8", i(&|s| s.worst_consumer.map(|(c, _)| c.index()))),
        ("worst_consumer_dp_bar", "f8", f(&|s| s.worst_consumer.map(|(_, p)| p.bar()))),
        ("max_velocity_pipe", "i8", i(&|s| s.max_velocity.map(|(p, _)| p.index()))),
        ("max_velocity_m_per_s", "f8", f(&|s| s.max_velocity.map(|(_, v)| v.0))),
        ("min_pressure_junction", "i8", i(&|s| s.min_pressure.map(|(j, _)| j.index()))),
        ("min_pressure_bar", "f8", f(&|s| s.min_pressure.map(|(_, p)| p.bar()))),
    ]
}

fn limits(max_bytes: Option<u64>, max_elements: Option<u64>) -> Limits {
    let d = Limits::default();
    Limits { bytes: max_bytes.unwrap_or(d.bytes), elements: max_elements.unwrap_or(d.elements), ..d }
}

#[pymodule]
mod _native {
    use super::*;

    #[pymodule_init]
    fn init(m: &Bound<'_, PyModule>) -> PyResult<()> {
        let py = m.py();
        m.add("__version__", env!("CARGO_PKG_VERSION"))?;
        m.add("Error", py.get_type::<Error>())?;
        m.add("ParseError", py.get_type::<ParseError>())?;
        m.add("LimitError", py.get_type::<LimitError>())?;
        m.add("UnsupportedError", py.get_type::<UnsupportedError>())?;
        m.add("InvalidNetworkError", py.get_type::<InvalidNetworkError>())?;
        m.add("NotConvergedError", py.get_type::<NotConvergedError>())?;
        m.add("UnsuppliedError", py.get_type::<UnsuppliedError>())?;
        m.add("InfeasibleError", py.get_type::<InfeasibleError>())?;
        m.add("InterruptedSeriesError", py.get_type::<InterruptedSeriesError>())?;
        let d = Limits::default();
        m.add("MAX_BYTES", d.bytes)?;
        m.add("MAX_ELEMENTS", d.elements)
    }

    /// A network being built or loaded.
    #[pyclass(module = "pipegrid._native")]
    struct Network(RsNetwork);

    #[pymethods]
    impl Network {
        /// A network from pipegrid JSON text.
        #[staticmethod]
        #[pyo3(signature = (text, max_bytes=None, max_elements=None))]
        fn from_json(
            py: Python<'_>,
            text: &str,
            max_bytes: Option<u64>,
            max_elements: Option<u64>,
        ) -> PyResult<Network> {
            let l = limits(max_bytes, max_elements);
            py.detach(|| RsNetwork::from_json_with(text, &l)).map(Network).map_err(|e| to_py(py, &e))
        }

        /// A network from pandapipes JSON text.
        #[staticmethod]
        #[pyo3(signature = (text, max_bytes=None, max_elements=None))]
        fn from_pandapipes_json(
            py: Python<'_>,
            text: &str,
            max_bytes: Option<u64>,
            max_elements: Option<u64>,
        ) -> PyResult<Network> {
            let l = limits(max_bytes, max_elements);
            py.detach(|| RsNetwork::from_pandapipes_json_with(text, &l))
                .map(Network)
                .map_err(|e| to_py(py, &e))
        }

        /// Add one element given as a pipegrid JSON object; returns its id.
        fn add(&mut self, py: Python<'_>, kind_name: &str, element: &str) -> PyResult<usize> {
            let k = kind(kind_name)?;
            self.0.add_json(k, element).map_err(|e| to_py(py, &e))
        }

        /// One normalized input record, before any scenario overrides.
        fn element_json(&self, py: Python<'_>, table: &str, index: usize) -> PyResult<String> {
            self.0.element_json(table_kind(table)?, index).map_err(|e| to_py(py, &e))
        }

        /// The network as pipegrid JSON.
        fn to_json(&self) -> String {
            self.0.to_json()
        }

        fn __len__(&self) -> usize {
            self.0.len()
        }

        /// The number of elements of a table's kind (1 for `network`).
        fn count(&self, kind_name: &str) -> PyResult<usize> {
            Ok(self.0.count(profile_kind(kind_name)?))
        }

        fn check_scenarios(&self, py: Python<'_>, count: usize, maximum: Option<u64>) -> PyResult<()> {
            let mut limits = Limits::default();
            if let Some(maximum) = maximum {
                limits.scenarios = maximum;
            }
            limits.check_scenarios(count).map_err(|e| to_py(py, &e))
        }

        #[pyo3(signature=(scenarios,profiles,keep=None,columns=None,max_scenarios=None))]
        fn batch_output_bytes(
            &self,
            py: Python<'_>,
            scenarios: usize,
            profiles: Vec<RawProfile<'_>>,
            keep: Option<Vec<String>>,
            columns: Option<Selection>,
            max_scenarios: Option<u64>,
        ) -> PyResult<u64> {
            let b = output(
                batch(&self.0, scenarios, profiles, None, false, None, max_scenarios)?,
                keep,
                columns,
            )?;
            py.detach(|| self.0.batch_output_bytes(&b)).map_err(|e| to_py(py, &e))
        }

        #[pyo3(signature=(scenarios,profiles,threads=None,independent=false,time_step_s=None,max_scenarios=None,pressure_tolerance_pa=None,temperature_tolerance_k=None,max_iterations=None,max_coupling_iterations=None))]
        #[allow(clippy::too_many_arguments)]
        fn check_service(
            &self,
            py: Python<'_>,
            scenarios: usize,
            profiles: Vec<RawProfile<'_>>,
            threads: Option<usize>,
            independent: bool,
            time_step_s: Option<f64>,
            max_scenarios: Option<u64>,
            pressure_tolerance_pa: Option<f64>,
            temperature_tolerance_k: Option<f64>,
            max_iterations: Option<u32>,
            max_coupling_iterations: Option<u32>,
        ) -> PyResult<ServiceReport> {
            let b = batch(&self.0, scenarios, profiles, threads, independent, time_step_s, max_scenarios)?;
            let o = options(
                pressure_tolerance_pa,
                temperature_tolerance_k,
                max_iterations,
                max_coupling_iterations,
            );
            py.detach(|| self.0.check_service(&b, &o)).map(ServiceReport).map_err(|e| to_py(py, &e))
        }

        /// Solve `scenarios` variants of the network. A profile is (kind, field, ids or `None`
        /// for every element, shared flag, scenario-major little-endian f64 values).
        #[pyo3(signature = (scenarios, profiles, keep=None, columns=None, max_output_bytes=None, threads=None, independent=false, time_step_s=None, max_scenarios=None, pressure_tolerance_pa=None, temperature_tolerance_k=None, max_iterations=None, max_coupling_iterations=None))]
        #[allow(clippy::too_many_arguments)]
        fn solve_batch(
            &self,
            py: Python<'_>,
            scenarios: usize,
            profiles: Vec<RawProfile<'_>>,
            keep: Option<Vec<String>>,
            columns: Option<Selection>,
            max_output_bytes: Option<u64>,
            threads: Option<usize>,
            independent: bool,
            time_step_s: Option<f64>,
            max_scenarios: Option<u64>,
            pressure_tolerance_pa: Option<f64>,
            temperature_tolerance_k: Option<f64>,
            max_iterations: Option<u32>,
            max_coupling_iterations: Option<u32>,
        ) -> PyResult<BatchSolution> {
            let mut batch = output(
                batch(&self.0, scenarios, profiles, threads, independent, time_step_s, max_scenarios)?,
                keep,
                columns,
            )?;
            if let Some(limit) = max_output_bytes {
                batch = batch.max_output_bytes(limit);
            }
            let o = options(
                pressure_tolerance_pa,
                temperature_tolerance_k,
                max_iterations,
                max_coupling_iterations,
            );
            let net = &self.0;
            py.detach(|| net.solve_batch(&batch, &o)).map(BatchSolution).map_err(|e| to_py(py, &e))
        }

        /// The error of a schedule per sensor.
        #[pyo3(signature = (scenarios, profiles, sensors, threads=None, time_step_s=None, max_scenarios=None, pressure_tolerance_pa=None, temperature_tolerance_k=None, max_iterations=None, max_coupling_iterations=None))]
        #[allow(clippy::too_many_arguments)]
        fn score(
            &self,
            py: Python<'_>,
            scenarios: usize,
            profiles: Vec<RawProfile<'_>>,
            sensors: Vec<RawSensor<'_>>,
            threads: Option<usize>,
            time_step_s: Option<f64>,
            max_scenarios: Option<u64>,
            pressure_tolerance_pa: Option<f64>,
            temperature_tolerance_k: Option<f64>,
            max_iterations: Option<u32>,
            max_coupling_iterations: Option<u32>,
        ) -> PyResult<Vec<RawScore>> {
            let b = batch(&self.0, scenarios, profiles, threads, false, time_step_s, max_scenarios)?;
            let sensors = read_sensors(sensors)?;
            let o = options(
                pressure_tolerance_pa,
                temperature_tolerance_k,
                max_iterations,
                max_coupling_iterations,
            );
            let scores = py.detach(|| self.0.score(&b, &sensors, &o)).map_err(|e| to_py(py, &e))?;
            Ok(scores.iter().map(raw_score).collect())
        }

        /// Fit one factor per group: the corrected network, (value, standard error) per group,
        /// the scores, the misfit and the iterations.
        #[pyo3(signature = (scenarios, profiles, sensors, groups, threads=None, time_step_s=None, max_scenarios=None, pressure_tolerance_pa=None, temperature_tolerance_k=None, max_iterations=None, max_coupling_iterations=None))]
        #[allow(clippy::too_many_arguments, clippy::type_complexity)]
        fn calibrate(
            &self,
            py: Python<'_>,
            scenarios: usize,
            profiles: Vec<RawProfile<'_>>,
            sensors: Vec<RawSensor<'_>>,
            groups: Vec<(String, String, Vec<usize>)>,
            threads: Option<usize>,
            time_step_s: Option<f64>,
            max_scenarios: Option<u64>,
            pressure_tolerance_pa: Option<f64>,
            temperature_tolerance_k: Option<f64>,
            max_iterations: Option<u32>,
            max_coupling_iterations: Option<u32>,
        ) -> PyResult<(Network, Vec<(f64, f64)>, Vec<RawScore>, f64, u32)> {
            let b = batch(&self.0, scenarios, profiles, threads, false, time_step_s, max_scenarios)?;
            let sensors = read_sensors(sensors)?;
            let groups = groups
                .into_iter()
                .map(|(name, quantity, ids)| {
                    let quantity = match quantity.as_str() {
                        "heat_loss" => Quantity::HeatLoss,
                        "roughness" => Quantity::Roughness,
                        "demand" => Quantity::Demand,
                        other => {
                            return Err(PyValueError::new_err(format!(
                                "group {name:?}: {other:?} is not heat_loss, roughness or demand"
                            )));
                        }
                    };
                    Ok(Group { name, quantity, ids })
                })
                .collect::<PyResult<Vec<_>>>()?;
            let o = options(
                pressure_tolerance_pa,
                temperature_tolerance_k,
                max_iterations,
                max_coupling_iterations,
            );
            let c = py.detach(|| self.0.calibrate(&b, &sensors, &groups, &o)).map_err(|e| to_py(py, &e))?;
            Ok((
                Network(c.network),
                c.factors.iter().map(|f| (f.value, f.std_error)).collect(),
                c.scores.iter().map(raw_score).collect(),
                c.misfit,
                c.iterations,
            ))
        }

        /// The lowest supply temperature of every scenario between `floor_c` and `ceiling_c`.
        #[pyo3(signature = (scenarios, profiles, floor_c, ceiling_c, tolerance_k=None, plants=None, threads=None, independent=false, max_scenarios=None, pressure_tolerance_pa=None, temperature_tolerance_k=None, max_iterations=None, max_coupling_iterations=None))]
        #[allow(clippy::too_many_arguments)]
        fn lowest_supply(
            &self,
            py: Python<'_>,
            scenarios: usize,
            profiles: Vec<RawProfile<'_>>,
            floor_c: f64,
            ceiling_c: f64,
            tolerance_k: Option<f64>,
            plants: Option<Vec<usize>>,
            threads: Option<usize>,
            independent: bool,
            max_scenarios: Option<u64>,
            pressure_tolerance_pa: Option<f64>,
            temperature_tolerance_k: Option<f64>,
            max_iterations: Option<u32>,
            max_coupling_iterations: Option<u32>,
        ) -> PyResult<SupplyCurve> {
            let batch = batch(&self.0, scenarios, profiles, threads, independent, None, max_scenarios)?;
            let mut search = SupplySearch::new(celsius(floor_c), celsius(ceiling_c));
            if let Some(t) = tolerance_k {
                search = search.tolerance(KelvinDelta(t));
            }
            if let Some(p) = plants {
                search = search.plants(&p.into_iter().map(PlantId::from_index).collect::<Vec<_>>());
            }
            let o = options(
                pressure_tolerance_pa,
                temperature_tolerance_k,
                max_iterations,
                max_coupling_iterations,
            );
            let net = &self.0;
            py.detach(|| net.lowest_supply(&batch, &search, &o)).map(SupplyCurve).map_err(|e| to_py(py, &e))
        }

        /// Solve; `None` keeps the crate's default.
        #[pyo3(signature = (pressure_tolerance_pa=None, temperature_tolerance_k=None, max_iterations=None, max_coupling_iterations=None))]
        fn solve(
            &self,
            py: Python<'_>,
            pressure_tolerance_pa: Option<f64>,
            temperature_tolerance_k: Option<f64>,
            max_iterations: Option<u32>,
            max_coupling_iterations: Option<u32>,
        ) -> PyResult<Solution> {
            let o = options(
                pressure_tolerance_pa,
                temperature_tolerance_k,
                max_iterations,
                max_coupling_iterations,
            );
            let net = &self.0;
            py.detach(|| net.solve_with(&o)).map(Solution).map_err(|e| to_py(py, &e))
        }
    }

    /// A converged steady state.
    #[pyclass(module = "pipegrid._native", frozen)]
    struct Solution(RsSolution);

    #[pymethods]
    impl Solution {
        fn service(&self, py: Python<'_>) -> PyResult<ServiceReport> {
            let service = py.detach(|| self.0.service()).map_err(|e| to_py(py, &e))?;
            Ok(ServiceReport(pipegrid::ServiceReport::from_hours(vec![Ok(service)])))
        }

        /// One table as (column, dtype, payload) triples: bytes for numbers and flags, a list
        /// for text.
        fn table<'py>(
            &self,
            py: Python<'py>,
            name: &str,
        ) -> PyResult<Vec<(&'static str, &'static str, Bound<'py, PyAny>)>> {
            let t = py.detach(|| table_kind(name).map(|k| self.0.table(k)))?;
            t.columns
                .iter()
                .map(|c| {
                    let (dtype, payload) = match &c.values {
                        Values::F64(v) => (
                            "f8",
                            PyBytes::new(py, &v.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>())
                                .into_any(),
                        ),
                        Values::I64(v) => (
                            "i8",
                            PyBytes::new(py, &v.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>())
                                .into_any(),
                        ),
                        Values::Bool(v) => (
                            "bool",
                            PyBytes::new(py, &v.iter().map(|x| u8::from(*x)).collect::<Vec<u8>>()).into_any(),
                        ),
                        Values::Text(v) => {
                            ("str", PyList::new(py, v.iter().map(Option::as_deref))?.into_any())
                        }
                    };
                    Ok((c.name, dtype, payload))
                })
                .collect()
        }

        /// The planner's summary, units in the keys.
        fn summary<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
            let s = self.0.summary();
            let d = PyDict::new(py);
            d.set_item("plant_heat_kw", s.plant_heat.kw())?;
            d.set_item("consumer_heat_kw", s.consumer_heat.kw())?;
            d.set_item("heat_loss_kw", s.heat_loss.kw())?;
            d.set_item("stored_heat_kw", s.stored_heat.kw())?;
            d.set_item("unmet_heat_kw", s.unmet_heat.kw())?;
            d.set_item("boundary_heat_kw", s.boundary_heat.map(pipegrid::units::Watts::kw))?;
            d.set_item("heat_residual_kw", s.heat_residual().map(pipegrid::units::Watts::kw))?;
            d.set_item("pump_power_kw", s.pump_power.kw())?;
            d.set_item("worst_consumer", s.worst_consumer.map(|(id, _)| id.index()))?;
            d.set_item("worst_consumer_dp_bar", s.worst_consumer.map(|(_, p)| p.bar()))?;
            d.set_item("max_velocity_pipe", s.max_velocity.map(|(id, _)| id.index()))?;
            d.set_item("max_velocity_m_per_s", s.max_velocity.map(|(_, v)| v.0))?;
            d.set_item("min_pressure_junction", s.min_pressure.map(|(id, _)| id.index()))?;
            d.set_item("min_pressure_bar", s.min_pressure.map(|(_, p)| p.bar()))?;
            Ok(d)
        }

        /// How the solution was computed.
        fn report<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
            let r = self.0.report();
            let d = PyDict::new(py);
            d.set_item("version", r.version)?;
            d.set_item("method", r.method)?;
            d.set_item("pressure_tolerance_pa", r.pressure_tolerance)?;
            d.set_item("temperature_tolerance_k", r.temperature_tolerance)?;
            d.set_item("coupling_iterations", r.coupling_iterations)?;
            d.set_item("hydraulic_iterations", r.hydraulic_iterations)?;
            d.set_item("residuals_pa", r.residuals.clone())?;
            d.set_item("coupling_changes", r.coupling_changes.clone())?;
            Ok(d)
        }
    }

    /// The solutions of a batch, scenario by scenario.
    #[pyclass(module = "pipegrid._native", frozen)]
    struct BatchSolution(RsBatchSolution);

    #[pymethods]
    impl BatchSolution {
        fn __len__(&self) -> usize {
            self.0.len()
        }

        fn failed(&self) -> usize {
            self.0.failed()
        }

        /// One byte per scenario: 1 solved, 0 failed.
        fn ok<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
            PyBytes::new_with(py, self.0.len(), |buf| {
                for (i, byte) in buf.iter_mut().enumerate() {
                    *byte = u8::from(self.0.ok(i));
                }
                Ok(())
            })
        }

        fn error(&self, py: Python<'_>, k: usize) -> PyResult<Option<PyErr>> {
            scenario_range(self.0.len(), Some(k))?;
            Ok(self.0.error(k).map(|e| to_py(py, e)))
        }

        /// The failed scenarios with their exceptions.
        fn errors(&self, py: Python<'_>) -> Vec<(usize, PyErr)> {
            (0..self.0.len()).filter_map(|k| self.0.error(k).map(|e| (k, to_py(py, e)))).collect()
        }

        /// All summaries or a single stored row, with the same missing-value markers.
        #[pyo3(signature = (k=None))]
        fn summary<'py>(&self, py: Python<'py>, k: Option<usize>) -> PyResult<Vec<RawColumn<'py>>> {
            let rows = scenario_range(self.0.len(), k)?;
            let s: Vec<_> = rows.clone().map(|k| self.0.summary(k)).collect();
            let iterations = |g: &dyn Fn(&pipegrid::Scenario) -> u32| {
                i64_bytes(
                    py,
                    rows.clone().map(|k| match self.0.scenario(k) {
                        Some(Ok(sc)) => i64::from(g(sc)),
                        _ => 0,
                    }),
                )
                .into_any()
            };
            let mut columns = summary_columns(py, &s);
            columns.push(("hydraulic_iterations", "i8", iterations(&|sc| sc.hydraulic_iterations)));
            columns.push(("coupling_iterations", "i8", iterations(&|sc| sc.coupling_iterations)));
            Ok(columns)
        }

        /// The names of the kept tables.
        fn kept(&self) -> Vec<&'static str> {
            self.0.tables().iter().map(|t| t.name).collect()
        }

        /// Schema only. Numeric data crosses the boundary on demand.
        fn table(&self, name: &str) -> PyResult<Option<(usize, Vec<&'static str>)>> {
            Ok(self.0.table(table_kind(name)?).map(|t| (t.rows, t.columns.iter().map(|c| c.name).collect())))
        }

        /// One scenario-major column or a single contiguous row of it.
        fn column<'py>(
            &self,
            py: Python<'py>,
            name: &str,
            field: &str,
            scenario: Option<usize>,
        ) -> PyResult<Bound<'py, PyBytes>> {
            let table =
                self.0.table(table_kind(name)?).ok_or_else(|| PyKeyError::new_err(name.to_owned()))?;
            let mut values = table.column(field).ok_or_else(|| PyKeyError::new_err(field.to_owned()))?;
            if let Some(k) = scenario {
                if k >= table.scenarios {
                    return Err(PyIndexError::new_err("scenario out of range"));
                }
                let start = k * table.rows;
                values = values
                    .get(start..start + table.rows)
                    .ok_or_else(|| PyIndexError::new_err("scenario out of range"))?;
            }
            PyBytes::new_with(py, std::mem::size_of_val(values), |buf| {
                for (dst, value) in buf.chunks_exact_mut(8).zip(values) {
                    dst.copy_from_slice(&value.to_le_bytes());
                }
                Ok(())
            })
        }

        /// Replay through scenario `k` with every table.
        fn solution(&self, py: Python<'_>, k: usize) -> PyResult<Solution> {
            let b = &self.0;
            py.detach(|| b.solution(k)).map(Solution).map_err(|e| to_py(py, &e))
        }
    }

    #[pyclass(module = "pipegrid._native", frozen)]
    struct ServiceReport(pipegrid::ServiceReport);

    #[pymethods]
    impl ServiceReport {
        fn scenario(&self, k: usize) -> PyResult<Self> {
            let hour = self.0.hours.get(k).ok_or_else(|| PyIndexError::new_err("scenario out of range"))?;
            Ok(Self(pipegrid::ServiceReport::from_hours(vec![hour.clone()])))
        }

        fn status(&self) -> &'static str {
            use pipegrid::ServiceStatus;
            match self.0.status() {
                ServiceStatus::Incomplete => "incomplete",
                ServiceStatus::Violated => "violated",
                ServiceStatus::Met => "met",
                ServiceStatus::Unconstrained => "unconstrained",
            }
        }

        fn counts(&self) -> (usize, usize, usize, usize) {
            (self.0.met, self.0.violated, self.0.failed, self.0.unconstrained)
        }

        fn errors(&self, py: Python<'_>) -> Vec<(usize, PyErr)> {
            self.0
                .hours
                .iter()
                .enumerate()
                .filter_map(|(k, h)| h.as_ref().err().map(|e| (k, to_py(py, e))))
                .collect()
        }

        fn coverage(&self, pressure: bool) -> (usize, usize, Option<usize>) {
            let c = if pressure { self.0.pressure } else { self.0.temperature };
            (c.checked, c.violated, c.worst)
        }

        fn table<'py>(&self, py: Python<'py>, pressure: bool) -> Vec<RawColumn<'py>> {
            let hours = &self.0.hours;
            let number = |get: &dyn Fn(&pipegrid::Service) -> Option<f64>| {
                f64_bytes(py, hours.iter().map(|r| r.as_ref().ok().and_then(get).unwrap_or(f64::NAN)))
                    .into_any()
            };
            let index = |get: &dyn Fn(&pipegrid::Service) -> Option<usize>| {
                i64_bytes(py, hours.iter().map(|r| id(r.as_ref().ok().and_then(get)))).into_any()
            };
            let mut cols = if pressure {
                vec![
                    ("consumer", "i8", index(&|s| s.pressure.worst.map(|w| w.consumer.index()))),
                    ("actual_bar", "f8", number(&|s| s.pressure.worst.map(|w| w.actual.bar()))),
                    ("required_bar", "f8", number(&|s| s.pressure.worst.map(|w| w.required.bar()))),
                    ("margin_bar", "f8", number(&|s| s.pressure.worst.map(|w| w.margin.bar()))),
                ]
            } else {
                vec![
                    ("consumer", "i8", index(&|s| s.temperature.worst.map(|w| w.consumer.index()))),
                    ("actual_c", "f8", number(&|s| s.temperature.worst.map(|w| w.actual.celsius()))),
                    ("required_c", "f8", number(&|s| s.temperature.worst.map(|w| w.required.celsius()))),
                    ("margin_k", "f8", number(&|s| s.temperature.worst.map(|w| w.margin.0))),
                ]
            };
            cols.push((
                "checked",
                "i8",
                index(&|s| Some(if pressure { s.pressure.checked } else { s.temperature.checked })),
            ));
            cols.push((
                "violated",
                "i8",
                index(&|s| Some(if pressure { s.pressure.violated } else { s.temperature.violated })),
            ));
            cols
        }
    }

    /// The lowest supply temperature of every scenario.
    #[pyclass(module = "pipegrid._native", frozen)]
    struct SupplyCurve(RsSupplyCurve);

    #[pymethods]
    impl SupplyCurve {
        fn __len__(&self) -> usize {
            self.0.len()
        }

        #[pyo3(signature = (k=None))]
        fn service(&self, k: Option<usize>) -> PyResult<ServiceReport> {
            let Some(k) = k else {
                return Ok(ServiceReport(self.0.service()));
            };
            let point = self.0.point(k).ok_or_else(|| PyIndexError::new_err("scenario out of range"))?;
            let hour = point.as_ref().map(|p| p.service).map_err(Clone::clone);
            Ok(ServiceReport(pipegrid::ServiceReport::from_hours(vec![hour])))
        }

        fn failed(&self) -> usize {
            self.0.failed()
        }

        fn ok<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
            PyBytes::new_with(py, self.0.len(), |buf| {
                for (byte, point) in buf.iter_mut().zip(self.0.points()) {
                    *byte = u8::from(point.is_ok());
                }
                Ok(())
            })
        }

        /// All answers or one stored point as (column, dtype, payload): `supply_c`, `set_by` (text),
        /// `consumer`, `solves` and the summary at the answer; NaN, -1 and `None` where a
        /// scenario has no answer.
        #[pyo3(signature = (k=None))]
        fn table<'py>(&self, py: Python<'py>, k: Option<usize>) -> PyResult<Vec<RawColumn<'py>>> {
            let rows = scenario_range(self.0.len(), k)?;
            let points: Vec<_> = rows.map(|i| self.0.point(i).and_then(|p| p.as_ref().ok())).collect();
            let set_by = points.iter().map(|p| {
                p.map(|p| match p.set_by {
                    SetBy::Floor => "floor",
                    SetBy::Supply(_) => "supply",
                    SetBy::ReturnTemperature(_) => "return",
                    SetBy::DifferentialPressure(_) => "dp",
                })
            });
            let consumer = points.iter().map(|p| {
                id(p.and_then(|p| match p.set_by {
                    SetBy::Supply(c) | SetBy::ReturnTemperature(c) | SetBy::DifferentialPressure(c) => {
                        Some(c.index())
                    }
                    _ => None,
                }))
            });
            let mut columns = vec![
                (
                    "supply_c",
                    "f8",
                    f64_bytes(py, points.iter().map(|p| p.map_or(f64::NAN, |p| p.supply.celsius())))
                        .into_any(),
                ),
                ("set_by", "str", PyList::new(py, set_by)?.into_any()),
                ("consumer", "i8", i64_bytes(py, consumer).into_any()),
                (
                    "solves",
                    "i8",
                    i64_bytes(py, points.iter().map(|p| p.map_or(-1, |p| i64::from(p.solves)))).into_any(),
                ),
            ];
            let summaries: Vec<Option<&Summary>> = points.iter().map(|p| p.map(|p| &p.summary)).collect();
            columns.extend(summary_columns(py, &summaries));
            Ok(columns)
        }

        fn error(&self, py: Python<'_>, k: usize) -> PyResult<Option<PyErr>> {
            scenario_range(self.0.len(), Some(k))?;
            Ok(self.0.error(k).map(|e| to_py(py, e)))
        }

        /// The scenarios without an answer, with their exceptions.
        fn errors(&self, py: Python<'_>) -> Vec<(usize, PyErr)> {
            (0..self.0.len()).filter_map(|k| self.0.error(k).map(|e| (k, to_py(py, e)))).collect()
        }

        /// Scenario `k` solved at its answer, with every table.
        fn solution(&self, py: Python<'_>, k: usize) -> PyResult<Solution> {
            let c = &self.0;
            py.detach(|| c.solution(k)).map(Solution).map_err(|e| to_py(py, &e))
        }
    }
}
