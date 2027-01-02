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
    Batch, BatchSolution as RsBatchSolution, Cancel, Component, ElementRef, Error as RsError, Group,
    JunctionId, Kind, Limits, Network as RsNetwork, Options, PlantId, Quantity, Score, Sensor, SetBy,
    Solution as RsSolution, Summary, SupplyCurve as RsSupplyCurve, SupplySearch, Table, Values, epanet,
};
use std::sync::{Arc, Mutex, PoisonError, mpsc};
use std::time::Duration;

use pyo3::exceptions::{PyIndexError, PyKeyError, PyRuntimeError, PyValueError};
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
    // The simulation of a water network says when it failed.
    let (e, time_s) = match e {
        RsError::At { time_s, error } => (&**error, Some(*time_s)),
        e => (e, None),
    };
    value.setattr("time_s", time_s)?;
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
    let cause = if let RsError::At { error, .. } = e { &**error } else { e };
    let err = match cause {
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

/// Solver settings as they cross: pressure tolerance in Pa, temperature tolerance in K, hydraulic
/// and coupling iteration limits; `None` keeps the crate's default.
type RawOptions = (Option<f64>, Option<f64>, Option<u32>, Option<u32>);

fn options((pressure, temperature, iterations, couplings): RawOptions) -> Options {
    let d = Options::default();
    Options {
        pressure_tolerance: pressure.map_or(d.pressure_tolerance, Pascals),
        temperature_tolerance: temperature.map_or(d.temperature_tolerance, KelvinDelta),
        max_iterations: iterations.unwrap_or(d.max_iterations),
        max_coupling_iterations: couplings.unwrap_or(d.max_coupling_iterations),
    }
}

/// Run `f` on `batch` without the GIL, until Ctrl-C.
fn run<T: Send>(
    py: Python<'_>,
    batch: Batch,
    f: impl FnOnce(&Batch) -> Result<T, RsError> + Send,
) -> PyResult<T> {
    interruptible(py, |cancel| f(&batch.cancel_on(cancel)))
}

/// Run `f` without the GIL. Signals are looked at while it runs: Ctrl-C cancels it and raises
/// `KeyboardInterrupt`.
fn interruptible<T: Send>(
    py: Python<'_>,
    f: impl FnOnce(&Cancel) -> Result<T, RsError> + Send,
) -> PyResult<T> {
    let cancel = &Cancel::new();
    py.detach(|| {
        std::thread::scope(|scope| {
            let (done, finished) = mpsc::channel();
            scope.spawn(move || done.send(f(cancel)));
            loop {
                match finished.recv_timeout(Duration::from_millis(50)) {
                    Ok(result) => return result.map_err(|e| Python::attach(|py| to_py(py, &e))),
                    Err(mpsc::RecvTimeoutError::Timeout) => {
                        if let Err(signal) = Python::attach(|py| py.check_signals()) {
                            cancel.cancel();
                            return Err(signal);
                        }
                    }
                    // The worker panicked: the scope reports it.
                    Err(mpsc::RecvTimeoutError::Disconnected) => {
                        return Err(PyRuntimeError::new_err("the solver stopped unexpectedly"));
                    }
                }
            }
        })
    })
}

fn f64_bytes<'py>(py: Python<'py>, values: impl IntoIterator<Item = f64>) -> Bound<'py, PyBytes> {
    PyBytes::new(py, &values.into_iter().flat_map(f64::to_le_bytes).collect::<Vec<u8>>())
}

fn i64_bytes<'py>(py: Python<'py>, values: impl IntoIterator<Item = i64>) -> Bound<'py, PyBytes> {
    PyBytes::new(py, &values.into_iter().flat_map(i64::to_le_bytes).collect::<Vec<u8>>())
}

/// A column of a table: name, dtype, and bytes for numbers and flags or a list for text.
type RawColumn<'py> = (&'static str, &'static str, Bound<'py, PyAny>);

fn raw_table<'py>(py: Python<'py>, table: &Table) -> PyResult<Vec<RawColumn<'py>>> {
    table
        .columns
        .iter()
        .map(|c| {
            let (dtype, payload) = match &c.values {
                Values::F64(v) => ("f8", f64_bytes(py, v.iter().copied()).into_any()),
                Values::I64(v) => ("i8", i64_bytes(py, v.iter().copied()).into_any()),
                Values::Bool(v) => (
                    "bool",
                    PyBytes::new(py, &v.iter().map(|x| u8::from(*x)).collect::<Vec<u8>>()).into_any(),
                ),
                Values::Text(v) => ("str", PyList::new(py, v.iter().map(Option::as_deref))?.into_any()),
            };
            Ok((c.name, dtype, payload))
        })
        .collect()
}

/// An element id as a table value; -1 for none.
fn id(i: Option<usize>) -> i64 {
    i.and_then(|i| i64::try_from(i).ok()).unwrap_or(-1)
}

/// A profile as it crosses: (kind, field, ids or `None` for every element, shared flag, scenario-major
/// little-endian f64 values).
type RawProfile<'a> = (String, String, Option<Vec<usize>>, bool, Bound<'a, PyBytes>);

/// A batch as it crosses: scenarios, profiles, threads, independent, time step in s, scenario
/// limit.
type RawBatch<'a> = (usize, Vec<RawProfile<'a>>, Option<usize>, bool, Option<f64>, Option<u64>);

fn batch(net: &RsNetwork, raw: RawBatch<'_>) -> PyResult<Batch> {
    let (scenarios, profiles, threads, independent, time_step_s, max_scenarios) = raw;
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
        // What every error has, also one raised in Python.
        let error = py.get_type::<Error>();
        error.setattr("time_s", py.None())?;
        m.add("Error", error)?;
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

    /// An EPANET input file.
    #[pyclass(module = "pipegrid._native", frozen)]
    struct Inp(Mutex<epanet::Inp>);

    impl Inp {
        /// Read the file. The lock is free again before a Python exception is made, as in
        /// [`Network::change`].
        fn with<T>(&self, read: impl FnOnce(&epanet::Inp) -> T) -> T {
            read(&self.0.lock().unwrap_or_else(PoisonError::into_inner))
        }
    }

    /// Nodes or links over time: times, ids, kinds and columns as bytes.
    type RawSeries<'py> =
        (Vec<u32>, Vec<String>, Vec<&'static str>, Vec<(&'static str, Bound<'py, PyBytes>)>);

    fn raw_series<'py>(py: Python<'py>, s: epanet::Series) -> RawSeries<'py> {
        let columns = s.columns.into_iter().map(|c| (c.name, f64_bytes(py, c.values))).collect();
        (s.times_s, s.ids, s.kinds.into_iter().map(Kind::as_str).collect(), columns)
    }

    #[pymethods]
    impl Inp {
        #[new]
        #[pyo3(signature = (data, max_bytes=None, max_elements=None))]
        fn new(
            py: Python<'_>,
            data: &[u8],
            max_bytes: Option<u64>,
            max_elements: Option<u64>,
        ) -> PyResult<Inp> {
            let l = limits(max_bytes, max_elements);
            py.detach(|| epanet::Inp::from_bytes_with(data, &l))
                .map(|inp| Inp(Mutex::new(inp)))
                .map_err(|e| to_py(py, &e))
        }

        fn copy(&self) -> Inp {
            Inp(Mutex::new(self.with(Clone::clone)))
        }

        fn to_bytes<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
            PyBytes::new(py, &self.with(epanet::Inp::to_bytes))
        }

        fn text(&self) -> String {
            self.with(ToString::to_string)
        }

        fn value(&self, py: Python<'_>, section: &str, id: &str, field: &str) -> PyResult<Option<String>> {
            self.with(|inp| inp.get(section, id, field).map(|v| v.map(str::to_owned)))
                .map_err(|e| to_py(py, &e))
        }

        fn set(&self, py: Python<'_>, section: &str, id: &str, field: &str, value: &str) -> PyResult<()> {
            let result = self.0.lock().unwrap_or_else(PoisonError::into_inner).set(section, id, field, value);
            result.map_err(|e| to_py(py, &e))
        }

        /// Section, line, what and whether it blocks a simulation.
        fn remarks(&self) -> Vec<(String, usize, String, bool)> {
            let remarks = self.with(epanet::Inp::remarks);
            remarks.into_iter().map(|r| (r.section, r.line, r.what, r.blocks)).collect()
        }

        /// Nodes, links, events (time, kind, id, change), pumps, totals by name and the number of
        /// steps.
        #[allow(clippy::type_complexity)]
        fn simulate<'py>(
            &self,
            py: Python<'py>,
            pressure_tolerance_pa: Option<f64>,
            max_iterations: Option<u32>,
            allow_below_vacuum: bool,
        ) -> PyResult<(
            RawSeries<'py>,
            RawSeries<'py>,
            Vec<(u32, &'static str, String, String)>,
            Vec<(String, f64, f64, f64, f64, f64, f64)>,
            Vec<(&'static str, f64)>,
            usize,
        )> {
            let inp = self.with(Clone::clone);
            let d = epanet::Options::default();
            let options = epanet::Options {
                pressure_tolerance: pressure_tolerance_pa.map_or(d.pressure_tolerance, Pascals),
                max_iterations: max_iterations.unwrap_or(d.max_iterations),
                allow_below_vacuum,
            };
            let run = interruptible(py, |cancel| inp.simulate_with(&options, cancel))?;
            let totals = vec![
                ("supplied_m3", run.supplied_m3),
                ("drawn_m3", run.drawn_m3),
                ("leaked_m3", run.leaked_m3),
                ("stored_m3", run.stored_m3),
                ("spilled_m3", run.spilled_m3),
                ("missing_m3", run.missing_m3),
                ("residual_m3", run.residual_m3()),
                ("energy_kwh", run.energy_kwh()),
                ("peak_kw", run.peak_kw),
                ("demand_charge", run.demand_charge),
                ("cost", run.cost()),
            ];
            let events = run.events.into_iter().map(|e| {
                (e.time_s, e.element.kind.as_str(), e.element.name.unwrap_or_default(), e.change.to_string())
            });
            let pumps = run
                .pumps
                .into_iter()
                .map(|p| (p.id, p.running_h, p.volume_m3, p.energy_kwh, p.efficiency, p.peak_kw, p.cost));
            Ok((
                raw_series(py, run.nodes),
                raw_series(py, run.links),
                events.collect(),
                pumps.collect(),
                totals,
                run.steps,
            ))
        }
    }

    /// A network being built or loaded. A solve works on a snapshot, so another thread may go on
    /// building; elements are copied only then.
    #[pyclass(module = "pipegrid._native", frozen)]
    struct Network(Mutex<Arc<RsNetwork>>);

    impl Network {
        fn new(net: RsNetwork) -> Network {
            Network(Mutex::new(Arc::new(net)))
        }

        /// Change the network. The lock is free again when this returns: making a Python
        /// exception releases the GIL, and a thread that then waited here would hold it.
        fn change<T>(&self, change: impl FnOnce(&mut RsNetwork) -> T) -> T {
            let mut net = self.0.lock().unwrap_or_else(PoisonError::into_inner);
            change(Arc::make_mut(&mut net))
        }

        fn get(&self) -> Arc<RsNetwork> {
            self.0.lock().unwrap_or_else(PoisonError::into_inner).clone()
        }
    }

    #[pymethods]
    impl Network {
        /// A network from pipegrid or pandapipes JSON text.
        #[staticmethod]
        #[pyo3(signature = (text, max_bytes=None, max_elements=None))]
        fn from_json(
            py: Python<'_>,
            text: &str,
            max_bytes: Option<u64>,
            max_elements: Option<u64>,
        ) -> PyResult<Network> {
            let l = limits(max_bytes, max_elements);
            py.detach(|| RsNetwork::from_json_with(text, &l)).map(Network::new).map_err(|e| to_py(py, &e))
        }

        fn copy(&self) -> Network {
            Network(Mutex::new(self.get()))
        }

        /// Add one element given as a pipegrid JSON object; returns its id.
        fn add(&self, py: Python<'_>, kind_name: &str, element: &str) -> PyResult<usize> {
            let k = kind(kind_name)?;
            self.change(|net| net.add_json(k, element)).map_err(|e| to_py(py, &e))
        }

        /// Replace one element by a pipegrid JSON object.
        fn replace(&self, py: Python<'_>, table: &str, index: usize, element: &str) -> PyResult<()> {
            let k = table_kind(table)?;
            self.change(|net| net.replace_json(k, index, element)).map_err(|e| to_py(py, &e))
        }

        /// One normalized input record, before any scenario overrides.
        fn element_json(&self, py: Python<'_>, table: &str, index: usize) -> PyResult<String> {
            self.get().element_json(table_kind(table)?, index).map_err(|e| to_py(py, &e))
        }

        /// The name of every element of a table.
        fn names(&self, table: &str) -> PyResult<Vec<Option<String>>> {
            Ok(self.get().names(table_kind(table)?).into_iter().map(|n| n.map(str::to_owned)).collect())
        }

        /// The ids of a table's elements with this name.
        fn named(&self, table: &str, name: &str) -> PyResult<Vec<usize>> {
            let (net, k) = (self.get(), table_kind(table)?);
            let names = net.names(k).into_iter().enumerate();
            Ok(names.filter(|(_, n)| *n == Some(name)).map(|(i, _)| i).collect())
        }

        #[getter]
        fn ambient_c(&self) -> f64 {
            self.get().ambient.celsius()
        }

        #[setter]
        fn set_ambient_c(&self, value: f64) {
            self.change(|net| net.ambient = pipegrid::units::celsius(value));
        }

        /// The network as pipegrid JSON.
        fn to_json(&self) -> String {
            self.get().to_json()
        }

        fn __len__(&self) -> usize {
            self.get().len()
        }

        /// The number of elements of a table's kind (1 for `network`).
        fn count(&self, kind_name: &str) -> PyResult<usize> {
            Ok(self.get().count(profile_kind(kind_name)?))
        }

        fn check_scenarios(&self, py: Python<'_>, count: usize, maximum: Option<u64>) -> PyResult<()> {
            let mut limits = Limits::default();
            if let Some(maximum) = maximum {
                limits.scenarios = maximum;
            }
            limits.check_scenarios(count).map_err(|e| to_py(py, &e))
        }

        #[pyo3(signature = (raw, keep=None, columns=None))]
        fn batch_output_bytes(
            &self,
            py: Python<'_>,
            raw: RawBatch<'_>,
            keep: Option<Vec<String>>,
            columns: Option<Selection>,
        ) -> PyResult<u64> {
            let net = self.get();
            let b = output(batch(&net, raw)?, keep, columns)?;
            py.detach(|| net.batch_output_bytes(&b)).map_err(|e| to_py(py, &e))
        }

        fn check_service(
            &self,
            py: Python<'_>,
            raw: RawBatch<'_>,
            solver: RawOptions,
        ) -> PyResult<ServiceReport> {
            let net = self.get();
            run(py, batch(&net, raw)?, |b| net.check_service(b, &options(solver))).map(ServiceReport)
        }

        /// Solve the scenarios of a batch.
        #[pyo3(signature = (raw, solver, keep=None, columns=None, max_output_bytes=None))]
        fn solve_batch(
            &self,
            py: Python<'_>,
            raw: RawBatch<'_>,
            solver: RawOptions,
            keep: Option<Vec<String>>,
            columns: Option<Selection>,
            max_output_bytes: Option<u64>,
        ) -> PyResult<BatchSolution> {
            let net = self.get();
            let mut b = output(batch(&net, raw)?, keep, columns)?;
            if let Some(limit) = max_output_bytes {
                b = b.max_output_bytes(limit);
            }
            run(py, b, |b| net.solve_batch(b, &options(solver))).map(BatchSolution)
        }

        /// The error of a schedule per sensor.
        fn score(
            &self,
            py: Python<'_>,
            raw: RawBatch<'_>,
            sensors: Vec<RawSensor<'_>>,
            solver: RawOptions,
        ) -> PyResult<Vec<RawScore>> {
            let net = self.get();
            let sensors = read_sensors(sensors)?;
            let scores = run(py, batch(&net, raw)?, |b| net.score(b, &sensors, &options(solver)))?;
            Ok(scores.iter().map(raw_score).collect())
        }

        /// Fit one factor per group: the corrected network, (value, standard error) per group,
        /// the scores, the misfit and the iterations.
        #[allow(clippy::type_complexity)]
        fn calibrate(
            &self,
            py: Python<'_>,
            raw: RawBatch<'_>,
            sensors: Vec<RawSensor<'_>>,
            groups: Vec<(String, String, Vec<usize>)>,
            solver: RawOptions,
        ) -> PyResult<(Network, Vec<(f64, f64)>, Vec<RawScore>, f64, u32)> {
            let net = self.get();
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
            let c = run(py, batch(&net, raw)?, |b| net.calibrate(b, &sensors, &groups, &options(solver)))?;
            Ok((
                Network::new(c.network),
                c.factors.iter().map(|f| (f.value, f.std_error)).collect(),
                c.scores.iter().map(raw_score).collect(),
                c.misfit,
                c.iterations,
            ))
        }

        /// The lowest supply temperature of every scenario between `floor_c` and `ceiling_c`.
        #[pyo3(signature = (raw, solver, floor_c, ceiling_c, tolerance_k=None, plants=None))]
        #[allow(clippy::too_many_arguments)]
        fn lowest_supply(
            &self,
            py: Python<'_>,
            raw: RawBatch<'_>,
            solver: RawOptions,
            floor_c: f64,
            ceiling_c: f64,
            tolerance_k: Option<f64>,
            plants: Option<Vec<usize>>,
        ) -> PyResult<SupplyCurve> {
            let net = self.get();
            let mut search = SupplySearch::new(celsius(floor_c), celsius(ceiling_c));
            if let Some(t) = tolerance_k {
                search = search.tolerance(KelvinDelta(t));
            }
            if let Some(p) = plants {
                search = search.plants(&p.into_iter().map(PlantId::from_index).collect::<Vec<_>>());
            }
            run(py, batch(&net, raw)?, |b| net.lowest_supply(b, &search, &options(solver))).map(SupplyCurve)
        }

        fn solve(&self, py: Python<'_>, solver: RawOptions) -> PyResult<Solution> {
            let net = self.get();
            py.detach(|| net.solve_with(&options(solver))).map(Solution).map_err(|e| to_py(py, &e))
        }
    }

    /// A converged steady state.
    #[pyclass(module = "pipegrid._native", frozen)]
    struct Solution(RsSolution);

    impl Solution {
        /// An `IndexError` for a junction that does not exist.
        fn known(&self, junction: usize) -> PyResult<()> {
            if junction < self.0.network().junctions.len() {
                return Ok(());
            }
            Err(PyIndexError::new_err(format!("there is no junction {junction}")))
        }
    }

    #[pymethods]
    impl Solution {
        fn service(&self, py: Python<'_>) -> PyResult<ServiceReport> {
            let service = py.detach(|| self.0.service()).map_err(|e| to_py(py, &e))?;
            Ok(ServiceReport(pipegrid::ServiceReport::from_hours(vec![Ok(service)])))
        }

        /// The mole fractions at a junction, without the components that are absent.
        fn gas<'py>(&self, py: Python<'py>, junction: usize) -> PyResult<Option<Bound<'py, PyDict>>> {
            self.known(junction)?;
            let Some(gas) = self.0.gas(JunctionId::from_index(junction)) else { return Ok(None) };
            if gas.calorific_value().is_none() {
                return Ok(None);
            }
            let out = PyDict::new(py);
            for c in Component::ALL {
                let x = gas.fraction(c);
                if x > 0.0 {
                    out.set_item(c.name(), x)?;
                }
            }
            Ok(Some(out))
        }

        /// One table as (column, dtype, payload) triples.
        fn table<'py>(&self, py: Python<'py>, name: &str) -> PyResult<Vec<RawColumn<'py>>> {
            raw_table(py, &py.detach(|| table_kind(name).map(|k| self.0.table(k)))?)
        }

        /// The route to a junction, or from it; `None` if it is unsupplied.
        fn route<'py>(
            &self,
            py: Python<'py>,
            junction: usize,
            from: bool,
        ) -> PyResult<Option<Vec<RawColumn<'py>>>> {
            self.known(junction)?;
            let id = JunctionId::from_index(junction);
            let route = py.detach(|| if from { self.0.route_from(id) } else { self.0.route_to(id) });
            route.map(|t| raw_table(py, &t)).transpose()
        }

        /// The planner's summary, as one row of [`BatchSolution::summary`].
        fn summary<'py>(&self, py: Python<'py>) -> Vec<RawColumn<'py>> {
            summary_columns(py, &[Some(self.0.summary())])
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
                    SetBy::Infeasible(_) => "infeasible",
                    SetBy::DifferentialPressure(_) => "dp",
                })
            });
            let consumer = points.iter().map(|p| {
                id(p.and_then(|p| match p.set_by {
                    SetBy::Supply(c) | SetBy::DifferentialPressure(c) => Some(c.index()),
                    SetBy::Infeasible(c) => c.map(pipegrid::ConsumerId::index),
                    SetBy::Floor => None,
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
