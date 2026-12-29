//! The solution: typed results per element, tables, a planner's summary, and how it was
//! computed.
//!
//! Getters return `None` for an element that is out of service or lies in an unsupplied part
//! of the network. Tables carry every element of a kind in id order, units in the column
//! names (`p_bar`, `t_c`, `mdot_kg_per_s`, `heat_kw`), and `NaN` where a value does not exist.
//! A gas network's tables leave out the heat columns and add the normal volume flow,
//! `vdot_norm_m3_per_h` (0 °C, 1.01325 bar), to pipes, feeds, sinks and sources, and its power
//! on the superior calorific value to the last three. Junctions have the quality of their gas.

use core::fmt::Write as _;

use crate::error::Kind;
use crate::fluid::Fluid;
use crate::model::{
    ConsumerId, FeedId, JunctionId, Network, PipeId, PlantId, PumpId, SinkId, SourceId, ValveId,
};
use crate::units::{
    CubicMetresPerSecond, JoulesPerCubicMetre, Kelvin, KilogramsPerSecond, MetresPerSecond, Pascals, Watts,
};

/// Pressure and temperature at a supplied junction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct JunctionResult {
    /// Gauge pressure.
    pub pressure: Pascals,
    /// Temperature.
    pub temperature: Kelvin,
}

/// Flow and heat loss in a pipe.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PipeResult {
    /// Mass flow, positive from `from` to `to`.
    pub mass_flow: KilogramsPerSecond,
    /// Mean velocity, signed like the mass flow.
    pub velocity: MetresPerSecond,
    /// `p_from − p_to`.
    pub pressure_drop: Pascals,
    /// Temperature where the water enters (the upstream end).
    pub inlet_temperature: Kelvin,
    /// Temperature where the water leaves (the downstream end).
    pub outlet_temperature: Kelvin,
    /// Heat lost to the surroundings.
    pub heat_loss: Watts,
    /// Reynolds number.
    pub reynolds: f64,
    /// Darcy friction factor; `None` at zero flow, where it does not exist.
    pub friction_factor: Option<f64>,
    /// A gas's flow as volume at normal conditions (0 °C, 1.01325 bar); `None` for a liquid.
    pub normal_volume_flow: Option<CubicMetresPerSecond>,
}

/// Flow through a valve.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ValveResult {
    /// Mass flow, positive from `from` to `to` (zero when closed).
    pub mass_flow: KilogramsPerSecond,
    /// `p_from − p_to`.
    pub pressure_drop: Pascals,
}

/// Operating point of a pump.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PumpResult {
    /// Mass flow, positive from suction to discharge.
    pub mass_flow: KilogramsPerSecond,
    /// `p_to − p_from`.
    pub lift: Pascals,
    /// Hydraulic power, lift times volume flow.
    pub power: Watts,
}

/// Operating point of a plant.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlantResult {
    /// Mass flow delivered at the outlet.
    pub mass_flow: KilogramsPerSecond,
    /// Pressure at the inlet (return line).
    pub inlet_pressure: Pascals,
    /// Pressure at the outlet (supply line).
    pub outlet_pressure: Pascals,
    /// Temperature of the water coming back.
    pub inlet_temperature: Kelvin,
    /// Supply temperature.
    pub outlet_temperature: Kelvin,
    /// Heat delivered.
    pub heat: Watts,
    /// Hydraulic power of its circulation pump.
    pub pump_power: Watts,
}

/// What a feed or source delivers, or a sink draws.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExternalFlow {
    /// Mass flow (negative: a feed takes from the network).
    pub mass_flow: KilogramsPerSecond,
    /// A gas's flow as volume at normal conditions (0 °C, 1.01325 bar); `None` for a liquid.
    pub normal_volume_flow: Option<CubicMetresPerSecond>,
    /// The power of a gas given by its composition, on the superior calorific value.
    pub power: Option<Watts>,
}

impl ExternalFlow {
    /// `m` kg/s of `gas`, or of a liquid.
    pub(crate) fn new(m: f64, gas: Option<&LocalGas>) -> ExternalFlow {
        ExternalFlow {
            mass_flow: KilogramsPerSecond(m),
            normal_volume_flow: gas.map(|g| CubicMetresPerSecond(m / g.normal_density)),
            power: gas.and_then(|g| g.calorific_value.map(|h| Watts(m / g.normal_density * h.0))),
        }
    }
}

/// A gas somewhere in the network, with what its tables show.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct LocalGas {
    pub fluid: Fluid,
    /// kg/m³.
    pub normal_density: f64,
    /// Superior.
    pub calorific_value: Option<JoulesPerCubicMetre>,
}

impl LocalGas {
    pub fn new(fluid: Fluid) -> LocalGas {
        let normal_density = fluid.normal_density();
        LocalGas { calorific_value: fluid.calorific_value_at(normal_density), normal_density, fluid }
    }

    fn relative_density(&self) -> f64 {
        self.normal_density / crate::fluid::AIR
    }
}

/// Operating point of a consumer.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ConsumerResult {
    /// Mass flow through it.
    pub mass_flow: KilogramsPerSecond,
    /// Supply temperature reaching it.
    pub inlet_temperature: Kelvin,
    /// Return temperature leaving it.
    pub outlet_temperature: Kelvin,
    /// Differential pressure available across it, `p_inlet − p_outlet`.
    pub differential_pressure: Pascals,
    /// Heat drawn.
    pub heat: Watts,
}

/// The figures a planner looks at first.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Summary {
    /// Heat delivered by all plants.
    pub plant_heat: Watts,
    /// Heat drawn by all consumers.
    pub consumer_heat: Watts,
    /// Demand that consumers did not get over a time step because their supply was too cold; 0
    /// in a steady state.
    pub unmet_heat: Watts,
    /// Heat lost by all pipes.
    pub heat_loss: Watts,
    /// Rate at which the water and walls of all pipes gain heat over a time step
    /// ([`crate::Batch::time_step`]); 0 in a steady state.
    pub stored_heat: Watts,
    /// Net enthalpy rate entering with feeds and sources, less withdrawals (liquid only).
    /// Specific enthalpy is relative to 0 °C. See [`Self::heat_residual`].
    pub boundary_heat: Option<Watts>,
    /// Hydraulic power of all pumps and plant circulation pumps.
    pub pump_power: Watts,
    /// The consumer with the smallest differential pressure (the worst point).
    pub worst_consumer: Option<(ConsumerId, Pascals)>,
    /// The pipe with the highest velocity.
    pub max_velocity: Option<(PipeId, MetresPerSecond)>,
    /// The supplied junction with the lowest pressure.
    pub min_pressure: Option<(JunctionId, Pascals)>,
}

impl Summary {
    /// Heat surplus in a liquid network, or `None` for isothermal gas.
    ///
    /// Plant heat plus net boundary enthalpy minus consumer demand, pipe losses and stored heat.
    /// This thermal model excludes pump work and kinetic and potential energy changes
    /// (Yan 2022, *Introduction to Engineering Thermodynamics*, §§5.2.2–3).
    #[must_use]
    pub fn heat_residual(&self) -> Option<Watts> {
        self.boundary_heat.map(|net| {
            Watts(self.plant_heat.0 + net.0 - self.consumer_heat.0 - self.heat_loss.0 - self.stored_heat.0)
        })
    }
}

/// How a solution was computed.
#[derive(Clone, Debug, PartialEq)]
pub struct Report {
    /// The crate version.
    pub version: &'static str,
    /// The method.
    pub method: &'static str,
    /// Pressure tolerance reached by every branch, Pa.
    pub pressure_tolerance: f64,
    /// Temperature tolerance of the coupling, K (`NaN` for a gas, whose coupling converges on
    /// the pressure tolerance).
    pub temperature_tolerance: f64,
    /// Coupling iterations (hydraulics and temperatures alternating).
    pub coupling_iterations: u32,
    /// Hydraulic iterations in all.
    pub hydraulic_iterations: u32,
    /// Largest branch residual (Pa) of every hydraulic iteration, in order.
    pub residuals: Vec<f64>,
    /// Largest change of every coupling iteration, in order: temperature (K) for a liquid,
    /// absolute pressure (Pa) for a gas.
    pub coupling_changes: Vec<f64>,
}

/// The steady state of a network.
#[derive(Clone, Debug, PartialEq)]
pub struct Solution {
    pub(crate) network: Network,
    pub(crate) junctions: Vec<Option<JunctionResult>>,
    pub(crate) pipes: Vec<Option<PipeResult>>,
    pub(crate) valves: Vec<Option<ValveResult>>,
    pub(crate) pumps: Vec<Option<PumpResult>>,
    pub(crate) plants: Vec<Option<PlantResult>>,
    pub(crate) feeds: Vec<Option<ExternalFlow>>,
    pub(crate) sinks: Vec<Option<ExternalFlow>>,
    pub(crate) sources: Vec<Option<ExternalFlow>>,
    /// The distinct gases at the junctions, and which one each junction has; empty for a liquid.
    pub(crate) gases: Vec<LocalGas>,
    pub(crate) gas_at: Vec<usize>,
    pub(crate) consumers: Vec<Option<ConsumerResult>>,
    pub(crate) summary: Summary,
    pub(crate) report: Report,
}

impl Solution {
    /// A solution of `net` without a result for any element: the tables' layout.
    pub(crate) fn unsolved(net: &Network) -> Solution {
        Solution {
            network: net.clone(),
            junctions: vec![None; net.junctions.len()],
            pipes: vec![None; net.pipes.len()],
            valves: vec![None; net.valves.len()],
            pumps: vec![None; net.pumps.len()],
            plants: vec![None; net.plants.len()],
            feeds: vec![None; net.feeds.len()],
            sinks: vec![None; net.sinks.len()],
            sources: vec![None; net.sources.len()],
            gases: Vec::new(),
            gas_at: Vec::new(),
            consumers: vec![None; net.consumers.len()],
            summary: Summary::default(),
            report: Report {
                version: env!("CARGO_PKG_VERSION"),
                method: "",
                pressure_tolerance: f64::NAN,
                temperature_tolerance: f64::NAN,
                coupling_iterations: 0,
                hydraulic_iterations: 0,
                residuals: Vec::new(),
                coupling_changes: Vec::new(),
            },
        }
    }

    /// Pressure and temperature at a junction (`None` if unsupplied).
    #[must_use]
    pub fn junction(&self, id: JunctionId) -> Option<&JunctionResult> {
        self.junctions.get(id.0).and_then(Option::as_ref)
    }

    /// Gauge pressure at a junction (`None` if unsupplied).
    #[must_use]
    pub fn pressure(&self, id: JunctionId) -> Option<Pascals> {
        self.junction(id).map(|j| j.pressure)
    }

    /// Temperature at a junction (`None` if unsupplied).
    #[must_use]
    pub fn temperature(&self, id: JunctionId) -> Option<Kelvin> {
        self.junction(id).map(|j| j.temperature)
    }

    /// A pipe's result.
    #[must_use]
    pub fn pipe(&self, id: PipeId) -> Option<&PipeResult> {
        self.pipes.get(id.0).and_then(Option::as_ref)
    }

    /// A valve's result.
    #[must_use]
    pub fn valve(&self, id: ValveId) -> Option<&ValveResult> {
        self.valves.get(id.0).and_then(Option::as_ref)
    }

    /// A pump's result.
    #[must_use]
    pub fn pump(&self, id: PumpId) -> Option<&PumpResult> {
        self.pumps.get(id.0).and_then(Option::as_ref)
    }

    /// A plant's result.
    #[must_use]
    pub fn plant(&self, id: PlantId) -> Option<&PlantResult> {
        self.plants.get(id.0).and_then(Option::as_ref)
    }

    /// A feed's result.
    #[must_use]
    pub fn feed(&self, id: FeedId) -> Option<&ExternalFlow> {
        self.feeds.get(id.0).and_then(Option::as_ref)
    }

    /// A sink's result.
    #[must_use]
    pub fn sink(&self, id: SinkId) -> Option<&ExternalFlow> {
        self.sinks.get(id.0).and_then(Option::as_ref)
    }

    /// A source's result.
    #[must_use]
    pub fn source(&self, id: SourceId) -> Option<&ExternalFlow> {
        self.sources.get(id.0).and_then(Option::as_ref)
    }

    /// The gas at a junction: the mixture of what flows into it. `None` if unsupplied and in a
    /// liquid network.
    ///
    /// ```
    /// use pipegrid::{Component, prelude::*};
    /// let mut net = Network::with_fluid(Fluid::methane());
    /// let [plant, town] = net.junctions();
    /// net.add(Feed::gas(plant, bar(0.5)));
    /// net.add(Source::new(plant, kg_per_s(0.001)).delivering(Fluid::hydrogen()));
    /// net.add(Pipe::new(plant, town, m(500.0), mm(80.0)));
    /// net.add(Sink::with_power(town, kw(1000.0)));
    /// let gas = net.solve()?.gas(town).unwrap().clone();
    /// assert!((gas.fraction(Component::Hydrogen) - 0.33).abs() < 0.01);
    /// # Ok::<(), Error>(())
    /// ```
    #[must_use]
    pub fn gas(&self, id: JunctionId) -> Option<&Fluid> {
        self.local_gas(id.0).map(|g| &g.fluid)
    }

    fn local_gas(&self, j: usize) -> Option<&LocalGas> {
        self.junctions.get(j)?.as_ref()?;
        self.gases.get(*self.gas_at.get(j)?)
    }

    /// A consumer's result.
    #[must_use]
    pub fn consumer(&self, id: ConsumerId) -> Option<&ConsumerResult> {
        self.consumers.get(id.0).and_then(Option::as_ref)
    }

    /// The planner's summary.
    #[must_use]
    pub fn summary(&self) -> &Summary {
        &self.summary
    }

    /// How the solution was computed.
    #[must_use]
    pub fn report(&self) -> &Report {
        &self.report
    }

    /// The network that was solved.
    #[must_use]
    pub fn network(&self) -> &Network {
        &self.network
    }

    /// The table of one kind of element. `Network` and `Fluid` give an empty table.
    #[must_use]
    pub fn table(&self, kind: Kind) -> Table {
        tables::build(self, kind)
    }

    /// Every table, in the order junctions, pipes, valves, pumps, plants, feeds, sinks,
    /// sources, consumers.
    #[must_use]
    pub fn tables(&self) -> Vec<Table> {
        TABLE_KINDS.iter().map(|&k| self.table(k)).collect()
    }
}

/// The kinds that have a table.
pub const TABLE_KINDS: [Kind; 9] = [
    Kind::Junction,
    Kind::Pipe,
    Kind::Valve,
    Kind::Pump,
    Kind::Plant,
    Kind::Feed,
    Kind::Sink,
    Kind::Source,
    Kind::Consumer,
];

/// The values of one column.
#[derive(Clone, Debug, PartialEq)]
pub enum Values {
    /// Numbers (`NaN` where none exists).
    F64(Vec<f64>),
    /// Integers (ids, junction references).
    I64(Vec<i64>),
    /// Flags.
    Bool(Vec<bool>),
    /// Optional text (names).
    Text(Vec<Option<String>>),
}

impl Values {
    /// The number of rows.
    #[must_use]
    pub fn len(&self) -> usize {
        match self {
            Values::F64(v) => v.len(),
            Values::I64(v) => v.len(),
            Values::Bool(v) => v.len(),
            Values::Text(v) => v.len(),
        }
    }

    /// Whether there are no rows.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

/// One named column.
#[derive(Clone, Debug, PartialEq)]
pub struct Column {
    /// The column name, with its unit.
    pub name: &'static str,
    /// The values, one per row.
    pub values: Values,
}

/// A table of one kind of element, one row per element in id order.
#[derive(Clone, Debug, PartialEq)]
pub struct Table {
    /// The table name (`junctions`, `pipes`, …).
    pub name: &'static str,
    /// The columns.
    pub columns: Vec<Column>,
}

impl Table {
    /// A column by name.
    #[must_use]
    pub fn column(&self, name: &str) -> Option<&Values> {
        self.columns.iter().find(|c| c.name == name).map(|c| &c.values)
    }

    /// The number of rows.
    #[must_use]
    pub fn rows(&self) -> usize {
        self.columns.first().map_or(0, |c| c.values.len())
    }

    /// The table as CSV (RFC 4180): a header row, then one row per element; `NaN` as an empty
    /// field.
    #[must_use]
    pub fn to_csv(&self) -> String {
        let mut out = String::new();
        let header: Vec<&str> = self.columns.iter().map(|c| c.name).collect();
        out.push_str(&header.join(","));
        out.push_str("\r\n");
        for row in 0..self.rows() {
            for (i, c) in self.columns.iter().enumerate() {
                if i > 0 {
                    out.push(',');
                }
                match &c.values {
                    Values::F64(v) => {
                        if let Some(x) = v.get(row).filter(|x| x.is_finite()) {
                            let _ = write!(out, "{x}");
                        }
                    }
                    Values::I64(v) => {
                        if let Some(x) = v.get(row) {
                            let _ = write!(out, "{x}");
                        }
                    }
                    Values::Bool(v) => {
                        if let Some(x) = v.get(row) {
                            out.push_str(if *x { "true" } else { "false" });
                        }
                    }
                    Values::Text(v) => {
                        if let Some(Some(s)) = v.get(row) {
                            out.push_str(&csv_text(s));
                        }
                    }
                }
            }
            out.push_str("\r\n");
        }
        out
    }
}

mod tables {
    use super::{Column, ExternalFlow, LocalGas, Solution, Table, Values};
    use crate::error::Kind;
    use crate::gerg::Component;
    use crate::model::PlantControl;
    use crate::units::{CubicMetresPerSecond, JoulesPerCubicMetre, Watts};

    const NAN: f64 = f64::NAN;

    fn col(name: &'static str, values: Values) -> Column {
        Column { name, values }
    }

    fn ids(n: usize) -> Values {
        Values::I64((0..n as i64).collect())
    }

    fn f<T>(rows: &[Option<T>], get: impl Fn(&T) -> f64) -> Values {
        Values::F64(rows.iter().map(|r| r.as_ref().map_or(NAN, &get)).collect())
    }

    fn names<'a>(it: impl Iterator<Item = &'a Option<String>>) -> Values {
        Values::Text(it.cloned().collect())
    }

    fn j(it: impl Iterator<Item = usize>) -> Values {
        Values::I64(it.map(|v| v as i64).collect())
    }

    /// Drop the named columns.
    fn without(mut columns: Vec<Column>, names: &[&str]) -> Vec<Column> {
        columns.retain(|c| !names.contains(&c.name));
        columns
    }

    /// Insert `column` after the column named `after`.
    fn insert_after(columns: &mut Vec<Column>, after: &str, column: Column) {
        let at = columns.iter().position(|c| c.name == after).map_or(columns.len(), |i| i + 1);
        columns.insert(at, column);
    }

    pub(super) fn build(s: &Solution, kind: Kind) -> Table {
        let mut table = liquid(s, kind);
        if !s.network.fluid.is_gas() {
            return table;
        }
        // A gas: no heat columns; its normal volume flow, power and quality.
        table.columns = without(table.columns, &["t_in_c", "t_out_c", "heat_loss_kw"]);
        let external = |rows: &[Option<ExternalFlow>], columns: &mut Vec<Column>| {
            *columns = without(core::mem::take(columns), &["t_c"]);
            let vdot = f(rows, |r| r.normal_volume_flow.map_or(NAN, CubicMetresPerSecond::m3_per_h));
            insert_after(columns, "mdot_kg_per_s", col("vdot_norm_m3_per_h", vdot));
            let power = f(rows, |r| r.power.map_or(NAN, Watts::kw));
            insert_after(columns, "vdot_norm_m3_per_h", col("power_kw", power));
        };
        match kind {
            Kind::Pipe => {
                let vdot = f(&s.pipes, |r| r.normal_volume_flow.map_or(NAN, CubicMetresPerSecond::m3_per_h));
                insert_after(&mut table.columns, "mdot_kg_per_s", col("vdot_norm_m3_per_h", vdot));
            }
            Kind::Feed => external(&s.feeds, &mut table.columns),
            Kind::Sink => external(&s.sinks, &mut table.columns),
            Kind::Source => external(&s.sources, &mut table.columns),
            Kind::Junction => {
                let quality = |get: &dyn Fn(&LocalGas) -> f64| {
                    let of: Vec<f64> = s.gases.iter().map(get).collect();
                    Values::F64(
                        s.junctions
                            .iter()
                            .enumerate()
                            .map(|(j, r)| r.and_then(|_| of.get(*s.gas_at.get(j)?).copied()).unwrap_or(NAN))
                            .collect(),
                    )
                };
                let kwh = |h: Option<JoulesPerCubicMetre>| h.map_or(NAN, JoulesPerCubicMetre::kwh_per_m3);
                table.columns.extend([
                    col(
                        "hydrogen_fraction",
                        quality(&|g| {
                            if g.calorific_value.is_some() {
                                g.fluid.fraction(Component::Hydrogen)
                            } else {
                                NAN
                            }
                        }),
                    ),
                    col("calorific_value_kwh_per_m3", quality(&|g| kwh(g.calorific_value))),
                    col(
                        "wobbe_index_kwh_per_m3",
                        quality(&|g| kwh(g.calorific_value) / g.relative_density().sqrt()),
                    ),
                    col("relative_density", quality(&LocalGas::relative_density)),
                ]);
            }
            _ => {}
        }
        table
    }

    fn liquid(s: &Solution, kind: Kind) -> Table {
        let net = &s.network;
        let p_bar = |j: usize| s.junctions.get(j).and_then(Option::as_ref).map_or(NAN, |r| r.pressure.bar());
        let t_c =
            |j: usize| s.junctions.get(j).and_then(Option::as_ref).map_or(NAN, |r| r.temperature.celsius());
        // A feed out of service holds neither pressure nor temperature.
        let feeds = |get: &dyn Fn(&crate::model::Feed) -> f64| {
            Values::F64(net.feeds.iter().zip(&s.feeds).map(|(x, r)| r.map_or(NAN, |_| get(x))).collect())
        };
        match kind {
            Kind::Junction => Table {
                name: "junctions",
                columns: vec![
                    col("id", ids(net.junctions.len())),
                    col("name", names(net.junctions.iter().map(|x| &x.name))),
                    col("elevation_m", Values::F64(net.junctions.iter().map(|x| x.elevation.0).collect())),
                    col("supplied", Values::Bool(s.junctions.iter().map(Option::is_some).collect())),
                    col("p_bar", f(&s.junctions, |r| r.pressure.bar())),
                    col("t_c", f(&s.junctions, |r| r.temperature.celsius())),
                ],
            },
            Kind::Pipe => Table {
                name: "pipes",
                columns: vec![
                    col("id", ids(net.pipes.len())),
                    col("name", names(net.pipes.iter().map(|x| &x.name))),
                    col("from", j(net.pipes.iter().map(|x| x.from.0))),
                    col("to", j(net.pipes.iter().map(|x| x.to.0))),
                    col("mdot_kg_per_s", f(&s.pipes, |r| r.mass_flow.0)),
                    col("v_m_per_s", f(&s.pipes, |r| r.velocity.0)),
                    col("dp_bar", f(&s.pipes, |r| r.pressure_drop.bar())),
                    col("t_in_c", f(&s.pipes, |r| r.inlet_temperature.celsius())),
                    col("t_out_c", f(&s.pipes, |r| r.outlet_temperature.celsius())),
                    col("heat_loss_kw", f(&s.pipes, |r| r.heat_loss.kw())),
                    col("reynolds", f(&s.pipes, |r| r.reynolds)),
                    col("friction_factor", f(&s.pipes, |r| r.friction_factor.unwrap_or(f64::NAN))),
                ],
            },
            Kind::Valve => Table {
                name: "valves",
                columns: vec![
                    col("id", ids(net.valves.len())),
                    col("name", names(net.valves.iter().map(|x| &x.name))),
                    col("from", j(net.valves.iter().map(|x| x.from.0))),
                    col("to", j(net.valves.iter().map(|x| x.to.0))),
                    col("open", Values::Bool(net.valves.iter().map(|x| x.open).collect())),
                    col("mdot_kg_per_s", f(&s.valves, |r| r.mass_flow.0)),
                    col("dp_bar", f(&s.valves, |r| r.pressure_drop.bar())),
                ],
            },
            Kind::Pump => Table {
                name: "pumps",
                columns: vec![
                    col("id", ids(net.pumps.len())),
                    col("name", names(net.pumps.iter().map(|x| &x.name))),
                    col("from", j(net.pumps.iter().map(|x| x.from.0))),
                    col("to", j(net.pumps.iter().map(|x| x.to.0))),
                    col("mdot_kg_per_s", f(&s.pumps, |r| r.mass_flow.0)),
                    col("lift_bar", f(&s.pumps, |r| r.lift.bar())),
                    col("power_kw", f(&s.pumps, |r| r.power.kw())),
                ],
            },
            Kind::Plant => Table {
                name: "plants",
                columns: vec![
                    col("id", ids(net.plants.len())),
                    col("name", names(net.plants.iter().map(|x| &x.name))),
                    col("inlet", j(net.plants.iter().map(|x| x.inlet.0))),
                    col("outlet", j(net.plants.iter().map(|x| x.outlet.0))),
                    col(
                        "control",
                        Values::Text(
                            net.plants
                                .iter()
                                .map(|x| {
                                    Some(match x.control {
                                        PlantControl::Lift(_) => "lift".to_owned(),
                                        PlantControl::MassFlow(_) => "mass_flow".to_owned(),
                                    })
                                })
                                .collect(),
                        ),
                    ),
                    col("mdot_kg_per_s", f(&s.plants, |r| r.mass_flow.0)),
                    col("p_in_bar", f(&s.plants, |r| r.inlet_pressure.bar())),
                    col("p_out_bar", f(&s.plants, |r| r.outlet_pressure.bar())),
                    col("t_in_c", f(&s.plants, |r| r.inlet_temperature.celsius())),
                    col("t_out_c", f(&s.plants, |r| r.outlet_temperature.celsius())),
                    col("heat_kw", f(&s.plants, |r| r.heat.kw())),
                    col("pump_power_kw", f(&s.plants, |r| r.pump_power.kw())),
                ],
            },
            Kind::Feed => Table {
                name: "feeds",
                columns: vec![
                    col("id", ids(net.feeds.len())),
                    col("name", names(net.feeds.iter().map(|x| &x.name))),
                    col("junction", j(net.feeds.iter().map(|x| x.junction.0))),
                    col("mdot_kg_per_s", f(&s.feeds, |r| r.mass_flow.0)),
                    col("p_bar", feeds(&|x| x.pressure.bar())),
                    col("t_c", feeds(&|x| x.temperature.map_or(NAN, crate::units::Kelvin::celsius))),
                ],
            },
            Kind::Sink => Table {
                name: "sinks",
                columns: vec![
                    col("id", ids(net.sinks.len())),
                    col("name", names(net.sinks.iter().map(|x| &x.name))),
                    col("junction", j(net.sinks.iter().map(|x| x.junction.0))),
                    col("mdot_kg_per_s", f(&s.sinks, |r| r.mass_flow.0)),
                    col("p_bar", Values::F64(net.sinks.iter().map(|x| p_bar(x.junction.0)).collect())),
                    col("t_c", Values::F64(net.sinks.iter().map(|x| t_c(x.junction.0)).collect())),
                ],
            },
            Kind::Source => Table {
                name: "sources",
                columns: vec![
                    col("id", ids(net.sources.len())),
                    col("name", names(net.sources.iter().map(|x| &x.name))),
                    col("junction", j(net.sources.iter().map(|x| x.junction.0))),
                    col("mdot_kg_per_s", f(&s.sources, |r| r.mass_flow.0)),
                    col("p_bar", Values::F64(net.sources.iter().map(|x| p_bar(x.junction.0)).collect())),
                    col(
                        "t_c",
                        Values::F64(
                            net.sources
                                .iter()
                                .map(|x| {
                                    x.temperature
                                        .map_or_else(|| t_c(x.junction.0), crate::units::Kelvin::celsius)
                                })
                                .collect(),
                        ),
                    ),
                ],
            },
            Kind::Consumer => Table {
                name: "consumers",
                columns: vec![
                    col("id", ids(net.consumers.len())),
                    col("name", names(net.consumers.iter().map(|x| &x.name))),
                    col("inlet", j(net.consumers.iter().map(|x| x.inlet.0))),
                    col("outlet", j(net.consumers.iter().map(|x| x.outlet.0))),
                    col("mdot_kg_per_s", f(&s.consumers, |r| r.mass_flow.0)),
                    col("t_in_c", f(&s.consumers, |r| r.inlet_temperature.celsius())),
                    col("t_out_c", f(&s.consumers, |r| r.outlet_temperature.celsius())),
                    col("dp_bar", f(&s.consumers, |r| r.differential_pressure.bar())),
                    col("heat_kw", f(&s.consumers, |r| r.heat.kw())),
                ],
            },
            Kind::Network | Kind::Fluid | Kind::Reservoir | Kind::Tank => {
                Table { name: kind.as_str(), columns: Vec::new() }
            }
        }
    }
}

/// Text as a quoted CSV field (RFC 4180, §2).
pub(crate) fn csv_text(text: &str) -> String {
    format!("\"{}\"", text.replace('"', "\"\""))
}
