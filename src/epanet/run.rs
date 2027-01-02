//! Pressures and flows over the duration of an INP file (extended-period simulation, EPANET
//! manual, §3.2).
//!
//! At each instant the heads of tanks and reservoirs and the demands are known, and one steady
//! solve by [`hydraulic`] gives the rest. The tanks then fill or drain at those flows until the
//! next instant: the hydraulic, pattern or report step, a control's time, or the second in
//! which a tank becomes full or empty or reaches the level of a control, whichever is first.
//!
//! Check valves, pumps and the pipes at a full or empty tank pass water one way only. Which of
//! them close is found in two solves: one in which they resist reverse flow very steeply, a
//! convex problem with one answer, and one without the closed ones. The second is checked: no
//! open one runs backwards, no closed one would run forwards.
//!
//! A flow-control valve (FCV) is a bound on the flow of its link, an emitter a link from its junction
//! to a node without pressure, and demand that depends on pressure such a link with the bounds 0
//! and the full demand. All of them increase with the pressure that drives them, so the problem
//! stays convex and has one answer (Piller et al. 2020, see [`Bounds`]). An emitter gives
//! `q = c·p^γ`, a demand `d·((p − p_min)/(p_req − p_min))^e` (Wagner, J.M., Shamir, U. & Marks, D.H.
//! (1988), Water distribution reliability: simulation methods, J. Water Resour. Plann. Manage.
//! 114(3):276–294, doi:10.1061/(ASCE)0733-9496(1988)114:3(276)).
//!
//! Leaks are such links too: `c·√p` for the area a pipe's leaks have without pressure and `c·p^1.5` for
//! what the pressure adds to it, half of each pipe's at either end.
//!
//! A pressure-reducing valve (PRV) lets water pass one way and adds the loss `ℓ` that keeps its
//! outlet at its pressure `s`: `ℓ = max(0, p_in − R(q) − s)`. With `ℓ` given, the network is the
//! convex problem above, so the valve's three states are one equation for `ℓ` instead of guesses:
//! fully open at `ℓ = 0`, throttling at `ℓ > 0`, and closed where the outlet is above both `s` and
//! what is left of the inlet's pressure. A PRV has no content of its own to minimise (Deuerlein,
//! J., Simpson, A.R. & Dempe, S. (2009), J. Hydraul. Eng. 135(11):970–982,
//! doi:10.1061/(ASCE)HY.1943-7900.0000108); [`Simulation::solve`] finds `ℓ` by Newton's method.
//! A pressure-sustaining valve (PSV) is its mirror image: `ℓ = max(0, s − p_out − R(q))` keeps its
//! inlet at `s`.

use std::collections::{BTreeMap, HashMap};

use super::Inp;
use super::model::{
    Action, Control, Curve, DAY, Device, Drive, G, Headloss, Link, Model, RHO, Valve, When, line, read,
};
use super::rules::{self, Quantity};
use crate::batch::{BatchColumn, Cancel};
use crate::error::{ElementRef, Error, Kind, NotConverged, Stage};
use crate::limits::Limits;
use crate::math::pow;
use crate::solve::hydraulic::{self, Bounds, Edge, Failure, Law, Outcome, Settings, System};
use crate::units::{ATMOSPHERE, Pascals};

/// Pa per metre of head in the solver.
const WEIGHT: f64 = RHO * G;
/// Levels closer than this are equal, m.
const LEVEL: f64 = 1e-9;
/// Below this velocity a pipe's power law is taken as linear, m/s: less than 1e-7 m of head
/// per 100 m of pipe.
const CREEP: f64 = 1e-4;
/// How far beyond an FCV's setting a flow can only be forced, by more than 100 bar.
const FORCED: f64 = 1e-5;
/// A valve without loss: 1 m³/s takes 0.01 mm of head.
const NO_LOSS: f64 = 1e-5;
/// Less than this flow through a junction is none, kg/s.
const STILL: f64 = 1e-5;
/// Flow a one-way link may carry backwards (kg/s) and pressure it may withhold (Pa).
const BACKWARDS: f64 = 1e-6;
const WITHHELD: f64 = 0.1;
/// How far a step may take a valve's loss beyond the one that closes it at the present inlet
/// pressure, Pa: 1 m of head.
const BEYOND: f64 = WEIGHT;
/// Rounds of Newton's method for the losses of the valves that hold a pressure.
const VALVE_ROUNDS: u32 = 120;
/// Rounds after which a valve whose loss still outruns its bound is closed.
const PATIENCE: u32 = 8;

/// A pipe that would lose this much pressure at its flow is too thin for it, Pa: 1,000 km of head.
const ABSURD: f64 = 1e10;

/// Settings of [`Inp::simulate_with`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Options {
    /// Largest pressure residual (default 1 mPa).
    pub pressure_tolerance: Pascals,
    /// Limit of the iterations of each hydraulic solve (default 100).
    pub max_iterations: u32,
    /// Go on where a pressure falls below vacuum (default `false`: an error). No water flows like
    /// that, so such a result only shows where and how much pressure is missing;
    /// [`Change::BelowVacuum`] names the junctions.
    pub allow_below_vacuum: bool,
}

impl Default for Options {
    fn default() -> Options {
        let d = crate::Options::default();
        Options {
            pressure_tolerance: d.pressure_tolerance,
            max_iterations: d.max_iterations,
            allow_below_vacuum: false,
        }
    }
}

/// What happened to an element during a run.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Change {
    /// A control or rule opened a link or switched a pump on.
    Opened,
    /// A control or rule closed a link or switched a pump off.
    Closed,
    /// A control or rule set a pump's speed, the pressure of a PRV, PSV or PBV in bar, the flow of
    /// an FCV in L/s, the loss coefficient of a TCV or the opening of a PCV in percent.
    Set(f64),
    /// A tank reached its maximum level: it takes no more water, or spills if it may overflow.
    Full,
    /// A tank reached its minimum level: it gives no more water.
    Empty,
    /// The pressure of a junction fell below vacuum for the first time
    /// ([`Options::allow_below_vacuum`]).
    BelowVacuum,
}

impl core::fmt::Display for Change {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Change::Opened => f.write_str("opened"),
            Change::Closed => f.write_str("closed"),
            Change::Set(v) => write!(f, "set to {v}"),
            Change::Full => f.write_str("full"),
            Change::Empty => f.write_str("empty"),
            Change::BelowVacuum => f.write_str("below vacuum"),
        }
    }
}

/// A change and when it happened.
#[derive(Clone, Debug, PartialEq)]
pub struct Event {
    /// Seconds from the start.
    pub time_s: u32,
    /// The link, tank or junction.
    pub element: ElementRef,
    /// What happened.
    pub change: Change,
}

/// Results of all nodes or all links over time. A column holds `times · ids` values, time by
/// time; `NaN` where a node is cut off from every tank and reservoir, or stands without flow higher
/// than the pressure carries water.
#[derive(Clone, Debug, PartialEq)]
pub struct Series {
    /// Seconds from the start.
    pub times_s: Vec<u32>,
    /// The ids in the file.
    pub ids: Vec<String>,
    /// The kind of each element.
    pub kinds: Vec<Kind>,
    /// The columns. Nodes: `head_m`, `p_bar` and `demand_l_per_s`, for a tank or reservoir the
    /// flow into it; under pressure-driven demand also `missing_l_per_s`, the demand not met; with
    /// leaks also `leakage_l_per_s`, a part of the demand.
    /// Links: `flow_l_per_s`, `velocity_m_per_s`, `headloss_m` (negative across a pump) and `open`,
    /// 1 or 0; with pumps also `power_kw`, the electricity a pump draws; with leaks also
    /// `leakage_l_per_s`, which leaves a pipe beside its flow.
    pub columns: Vec<BatchColumn>,
    index: HashMap<String, usize>,
}

impl Series {
    fn new<'a>(elements: impl Iterator<Item = (&'a str, Kind)>, columns: &[&'static str]) -> Series {
        let (ids, kinds): (Vec<String>, Vec<Kind>) = elements.map(|(id, k)| (id.to_owned(), k)).unzip();
        Series {
            times_s: Vec::new(),
            index: ids.iter().enumerate().map(|(i, id)| (id.clone(), i)).collect(),
            ids,
            kinds,
            columns: columns.iter().map(|name| BatchColumn { name, values: Vec::new() }).collect(),
        }
    }

    fn push(&mut self, row: impl Iterator<Item = f64>) {
        for (c, v) in self.columns.iter_mut().zip(row) {
            c.values.push(v);
        }
    }

    /// A column by name.
    #[must_use]
    pub fn column(&self, name: &str) -> Option<&[f64]> {
        self.columns.iter().find(|c| c.name == name).map(|c| c.values.as_slice())
    }

    /// The results of one element by its id in the file.
    #[must_use]
    pub fn get(&self, id: &str) -> Option<Row<'_>> {
        self.index.get(id).map(|&index| Row { series: self, index })
    }

    /// One line per time and element.
    #[must_use]
    pub fn to_csv(&self) -> String {
        use std::fmt::Write as _;
        let mut out = String::from("time_s,id,element");
        for c in &self.columns {
            let _ = write!(out, ",{}", c.name);
        }
        out.push('\n');
        let n = self.ids.len();
        for (k, t) in self.times_s.iter().enumerate() {
            for (i, (id, kind)) in self.ids.iter().zip(&self.kinds).enumerate() {
                let _ = write!(out, "{t},{},{}", crate::results::csv_text(id), kind.as_str());
                for c in &self.columns {
                    match c.values.get(k * n + i) {
                        Some(v) if v.is_finite() => {
                            let _ = write!(out, ",{v}");
                        }
                        _ => out.push(','),
                    }
                }
                out.push('\n');
            }
        }
        out
    }
}

/// One element's results over time.
#[derive(Clone, Copy, Debug)]
pub struct Row<'a> {
    series: &'a Series,
    index: usize,
}

impl Row<'_> {
    /// The value of `column` at the `k`-th time.
    #[must_use]
    pub fn get(&self, column: &str, k: usize) -> Option<f64> {
        let at = k.checked_mul(self.series.ids.len())?.checked_add(self.index)?;
        self.series.column(column)?.get(at).copied()
    }

    /// The values of `column` over time.
    #[must_use]
    pub fn values(&self, column: &str) -> Option<Vec<f64>> {
        let values = self.series.column(column)?;
        Some(values.iter().skip(self.index).step_by(self.series.ids.len().max(1)).copied().collect())
    }
}

/// What a pump did over a run.
#[derive(Clone, Debug, PartialEq)]
pub struct Pumping {
    /// Its id in the file.
    pub id: String,
    /// How long it ran, h.
    pub running_h: f64,
    /// Water it lifted, m³.
    pub volume_m3: f64,
    /// Electricity it took, kWh.
    pub energy_kwh: f64,
    /// The share of that energy that reached the water; `NaN` if it never ran.
    pub efficiency: f64,
    /// Its highest electrical power, kW.
    pub peak_kw: f64,
    /// The price of its energy, in the currency of the file.
    pub cost: f64,
}

/// The results of [`Inp::simulate`].
#[derive(Clone, Debug, PartialEq)]
pub struct Run {
    /// Junctions, reservoirs and tanks, in this order, at the report times.
    pub nodes: Series,
    /// Pipes, pumps and valves, in this order, at the report times.
    pub links: Series,
    /// What controls, rules and tank levels did, also between report times, and the junctions below
    /// vacuum.
    pub events: Vec<Event>,
    /// Water from reservoirs, less what flowed back into them, m³.
    pub supplied_m3: f64,
    /// Water drawn at the junctions, less what entered there, and what leaked, m³.
    pub drawn_m3: f64,
    /// The part of it that leaked from pipes, m³.
    pub leaked_m3: f64,
    /// Water the tanks hold more at the end than at the start, m³.
    pub stored_m3: f64,
    /// Water customers wanted and did not get under pressure-driven demand, m³.
    pub missing_m3: f64,
    /// Water spilled by tanks that may overflow, m³.
    pub spilled_m3: f64,
    /// What each pump did, in the order of the file.
    pub pumps: Vec<Pumping>,
    /// The highest electrical power of all pumps together, kW.
    pub peak_kw: f64,
    /// The file's charge for that power.
    pub demand_charge: f64,
    /// The number of instants solved.
    pub steps: usize,
}

impl Run {
    /// A node's results by its id.
    #[must_use]
    pub fn node(&self, id: &str) -> Option<Row<'_>> {
        self.nodes.get(id)
    }

    /// A link's results by its id.
    #[must_use]
    pub fn link(&self, id: &str) -> Option<Row<'_>> {
        self.links.get(id)
    }

    /// What the volumes leave unexplained, m³: supplied less drawn, stored and spilled.
    #[must_use]
    pub fn residual_m3(&self) -> f64 {
        self.supplied_m3 - self.drawn_m3 - self.stored_m3 - self.spilled_m3
    }

    /// Electricity all pumps took, kWh.
    #[must_use]
    pub fn energy_kwh(&self) -> f64 {
        self.pumps.iter().map(|p| p.energy_kwh).sum()
    }

    /// What pumping cost over the run: the energy of every pump and the charge for the highest power.
    #[must_use]
    pub fn cost(&self) -> f64 {
        self.pumps.iter().map(|p| p.cost).sum::<f64>() + self.demand_charge
    }
}

impl Inp {
    /// Pressures and flows over the file's duration, at every report step.
    ///
    /// # Errors
    ///
    /// [`Error::Unsupported`] lists what pressures and flows depend on and pipegrid does not
    /// calculate ([`Inp::remarks`]); [`Error::Invalid`] every problem of the file with its line.
    /// [`Error::At`] names the time a solve failed.
    pub fn simulate(&self) -> Result<Run, Error> {
        self.simulate_with(&Options::default(), &Cancel::new())
    }

    /// [`Inp::simulate`] with [`Options`], until `cancel` stops it.
    ///
    /// # Errors
    ///
    /// As [`Inp::simulate`], and [`Error::Cancelled`].
    pub fn simulate_with(&self, options: &Options, cancel: &Cancel) -> Result<Run, Error> {
        crate::validate::options(&crate::Options {
            pressure_tolerance: options.pressure_tolerance,
            max_iterations: options.max_iterations,
            ..crate::Options::default()
        })?;
        Simulation::new(read(self)?, options, &self.limits)?.run(cancel)
    }
}

/// The links that carry water in one solve and the linear system for them.
struct Layout {
    links: Vec<usize>,
    /// Per node: connected to a known head.
    supplied: Vec<bool>,
    system: System,
}

/// A valve that keeps its outlet at most at a pressure, or `sustains` it at its inlet, Pa.
struct Holder {
    link: usize,
    pressure: f64,
    sustains: bool,
}

/// A valve in one step of Newton's method for its loss.
struct Active {
    link: usize,
    /// The node to bring to the valve's pressure; `None` where the loss is to become 0.
    node: Option<usize>,
    /// The pressure missing there, or the change that brings the loss to 0, Pa.
    miss: f64,
    /// The loss its pressures call for less the present one.
    more: f64,
    /// The most the loss may become.
    ceiling: f64,
}

/// A way out of a junction that depends on its pressure, a link to the node without pressure.
struct Outlet {
    node: usize,
    law: OutletLaw,
}

enum OutletLaw {
    /// `c·p^exponent` in m³/s with p in m. Water may enter through it with `backflow`.
    Opening { c: f64, exponent: f64, backflow: bool },
    /// The same out of leaks, with each pipe's part of `c`. None enters.
    Leak { c: f64, exponent: f64, parts: Vec<(usize, f64)> },
    /// Its demand under pressure-driven demand.
    Demand,
}

/// What the nodes and pumps draw at one instant, per node in kg/s.
struct Draws {
    /// All that leaves at a junction, and the parts that are missing and leak.
    demand: Vec<f64>,
    missing: Vec<f64>,
    leaked: Vec<f64>,
    /// What arrives by the links.
    inflow: Vec<f64>,
    /// Per pump the power the water takes and the electrical one, kW.
    power: Vec<(f64, f64)>,
}

struct Simulation {
    model: Model,
    /// They follow the links wherever a value per link is kept.
    outlets: Vec<Outlet>,
    /// Per link its law and a flow to start from, at its present setting.
    laws: Vec<(Law, f64)>,
    settings: Settings,
    /// Per node whether its pressure was below vacuum; `None` where that is an error.
    vacuum: Option<Vec<bool>>,
    max_steps: u64,
    /// The tanks' volumes, m³ (0 for other nodes).
    volume: Vec<f64>,
    /// Known heads as pressures.
    fixed: Vec<Option<f64>>,
    /// Per link its flow in kg/s, per node its head as a pressure.
    q: Vec<f64>,
    p: Vec<f64>,
    /// One-way links that are closed.
    shut: Vec<bool>,
    /// Per link the pressure a pressure-reducing valve takes off beyond its own loss, Pa.
    reduced: Vec<f64>,
    /// The links of the last solve and its outcome.
    last: Option<(Vec<bool>, Outcome)>,
    /// Layouts by the links in them, the latest ones.
    layouts: HashMap<Vec<bool>, Layout>,
    run: Run,
}

/// Layouts kept: pumps and valves switch between few combinations.
const LAYOUTS: usize = 16;

fn node_ref(model: &Model, j: usize) -> ElementRef {
    model.nodes.get(j).map_or_else(ElementRef::network, |n| ElementRef::new(n.kind, n.index, Some(&n.id)))
}

fn link_ref(link: &Link) -> ElementRef {
    ElementRef::new(link.kind, link.index, Some(&link.id))
}

fn at(v: &[f64], i: usize) -> f64 {
    v.get(i).copied().unwrap_or(f64::NAN)
}

fn set<T>(v: &mut [T], i: usize, x: T) {
    if let Some(slot) = v.get_mut(i) {
        *slot = x;
    }
}

fn multiplier(model: &Model, pattern: Option<usize>, t: u32) -> f64 {
    let period = (t + model.times.pattern_start) / model.times.pattern;
    pattern
        .and_then(|p| model.patterns.get(p))
        .and_then(|p| p.get(period as usize % p.len().max(1)))
        .copied()
        .unwrap_or(1.0)
}

/// Three significant digits, also of a very small number.
fn digits(x: f64) -> f64 {
    format!("{x:.2e}").parse().unwrap_or(x)
}

/// The leaks at every junction, those of constant area and those that grow with the pressure.
fn leaks_by_node(model: &Model) -> Vec<Outlet> {
    let mut all = Vec::new();
    for (exponent, growing) in [(0.5, false), (1.5, true)] {
        let mut parts: BTreeMap<usize, Vec<(usize, f64)>> = BTreeMap::new();
        for leak in &model.leaks {
            let c = if growing { leak.expanding } else { leak.fixed } / leak.nodes.len() as f64;
            for &node in leak.nodes.iter().filter(|_| c > 0.0) {
                parts.entry(node).or_default().push((leak.link, c));
            }
        }
        all.extend(parts.into_iter().map(|(node, mut parts)| {
            let c: f64 = parts.iter().map(|p| p.1).sum();
            for p in &mut parts {
                p.1 /= c;
            }
            Outlet { node, law: OutletLaw::Leak { c, exponent, parts } }
        }));
    }
    all
}

fn area(d: f64) -> f64 {
    core::f64::consts::PI * d * d / 4.0
}

impl Simulation {
    fn new(model: Model, options: &Options, limits: &Limits) -> Result<Simulation, Error> {
        let (nodes, links) = (&model.nodes, &model.links);
        let times = &model.times;
        let reports = u64::from(times.duration.saturating_sub(times.report_start) / times.report) + 1;
        let (driven, leaks) = (model.pressure_driven.is_some(), !model.leaks.is_empty());
        let pumps = !model.drives.is_empty();
        let columns = |all: &[(&'static str, bool)]| -> Vec<&'static str> {
            all.iter().filter(|(_, shown)| *shown).map(|(name, _)| *name).collect()
        };
        let of_nodes = columns(&[
            ("head_m", true),
            ("p_bar", true),
            ("demand_l_per_s", true),
            ("missing_l_per_s", driven),
            ("leakage_l_per_s", leaks),
        ]);
        let of_links = columns(&[
            ("flow_l_per_s", true),
            ("velocity_m_per_s", true),
            ("headloss_m", true),
            ("open", true),
            ("power_kw", pumps),
            ("leakage_l_per_s", leaks),
        ]);
        let row = (of_nodes.len() * nodes.len() + of_links.len() * links.len()) as u64;
        let bytes = reports.saturating_mul(row).saturating_mul(8);
        if bytes > limits.result_bytes {
            return Err(Error::Limit { what: "result bytes", limit: limits.result_bytes, actual: bytes });
        }
        let run = Run {
            nodes: Series::new(nodes.iter().map(|n| (n.id.as_str(), n.kind)), &of_nodes),
            links: Series::new(links.iter().map(|l| (l.id.as_str(), l.kind)), &of_links),
            events: Vec::new(),
            supplied_m3: 0.0,
            drawn_m3: 0.0,
            leaked_m3: 0.0,
            stored_m3: 0.0,
            missing_m3: 0.0,
            spilled_m3: 0.0,
            pumps: (model.drives.iter())
                .map(|d| Pumping {
                    id: links.get(d.link).map(|l| l.id.clone()).unwrap_or_default(),
                    running_h: 0.0,
                    volume_m3: 0.0,
                    energy_kwh: 0.0,
                    efficiency: 0.0,
                    peak_kw: 0.0,
                    cost: 0.0,
                })
                .collect(),
            peak_kw: 0.0,
            demand_charge: 0.0,
            steps: 0,
        };
        let opening =
            |c: f64| OutletLaw::Opening { c, exponent: model.emitter_exponent, backflow: model.backflow };
        let mut outlets: Vec<Outlet> =
            model.emitters.iter().map(|e| Outlet { node: e.node, law: opening(e.c) }).collect();
        outlets.extend(leaks_by_node(&model));
        if model.pressure_driven.is_some() {
            let draws = nodes
                .iter()
                .enumerate()
                .filter(|(_, n)| n.kind == Kind::Junction && n.demands.iter().any(|(base, _)| *base != 0.0));
            outlets.extend(draws.map(|(node, _)| Outlet { node, law: OutletLaw::Demand }));
        }
        let ways = links.len() + outlets.len();
        // The node without pressure comes after the others.
        let mut fixed = vec![None; nodes.len()];
        fixed.push(Some(0.0));
        Ok(Simulation {
            laws: links.iter().map(|l| law(&model, l)).collect(),
            outlets,
            settings: Settings {
                tolerance: options.pressure_tolerance.0,
                max_iterations: options.max_iterations,
            },
            vacuum: options.allow_below_vacuum.then(|| vec![false; nodes.len()]),
            max_steps: limits.scenarios,
            volume: nodes.iter().map(|n| n.tank.as_ref().map_or(0.0, |t| t.volume(t.level))).collect(),
            q: vec![f64::NAN; ways],
            p: vec![f64::NAN; fixed.len()],
            fixed,
            shut: vec![false; ways],
            reduced: vec![0.0; ways],
            last: None,
            layouts: HashMap::new(),
            run,
            model,
        })
    }

    fn run(mut self, cancel: &Cancel) -> Result<Run, Error> {
        let mut t = 0;
        let start: f64 = self.volume.iter().sum();
        loop {
            if cancel.is_cancelled() {
                return Err(Error::Cancelled);
            }
            self.run.steps += 1;
            if self.run.steps as u64 > self.max_steps {
                return Err(Error::Limit {
                    what: "time steps",
                    limit: self.max_steps,
                    actual: self.run.steps as u64,
                });
            }
            let wanted = self.instant(t).map_err(|e| Error::At { time_s: t, error: Box::new(e) })?;
            let draws = Draws {
                demand: self.drawn(&wanted),
                missing: self.missing(&wanted),
                leaked: self.leaked(),
                inflow: self.inflows(),
                power: self.power(),
            };
            let times = &self.model.times;
            if t >= times.report_start && (t - times.report_start) % times.report == 0 {
                self.report(t, &draws);
            }
            if t >= self.model.times.duration {
                self.run.stored_m3 = self.volume.iter().sum::<f64>() - start;
                self.run.demand_charge = self.model.demand_charge * self.run.peak_kw;
                for pump in &mut self.run.pumps {
                    // Until here the energy that reached the water.
                    pump.efficiency /= pump.energy_kwh;
                }
                return Ok(self.run);
            }
            let until = t + self.step(t, &draws.inflow);
            while t < until {
                // Between two solves the rules see the tanks change at the present flows.
                let rule = self.model.times.rule;
                let next = if self.model.rules.is_empty() { until } else { until.min(t + rule - t % rule) };
                self.advance(t, next - t, &draws);
                let changed = self.follow_rules(t, next, &draws.demand, &draws.inflow);
                t = next;
                if changed {
                    break;
                }
            }
        }
    }

    /// Everything at the instant `t`. Returns the demands in kg/s.
    fn instant(&mut self, t: u32) -> Result<Vec<f64>, Error> {
        let model = &self.model;
        let demand: Vec<f64> = model
            .nodes
            .iter()
            .map(|n| match n.kind {
                Kind::Junction => {
                    let sum: f64 = n.demands.iter().map(|(base, p)| base * multiplier(model, *p, t)).sum();
                    RHO * model.multiplier * sum
                }
                _ => 0.0,
            })
            .collect();
        for ((slot, n), v) in self.fixed.iter_mut().zip(&model.nodes).zip(&self.volume) {
            *slot = match &n.tank {
                Some(tank) => Some(WEIGHT * (n.elevation + tank.level_at(*v))),
                None => n
                    .demands
                    .first()
                    .filter(|_| n.kind == Kind::Reservoir)
                    .map(|(head, p)| WEIGHT * head * multiplier(model, *p, t)),
            };
        }
        // A pump's pattern gives its speed.
        let speeds: Vec<(usize, f64)> = (model.links.iter().enumerate())
            .filter_map(|(i, l)| match l.device {
                Device::Pump { pattern: Some(p), .. } => Some((i, multiplier(model, Some(p), t))),
                _ => None,
            })
            .collect();
        for (i, speed) in speeds {
            if let Some(link) = self.model.links.get_mut(i).filter(|l| l.setting != Some(speed)) {
                link.setting = Some(speed);
                self.renew(i);
            }
        }
        // Controls by time and by the level of a tank or reservoir, then those by the pressures
        // the solve gives. One that would have to act twice at one instant contradicts another.
        let clock = (t + self.model.times.clock) % DAY;
        self.control(t, |when, fixed| match when {
            When::Time(at) => at == t,
            When::Clock(at) => at == clock,
            When::Above(j, head) => {
                fixed.get(j).copied().flatten().is_some_and(|p| p >= WEIGHT * (head - LEVEL))
            }
            When::Below(j, head) => {
                fixed.get(j).copied().flatten().is_some_and(|p| p <= WEIGHT * (head + LEVEL))
            }
        });
        let mut acted = vec![false; self.model.controls.len()];
        loop {
            if let Err(e) = self.solve(&demand) {
                // A pipe far too thin for its flow is the reason then.
                let reason = matches!(e, Error::NotConverged(_)).then(|| self.too_thin()).flatten();
                return Err(reason.unwrap_or(e));
            }
            let p = core::mem::take(&mut self.p);
            let done = self.control(t, |when, fixed| match when {
                When::Above(j, head) => {
                    fixed.get(j).is_some_and(Option::is_none) && at(&p, j) > WEIGHT * head
                }
                When::Below(j, head) => {
                    fixed.get(j).is_some_and(Option::is_none) && at(&p, j) < WEIGHT * head
                }
                _ => false,
            });
            self.p = p;
            if done.is_empty() {
                break;
            }
            for i in done {
                if acted.get(i).copied().unwrap_or(true) {
                    let link = self.model.controls.get(i).and_then(|c| self.model.links.get(c.link));
                    return Err(Error::Infeasible {
                        element: link.map_or_else(ElementRef::network, link_ref),
                        message: "its controls contradict each other: each one's action brings about the pressure at which the other one acts".into(),
                        fix: "move the pressures of its controls further apart".into(),
                    });
                }
                set(&mut acted, i, true);
            }
        }
        self.check_vacuum(t)?;
        Ok(demand)
    }

    /// An error for the pipe that would lose the most at its flow, if that is absurd.
    fn too_thin(&self) -> Option<Error> {
        let mut worst = (ABSURD, None);
        for ((l, (law, _)), &q) in self.model.links.iter().zip(&self.laws).zip(&self.q) {
            if let Device::Pipe { diameter, .. } = l.device {
                let loss = law.eval(q).0.abs();
                if loss > worst.0 {
                    worst = (loss, Some((l, diameter, q)));
                }
            }
        }
        let (loss, (link, diameter, q)) = (worst.0, worst.1?);
        Some(Error::Infeasible {
            element: link_ref(link),
            message: format!(
                "is {} mm wide and has to carry {} L/s, which takes {:.0e} bar",
                digits(diameter * 1e3),
                digits(q.abs() / RHO * 1e3),
                loss / 1e5
            ),
            fix: "correct its diameter, or close it if it is not built".into(),
        })
    }

    /// Water cannot be below vacuum: an error, or an event for each junction. Where it stands still,
    /// it leaves the place and nothing else changes.
    fn check_vacuum(&mut self, t: u32) -> Result<(), Error> {
        let mut through = vec![0.0; self.model.nodes.len()];
        for (l, q) in self.model.links.iter().zip(&self.q) {
            for j in [l.from, l.to] {
                if let Some(slot) = through.get_mut(j) {
                    *slot += q.abs();
                }
            }
        }
        let mut below: Vec<(usize, f64)> = Vec::new();
        for (j, n) in self.model.nodes.iter().enumerate().filter(|(_, n)| n.kind == Kind::Junction) {
            let pressure = (at(&self.p, j) / WEIGHT - n.elevation) * self.model.weight;
            if pressure >= -ATMOSPHERE || pressure.is_nan() {
                continue;
            }
            if at(&through, j) <= STILL {
                set(&mut self.p, j, f64::NAN);
            } else {
                below.push((j, pressure));
            }
        }
        if below.is_empty() {
            return Ok(());
        }
        if let Some(error) = self.too_thin() {
            return Err(error);
        }
        if let Some(seen) = &mut self.vacuum {
            for (j, _) in below {
                if let Some(seen) = seen.get_mut(j).filter(|seen| !**seen) {
                    *seen = true;
                    let element = node_ref(&self.model, j);
                    self.run.events.push(Event { time_s: t, element, change: Change::BelowVacuum });
                }
            }
            return Ok(());
        }
        let Some(&(j, pressure)) = below.iter().min_by(|a, b| a.1.total_cmp(&b.1)) else { return Ok(()) };
        let others = match below.len() - 1 {
            0 => String::new(),
            1 => ", as at 1 other junction".into(),
            n => format!(", as at {n} other junctions"),
        };
        let fix = match self.model.pressure_driven {
            Some(_) => "check elevations, pipe sizes and whether a pump or tank is out of operation",
            None => {
                "check elevations, pipe sizes and pumps, or let demand fall with the pressure: DEMAND MODEL PDA"
            }
        };
        Err(Error::Infeasible {
            element: node_ref(&self.model, j),
            message: format!("its pressure would be {:.2} bar, below vacuum{others}", pressure / 1e5),
            fix: format!("{fix}; allow_below_vacuum calculates it all the same"),
        })
    }

    /// The water drawn at each junction, kg/s: the demand, or what its pressure gives, and what an
    /// emitter lets out.
    fn drawn(&self, wanted: &[f64]) -> Vec<f64> {
        let mut drawn = self.known(wanted);
        for (o, q) in self.outlets.iter().zip(self.q.iter().skip(self.model.links.len())) {
            if let Some(d) = drawn.get_mut(o.node) {
                *d += q;
            }
        }
        drawn
    }

    /// The demand each junction did not get, kg/s.
    fn missing(&self, wanted: &[f64]) -> Vec<f64> {
        if self.model.pressure_driven.is_none() {
            return vec![0.0; wanted.len()];
        }
        let mut missing: Vec<f64> = wanted.iter().map(|d| d.max(0.0)).collect();
        for (o, q) in self.outlets.iter().zip(self.q.iter().skip(self.model.links.len())) {
            if let (OutletLaw::Demand, Some(m)) = (&o.law, missing.get_mut(o.node)) {
                *m = (*m - q).max(0.0);
            }
        }
        missing
    }

    /// What leaks at each junction, kg/s.
    fn leaked(&self) -> Vec<f64> {
        let mut leaked = vec![0.0; self.model.nodes.len()];
        for (o, q) in self.outlets.iter().zip(self.q.iter().skip(self.model.links.len())) {
            if let (OutletLaw::Leak { .. }, Some(l)) = (&o.law, leaked.get_mut(o.node)) {
                // A shut leak carries a flow of rounding size either way.
                *l += q.max(0.0);
            }
        }
        leaked
    }

    /// What leaks from each pipe, kg/s.
    fn leaked_by_link(&self) -> Vec<f64> {
        let mut leaked = vec![0.0; self.model.links.len()];
        for (o, q) in self.outlets.iter().zip(self.q.iter().skip(self.model.links.len())) {
            let OutletLaw::Leak { parts, .. } = &o.law else { continue };
            for &(link, part) in parts {
                if let Some(l) = leaked.get_mut(link) {
                    *l += part * q.max(0.0);
                }
            }
        }
        leaked
    }

    /// The power each pump gives the water and the electrical one it takes, kW.
    fn power(&self) -> Vec<(f64, f64)> {
        let of = |d: &Drive| {
            let link = self.model.links.get(d.link)?;
            let flow = at(&self.q, d.link) / RHO;
            let lift = (at(&self.p, link.to) - at(&self.p, link.from)) / WEIGHT;
            let water = (self.model.weight * flow * lift / 1e3).max(0.0);
            (water > 0.0).then(|| (water, water / d.efficiency(flow, link.setting.unwrap_or(1.0))))
        };
        self.model.drives.iter().map(|d| of(d).unwrap_or((0.0, 0.0))).collect()
    }

    /// The part of the demand that is known before the solve: under pressure-driven demand only what
    /// enters the network.
    fn known(&self, wanted: &[f64]) -> Vec<f64> {
        let driven = self.model.pressure_driven.is_some();
        wanted.iter().map(|d| if driven { d.min(0.0) } else { *d }).collect()
    }

    /// Carry out what the rules decide at `to`, asked last at `from`. Returns whether a link changed.
    fn follow_rules(&mut self, from: u32, to: u32, demand: &[f64], inflow: &[f64]) -> bool {
        if self.model.rules.is_empty() {
            return false;
        }
        let model = &self.model;
        let volume = |j: usize| at(&self.volume, j);
        let tank = |j: usize| model.nodes.get(j).and_then(|n| n.tank.as_ref());
        // m above the node; a tank's level as it is now.
        let above = |j: usize| match (tank(j), model.nodes.get(j)) {
            (Some(tank), _) => tank.level_at(volume(j)),
            (None, Some(n)) => at(&self.p, j) / WEIGHT - n.elevation,
            _ => f64::NAN,
        };
        // Hours until the volume is reached at a flow towards it.
        let hours = |j: usize, level: fn(&super::model::Tank) -> f64| {
            let h =
                tank(j).map_or(f64::NAN, |t| (t.volume(level(t)) - volume(j)) * RHO / at(inflow, j) / 3600.0);
            if h >= 0.0 { h } else { f64::NAN }
        };
        let now = |what: Quantity| match what {
            Quantity::Demand(None) => demand.iter().sum::<f64>() / RHO,
            Quantity::Demand(Some(j)) => {
                let junction = model.nodes.get(j).is_some_and(|n| n.kind == Kind::Junction);
                at(if junction { demand } else { inflow }, j) / RHO
            }
            Quantity::Head(j) => above(j) + model.nodes.get(j).map_or(f64::NAN, |n| n.elevation),
            Quantity::Pressure(j) => above(j),
            Quantity::FillTime(j) => hours(j, |t| t.max),
            Quantity::DrainTime(j) => hours(j, |t| t.min),
            Quantity::Flow(i) => at(&self.q, i).abs() / RHO,
            Quantity::Status(i) => self.status(i),
            Quantity::Setting(i) => model.links.get(i).and_then(|l| l.setting).unwrap_or(f64::NAN),
            Quantity::Time => f64::from(to),
            Quantity::Clock => f64::from((to + model.times.clock) % DAY),
        };
        let mut changed = false;
        for (link, action) in rules::decide(&model.rules, (from, to), now) {
            changed |= self.act(to, link, action);
        }
        changed
    }

    /// Whether a link is closed, open or throttles to its setting, as the rules name it.
    fn status(&self, i: usize) -> f64 {
        let Some(link) = self.model.links.get(i) else { return f64::NAN };
        let capped = link.is(&Valve::Flow) && link.setting.is_some_and(|s| at(&self.q, i) >= RHO * s * 0.999);
        if !link.runs() || self.shut.get(i) == Some(&true) {
            rules::CLOSED
        } else if capped || at(&self.reduced, i) > WITHHELD {
            rules::ACTIVE
        } else {
            rules::OPEN
        }
    }

    /// Carry out the controls whose time or level `holds`; the ones that changed something.
    fn control(&mut self, t: u32, holds: impl Fn(When, &[Option<f64>]) -> bool) -> Vec<usize> {
        let mut done = Vec::new();
        for i in 0..self.model.controls.len() {
            let Some(&Control { link, action, when }) = self.model.controls.get(i) else { break };
            if holds(when, &self.fixed) && self.act(t, link, action) {
                done.push(i);
            }
        }
        done
    }

    /// Do `action` to a link. Returns whether it changed anything.
    fn act(&mut self, t: u32, link: usize, action: Action) -> bool {
        let index = link;
        let Some(link) = self.model.links.get_mut(link).filter(|l| l.changes(action)) else { return false };
        link.act(action);
        let shown = match &link.device {
            Device::Valve { kind: Valve::Reducing | Valve::Sustaining | Valve::Breaker, .. } => {
                self.model.weight / 1e5
            }
            Device::Valve { kind: Valve::Flow, .. } => 1e3,
            _ => 1.0,
        };
        let change = match action {
            // A number opens or closes a pipe.
            Action::Set(v) if link.open && link.kind != Kind::Pipe => Change::Set(v * shown),
            _ if link.open => Change::Opened,
            _ => Change::Closed,
        };
        self.run.events.push(Event { time_s: t, element: link_ref(link), change });
        self.renew(index);
        true
    }

    /// The law of a link whose setting changed.
    fn renew(&mut self, i: usize) {
        if let (Some(slot), Some(link)) = (self.laws.get_mut(i), self.model.links.get(i)) {
            *slot = law(&self.model, link);
        }
    }

    /// Per link the direction water may take: `None` both, `Some(0.0)` neither.
    fn ways(&self) -> Vec<Option<f64>> {
        // A full tank only gives and an empty one only takes water.
        let gives: Vec<Option<bool>> = (self.model.nodes.iter().zip(&self.volume))
            .map(|(n, v)| {
                n.tank.as_ref().and_then(|tank| {
                    let level = tank.level_at(*v);
                    if level >= tank.max - LEVEL && !tank.overflow {
                        Some(true)
                    } else {
                        (level <= tank.min + LEVEL).then_some(false)
                    }
                })
            })
            .collect();
        let gives = |j: usize| gives.get(j).copied().flatten();
        (self.model.links.iter())
            .map(|l| {
                if !l.runs() {
                    return Some(0.0);
                }
                let own = match l.device {
                    Device::Pipe { check, .. } => check.then_some(1.0),
                    Device::Pump { .. } => Some(1.0),
                    Device::Valve { .. } => {
                        let holds = l.is(&Valve::Reducing) || l.is(&Valve::Sustaining);
                        (holds && l.setting.is_some()).then_some(1.0)
                    }
                };
                let from = gives(l.from).map(|g| if g { 1.0 } else { -1.0 });
                let to = gives(l.to).map(|g| if g { -1.0 } else { 1.0 });
                [own, from, to].into_iter().flatten().reduce(|a: f64, b| if a * b > 0.0 { a } else { 0.0 })
            })
            .collect()
    }

    /// Heads and flows with the present heads, demands and settings.
    fn solve(&mut self, wanted: &[f64]) -> Result<(), Error> {
        let mut ways = self.ways();
        let demand = &self.known(wanted)[..];
        let mut edges = Vec::with_capacity(ways.len());
        for (i, (l, way)) in self.model.links.iter().zip(&mut ways).enumerate() {
            let Some((law, start)) = self.laws.get(i).cloned() else { continue };
            // A link that was closed starts anew.
            if !at(&self.q, i).is_finite() || at(&self.q, i) == 0.0 {
                set(&mut self.q, i, if *way == Some(-1.0) { -start } else { start });
            }
            // An FCV set to 0 is closed.
            let most = l.setting.filter(|_| l.is(&Valve::Flow)).map(|s| RHO * s);
            if most.is_some_and(|m| m <= 0.0) {
                *way = Some(0.0);
            }
            let bounds = most.filter(|m| *m > 0.0).map(|m| Bounds::between(f64::NEG_INFINITY, m, m));
            edges.push(Edge { from: l.from, to: l.to, c: 0.0, law, column: None, bounds });
        }
        for (k, o) in self.outlets.iter().enumerate() {
            let edge = self.outlet(o, at(wanted, o.node));
            let i = self.model.links.len() + k;
            if !at(&self.q, i).is_finite() {
                set(&mut self.q, i, 0.0);
            }
            ways.push(if edge.is_none() { Some(0.0) } else { None });
            let none = Edge {
                from: o.node,
                to: self.model.nodes.len(),
                c: 0.0,
                law: Law::Valve { c2: 1.0 },
                column: None,
                bounds: None,
            };
            edges.push(edge.unwrap_or(none));
        }
        let valves: Vec<Holder> = (0..self.model.links.len()).filter_map(|i| self.holder(i)).collect();
        let mut worst = (0.0, 0);
        for round in 0..VALVE_ROUNDS {
            for &Holder { link: i, .. } in &valves {
                if let Some(e) = edges.get_mut(i) {
                    e.c = at(&self.reduced, i);
                }
            }
            self.balance(&edges, demand, &ways)?;
            match self.throttle(&edges, &valves, round) {
                Some(off) => worst = off,
                None => return self.within_bounds(&edges),
            }
        }
        // Nothing but the water a PSV holds back can supply what lies behind it.
        let forced = |h: &&Holder| {
            let to = self.model.links.get(h.link).map_or(0, |l| l.to);
            let ground = self.model.nodes.get(to).map_or(0.0, |n| WEIGHT * n.elevation);
            h.sustains && (at(&self.p, to) < ground - ATMOSPHERE || self.is_only_way(&edges, h.link, demand))
        };
        if let Some(h) = valves.iter().find(forced) {
            return Err(Error::Infeasible {
                element: self.model.links.get(h.link).map_or_else(ElementRef::network, link_ref),
                message: "cannot hold the pressure before it and supply what lies behind it".into(),
                fix: "lower its setting or add another way".into(),
            });
        }
        Err(Error::NotConverged(Box::new(NotConverged {
            stage: Stage::Hydraulic,
            iterations: VALVE_ROUNDS,
            residual: worst.0,
            tolerance: self.valve_tolerance(),
            unit: "Pa",
            worst: self.model.links.get(worst.1).map(link_ref),
        })))
    }

    /// The link to the node without pressure that stands for an outlet; `None` where nothing is
    /// wanted.
    fn outlet(&self, o: &Outlet, wanted: f64) -> Option<Edge> {
        let model = &self.model;
        let elevation = model.nodes.get(o.node)?.elevation;
        // A head of 1 m gives `q`, from the head `above` the junction on.
        let edge = |q: f64, n: f64, above: f64, bounds: Option<Bounds>| {
            let n = 1.0 / n;
            // Straight below a head of 0.1 mm, or a flow for which that head is less.
            let small = q * pow(1e-4, 1.0 / n);
            let law = Law::Power { c: WEIGHT * pow(q, -n), n, c2: 0.0, small };
            let c = WEIGHT * (elevation + above);
            Edge { from: o.node, to: model.nodes.len(), c, law, column: None, bounds }
        };
        let only_out = |q: f64, n: f64| Bounds::between(0.0, f64::INFINITY, q * pow(10.0, n));
        match (&o.law, model.pressure_driven) {
            (&OutletLaw::Opening { c, exponent: n, backflow }, _) => {
                let q = RHO * c;
                Some(edge(q, n, 0.0, (!backflow).then(|| only_out(q, n))))
            }
            (&OutletLaw::Leak { c, exponent: n, .. }, _) => {
                let q = RHO * c;
                Some(edge(q, n, 0.0, Some(only_out(q, n))))
            }
            (OutletLaw::Demand, Some(w)) if wanted > 0.0 => {
                let q = wanted * pow(w.required - w.min, -w.exponent);
                Some(edge(q, w.exponent, w.min, Some(Bounds::between(0.0, wanted, wanted))))
            }
            _ => None,
        }
    }

    /// An error if the demand behind an FCV forces more through it than its setting.
    fn within_bounds(&self, edges: &[Edge]) -> Result<(), Error> {
        for ((l, e), q) in self.model.links.iter().zip(edges).zip(&self.q) {
            let Some(b) = e.bounds.filter(|b| *q > b.most * (1.0 + FORCED)) else { continue };
            return Err(Error::Infeasible {
                element: link_ref(l),
                message: format!(
                    "is set to {:.3} L/s, and what lies behind it draws {:.3} L/s through it",
                    b.most / RHO * 1e3,
                    q / RHO * 1e3
                ),
                fix: "raise its setting, add another way or use DEMAND MODEL PDA".into(),
            });
        }
        Ok(())
    }

    /// Whether demand would be cut off without link `i`.
    fn is_only_way(&self, edges: &[Edge], i: usize, demand: &[f64]) -> bool {
        let Some((used, _)) = &self.last else { return false };
        let mut used = used.clone();
        set(&mut used, i, false);
        self.layout(&used, edges)
            .is_ok_and(|l| l.supplied.iter().zip(demand).any(|(supplied, d)| !supplied && *d > 0.0))
    }

    /// The pressure link `i` holds, if it is a valve that does.
    fn holder(&self, i: usize) -> Option<Holder> {
        let link = self.model.links.get(i).filter(|l| l.runs())?;
        let sustains = link.is(&Valve::Sustaining);
        if !sustains && !link.is(&Valve::Reducing) {
            return None;
        }
        let node = self.model.nodes.get(if sustains { link.from } else { link.to })?;
        Some(Holder { link: i, pressure: WEIGHT * (node.elevation + link.setting?), sustains })
    }

    /// How far a valve's loss may be from the one its pressures call for, Pa.
    fn valve_tolerance(&self) -> f64 {
        WITHHELD.max(self.settings.tolerance)
    }

    /// Take one step of Newton's method for the losses `ℓ` of the valves that hold a pressure.
    /// Returns by how much `ℓ = max(0, p_in − R(q) − s)`, for a PSV `max(0, s − p_out − R(q))`, was
    /// missed most and at which link; `None`, without a step, where all valves meet it.
    fn throttle(&mut self, edges: &[Edge], valves: &[Holder], round: u32) -> Option<(f64, usize)> {
        let mut worst = (0.0, 0);
        let mut active: Vec<Active> = Vec::new();
        let mut settled: Vec<(usize, f64)> = Vec::new();
        for &Holder { link: i, pressure, sustains } in valves {
            let Some(e) = edges.get(i) else { continue };
            let present = at(&self.reduced, i);
            let own = e.law.eval(at(&self.q, i)).0;
            let (from, to) = (at(&self.p, e.from), at(&self.p, e.to));
            // The loss beyond its own, and the one that closes it whatever its own is. No number
            // where the other side is cut off and has no pressure.
            let most = if sustains { pressure - to } else { from - pressure };
            let left = most - own;
            let wanted = left.max(0.0);
            if self.shut.get(i) == Some(&true) && !left.is_finite() {
                settled.push((i, 0.0));
                continue;
            }
            let more = wanted - present;
            if more.abs() > worst.0 {
                worst = (more.abs(), i);
            }
            // Without flow and with the wrong pressure at its node a valve is closed, also where
            // its other side is cut off and would follow `ℓ` for ever.
            let short = if sustains { pressure - from } else { to - pressure };
            if at(&self.q, i) <= BACKWARDS && short > WITHHELD {
                set(&mut self.shut, i, true);
            }
            if self.shut.get(i) == Some(&true) || !left.is_finite() {
                settled.push((i, wanted));
            } else if wanted > 0.0 {
                let (node, miss) = if sustains { (e.from, more) } else { (e.to, -more) };
                active.push(Active {
                    link: i,
                    node: Some(node),
                    miss,
                    more,
                    ceiling: most.max(0.0) + BEYOND,
                });
            } else if present > 0.0 {
                active.push(Active { link: i, node: None, miss: -present, more, ceiling: 0.0 });
            }
        }
        if worst.0 <= self.valve_tolerance() {
            return None;
        }
        // Full steps settle most networks; shorter and shorter ones end a cycle between two sets of
        // closed valves.
        let part = match round {
            0..12 => 1.0,
            12..30 => 0.5,
            _ => 0.2,
        };
        let step = self.newton(&active);
        for (k, a) in active.iter().enumerate() {
            // Without a step, that of a valve whose flow does not depend on it.
            let change = step.as_ref().map_or(a.more, |s| at(s, k));
            let next = at(&self.reduced, a.link) + part * change;
            // Behind a pump of constant power the inlet rises as the flow falls, and no loss brings
            // the outlet of a PRV down to `s`: closed.
            if round >= PATIENCE && a.more > 0.0 && next > a.ceiling {
                set(&mut self.shut, a.link, true);
            }
            settled.push((a.link, next.clamp(0.0, a.ceiling)));
        }
        for (i, loss) in settled {
            set(&mut self.reduced, i, loss);
        }
        Some(worst)
    }

    /// The changes `Δℓ` that bring the node `n` of every valve to its pressure,
    /// `Σ_j (∂p_n,i/∂ℓ_j)·Δℓ_j = s_i − p_n,i`, and the other losses to 0.
    fn newton(&self, active: &[Active]) -> Option<Vec<f64>> {
        let (used, outcome) = self.last.as_ref()?;
        let layout = self.layouts.get(used)?;
        let branches: Option<Vec<usize>> =
            active.iter().map(|a| layout.links.binary_search(&a.link).ok()).collect();
        let nodes: Vec<usize> = active.iter().filter_map(|a| a.node).collect();
        let mut answers = hydraulic::responses(&layout.system, outcome, &nodes, &branches?).into_iter();
        let rows = active.iter().enumerate().map(|(k, a)| {
            let unit = || (0..active.len()).map(|j| f64::from(u8::from(j == k))).collect();
            let row = a.node.and_then(|_| answers.next()).unwrap_or_else(unit);
            (row, a.miss)
        });
        crate::linalg::solve_dense(rows.collect())
    }

    /// Heads and flows with the losses in `edges`; finds the one-way links that close.
    fn balance(&mut self, edges: &[Edge], demand: &[f64], ways: &[Option<f64>]) -> Result<(), Error> {
        // Closed ones of the previous instant first: they seldom change.
        for (s, way) in self.shut.iter_mut().zip(ways) {
            *s &= way.is_some_and(|w| w != 0.0);
        }
        let mut result = self.solve_filled(edges, demand, ways);
        for round in 0..=ROUNDS {
            let wrong = if result.is_ok() { self.wrong(edges, ways) } else { Vec::new() };
            if result.is_ok() && wrong.is_empty() {
                return Ok(());
            }
            if round == ROUNDS {
                break;
            }
            if round == 0 {
                // All of them at once, very steep against their direction. Where that asks for
                // pressures beyond the arithmetic, the check of the next solve decides.
                match self.solve_open(edges, demand, ways, true) {
                    Ok(()) | Err(Error::NotConverged(_)) => {}
                    Err(e) => return Err(e),
                }
                for ((s, way), q) in self.shut.iter_mut().zip(ways).zip(&self.q) {
                    // One without any flow stays as it was.
                    *s = way.is_some_and(|w| w != 0.0 && (q * w < -1e-10 || (*s && q * w < 1e-10)));
                }
            } else {
                // Round-off at the very edge of closing: turn the ones that are wrong.
                result?;
                for i in wrong.into_iter().take(if round < ROUNDS / 2 { usize::MAX } else { 1 }) {
                    if let Some(s) = self.shut.get_mut(i) {
                        *s = !*s;
                    }
                }
            }
            result = self.solve_filled(edges, demand, ways);
        }
        result?;
        let worst = self.wrong(edges, ways).first().and_then(|i| self.model.links.get(*i)).map(link_ref);
        Err(Error::NotConverged(Box::new(NotConverged {
            stage: Stage::Hydraulic,
            iterations: ROUNDS,
            residual: f64::NAN,
            tolerance: WITHHELD,
            unit: "Pa",
            worst,
        })))
    }

    /// Solve with the links that are open. A part that only closed links can fill has no pressure:
    /// the one that offers it the most is open. A pump of constant power whose water has nowhere to
    /// go has no defined lift: it stands still, and the part behind it stays without pressure.
    fn solve_filled(&mut self, edges: &[Edge], demand: &[f64], ways: &[Option<f64>]) -> Result<(), Error> {
        let constant = |e: &Edge| matches!(e.law, Law::ConstantPower { .. });
        let mut stopped: Vec<usize> = Vec::new();
        // Links opened to fill a part, and those of them that would have emptied it: water enters
        // there through an emitter, and the part has no supply.
        let (mut opened, mut refused): (Vec<usize>, Vec<usize>) = (Vec::new(), Vec::new());
        loop {
            let result = self.solve_open(edges, demand, ways, false);
            if result.is_ok() {
                let backwards = |i: &usize| {
                    let way = ways.get(*i).copied().flatten().unwrap_or(0.0);
                    at(&self.q, *i) * way < -STILL
                };
                if let Some(k) = opened.iter().position(backwards) {
                    let i = opened.swap_remove(k);
                    set(&mut self.shut, i, true);
                    refused.push(i);
                    continue;
                }
            }
            if result.is_ok() {
                let idle = |i: usize| self.shut.get(i) == Some(&false) && at(&self.q, i).abs() <= BACKWARDS;
                let new: Vec<usize> = (edges.iter().zip(ways).enumerate())
                    .filter(|&(i, (e, way))| {
                        constant(e) && *way != Some(0.0) && idle(i) && !stopped.contains(&i)
                    })
                    .map(|(i, _)| i)
                    .collect();
                if !new.is_empty() {
                    for &i in &new {
                        set(&mut self.shut, i, true);
                    }
                    stopped.extend(new);
                    continue;
                }
            }
            if !matches!(result, Ok(()) | Err(Error::Unsupplied { .. })) {
                return result;
            }
            let mut best = (f64::NEG_INFINITY, None);
            for (i, (e, way)) in edges.iter().zip(ways).enumerate() {
                let Some(way) = way.filter(|w| *w != 0.0 && self.shut.get(i) == Some(&true)) else {
                    continue;
                };
                // A pump of constant power starts for a demand only.
                if result.is_ok() && constant(e) || refused.contains(&i) {
                    continue;
                }
                // Nor does a PSV fill a part while the pressure before it is short of its setting.
                let short = |h: Holder| h.sustains && at(&self.p, e.from) < h.pressure;
                if result.is_ok() && self.holder(i).is_some_and(short) {
                    continue;
                }
                let (up, down) = if way > 0.0 { (e.from, e.to) } else { (e.to, e.from) };
                let offer = at(&self.p, up) - way * (e.law.eval(0.0).0 + e.c);
                if at(&self.p, down).is_nan() && offer > best.0 {
                    best = (offer, Some(i));
                }
            }
            // Every pass opens or refuses one link or stops a pump for the first time, so this ends.
            let Some(i) = best.1 else { return result };
            opened.push(i);
            set(&mut self.shut, i, false);
        }
    }

    /// One-way links that run backwards, or are closed though water would run forwards.
    fn wrong(&self, edges: &[Edge], ways: &[Option<f64>]) -> Vec<usize> {
        let mut out = Vec::new();
        for (i, (e, way)) in edges.iter().zip(ways).enumerate() {
            let Some(way) = way.filter(|w| *w != 0.0) else { continue };
            let is_wrong = if self.shut.get(i).copied().unwrap_or(false) {
                let (from, to) = (at(&self.p, e.from), at(&self.p, e.to));
                let drive = from - to - e.law.eval(0.0).0 - e.c;
                // A valve behind a pump that stands still because its water has nowhere to go
                // opens once its outlet is below its pressure.
                drive * way > WITHHELD
                    || (from.is_nan()
                        && self.holder(i).is_some_and(|h| !h.sustains && to < h.pressure - WITHHELD))
            } else {
                at(&self.q, i) * way < -BACKWARDS
            };
            if is_wrong {
                out.push(i);
            }
        }
        out
    }

    /// Solve with the links that are open; with `steep` also with the closed one-way ones, all
    /// of them very steep against their direction.
    fn solve_open(
        &mut self,
        edges: &[Edge],
        demand: &[f64],
        ways: &[Option<f64>],
        steep: bool,
    ) -> Result<(), Error> {
        let used: Vec<bool> =
            ways.iter().zip(&self.shut).map(|(w, shut)| *w != Some(0.0) && (steep || !shut)).collect();
        if !self.layouts.contains_key(&used) {
            if self.layouts.len() >= LAYOUTS {
                self.layouts.clear();
            }
            let layout = self.layout(&used, edges)?;
            self.layouts.insert(used.clone(), layout);
        }
        let Some(layout) = self.layouts.get(&used) else { return Err(Error::Cancelled) };
        let cut: Vec<usize> = (0..demand.len())
            .filter(|&j| at(demand, j) != 0.0 && !layout.supplied.get(j).copied().unwrap_or(false))
            .collect();
        if !cut.is_empty() {
            // Not solved: only which parts have supply is new, for the choice of a link to open.
            for (p, supplied) in self.p.iter_mut().zip(&layout.supplied) {
                *p = if !supplied {
                    f64::NAN
                } else if p.is_finite() {
                    *p
                } else {
                    0.0
                };
            }
            return Err(Error::Unsupplied {
                demand_kg_per_s: cut.iter().map(|&j| at(demand, j).abs()).sum(),
                junctions: cut.into_iter().map(|j| node_ref(&self.model, j)).collect(),
            });
        }
        let mut open = Vec::with_capacity(layout.links.len());
        let mut q = Vec::with_capacity(layout.links.len());
        for &i in &layout.links {
            let Some(e) = edges.get(i) else { continue };
            let bounds = match (ways.get(i).copied().flatten().filter(|_| steep), e.bounds) {
                (Some(way), Some(b)) if way > 0.0 => Some(Bounds::between(0.0, b.most, b.most)),
                (Some(way), _) => Some(Bounds::one_way(way)),
                (None, bounds) => bounds,
            };
            open.push(Edge { bounds, ..e.clone() });
            // 1 kg/s where nothing is known: every start converges.
            q.push(self.q.get(i).copied().filter(|q| q.is_finite()).unwrap_or(1.0));
        }
        let s: Vec<f64> = demand.iter().map(|d| -d).collect();
        let solved =
            hydraulic::solve(&layout.system, &open, &self.fixed, &s, &mut q, &mut self.p, &self.settings);
        let failed = |q: &mut Vec<f64>| q.iter().any(|v| !v.is_finite());
        if failed(&mut q) {
            self.q.fill(f64::NAN);
        } else {
            self.q.fill(0.0);
            for (&i, v) in layout.links.iter().zip(&q) {
                set(&mut self.q, i, *v);
            }
        }
        for (j, sup) in layout.supplied.iter().enumerate() {
            if !sup {
                set(&mut self.p, j, f64::NAN);
            }
        }
        self.last = None;
        solved.map(|outcome| self.last = Some((used, outcome))).map_err(|e| match e {
            Failure::NotConverged { iterations, residual, worst } => {
                Error::NotConverged(Box::new(NotConverged {
                    stage: Stage::Hydraulic,
                    iterations,
                    residual,
                    tolerance: self.settings.tolerance,
                    unit: "Pa",
                    worst: layout.links.get(worst).and_then(|i| self.model.links.get(*i)).map(link_ref),
                }))
            }
            Failure::Singular => Error::Infeasible {
                element: ElementRef::network(),
                message: "the pressure equations are singular or diverge".into(),
                fix: "check pump curves and pipes of extreme size".into(),
            },
        })
    }

    fn layout(&self, used: &[bool], edges: &[Edge]) -> Result<Layout, Error> {
        let mut links: Vec<usize> =
            (0..edges.len()).filter(|&i| used.get(i).copied().unwrap_or(false)).collect();
        let ends = |i: usize| edges.get(i).map_or((0, 0), |e| (e.from, e.to));
        // An outlet supplies nothing, and where nothing else does it stands still.
        let own = links.partition_point(|&i| i < self.model.links.len());
        let (_, supplied) = crate::solve::islands(links.iter().take(own).map(|&i| ends(i)), &self.fixed);
        links.retain(|&i| i < self.model.links.len() || supplied.get(ends(i).0) == Some(&true));
        let pairs: Vec<(usize, usize)> = links.iter().map(|&i| ends(i)).collect();
        let fixed: Vec<bool> = self.fixed.iter().map(Option::is_some).collect();
        let system = System::new(&pairs, vec![false; pairs.len()], &fixed, &supplied).map_err(|_| {
            Error::Infeasible {
                element: ElementRef::network(),
                message: "the pressure equations cannot be set up".into(),
                fix: "report this network as a bug".into(),
            }
        })?;
        Ok(Layout { links, supplied, system })
    }

    /// Per node the flow that arrives by its links, kg/s.
    fn inflows(&self) -> Vec<f64> {
        let mut out = vec![0.0; self.model.nodes.len()];
        for (l, q) in self.model.links.iter().zip(&self.q) {
            for (j, v) in [(l.from, -q), (l.to, *q)] {
                if let Some(slot) = out.get_mut(j) {
                    *slot += v;
                }
            }
        }
        out
    }

    /// Seconds until something changes.
    fn step(&self, t: u32, inflow: &[f64]) -> u32 {
        let m = &self.model;
        let times = &m.times;
        let until = |step: u32, since: u32| step - since % step;
        let mut dt =
            times.hydraulic.min(times.duration - t).min(until(times.pattern, t + times.pattern_start));
        dt = dt.min(if t < times.report_start {
            times.report_start - t
        } else {
            until(times.report, t - times.report_start)
        });
        for c in &m.controls {
            match c.when {
                When::Time(at) if at > t => dt = dt.min(at - t),
                When::Clock(at) => {
                    let now = (t + times.clock) % DAY;
                    dt = dt.min(if at > now { at - now } else { at + DAY - now });
                }
                _ => {}
            }
        }
        for (j, ((n, v), q)) in m.nodes.iter().zip(&self.volume).zip(inflow).enumerate() {
            let Some(tank) = &n.tank else { continue };
            let level = tank.level_at(*v);
            // The first whole second in which the tank has reached a level ahead of it.
            let mut reach = |target: f64| {
                let ahead = if *q > 0.0 { target > level + LEVEL } else { target < level - LEVEL };
                let wait = ((tank.volume(target) - v) * RHO / q).ceil();
                if ahead && wait < f64::from(dt) {
                    dt = (wait as u32).max(1);
                }
            };
            if *q == 0.0 {
                continue;
            }
            reach(if *q > 0.0 { tank.max } else { tank.min });
            for c in &m.controls {
                let head = match c.when {
                    When::Above(k, head) if k == j && *q > 0.0 => head,
                    When::Below(k, head) if k == j && *q < 0.0 => head,
                    _ => continue,
                };
                if m.links.get(c.link).is_some_and(|l| l.changes(c.action)) {
                    reach(head - n.elevation);
                }
            }
        }
        dt
    }

    /// Let the tanks fill and drain for `dt` seconds.
    fn advance(&mut self, t: u32, dt: u32, draws: &Draws) {
        let dt_s = f64::from(dt);
        for (j, (n, v)) in self.model.nodes.iter().zip(&mut self.volume).enumerate() {
            let entering = at(&draws.inflow, j) / RHO * dt_s;
            match &n.tank {
                Some(tank) => {
                    let state = |v: f64| {
                        let level = tank.level_at(v);
                        (level >= tank.max - LEVEL, level <= tank.min + LEVEL)
                    };
                    let before = state(*v);
                    *v += entering;
                    if tank.overflow {
                        let spill = (*v - tank.volume(tank.max)).max(0.0);
                        self.run.spilled_m3 += spill;
                        *v -= spill;
                    }
                    let after = state(*v);
                    let change = match (after.0 && !before.0, after.1 && !before.1) {
                        (true, _) => Change::Full,
                        (_, true) => Change::Empty,
                        _ => continue,
                    };
                    let element = ElementRef::new(n.kind, n.index, Some(&n.id));
                    self.run.events.push(Event { time_s: t + dt, element, change });
                }
                None if n.kind == Kind::Reservoir => self.run.supplied_m3 -= entering,
                None => {
                    self.run.drawn_m3 += at(&draws.demand, j) / RHO * dt_s;
                    self.run.missing_m3 += at(&draws.missing, j) / RHO * dt_s;
                    self.run.leaked_m3 += at(&draws.leaked, j) / RHO * dt_s;
                }
            }
        }
        let hours = dt_s / 3600.0;
        let pumps = self.run.pumps.iter_mut().zip(&self.model.drives).zip(&draws.power);
        for ((pump, drive), &(water, electric)) in pumps {
            let flow = at(&self.q, drive.link) / RHO;
            pump.running_h += if flow > 0.0 { hours } else { 0.0 };
            pump.volume_m3 += flow * dt_s;
            pump.energy_kwh += electric * hours;
            pump.efficiency += water * hours;
            pump.peak_kw = pump.peak_kw.max(electric);
            pump.cost += electric * hours * drive.price * multiplier(&self.model, drive.pattern, t);
        }
        self.run.peak_kw = self.run.peak_kw.max(draws.power.iter().map(|p| p.1).sum());
    }

    fn report(&mut self, t: u32, draws: &Draws) {
        let litres = 1e3 / RHO;
        let (driven, leaks) = (self.model.pressure_driven.is_some(), !self.model.leaks.is_empty());
        for (j, n) in self.model.nodes.iter().enumerate() {
            let head = at(&self.p, j) / WEIGHT;
            // A reservoir's surface is at the pressure of the air.
            let above = if n.kind == Kind::Reservoir { 0.0 } else { head - n.elevation };
            let flow = if n.kind == Kind::Junction { at(&draws.demand, j) } else { at(&draws.inflow, j) };
            let bar = above * self.model.weight / 1e5;
            let more = [(driven, &draws.missing), (leaks, &draws.leaked)];
            let more = more.into_iter().filter(|m| m.0).map(|m| at(m.1, j) * litres);
            self.run.nodes.push([head, bar, flow * litres].into_iter().chain(more));
        }
        let leaked = self.leaked_by_link();
        let mut power = vec![0.0; self.model.links.len()];
        for (d, p) in self.model.drives.iter().zip(&draws.power) {
            set(&mut power, d.link, p.1);
        }
        for (i, l) in self.model.links.iter().enumerate() {
            let q = at(&self.q, i);
            let velocity = match l.device {
                Device::Pipe { diameter, .. } | Device::Valve { diameter, .. } => q / RHO / area(diameter),
                Device::Pump { .. } => f64::NAN,
            };
            let loss = (at(&self.p, l.from) - at(&self.p, l.to)) / WEIGHT;
            let open = self.shut.get(i) == Some(&false) && l.runs();
            let more = [(!draws.power.is_empty(), at(&power, i)), (leaks, at(&leaked, i) * litres)];
            let more = more.into_iter().filter(|m| m.0).map(|m| m.1);
            let row = [q * litres, velocity, loss, f64::from(u8::from(open))];
            self.run.links.push(row.into_iter().chain(more));
        }
        self.run.nodes.times_s.push(t);
        self.run.links.times_s.push(t);
    }
}

/// Rounds in which one-way links may still change after the solve that decides them; in the
/// second half one at a time.
const ROUNDS: u32 = 40;

/// The curve of a GPV for both directions, as points of flow in kg/s and lift in Pa, rising by at
/// least the slope of a valve without loss. Where it does not start at zero flow its first piece is
/// drawn on to a flow that is almost none.
fn both_ways(points: &[(f64, f64)]) -> std::sync::Arc<[(f64, f64)]> {
    let mut half: Vec<(f64, f64)> =
        points.iter().map(|&(q, h)| (q * RHO, WEIGHT * (h + NO_LOSS * q))).filter(|p| p.0 > 0.0).collect();
    let largest = half.last().map_or(1.0, |p| p.0);
    let first = WEIGHT * line(points, 0.0, |p| p).max(0.0);
    if first > 0.0 {
        half.insert(0, (1e-6 * largest, first));
    }
    let mirrored = half.iter().rev().map(|&(q, h)| (-q, h));
    mirrored.chain([(0.0, 0.0)]).chain(half.iter().map(|&(q, h)| (q, -h))).collect()
}

/// The law of a link in Pa and kg/s, and a flow to start from.
fn law(m: &Model, link: &Link) -> (Law, f64) {
    // A loss coefficient K takes K·v²/(2g) of head.
    let minor = |k: f64, d: f64| k / (2.0 * RHO * area(d) * area(d));
    match &link.device {
        &Device::Pipe { length, diameter, roughness, minor: k, .. } => {
            let (a, c2) = (area(diameter), minor(k, diameter));
            let law = if m.headloss == Headloss::DarcyWeisbach {
                let mu = m.viscosity * RHO;
                Law::Pipe {
                    c1: mu * length / (2.0 * RHO * diameter * diameter * a),
                    kappa: 4.0 / (core::f64::consts::PI * diameter * mu),
                    rel: roughness / diameter,
                    c2,
                }
            } else {
                let (c, n) = m.resistance(length, diameter, roughness);
                Law::Power { c: WEIGHT * c * pow(RHO, -n), n, c2, small: CREEP * a * RHO }
            };
            (law, 0.3 * a * RHO)
        }
        &Device::Valve { diameter, minor: k, ref kind } => {
            let c = WEIGHT * NO_LOSS / RHO;
            let open = |k: f64| Law::Power { c, n: 1.0, c2: minor(k, diameter), small: 1.0 };
            let law = match (kind, link.setting) {
                (Valve::Throttle, Some(k)) => open(k),
                (Valve::Breaker, Some(s)) if s > 0.0 => {
                    Law::Drop { least: WEIGHT * s, c2: minor(k, diameter), c }
                }
                // The flow coefficient is a share of the open valve's, and the loss goes with its
                // inverse square.
                (Valve::Position(curve), Some(opening)) => {
                    let share = if curve.len() < 2 { opening } else { line(curve, opening, |p| p) };
                    open(k * pow(share.clamp(0.1, 100.0) / 100.0, -2.0))
                }
                (Valve::Curve(points), _) => Law::Points(both_ways(points)),
                _ => open(k),
            };
            (law, 0.3 * area(diameter) * RHO)
        }
        Device::Pump { curve, .. } => {
            // The affinity laws: flow with the speed, lift with its square (EPANET manual, §3.1).
            let speed = link.setting.unwrap_or(1.0).max(0.0);
            match curve {
                &Curve::Power { h0, r, n } => {
                    let largest = pow(h0 / r, 1.0 / n) * speed;
                    let law = Law::Lift {
                        h0: WEIGHT * h0 * speed * speed,
                        r: WEIGHT * r * pow(speed, 2.0 - n) * pow(RHO, -n),
                        n,
                        small: 1e-3 * largest * RHO,
                    };
                    (law, 0.5 * largest * RHO)
                }
                Curve::Points(points) => {
                    let scaled =
                        points.iter().map(|(q, h)| (q * speed * RHO, h * speed * speed * WEIGHT)).collect();
                    let middle = points.get(points.len() / 2).map_or(0.0, |p| p.0);
                    (Law::Points(scaled), middle * speed * RHO)
                }
                // Δp = P/Q; the lift ends at some 10 km, which no pump reaches.
                &Curve::Constant(watts) => {
                    let k = watts * RHO * pow(speed, 3.0);
                    (Law::ConstantPower { k, small: k / 1e8 }, k / (30.0 * WEIGHT))
                }
            }
        }
    }
}
