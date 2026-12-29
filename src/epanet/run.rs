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

use std::collections::HashMap;

use super::Inp;
use super::model::{Action, Curve, DAY, Device, G, Headloss, Link, Model, RHO, When, read};
use crate::batch::{BatchColumn, Cancel};
use crate::error::{ElementRef, Error, Kind, NotConverged, Stage};
use crate::limits::Limits;
use crate::math::pow;
use crate::solve::Options;
use crate::solve::hydraulic::{self, Edge, Failure, Law, Settings, System};
use crate::units::ATMOSPHERE;

/// Pa per metre of head in the solver.
const WEIGHT: f64 = RHO * G;
/// Levels closer than this are equal, m.
const LEVEL: f64 = 1e-9;
/// Below this velocity a pipe's power law is taken as linear, m/s: less than 1e-7 m of head
/// per 100 m of pipe.
const CREEP: f64 = 1e-4;
/// A valve without loss: 1 m³/s takes 0.01 mm of head.
const NO_LOSS: f64 = 1e-5;
/// Flow a one-way link may carry backwards (kg/s) and pressure it may withhold (Pa).
const BACKWARDS: f64 = 1e-6;
const WITHHELD: f64 = 0.1;

/// What happened to an element during a run.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Change {
    /// A control opened a link or switched a pump on.
    Opened,
    /// A control closed a link or switched a pump off.
    Closed,
    /// A control set a pump's speed or a valve's loss coefficient.
    Set(f64),
    /// A tank reached its maximum level: it takes no more water, or spills if it may overflow.
    Full,
    /// A tank reached its minimum level: it gives no more water.
    Empty,
}

impl core::fmt::Display for Change {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Change::Opened => f.write_str("opened"),
            Change::Closed => f.write_str("closed"),
            Change::Set(v) => write!(f, "set to {v}"),
            Change::Full => f.write_str("full"),
            Change::Empty => f.write_str("empty"),
        }
    }
}

/// A change and when it happened.
#[derive(Clone, Debug, PartialEq)]
pub struct Event {
    /// Seconds from the start.
    pub time_s: u32,
    /// The link or tank.
    pub element: ElementRef,
    /// What happened.
    pub change: Change,
}

/// Results of all nodes or all links over time. A column holds `times · ids` values, time by
/// time; `NaN` where a node is cut off from every tank and reservoir.
#[derive(Clone, Debug, PartialEq)]
pub struct Series {
    /// Seconds from the start.
    pub times_s: Vec<u32>,
    /// The ids in the file.
    pub ids: Vec<String>,
    /// The kind of each element.
    pub kinds: Vec<Kind>,
    /// The columns. Nodes: `head_m`, `p_bar` and `demand_l_per_s`, for a tank or reservoir the
    /// flow into it. Links: `flow_l_per_s`, `velocity_m_per_s`, `headloss_m` (negative across a
    /// pump) and `open`, 1 or 0.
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

    fn push(&mut self, row: &[f64]) {
        for (c, v) in self.columns.iter_mut().zip(row) {
            c.values.push(*v);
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

/// The results of [`Inp::simulate`].
#[derive(Clone, Debug, PartialEq)]
pub struct Run {
    /// Junctions, reservoirs and tanks, in this order, at the report times.
    pub nodes: Series,
    /// Pipes, pumps and valves, in this order, at the report times.
    pub links: Series,
    /// What controls and tank levels did, also between report times.
    pub events: Vec<Event>,
    /// Water from reservoirs, less what flowed back into them, m³.
    pub supplied_m3: f64,
    /// Water drawn at the junctions, less what entered there, m³.
    pub drawn_m3: f64,
    /// Water the tanks hold more at the end than at the start, m³.
    pub stored_m3: f64,
    /// Water spilled by tanks that may overflow, m³.
    pub spilled_m3: f64,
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

    /// [`Inp::simulate`] with solver options (`pressure_tolerance` and `max_iterations`), until
    /// `cancel` stops it.
    ///
    /// # Errors
    ///
    /// As [`Inp::simulate`], and [`Error::Cancelled`].
    pub fn simulate_with(&self, options: &Options, cancel: &Cancel) -> Result<Run, Error> {
        crate::validate::options(options)?;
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

struct Simulation {
    model: Model,
    settings: Settings,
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

fn area(d: f64) -> f64 {
    core::f64::consts::PI * d * d / 4.0
}

impl Simulation {
    fn new(model: Model, options: &Options, limits: &Limits) -> Result<Simulation, Error> {
        let (nodes, links) = (&model.nodes, &model.links);
        let times = &model.times;
        let reports = u64::from(times.duration.saturating_sub(times.report_start) / times.report) + 1;
        let row = 3 * nodes.len() as u64 + 4 * links.len() as u64;
        let bytes = reports.saturating_mul(row).saturating_mul(8);
        if bytes > limits.result_bytes {
            return Err(Error::Limit { what: "result bytes", limit: limits.result_bytes, actual: bytes });
        }
        let run = Run {
            nodes: Series::new(
                nodes.iter().map(|n| (n.id.as_str(), n.kind)),
                &["head_m", "p_bar", "demand_l_per_s"],
            ),
            links: Series::new(
                links.iter().map(|l| (l.id.as_str(), l.kind)),
                &["flow_l_per_s", "velocity_m_per_s", "headloss_m", "open"],
            ),
            events: Vec::new(),
            supplied_m3: 0.0,
            drawn_m3: 0.0,
            stored_m3: 0.0,
            spilled_m3: 0.0,
            steps: 0,
        };
        Ok(Simulation {
            settings: Settings {
                tolerance: options.pressure_tolerance.0,
                max_iterations: options.max_iterations,
            },
            max_steps: limits.scenarios,
            volume: nodes.iter().map(|n| n.tank.as_ref().map_or(0.0, |t| t.volume(t.level))).collect(),
            fixed: vec![None; nodes.len()],
            q: vec![f64::NAN; links.len()],
            p: vec![f64::NAN; nodes.len()],
            shut: vec![false; links.len()],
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
            let demand = self.instant(t).map_err(|e| Error::At { time_s: t, error: Box::new(e) })?;
            let inflow = self.inflows();
            let times = &self.model.times;
            if t >= times.report_start && (t - times.report_start) % times.report == 0 {
                self.report(t, &demand, &inflow);
            }
            if t >= self.model.times.duration {
                self.run.stored_m3 = self.volume.iter().sum::<f64>() - start;
                return Ok(self.run);
            }
            let dt = self.step(t, &inflow);
            self.advance(t, dt, &demand, &inflow);
            t += dt;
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
            if let Some(link) = self.model.links.get_mut(i) {
                link.setting = Some(speed);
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
            self.solve(&demand)?;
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
        // Water cannot be below vacuum.
        for (j, n) in self.model.nodes.iter().enumerate().filter(|(_, n)| n.kind == Kind::Junction) {
            let pressure = (at(&self.p, j) / WEIGHT - n.elevation) * self.model.weight;
            if pressure < -ATMOSPHERE {
                return Err(Error::Infeasible {
                    element: node_ref(&self.model, j),
                    message: format!("its pressure would be {:.2} bar, below vacuum", pressure / 1e5),
                    fix: "check elevations, pipe sizes and whether a pump or tank is out of operation".into(),
                });
            }
        }
        Ok(demand)
    }

    /// Carry out the controls whose time or level `holds`; the ones that changed something.
    fn control(&mut self, t: u32, holds: impl Fn(When, &[Option<f64>]) -> bool) -> Vec<usize> {
        let mut done = Vec::new();
        for (i, c) in self.model.controls.iter().enumerate() {
            let Some(link) = self.model.links.get_mut(c.link) else { continue };
            if !holds(c.when, &self.fixed) || !link.changes(c.action) {
                continue;
            }
            link.act(c.action);
            let change = match c.action {
                Action::Set(v) if link.open => Change::Set(v),
                _ if link.open => Change::Opened,
                _ => Change::Closed,
            };
            self.run.events.push(Event { time_s: t, element: link_ref(link), change });
            done.push(i);
        }
        done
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
                    Device::Valve { .. } => None,
                };
                let from = gives(l.from).map(|g| if g { 1.0 } else { -1.0 });
                let to = gives(l.to).map(|g| if g { -1.0 } else { 1.0 });
                [own, from, to].into_iter().flatten().reduce(|a: f64, b| if a * b > 0.0 { a } else { 0.0 })
            })
            .collect()
    }

    /// Heads and flows with the present heads, demands and settings.
    fn solve(&mut self, demand: &[f64]) -> Result<(), Error> {
        let ways = self.ways();
        let mut edges = Vec::with_capacity(ways.len());
        for (i, (l, way)) in self.model.links.iter().zip(&ways).enumerate() {
            let (law, start) = law(&self.model, l);
            // A link that was closed starts anew.
            if !at(&self.q, i).is_finite() || at(&self.q, i) == 0.0 {
                set(&mut self.q, i, if *way == Some(-1.0) { -start } else { start });
            }
            edges.push(Edge { from: l.from, to: l.to, c: 0.0, law, column: None, one_way: None });
        }
        // Closed ones of the previous instant first: they seldom change.
        for (s, way) in self.shut.iter_mut().zip(&ways) {
            *s &= way.is_some_and(|w| w != 0.0);
        }
        let mut result = self.solve_open(&edges, demand, &ways, false);
        for round in 0..=ROUNDS {
            let wrong = if result.is_ok() { self.wrong(&edges, &ways) } else { Vec::new() };
            if result.is_ok() && wrong.is_empty() {
                return Ok(());
            }
            if round == ROUNDS {
                break;
            }
            if round == 0 {
                // All of them at once, very steep against their direction. Where that asks for
                // pressures beyond the arithmetic, the check of the next solve decides.
                match self.solve_open(&edges, demand, &ways, true) {
                    Ok(()) | Err(Error::NotConverged(_)) => {}
                    Err(e) => return Err(e),
                }
                for ((s, way), q) in self.shut.iter_mut().zip(&ways).zip(&self.q) {
                    *s = way.is_some_and(|w| w != 0.0 && q * w < -1e-10);
                }
            } else {
                // Round-off at the very edge of closing: turn the ones that are wrong.
                result?;
                for i in wrong {
                    if let Some(s) = self.shut.get_mut(i) {
                        *s = !*s;
                    }
                }
            }
            result = self.solve_open(&edges, demand, &ways, false);
        }
        result?;
        let worst = self.wrong(&edges, &ways).first().and_then(|i| self.model.links.get(*i)).map(link_ref);
        Err(Error::NotConverged(Box::new(NotConverged {
            stage: Stage::Hydraulic,
            iterations: ROUNDS,
            residual: f64::NAN,
            tolerance: WITHHELD,
            unit: "Pa",
            worst,
        })))
    }

    /// One-way links that run backwards, or are closed though water would run forwards.
    fn wrong(&self, edges: &[Edge], ways: &[Option<f64>]) -> Vec<usize> {
        let mut out = Vec::new();
        for (i, (e, way)) in edges.iter().zip(ways).enumerate() {
            let Some(way) = way.filter(|w| *w != 0.0) else { continue };
            let is_wrong = if self.shut.get(i).copied().unwrap_or(false) {
                let drive = at(&self.p, e.from) - at(&self.p, e.to) - e.law.eval(0.0).0;
                drive * way > WITHHELD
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
            return Err(Error::Unsupplied {
                demand_kg_per_s: cut.iter().map(|&j| at(demand, j).abs()).sum(),
                junctions: cut.into_iter().map(|j| node_ref(&self.model, j)).collect(),
            });
        }
        let mut open = Vec::with_capacity(layout.links.len());
        let mut q = Vec::with_capacity(layout.links.len());
        for &i in &layout.links {
            let Some(e) = edges.get(i) else { continue };
            open.push(Edge {
                one_way: if steep { ways.get(i).copied().flatten() } else { None },
                ..e.clone()
            });
            q.push(at(&self.q, i));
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
        solved.map(|_| ()).map_err(|e| match e {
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
        let links: Vec<usize> = (0..edges.len()).filter(|&i| used.get(i).copied().unwrap_or(false)).collect();
        let pairs: Vec<(usize, usize)> =
            links.iter().filter_map(|&i| edges.get(i)).map(|e| (e.from, e.to)).collect();
        let (_, supplied) = crate::solve::islands(pairs.iter().copied(), &self.fixed);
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
    fn advance(&mut self, t: u32, dt: u32, demand: &[f64], inflow: &[f64]) {
        let dt_s = f64::from(dt);
        for (j, (n, v)) in self.model.nodes.iter().zip(&mut self.volume).enumerate() {
            let entering = at(inflow, j) / RHO * dt_s;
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
                None => self.run.drawn_m3 += at(demand, j) / RHO * dt_s,
            }
        }
    }

    fn report(&mut self, t: u32, demand: &[f64], inflow: &[f64]) {
        let litres = 1e3 / RHO;
        for (j, n) in self.model.nodes.iter().enumerate() {
            let head = at(&self.p, j) / WEIGHT;
            // A reservoir's surface is at the pressure of the air.
            let above = if n.kind == Kind::Reservoir { 0.0 } else { head - n.elevation };
            let flow = if n.kind == Kind::Junction { at(demand, j) } else { at(inflow, j) };
            self.run.nodes.push(&[head, above * self.model.weight / 1e5, flow * litres]);
        }
        for (i, l) in self.model.links.iter().enumerate() {
            let q = at(&self.q, i);
            let velocity = match l.device {
                Device::Pipe { diameter, .. } | Device::Valve { diameter, .. } => q / RHO / area(diameter),
                Device::Pump { .. } => f64::NAN,
            };
            let loss = (at(&self.p, l.from) - at(&self.p, l.to)) / WEIGHT;
            let open = self.shut.get(i) == Some(&false) && l.runs();
            self.run.links.push(&[q * litres, velocity, loss, f64::from(u8::from(open))]);
        }
        self.run.nodes.times_s.push(t);
        self.run.links.times_s.push(t);
    }
}

/// Rounds in which one-way links may still change after the solve that decides them.
const ROUNDS: u32 = 20;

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
        &Device::Valve { diameter, minor: k } => {
            let c2 = minor(link.setting.unwrap_or(k), diameter);
            (Law::Power { c: WEIGHT * NO_LOSS / RHO, n: 1.0, c2, small: 0.0 }, 0.3 * area(diameter) * RHO)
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
