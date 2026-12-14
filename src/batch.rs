//! Batches: one network solved for many scenarios, such as the hours of a year or variants
//! with elements switched off.
//!
//! A [`Batch`] holds profiles: one field of pipegrid JSON (`heat_kw`, `supply_c`,
//! `in_service`, …) for a list of elements, one value per scenario and element, `NaN` keeping
//! the network's value. Every scenario is the network with its values applied, validated and
//! solved like [`Network::solve_with`]. Scenarios run in fixed blocks of [`BLOCK`]: the first
//! of a block starts cold, the others from the flows and temperatures of the scenario before
//! them when the same branches are active, as extended-period simulation starts each period
//! from the previous solution (Rossman, L.A. (2000), EPANET 2 Users Manual,
//! EPA/600/R-00/057, ch. 12), and reuse its linear systems (structure and fill-reducing
//! ordering) when they are built from the same inputs. A scenario after
//! a failure starts cold, and a warm start that fails is repeated cold, so a failure never
//! seeds another scenario. Blocks are spread over threads; a block's results never depend on
//! the thread count, so they are bitwise identical for any number of threads.
#![deny(clippy::indexing_slicing)]

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Mutex, PoisonError};

use crate::error::{ElementRef, Error, Kind, Problem};
use crate::limits::Limits;
use crate::model::{ConsumerControl, Network, PlantControl};
use crate::results::{Summary, TABLE_KINDS, Values};
use crate::solve::{Options, Start, solve};
use crate::units::{Kelvin, KelvinDelta, KilogramsPerSecond, PA_PER_BAR, Pascals, Watts, ZERO_CELSIUS};

/// Scenarios per block: a chain of warm starts.
pub const BLOCK: usize = 64;

/// One field of one element kind for a list of elements, a value per scenario and element.
#[derive(Clone, Debug, PartialEq)]
pub struct Profile {
    /// The element kind ([`Kind::Network`] for the network's `ambient_c`, id 0).
    pub kind: Kind,
    /// The field, named as in pipegrid JSON (`heat_kw`, `supply_c`, `in_service`, …).
    pub field: String,
    /// The elements.
    pub ids: Vec<usize>,
    /// Scenario-major: `values[k · ids.len() + i]` is element `ids[i]` in scenario `k`.
    /// `NaN` keeps the network's value; flags are 0 or 1.
    pub values: Vec<f64>,
}

/// Scenarios of one network for [`Network::solve_batch`].
///
/// ```
/// use pipegrid::{Batch, Kind};
/// let demand: Vec<f64> = (0..24).map(|h| 100.0 + 50.0 * (h as f64 / 4.0).sin()).collect();
/// let day = Batch::new(24).set(Kind::Consumer, "heat_kw", &[0], demand);
/// assert_eq!(day.len(), 24);
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct Batch {
    scenarios: usize,
    profiles: Vec<Profile>,
    keep: Vec<Kind>,
    pub(crate) threads: Option<usize>,
    limits: Limits,
}

impl Batch {
    /// A batch of `scenarios` scenarios that change nothing yet. It keeps the tables of every
    /// kind but junctions and pipes, and runs on every available core.
    #[must_use]
    pub fn new(scenarios: usize) -> Batch {
        Batch {
            scenarios,
            profiles: Vec::new(),
            keep: TABLE_KINDS.into_iter().filter(|k| !matches!(k, Kind::Junction | Kind::Pipe)).collect(),
            threads: None,
            limits: Limits::default(),
        }
    }

    /// Set `field` of the elements `ids` per scenario; `values` is scenario-major
    /// (`scenarios · ids.len()` values).
    #[must_use]
    pub fn set(mut self, kind: Kind, field: &str, ids: &[usize], values: Vec<f64>) -> Batch {
        self.profiles.push(Profile { kind, field: field.to_owned(), ids: ids.to_vec(), values });
        self
    }

    /// The kinds whose result tables are kept for every scenario.
    #[must_use]
    pub fn keep(mut self, kinds: &[Kind]) -> Batch {
        self.keep = TABLE_KINDS.into_iter().filter(|k| kinds.contains(k)).collect();
        self
    }

    /// The number of threads (0: every available core). Results do not depend on it.
    #[must_use]
    pub fn threads(mut self, threads: usize) -> Batch {
        self.threads = (threads > 0).then_some(threads);
        self
    }

    /// Size limits; only `scenarios` applies to a batch.
    #[must_use]
    pub fn limits(mut self, limits: Limits) -> Batch {
        self.limits = limits;
        self
    }

    /// The number of scenarios.
    #[must_use]
    pub fn len(&self) -> usize {
        self.scenarios
    }

    /// Whether there are no scenarios.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.scenarios == 0
    }

    /// The profiles.
    #[must_use]
    pub fn profiles(&self) -> &[Profile] {
        &self.profiles
    }

    /// The network of scenario `k`: a copy with the scenario's values applied.
    ///
    /// # Errors
    /// [`Error::Invalid`] with every problem of the profiles; [`Error::Unsupported`] for `k`
    /// out of range.
    pub fn network(&self, net: &Network, k: usize) -> Result<Network, Error> {
        let fields = self.check(net)?;
        if k >= self.scenarios {
            return Err(Error::Unsupported { what: format!("scenario {k} of {}", self.scenarios) });
        }
        Ok(self.apply(net, &fields, k))
    }

    /// Every problem of the profiles at once; the field of every profile.
    pub(crate) fn check(&self, net: &Network) -> Result<Vec<Field>, Error> {
        self.limits.check_scenarios(self.scenarios)?;
        let mut problems = Vec::new();
        let mut fields = Vec::with_capacity(self.profiles.len());
        for (n, p) in self.profiles.iter().enumerate() {
            let at = |i: usize| ElementRef::new(p.kind, i, None);
            // A problem of the whole profile.
            let whole = |rule: String, fix: String| Problem {
                element: ElementRef::network(),
                field: "profile",
                rule,
                fix,
            };
            let field = Field::of(p.kind, &p.field);
            if field.is_none() {
                problems.push(whole(
                    format!(
                        "profile {n} names \"{}\", which is not a field a {} profile can set",
                        crate::error::escape(&p.field),
                        p.kind.as_str()
                    ),
                    format!("use one of {}", Field::names(p.kind)),
                ));
            }
            fields.push(field.unwrap_or(Field::Ambient));
            let count = net.count(p.kind);
            for &id in &p.ids {
                if id >= count {
                    problems.push(Problem {
                        element: at(id),
                        field: "profile",
                        rule: format!("profile {n} names it, but the network has {count}"),
                        fix: "give ids of existing elements".into(),
                    });
                }
            }
            let expected = self.scenarios.saturating_mul(p.ids.len());
            if p.values.len() != expected {
                problems.push(whole(
                    format!(
                        "profile {n} ({}) has {} values, not scenarios × elements = {} × {} = {expected}",
                        crate::error::escape(&p.field),
                        p.values.len(),
                        self.scenarios,
                        p.ids.len()
                    ),
                    "give one value per scenario and element, scenario by scenario".into(),
                ));
            } else if field.is_some_and(Field::is_flag) {
                #[allow(clippy::float_cmp)] // exactly 0 or 1
                let bad = p.values.iter().position(|v| !(v.is_nan() || *v == 0.0 || *v == 1.0));
                if let Some(i) = bad {
                    let width = p.ids.len().max(1);
                    problems.push(Problem {
                        element: at(p.ids.get(i % width).copied().unwrap_or(0)),
                        field: "profile",
                        rule: format!(
                            "profile {n} ({}) holds {} in scenario {}, not a flag",
                            crate::error::escape(&p.field),
                            p.values.get(i).copied().unwrap_or(f64::NAN),
                            i / width
                        ),
                        fix: "give 0, 1 or NaN".into(),
                    });
                }
            }
        }
        if problems.is_empty() { Ok(fields) } else { Err(Error::Invalid(problems)) }
    }

    /// Scenario `k` of a checked batch.
    pub(crate) fn apply(&self, net: &Network, fields: &[Field], k: usize) -> Network {
        let mut out = net.clone();
        for (p, &field) in self.profiles.iter().zip(fields) {
            let n = p.ids.len();
            let row = p.values.get(k * n..(k + 1) * n).unwrap_or(&[]);
            for (&id, &v) in p.ids.iter().zip(row) {
                if !v.is_nan() {
                    field.set(p.kind, &mut out, id, v);
                }
            }
        }
        out
    }
}

/// A field a profile can set.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Field {
    Ambient,
    InService,
    ConsumerHeat,
    ConsumerDrop,
    ConsumerReturn,
    ConsumerMass,
    ConsumerMinSupply,
    ConsumerMinDp,
    PlantPressure,
    PlantSupply,
    PlantLift,
    PlantMass,
    FeedPressure,
    FeedTemperature,
    Mass,
    SourceTemperature,
    PipeAmbient,
    ValveOpen,
    ValveLoss,
}

impl Field {
    const fn table(kind: Kind) -> &'static [(&'static str, Field)] {
        match kind {
            Kind::Network => &[("ambient_c", Field::Ambient)],
            Kind::Consumer => &[
                ("heat_kw", Field::ConsumerHeat),
                ("dt_k", Field::ConsumerDrop),
                ("return_c", Field::ConsumerReturn),
                ("mdot_kg_per_s", Field::ConsumerMass),
                ("min_supply_c", Field::ConsumerMinSupply),
                ("min_dp_bar", Field::ConsumerMinDp),
                ("in_service", Field::InService),
            ],
            Kind::Plant => &[
                ("supply_pressure_bar", Field::PlantPressure),
                ("supply_c", Field::PlantSupply),
                ("lift_bar", Field::PlantLift),
                ("mdot_kg_per_s", Field::PlantMass),
                ("in_service", Field::InService),
            ],
            Kind::Feed => &[
                ("pressure_bar", Field::FeedPressure),
                ("temperature_c", Field::FeedTemperature),
                ("in_service", Field::InService),
            ],
            Kind::Sink => &[("mdot_kg_per_s", Field::Mass), ("in_service", Field::InService)],
            Kind::Source => &[
                ("mdot_kg_per_s", Field::Mass),
                ("temperature_c", Field::SourceTemperature),
                ("in_service", Field::InService),
            ],
            Kind::Pipe => &[("ambient_c", Field::PipeAmbient), ("in_service", Field::InService)],
            Kind::Valve => &[
                ("open", Field::ValveOpen),
                ("loss_coefficient", Field::ValveLoss),
                ("in_service", Field::InService),
            ],
            Kind::Pump => &[("in_service", Field::InService)],
            Kind::Junction | Kind::Fluid => &[],
        }
    }

    fn of(kind: Kind, name: &str) -> Option<Field> {
        Field::table(kind).iter().find(|(n, _)| *n == name).map(|&(_, f)| f)
    }

    fn names(kind: Kind) -> String {
        let names: Vec<&str> = Field::table(kind).iter().map(|&(n, _)| n).collect();
        if names.is_empty() {
            format!("no field: a {} has no profile", kind.as_str())
        } else {
            names.join(", ")
        }
    }

    const fn is_flag(self) -> bool {
        matches!(self, Field::InService | Field::ValveOpen)
    }

    /// Set the field of element `id` of `kind` to `v`, in the unit of its pipegrid JSON name.
    fn set(self, kind: Kind, net: &mut Network, id: usize, v: f64) {
        let c = |v: f64| Kelvin(v + ZERO_CELSIUS);
        match self {
            Field::Ambient => net.ambient = c(v),
            Field::InService => set_in_service(net, kind, id, v > 0.5),
            Field::ConsumerHeat
            | Field::ConsumerDrop
            | Field::ConsumerReturn
            | Field::ConsumerMass
            | Field::ConsumerMinSupply
            | Field::ConsumerMinDp => {
                if let Some(x) = net.consumers.get_mut(id) {
                    match self {
                        Field::ConsumerHeat => x.demand = Watts(v * 1e3),
                        Field::ConsumerDrop => x.control = ConsumerControl::TemperatureDrop(KelvinDelta(v)),
                        Field::ConsumerReturn => x.control = ConsumerControl::ReturnTemperature(c(v)),
                        Field::ConsumerMinSupply => x.min_supply = Some(c(v)),
                        Field::ConsumerMinDp => x.min_dp = Some(Pascals(v * PA_PER_BAR)),
                        _ => x.control = ConsumerControl::MassFlow(KilogramsPerSecond(v)),
                    }
                }
            }
            Field::PlantPressure | Field::PlantSupply | Field::PlantLift | Field::PlantMass => {
                if let Some(x) = net.plants.get_mut(id) {
                    match self {
                        Field::PlantPressure => x.supply_pressure = Pascals(v * PA_PER_BAR),
                        Field::PlantSupply => x.supply_temperature = c(v),
                        Field::PlantLift => x.control = PlantControl::Lift(Pascals(v * PA_PER_BAR)),
                        _ => x.control = PlantControl::MassFlow(KilogramsPerSecond(v)),
                    }
                }
            }
            Field::FeedPressure | Field::FeedTemperature => {
                if let Some(x) = net.feeds.get_mut(id) {
                    if self == Field::FeedPressure {
                        x.pressure = Pascals(v * PA_PER_BAR);
                    } else {
                        x.temperature = Some(c(v));
                    }
                }
            }
            Field::Mass => {
                if kind == Kind::Sink {
                    if let Some(x) = net.sinks.get_mut(id) {
                        x.mass_flow = KilogramsPerSecond(v);
                    }
                } else if let Some(x) = net.sources.get_mut(id) {
                    x.mass_flow = KilogramsPerSecond(v);
                }
            }
            Field::SourceTemperature => {
                if let Some(x) = net.sources.get_mut(id) {
                    x.temperature = Some(c(v));
                }
            }
            Field::PipeAmbient => {
                if let Some(x) = net.pipes.get_mut(id) {
                    x.ambient = Some(c(v));
                }
            }
            Field::ValveOpen => {
                if let Some(x) = net.valves.get_mut(id) {
                    x.open = v > 0.5;
                }
            }
            Field::ValveLoss => {
                if let Some(x) = net.valves.get_mut(id) {
                    x.loss_coefficient = v;
                }
            }
        }
    }
}

fn set_in_service(net: &mut Network, kind: Kind, id: usize, on: bool) {
    let slot = match kind {
        Kind::Pipe => net.pipes.get_mut(id).map(|x| &mut x.in_service),
        Kind::Valve => net.valves.get_mut(id).map(|x| &mut x.in_service),
        Kind::Pump => net.pumps.get_mut(id).map(|x| &mut x.in_service),
        Kind::Plant => net.plants.get_mut(id).map(|x| &mut x.in_service),
        Kind::Feed => net.feeds.get_mut(id).map(|x| &mut x.in_service),
        Kind::Sink => net.sinks.get_mut(id).map(|x| &mut x.in_service),
        Kind::Source => net.sources.get_mut(id).map(|x| &mut x.in_service),
        Kind::Consumer => net.consumers.get_mut(id).map(|x| &mut x.in_service),
        Kind::Network | Kind::Junction | Kind::Fluid => None,
    };
    if let Some(slot) = slot {
        *slot = on;
    }
}

/// The outcome of one scenario that converged.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Scenario {
    /// The planner's summary.
    pub summary: Summary,
    /// Hydraulic iterations in all.
    pub hydraulic_iterations: u32,
    /// Coupling iterations.
    pub coupling_iterations: u32,
}

/// One result column of a [`BatchTable`]: scenario-major, `values[k · rows + r]`.
#[derive(Clone, Debug, PartialEq)]
pub struct BatchColumn {
    /// The column name, with its unit (as in the single-solve tables).
    pub name: &'static str,
    /// The values; `NaN` where a value does not exist or the scenario failed.
    pub values: Vec<f64>,
}

/// The numeric result columns of one element kind over all scenarios. Ids, names and other
/// columns that are the network's are in [`crate::Solution::table`].
#[derive(Clone, Debug, PartialEq)]
pub struct BatchTable {
    /// The table name (`consumers`, `plants`, …).
    pub name: &'static str,
    /// The element kind.
    pub kind: Kind,
    /// The number of scenarios.
    pub scenarios: usize,
    /// The number of rows (elements) per scenario.
    pub rows: usize,
    /// The columns.
    pub columns: Vec<BatchColumn>,
}

impl BatchTable {
    /// A column by name: `scenarios · rows` values, scenario by scenario.
    #[must_use]
    pub fn column(&self, name: &str) -> Option<&[f64]> {
        self.columns.iter().find(|c| c.name == name).map(|c| c.values.as_slice())
    }

    /// The value of `column` for row `row` in scenario `k`.
    #[must_use]
    pub fn get(&self, column: &str, k: usize, row: usize) -> Option<f64> {
        if row >= self.rows {
            return None;
        }
        self.column(column)?.get(k.checked_mul(self.rows)?.checked_add(row)?).copied()
    }
}

/// The results of a batch: per scenario its outcome or the error that says why, and the kept
/// tables.
#[derive(Clone, Debug)]
pub struct BatchSolution {
    network: Network,
    batch: Batch,
    options: Options,
    outcomes: Vec<Result<Scenario, Error>>,
    tables: Vec<BatchTable>,
}

impl BatchSolution {
    /// The number of scenarios.
    #[must_use]
    pub fn len(&self) -> usize {
        self.outcomes.len()
    }

    /// Whether there are no scenarios.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.outcomes.is_empty()
    }

    /// Whether scenario `k` converged.
    #[must_use]
    pub fn ok(&self, k: usize) -> bool {
        self.outcomes.get(k).is_some_and(Result::is_ok)
    }

    /// The number of scenarios that failed.
    #[must_use]
    pub fn failed(&self) -> usize {
        self.outcomes.iter().filter(|o| o.is_err()).count()
    }

    /// The outcome of scenario `k`: its summary and iterations, or its error.
    #[must_use]
    pub fn scenario(&self, k: usize) -> Option<&Result<Scenario, Error>> {
        self.outcomes.get(k)
    }

    /// The error of scenario `k`, if it failed.
    #[must_use]
    pub fn error(&self, k: usize) -> Option<&Error> {
        self.outcomes.get(k).and_then(|o| o.as_ref().err())
    }

    /// The summary of scenario `k`, if it converged.
    #[must_use]
    pub fn summary(&self, k: usize) -> Option<&Summary> {
        self.outcomes.get(k).and_then(|o| o.as_ref().ok()).map(|s| &s.summary)
    }

    /// The kept table of `kind`.
    #[must_use]
    pub fn table(&self, kind: Kind) -> Option<&BatchTable> {
        self.tables.iter().find(|t| t.kind == kind)
    }

    /// Every kept table.
    #[must_use]
    pub fn tables(&self) -> &[BatchTable] {
        &self.tables
    }

    /// Scenario `k` solved again on its own, with every table. Its values equal the batch's
    /// within the tolerances (the batch may have started from the scenario before).
    ///
    /// # Errors
    /// The scenario's own error; [`Error::Unsupported`] for `k` out of range.
    pub fn solution(&self, k: usize) -> Result<crate::Solution, Error> {
        self.batch.network(&self.network, k)?.solve_with(&self.options)
    }

    /// The batch that was solved.
    #[must_use]
    pub fn batch(&self) -> &Batch {
        &self.batch
    }
}

/// What a block of scenarios hands back: outcomes and, per kept table and column, the
/// block's values.
struct Block {
    first: usize,
    outcomes: Vec<Result<Scenario, Error>>,
    columns: Vec<Vec<Vec<f64>>>,
}

impl Network {
    /// Solve every scenario of `batch`. A scenario that fails does not fail the batch: it
    /// keeps its error, and its rows in the kept tables are `NaN`.
    ///
    /// ```
    /// use pipegrid::prelude::*;
    /// use pipegrid::{Batch, Kind};
    ///
    /// let mut net = Network::new();
    /// let [a, b] = net.junctions();
    /// net.add(Feed::new(a, bar(3.0), celsius(70.0)));
    /// net.add(Pipe::new(a, b, m(200.0), mm(80.0)));
    /// net.add(Sink::new(b, kg_per_s(1.0)));
    /// let flows = Batch::new(3).set(Kind::Sink, "mdot_kg_per_s", &[0], vec![1.0, 2.0, 3.0]);
    /// let day = net.solve_batch(&flows, &Options::default())?;
    /// assert_eq!(day.failed(), 0);
    /// let p = day.solution(2)?.pressure(b).unwrap();
    /// # Ok::<(), Error>(())
    /// ```
    ///
    /// # Errors
    /// [`Error::Invalid`] with every problem of the profiles, [`Error::Limit`] above the
    /// scenario limit; nothing is solved then.
    pub fn solve_batch(&self, batch: &Batch, options: &Options) -> Result<BatchSolution, Error> {
        let fields = batch.check(self)?;
        let n = batch.scenarios;
        let layout = crate::results::Solution::unsolved(self);
        let mut tables: Vec<BatchTable> = batch
            .keep
            .iter()
            .map(|&kind| {
                let t = layout.table(kind);
                let rows = t.rows();
                let columns = t
                    .columns
                    .iter()
                    .filter(|c| matches!(c.values, Values::F64(_)))
                    .map(|c| BatchColumn { name: c.name, values: vec![f64::NAN; n.saturating_mul(rows)] })
                    .collect();
                BatchTable { name: t.name, kind, scenarios: n, rows, columns }
            })
            .collect();
        let mut outcomes = Vec::with_capacity(n);
        for block in
            run_blocks(n, batch.threads, |first, end| self.block(batch, &fields, options, first, end))
        {
            for (table, columns) in tables.iter_mut().zip(block.columns) {
                let offset = block.first * table.rows;
                for (column, values) in table.columns.iter_mut().zip(columns) {
                    if let Some(dst) = column.values.get_mut(offset..offset + values.len()) {
                        dst.copy_from_slice(&values);
                    }
                }
            }
            outcomes.extend(block.outcomes);
        }
        Ok(BatchSolution { network: self.clone(), batch: batch.clone(), options: *options, outcomes, tables })
    }

    /// Scenarios `first..end`, warm-started one from the other.
    fn block(&self, batch: &Batch, fields: &[Field], options: &Options, first: usize, end: usize) -> Block {
        let mut out = Block {
            first,
            outcomes: Vec::with_capacity(end - first),
            columns: batch.keep.iter().map(|_| Vec::new()).collect(),
        };
        let mut start: Option<Start> = None;
        for k in first..end {
            let net = batch.apply(self, fields, k);
            let result = crate::validate::validate(&net).and_then(|()| {
                let had_start = start.is_some();
                match solve(&net, options, start.take()) {
                    Err(_) if had_start => solve(&net, options, None),
                    result => result,
                }
            });
            match result {
                Ok((solution, end_state)) => {
                    start = Some(end_state);
                    append(&mut out.columns, &batch.keep, &solution);
                    let report = solution.report();
                    out.outcomes.push(Ok(Scenario {
                        summary: *solution.summary(),
                        hydraulic_iterations: report.hydraulic_iterations,
                        coupling_iterations: report.coupling_iterations,
                    }));
                }
                Err(e) => {
                    // The next scenario starts cold (a failed validation took nothing).
                    start = None;
                    let layout = crate::results::Solution::unsolved(&net);
                    append(&mut out.columns, &batch.keep, &layout);
                    out.outcomes.push(Err(e));
                }
            }
        }
        out
    }
}

/// Append the numeric columns of `solution`'s tables of `kinds` to `columns`.
fn append(columns: &mut [Vec<Vec<f64>>], kinds: &[Kind], solution: &crate::Solution) {
    for (kind, columns) in kinds.iter().zip(columns) {
        let f64s = solution.table(*kind).columns.into_iter().filter_map(|c| match c.values {
            Values::F64(v) => Some(v),
            _ => None,
        });
        if columns.is_empty() {
            columns.extend(f64s);
        } else {
            for (column, values) in columns.iter_mut().zip(f64s) {
                column.extend(values);
            }
        }
    }
}

/// Run `run(first, end)` on fixed blocks of [`BLOCK`] of `n` scenarios over `threads` (default:
/// every core) and return the blocks' results in order: what a block computes never depends on
/// the thread count. A thread that cannot be started leaves its blocks to the others.
pub(crate) fn run_blocks<T: Send>(
    n: usize,
    threads: Option<usize>,
    run: impl Fn(usize, usize) -> T + Sync,
) -> Vec<T> {
    let blocks = n.div_ceil(BLOCK);
    let results: Mutex<Vec<Option<T>>> = Mutex::new((0..blocks).map(|_| None).collect());
    let next = AtomicUsize::new(0);
    let worker = || {
        loop {
            let b = next.fetch_add(1, Ordering::Relaxed);
            if b >= blocks {
                break;
            }
            let block = run(b * BLOCK, ((b + 1) * BLOCK).min(n));
            if let Some(slot) = results.lock().unwrap_or_else(PoisonError::into_inner).get_mut(b) {
                *slot = Some(block);
            }
        }
    };
    let threads = threads
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, std::num::NonZero::get))
        .min(blocks);
    if threads > 1 {
        std::thread::scope(|scope| {
            for _ in 1..threads {
                let _ = std::thread::Builder::new().spawn_scoped(scope, worker);
            }
            worker();
        });
    } else {
        worker();
    }
    // Every block ran: the calling thread works until none is left.
    results.into_inner().unwrap_or_else(PoisonError::into_inner).into_iter().flatten().collect()
}
