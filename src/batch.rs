//! Batches: one network solved for many scenarios, such as the hours of a year or variants
//! with elements switched off.
//!
//! A [`Batch`] sets a network field or a relative heat demand per scenario.
//! Profiles can share values across elements.
//! Each scenario starts from a copy of the base network. Validation and solving
//! follow [`Network::solve_with`]. Scenarios run in fixed blocks of [`BLOCK`] by default. The first
//! of a block starts cold, the others from the flows and temperatures of the scenario before
//! them when the same branches are active, as extended-period simulation starts each period
//! from the previous solution (Rossman, L.A. (2000), EPANET 2 Users Manual,
//! EPA/600/R-00/057, ch. 12), and reuse its linear systems (structure and fill-reducing
//! ordering) when they are built from the same inputs. A scenario after
//! a failure starts cold, and a warm start that fails is repeated cold, so a failure never
//! seeds another scenario. Blocks are spread over threads; a block's results never depend on
//! the thread count, so they are bitwise identical for any number of threads.
//!
//! [`Batch::time_step`] turns the scenarios into consecutive steps of one simulation, in which
//! water takes its travel time through the pipes. They run in order on one thread.
#![deny(clippy::indexing_slicing)]

use std::collections::{HashMap, HashSet};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, PoisonError};
use std::time::Duration;

use crate::error::{ElementRef, Error, Kind, Problem};
use crate::limits::Limits;
use crate::model::{ConsumerControl, Network, PlantControl, SinkDemand};
use crate::results::{Summary, TABLE_KINDS, Values};
use crate::solve::transport::Water;
use crate::solve::{Options, Start, fill, solve};
use crate::units::{Kelvin, KelvinDelta, KilogramsPerSecond, PA_PER_BAR, Pascals, Watts, ZERO_CELSIUS};

/// Scenarios per block: a chain of warm starts.
pub const BLOCK: usize = 64;

/// A series keeps its state every so many steps, at most [`CHECKPOINTS`] times.
const CHECKPOINT: usize = 256;
const CHECKPOINTS: usize = 64;

/// One field of one element kind for a list of elements, shared or per element.
#[derive(Clone, Debug, PartialEq)]
pub struct Profile {
    /// The element kind ([`Kind::Network`] for the network's `ambient_c`, id 0).
    pub kind: Kind,
    /// A pipegrid JSON field or the consumer profile field `heat_factor`.
    pub field: String,
    /// The elements.
    pub ids: Vec<usize>,
    /// If true, every selected element uses `values[k]` in scenario `k`.
    pub broadcast: bool,
    /// Otherwise scenario-major: `values[k · ids.len() + i]` is element `ids[i]` in scenario `k`.
    /// `NaN` leaves the element to another control of the same choice ([`Batch::set`]). Flags
    /// are 0 or 1.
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
    keep: Option<Vec<Kind>>,
    columns: Option<Vec<(Kind, String)>>,
    max_output_bytes: Option<u64>,
    threads: Option<usize>,
    pub(crate) independent: bool,
    pub(crate) time_step: Option<Duration>,
    pub(crate) limits: Limits,
    cancel: Option<Cancel>,
}

/// Stops a running [`Batch`] from another thread: give it to [`Batch::cancel_on`], keep a clone.
///
/// ```
/// use pipegrid::prelude::*;
/// use pipegrid::{Batch, Cancel};
/// let stop = Cancel::new();
/// let year = Batch::new(8760).cancel_on(&stop);
/// stop.cancel(); // from a signal handler, a closed window, a timeout
/// assert_eq!(Network::new().solve_batch(&year, &Options::default()).unwrap_err(), Error::Cancelled);
/// ```
#[derive(Clone, Debug, Default)]
pub struct Cancel(Arc<AtomicBool>);

impl Cancel {
    /// Not cancelled yet.
    #[must_use]
    pub fn new() -> Cancel {
        Cancel::default()
    }

    /// Stop after the scenarios being solved; the call returns [`Error::Cancelled`].
    pub fn cancel(&self) {
        self.0.store(true, Ordering::Relaxed);
    }

    /// Whether [`cancel`](Cancel::cancel) was called.
    #[must_use]
    pub fn is_cancelled(&self) -> bool {
        self.0.load(Ordering::Relaxed)
    }
}

/// The same signal.
impl PartialEq for Cancel {
    fn eq(&self, other: &Cancel) -> bool {
        Arc::ptr_eq(&self.0, &other.0)
    }
}

impl Batch {
    /// A batch of `scenarios` scenarios that change nothing yet. It keeps the tables of every
    /// kind but junctions and pipes, and runs on every available core.
    #[must_use]
    pub fn new(scenarios: usize) -> Batch {
        Batch {
            scenarios,
            profiles: Vec::new(),
            keep: None,
            columns: None,
            max_output_bytes: None,
            threads: None,
            independent: false,
            time_step: None,
            limits: Limits::default(),
            cancel: None,
        }
    }

    /// Set `field` of the elements `ids` per scenario; `values` is scenario-major
    /// (`scenarios · ids.len()` values). Each element can appear only once per field
    /// across all profiles.
    ///
    /// Of competing controls (`heat_kw` or `heat_factor`; `dt_k`, `return_c` or `mdot_kg_per_s`;
    /// a plant's `lift_bar` or `mdot_kg_per_s`; a sink's `mdot_kg_per_s` or `power_kw`) exactly
    /// one may be set per element and scenario, and `NaN` marks the others. Any other `NaN` is a
    /// gap in the data and refused.
    ///
    /// For consumers, `heat_factor` multiplies each base heat demand by a finite,
    /// nonnegative factor (demand patterns in Rossman et al., 2020, EPANET 2.2
    /// User Manual, §C.2.12). Set either `heat_kw` or `heat_factor` per consumer
    /// and scenario. A factor changes heat demand only, never the flow control.
    #[must_use]
    pub fn set(mut self, kind: Kind, field: &str, ids: &[usize], values: Vec<f64>) -> Batch {
        self.profiles.push(Profile {
            kind,
            field: field.to_owned(),
            ids: ids.to_vec(),
            broadcast: false,
            values,
        });
        self
    }

    /// Apply one value per scenario to all selected elements without expanding a matrix.
    /// The rules of [`Self::set`] apply.
    #[must_use]
    pub fn broadcast(mut self, kind: Kind, field: &str, ids: &[usize], values: Vec<f64>) -> Batch {
        self.profiles.push(Profile {
            kind,
            field: field.to_owned(),
            ids: ids.to_vec(),
            broadcast: true,
            values,
        });
        self
    }

    /// The kinds whose result tables are kept for every scenario.
    #[must_use]
    pub fn keep(mut self, kinds: &[Kind]) -> Batch {
        self.keep = Some(kinds.to_vec());
        self
    }

    /// Keep only these numeric columns, in table order. An empty selection keeps
    /// just the outcomes. Cannot be combined with [`Self::keep`].
    #[must_use]
    pub fn columns(mut self, columns: &[(Kind, &str)]) -> Batch {
        self.columns = Some(columns.iter().map(|&(k, n)| (k, n.to_owned())).collect());
        self
    }

    /// Inclusive limit on retained numeric column bytes. Excludes inputs, outcomes,
    /// solver scratch space and any copies made by bindings.
    #[must_use]
    pub fn max_output_bytes(mut self, bytes: u64) -> Batch {
        self.max_output_bytes = Some(bytes);
        self
    }

    /// Refuse a table selection where the result has no tables.
    pub(crate) fn no_tables(&self, what: &str) -> Result<(), Error> {
        if self.selects_tables() || self.max_output_bytes.is_some() {
            return Err(Error::Unsupported {
                what: format!("keep, columns or max_output_bytes in {what}, which keeps no tables"),
            });
        }
        Ok(())
    }

    pub(crate) fn selects_tables(&self) -> bool {
        self.keep.is_some() || self.columns.is_some()
    }

    /// Start every scenario as if it were the only case. Use this for unordered
    /// design alternatives. Service checks and supply searches follow the same
    /// policy. Trials within one supply search can still reuse prior trials.
    /// Full replay runs only the requested scenario.
    #[must_use]
    pub fn independent(mut self) -> Batch {
        self.independent = true;
        self
    }

    /// Make the scenarios consecutive steps of this length in one simulation with transport
    /// delays: a temperature change reaches a consumer after the water's travel time. The
    /// series starts from the steady state of scenario 0. Flows hold during a step, and
    /// temperatures and heat are means over it. Water in a pipe that is out of service goes on
    /// cooling: that loss is in the summary, while the pipe's own row is `NaN`.
    ///
    /// A step that fails ends the series: later ones report [`Error::Interrupted`]. Not for
    /// gas, [`Self::independent`] cases or [`Network::lowest_supply`].
    ///
    /// ```
    /// use pipegrid::prelude::*;
    /// use pipegrid::{Batch, Kind};
    /// use std::time::Duration;
    ///
    /// let mut net = Network::new();
    /// let [plant, home] = net.junctions();
    /// net.add(Feed::new(plant, bar(3.0), celsius(70.0)));
    /// net.add(Pipe::new(plant, home, m(1000.0), mm(100.0)));
    /// net.add(Sink::new(home, kg_per_s(2.0)));
    /// // 80 °C from the second of 24 five-minute steps on.
    /// let supply = (0..24).map(|k| if k == 0 { 70.0 } else { 80.0 }).collect();
    /// let steps = Batch::new(24)
    ///     .broadcast(Kind::Feed, "temperature_c", &[0], supply)
    ///     .keep(&[Kind::Junction])
    ///     .time_step(Duration::from_secs(300));
    /// let run = net.solve_batch(&steps, &Options::default())?;
    /// let t = |k| run.table(Kind::Junction).unwrap().get("t_c", k, home.index()).unwrap();
    /// // 7.7 t of water at 2 kg/s: 64 minutes.
    /// assert!(t(12) < 70.01 && t(14) > 79.99);
    /// # Ok::<(), Error>(())
    /// ```
    #[must_use]
    pub fn time_step(mut self, step: Duration) -> Batch {
        self.time_step = Some(step);
        self
    }

    /// Maximum worker count, including the caller. Zero uses all available
    /// parallelism. The runtime caps larger requests at that estimate.
    #[must_use]
    pub fn threads(mut self, threads: usize) -> Batch {
        self.threads = (threads > 0).then_some(threads);
        self
    }

    /// Size limits: `scenarios`, and `elements` for the readings times groups of
    /// [`Network::calibrate`].
    #[must_use]
    pub fn limits(mut self, limits: Limits) -> Batch {
        self.limits = limits;
        self
    }

    /// Stop when `cancel` says so. Every call that takes the batch then returns
    /// [`Error::Cancelled`].
    #[must_use]
    pub fn cancel_on(mut self, cancel: &Cancel) -> Batch {
        self.cancel = Some(cancel.clone());
        self
    }

    pub(crate) fn live(&self) -> Result<(), Error> {
        if self.cancel.as_ref().is_some_and(Cancel::is_cancelled) { Err(Error::Cancelled) } else { Ok(()) }
    }

    /// Threads this batch may use.
    pub(crate) fn workers(&self) -> usize {
        self.capped(std::thread::available_parallelism().map_or(1, std::num::NonZero::get))
    }

    /// The set thread count, at most `available`.
    fn capped(&self, available: usize) -> usize {
        self.threads.unwrap_or(available).min(available).max(1)
    }

    /// Multiply the `heat_kw` profiles of `consumers`; `heat_factor` scales the network's own
    /// demand and stays.
    pub(crate) fn scale_demand(&mut self, consumers: &[usize], factor: f64) {
        for p in self.profiles.iter_mut().filter(|p| p.kind == Kind::Consumer && p.field == "heat_kw") {
            let chosen: Vec<bool> = p.ids.iter().map(|id| consumers.contains(id)).collect();
            if !chosen.contains(&true) {
                continue;
            }
            if p.broadcast {
                // The chosen elements no longer share the others' values.
                p.values = p.values.iter().flat_map(|&v| p.ids.iter().map(move |_| v)).collect();
                p.broadcast = false;
            }
            for (v, _) in p.values.iter_mut().zip(chosen.iter().cycle()).filter(|(_, c)| **c) {
                *v *= factor;
            }
        }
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
        if let Some(step) = self.time_step {
            if self.independent {
                return Err(Error::Unsupported {
                    what: "independent scenarios with a time step: steps follow one another".into(),
                });
            }
            if net.fluid.is_gas() {
                return Err(Error::Unsupported {
                    what: "a time step in a gas network, which has no temperature fronts".into(),
                });
            }
            if step.is_zero() {
                problems.push(Problem {
                    element: ElementRef::network(),
                    field: "time_step",
                    rule: "is zero".into(),
                    fix: "give the length of one scenario".into(),
                });
            }
        }
        let mut fields = Vec::with_capacity(self.profiles.len());
        for p in &self.profiles {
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
                        "names \"{}\", which is not a field a {} profile can set",
                        crate::error::escape(&p.field),
                        p.kind.as_str()
                    ),
                    format!("use one of {}", Field::names(p.kind)),
                ));
            }
            fields.push(field.unwrap_or(Field::Ambient));
            let label = format!("{} {}", p.kind.as_str(), crate::error::escape(&p.field));
            if p.ids.is_empty() {
                problems.push(whole(
                    format!("{label} names no element"),
                    "give the ids of its elements, or drop it".into(),
                ));
            }
            let count = net.count(p.kind);
            for &id in &p.ids {
                if id >= count {
                    problems.push(Problem {
                        element: at(id),
                        field: "profile",
                        rule: format!(
                            "{} names it, but the network has {count}",
                            crate::error::escape(&p.field)
                        ),
                        fix: "give ids of existing elements".into(),
                    });
                }
            }
            let width = if p.broadcast { 1 } else { p.ids.len() };
            let expected = self.scenarios.saturating_mul(width);
            if p.values.len() != expected {
                problems.push(whole(
                    format!(
                        "{label} has {} values, not scenarios × row width = {} × {} = {expected}",
                        p.values.len(),
                        self.scenarios,
                        width
                    ),
                    if p.broadcast {
                        "give one value per scenario".into()
                    } else {
                        "give one value per scenario and element, scenario by scenario".into()
                    },
                ));
            } else if field == Some(Field::ConsumerHeatFactor) {
                if let Some(i) = p.values.iter().position(|v| v.is_infinite() || *v < 0.) {
                    problems.push(whole(
                        format!("{label} has an invalid multiplier in scenario {}", i / width),
                        "give a finite nonnegative factor".into(),
                    ));
                }
            } else if !p.ids.is_empty() && field.is_some_and(Field::is_flag) {
                #[allow(clippy::float_cmp)] // exactly 0 or 1
                let bad = p.values.iter().position(|v| !(v.is_nan() || *v == 0.0 || *v == 1.0));
                if let Some(i) = bad {
                    problems.push(Problem {
                        element: at(p.ids.get(i % width).copied().unwrap_or(0)),
                        field: "profile",
                        rule: format!(
                            "{} holds {} in scenario {}, not a flag",
                            crate::error::escape(&p.field),
                            p.values.get(i).copied().unwrap_or(f64::NAN),
                            i / width
                        ),
                        fix: "give 0 or 1".into(),
                    });
                }
            }
        }
        self.check_targets(&fields, &mut problems);
        if problems.is_empty() {
            self.check_gaps(&fields, &mut problems);
        }
        if problems.is_empty() { Ok(fields) } else { Err(Error::Invalid(problems)) }
    }

    /// One column per field and element. Only competing controls need a row scan.
    fn check_targets(&self, fields: &[Field], problems: &mut Vec<Problem>) {
        let mut counts = HashMap::new();
        for (p, &field) in self.profiles.iter().zip(fields) {
            *counts.entry((p.kind, field.group())).or_insert(0_usize) += 1;
        }
        let mut seen = HashMap::new();
        let mut shared = HashSet::new();
        for (n, (p, &field)) in self.profiles.iter().zip(fields).enumerate() {
            let group = (p.kind, field.group());
            // The common case is a single profile over all elements in index order.
            if counts.get(&group) == Some(&1) && p.ids.is_sorted_by(|a, b| a < b) {
                continue;
            }
            if Field::of(p.kind, &p.field).is_none() {
                continue;
            }
            for (col, &id) in p.ids.iter().enumerate() {
                let key = (p.kind, field, id);
                if let Some(&(prev, _, first)) = seen.get(&key) {
                    problems.push(Problem {
                        element: ElementRef::new(p.kind, id, None),
                        field: "profile",
                        rule: if prev == n {
                            format!("{} has a duplicate: ids {first} and {col} both name it", p.field)
                        } else {
                            format!("{} has a duplicate: two profiles set it", p.field)
                        },
                        fix: "give each element only once per field".into(),
                    });
                    continue;
                }
                seen.insert(key, (n, p, col));
                for &other in field.controls().iter().filter(|&&other| other != field) {
                    let Some(&(prev, q, j)) = seen.get(&(p.kind, other, id)) else { continue };
                    if p.broadcast && q.broadcast && !shared.insert((prev, n)) {
                        continue;
                    }
                    if let Some(k) =
                        p.column(col).zip(q.column(j)).position(|(a, b)| !a.is_nan() && !b.is_nan())
                    {
                        problems.push(Problem {
                            element: ElementRef::new(p.kind, id, None),
                            field: "profile",
                            rule: format!("{} and {} conflict in scenario {k}", q.field, p.field),
                            fix: "set one of these fields per scenario and use NaN for the others".into(),
                        });
                    }
                }
            }
        }
    }

    /// The first gap of every profile: a `NaN` where no other control of the element is set.
    fn check_gaps(&self, fields: &[Field], problems: &mut Vec<Problem>) {
        for (n, (p, field)) in self.profiles.iter().zip(fields).enumerate() {
            if !p.values.iter().any(|v| v.is_nan()) {
                continue;
            }
            // The competing profiles, and where each of their elements is.
            let others: Vec<(&Profile, HashMap<usize, usize>)> = self
                .profiles
                .iter()
                .zip(fields)
                .enumerate()
                .filter(|&(m, (q, other))| m != n && q.kind == p.kind && field.controls().contains(other))
                .map(|(_, (q, _))| (q, q.ids.iter().enumerate().map(|(j, &id)| (id, j)).collect()))
                .collect();
            // Elements that share every column need one scan.
            let mut scanned = HashSet::new();
            let gap = p.ids.iter().enumerate().find_map(|(col, &id)| {
                let columns: Vec<Option<usize>> = std::iter::once(Some(if p.broadcast { 0 } else { col }))
                    .chain(others.iter().map(|(q, at)| at.get(&id).map(|&j| if q.broadcast { 0 } else { j })))
                    .collect();
                if !scanned.insert(columns) {
                    return None;
                }
                let mut covered = vec![false; self.scenarios];
                for (q, at) in &others {
                    let Some(&j) = at.get(&id) else { continue };
                    for (c, v) in covered.iter_mut().zip(q.column(j)) {
                        *c |= !v.is_nan();
                    }
                }
                let k = p.column(col).zip(&covered).position(|(v, c)| v.is_nan() && !c)?;
                Some((id, k))
            });
            if let Some((id, k)) = gap {
                let choice: Vec<&str> = Field::table(p.kind)
                    .iter()
                    .filter(|(_, f)| f != field && field.controls().contains(f))
                    .map(|(name, _)| *name)
                    .collect();
                problems.push(Problem {
                    element: ElementRef::new(p.kind, id, None),
                    field: "profile",
                    rule: format!("{} has no value in scenario {k}", p.field),
                    fix: if choice.is_empty() {
                        "fill the gap".into()
                    } else {
                        format!("fill the gap, or set {} there", choice.join(" or "))
                    },
                });
            }
        }
    }

    /// Scenario `k` of a checked batch.
    pub(crate) fn apply(&self, net: &Network, fields: &[Field], k: usize) -> Network {
        let mut out = net.clone();
        for (p, &field) in self.profiles.iter().zip(fields) {
            if p.broadcast {
                if let Some(&v) = p.values.get(k).filter(|v| !v.is_nan()) {
                    for &id in &p.ids {
                        field.set(p.kind, &mut out, id, v);
                    }
                }
                continue;
            }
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

impl Profile {
    fn column(&self, col: usize) -> impl Iterator<Item = &f64> {
        let (start, width) = if self.broadcast { (0, 1) } else { (col, self.ids.len()) };
        self.values.iter().skip(start).step_by(width)
    }
}

/// A field a profile can set.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum Field {
    Ambient,
    InService,
    ConsumerHeat,
    ConsumerHeatFactor,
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
    SinkPower,
    SourceTemperature,
    PipeAmbient,
    ValveOpen,
    ValveLoss,
}

impl Field {
    fn group(self) -> Field {
        self.controls().first().copied().unwrap_or(self)
    }

    const fn controls(self) -> &'static [Field] {
        match self {
            Self::ConsumerHeat | Self::ConsumerHeatFactor => &[Self::ConsumerHeat, Self::ConsumerHeatFactor],
            Self::ConsumerDrop | Self::ConsumerReturn | Self::ConsumerMass => {
                &[Self::ConsumerDrop, Self::ConsumerReturn, Self::ConsumerMass]
            }
            Self::PlantLift | Self::PlantMass => &[Self::PlantLift, Self::PlantMass],
            // A source's mass flow stands alone: groups are kept per kind.
            Self::Mass | Self::SinkPower => &[Self::Mass, Self::SinkPower],
            _ => &[],
        }
    }

    const fn table(kind: Kind) -> &'static [(&'static str, Field)] {
        match kind {
            Kind::Network => &[("ambient_c", Field::Ambient)],
            Kind::Consumer => &[
                ("heat_kw", Field::ConsumerHeat),
                ("heat_factor", Field::ConsumerHeatFactor),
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
            Kind::Sink => &[
                ("mdot_kg_per_s", Field::Mass),
                ("power_kw", Field::SinkPower),
                ("in_service", Field::InService),
            ],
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
            Kind::Junction | Kind::Fluid | Kind::Reservoir | Kind::Tank => &[],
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

    /// Apply a profile value in the units described by [`Batch::set`].
    fn set(self, kind: Kind, net: &mut Network, id: usize, v: f64) {
        let c = |v: f64| Kelvin(v + ZERO_CELSIUS);
        match self {
            Field::Ambient => net.ambient = c(v),
            Field::InService => set_in_service(net, kind, id, v > 0.5),
            Field::ConsumerHeat
            | Field::ConsumerHeatFactor
            | Field::ConsumerDrop
            | Field::ConsumerReturn
            | Field::ConsumerMass
            | Field::ConsumerMinSupply
            | Field::ConsumerMinDp => {
                if let Some(x) = net.consumers.get_mut(id) {
                    match self {
                        Field::ConsumerHeat => x.demand = Watts(v * 1e3),
                        Field::ConsumerHeatFactor => {
                            // Preserve invalid base loads for validation even when the factor is zero.
                            if x.demand.0 >= 0. {
                                x.demand.0 *= v;
                            }
                        }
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
                        x.demand = SinkDemand::MassFlow(KilogramsPerSecond(v));
                    }
                } else if let Some(x) = net.sources.get_mut(id) {
                    x.mass_flow = KilogramsPerSecond(v);
                }
            }
            Field::SinkPower => {
                if let Some(x) = net.sinks.get_mut(id) {
                    x.demand = SinkDemand::Power(Watts(v * 1e3));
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
        Kind::Network | Kind::Junction | Kind::Fluid | Kind::Reservoir | Kind::Tank => None,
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
    fields: Vec<Field>,
    outcomes: Vec<Result<Scenario, Error>>,
    tables: Vec<BatchTable>,
    checkpoints: Arc<Checkpoints>,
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

    /// Return all tables for scenario `k`. Independent cases replay alone, others from the
    /// start of their block or after the last failure, and steps of a [`Batch::time_step`]
    /// series from the nearest kept state.
    ///
    /// # Errors
    /// The scenario's own error; [`Error::Unsupported`] for `k` out of range.
    pub fn solution(&self, k: usize) -> Result<crate::Solution, Error> {
        let mut first = self.batch.replay_start(&self.outcomes, k)?;
        if let Some(step) = self.batch.time_step {
            let mut series = Series::new(step);
            first = 0;
            if let Some(c) = self.checkpoints.0.iter().take_while(|c| c.step <= k).last() {
                (first, series.start, series.water) = (c.step, Some(c.start.light()), Some(c.water.clone()));
            }
            for i in first..k {
                series.step(&self.batch.apply(&self.network, &self.fields, i), &self.options)?;
            }
            return series.step(&self.batch.apply(&self.network, &self.fields, k), &self.options);
        }
        let mut start = None;
        for i in first..k {
            let net = self.batch.apply(&self.network, &self.fields, i);
            solve_step(&net, &self.options, &mut start, None)?;
        }
        let net = self.batch.apply(&self.network, &self.fields, k);
        solve_step(&net, &self.options, &mut start, None)
    }

    /// The batch that was solved.
    #[must_use]
    pub fn batch(&self) -> &Batch {
        &self.batch
    }
}

impl Batch {
    /// Only successful predecessors in this block can affect the requested solve.
    pub(crate) fn replay_start<T>(&self, results: &[Result<T, Error>], k: usize) -> Result<usize, Error> {
        results
            .get(k)
            .ok_or_else(|| Error::Unsupported { what: format!("scenario {k} of {}", results.len()) })?
            .as_ref()
            .map_err(Clone::clone)?;
        let mut first = k;
        while !self.independent && first % BLOCK != 0 && results.get(first - 1).is_some_and(Result::is_ok) {
            first -= 1;
        }
        Ok(first)
    }

    // Time-series boundaries determine starts. Independent cases may be split
    // into shorter runs to distribute small studies across available workers.
    fn work_layout(&self, available: usize) -> (usize, usize) {
        let workers = self.capped(available);
        let width = if self.independent { self.len().div_ceil(workers).clamp(1, BLOCK) } else { BLOCK };
        (width, workers.min(self.len().div_ceil(width)))
    }
}

/// The state of a series before one of its steps.
struct Checkpoint {
    step: usize,
    start: Start,
    water: Water,
}

#[derive(Default)]
pub(crate) struct Checkpoints(Vec<Checkpoint>);

impl std::fmt::Debug for Checkpoints {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{} checkpoints", self.0.len())
    }
}

/// A simulation with transport delays, step by step.
struct Series {
    dt: f64,
    start: Option<Start>,
    water: Option<Water>,
}

impl Series {
    fn new(step: Duration) -> Series {
        Series { dt: step.as_secs_f64(), start: None, water: None }
    }

    /// The first step is the steady state that fills the pipes.
    fn step(&mut self, net: &Network, options: &Options) -> Result<crate::Solution, Error> {
        let solution = solve_step(net, options, &mut self.start, self.water.as_mut())?;
        if self.water.is_none() {
            self.water = Some(fill(&solution, self.dt));
        }
        Ok(solution)
    }

    fn checkpoint(&self, step: usize) -> Option<Checkpoint> {
        Some(Checkpoint { step, start: self.start.as_ref()?.light(), water: self.water.clone()? })
    }
}

fn solve_step(
    net: &Network,
    options: &Options,
    start: &mut Option<Start>,
    mut water: Option<&mut Water>,
) -> Result<crate::Solution, Error> {
    let warm = start.take();
    crate::validate::validate(net)?;
    let retry = warm.is_some();
    // A failed solve leaves the water where it was.
    let (solution, next) = match solve(net, options, warm, water.as_deref_mut()) {
        Err(_) if retry => solve(net, options, None, water),
        r => r,
    }?;
    *start = Some(next);
    Ok(solution)
}

fn too_large() -> Error {
    Error::Unsupported {
        what: "batch output too large to represent or reserve, reduce scenarios or columns".into(),
    }
}

impl Network {
    /// Retained numeric column bytes for this batch, ignoring its output budget.
    ///
    /// # Errors
    /// Invalid profiles or selections, scenario limit or unrepresentable size.
    pub fn batch_output_bytes(&self, batch: &Batch) -> Result<u64, Error> {
        batch.check(self)?;
        self.layout(batch).map(|(_, bytes)| bytes)
    }

    fn layout(&self, batch: &Batch) -> Result<(Vec<BatchTable>, u64), Error> {
        // Get the single-solve schema without cloning any network rows.
        let empty = crate::Solution::unsolved(&Network::with_fluid(self.fluid.clone()));
        let mut problems = Vec::new();
        let mut problem = |rule: String| {
            problems.push(Problem {
                element: ElementRef::network(),
                field: "columns",
                rule,
                fix: "select each numeric column once, without keep".into(),
            });
        };
        let mut selected = std::collections::BTreeSet::new();
        if let Some(fields) = &batch.columns {
            if batch.keep.is_some() {
                problem("columns and keep are mutually exclusive".into());
            }
            for (kind, name) in fields {
                if !selected.insert((*kind, name.as_str())) {
                    problem(format!("duplicate {} column {name:?}", kind.as_str()));
                }
            }
        }
        let mut tables = Vec::new();
        for kind in TABLE_KINDS {
            if batch.columns.is_none()
                && !batch
                    .keep
                    .as_ref()
                    .map_or(!matches!(kind, Kind::Junction | Kind::Pipe), |k| k.contains(&kind))
            {
                continue;
            }
            let t = empty.table(kind);
            let columns: Vec<_> = t
                .columns
                .into_iter()
                .filter(|c| {
                    matches!(c.values, Values::F64(_))
                        && (batch.columns.is_none() || selected.remove(&(kind, c.name)))
                })
                .map(|c| BatchColumn { name: c.name, values: Vec::new() })
                .collect();
            if !columns.is_empty() || batch.columns.is_none() {
                tables.push(BatchTable {
                    name: t.name,
                    kind,
                    scenarios: batch.len(),
                    rows: self.count(kind),
                    columns,
                });
            }
        }
        for (kind, name) in selected {
            problem(format!("no numeric {} column {name:?}", kind.as_str()));
        }
        if !problems.is_empty() {
            return Err(Error::Invalid(problems));
        }
        let mut bytes = 0u64;
        for t in &tables {
            let size = t
                .rows
                .checked_mul(batch.len())
                .and_then(|v| v.checked_mul(size_of::<f64>()))
                .filter(|&v| isize::try_from(v).is_ok())
                .ok_or_else(too_large)?;
            bytes = bytes
                .checked_add((size as u64).checked_mul(t.columns.len() as u64).ok_or_else(too_large)?)
                .ok_or_else(too_large)?;
        }
        Ok((tables, bytes))
    }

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
    /// scenario or output limit, or [`Error::Unsupported`] for an unrepresentable
    /// size. Nothing is solved in these cases.
    pub fn solve_batch(&self, batch: &Batch, options: &Options) -> Result<BatchSolution, Error> {
        let fields = batch.check(self)?;
        let (mut tables, bytes) = self.layout(batch)?;
        if let Some(limit) = batch.max_output_bytes.filter(|&b| bytes > b) {
            return Err(Error::Limit { what: "output bytes", limit, actual: bytes });
        }
        for t in &mut tables {
            for c in &mut t.columns {
                let len = t.rows * batch.len();
                c.values.try_reserve_exact(len).map_err(|_| too_large())?;
                c.values.resize(len, f64::NAN);
            }
        }
        // Each worker materialises one scenario table at a time. Lock only for
        // the copy into its final rows. Failed rows already contain NaNs.
        let output: Vec<_> = tables.into_iter().map(|t| (t.kind, t.rows, Mutex::new(t))).collect();
        let (outcomes, checkpoints) = self.map_batch(batch, &fields, options, true, |k, solution| {
            for (kind, rows, slot) in &output {
                if *rows == 0 {
                    continue;
                }
                let table = solution.table(*kind);
                let mut dst = slot.lock().unwrap_or_else(PoisonError::into_inner);
                let rows = dst.rows;
                for column in &mut dst.columns {
                    let Some(Values::F64(values)) =
                        table.columns.iter().find(|c| c.name == column.name).map(|c| &c.values)
                    else {
                        return Err(Error::Unsupported { what: "inconsistent result schema".into() });
                    };
                    let target = column.values.get_mut(k * rows..(k + 1) * rows).ok_or_else(too_large)?;
                    target.copy_from_slice(values);
                }
            }
            let report = solution.report();
            Ok(Scenario {
                summary: *solution.summary(),
                hydraulic_iterations: report.hydraulic_iterations,
                coupling_iterations: report.coupling_iterations,
            })
        })?;
        let tables = output
            .into_iter()
            .map(|(_, _, slot)| slot.into_inner().unwrap_or_else(PoisonError::into_inner))
            .collect();
        Ok(BatchSolution {
            network: self.clone(),
            batch: batch.clone(),
            options: *options,
            fields,
            outcomes,
            tables,
            checkpoints: Arc::new(checkpoints),
        })
    }

    pub(crate) fn map_batch<T: Send>(
        &self,
        batch: &Batch,
        fields: &[Field],
        options: &Options,
        checkpoint: bool,
        read: impl Fn(usize, &crate::Solution) -> Result<T, Error> + Sync,
    ) -> Result<(Vec<Result<T, Error>>, Checkpoints), Error> {
        crate::validate::options(options)?;
        let mut outcomes = Vec::new();
        outcomes.try_reserve_exact(batch.len()).map_err(|_| too_large())?;
        if let Some(step) = batch.time_step {
            let mut series = Series::new(step);
            let mut checkpoints = Checkpoints::default();
            let every = CHECKPOINT.max(batch.len().div_ceil(CHECKPOINTS));
            let mut failed = None;
            batch.live()?;
            for k in 0..batch.len() {
                if let Some(step) = failed {
                    outcomes.push(Err(Error::Interrupted { step }));
                    continue;
                }
                batch.live()?;
                if checkpoint && k > 0 && k % every == 0 {
                    checkpoints.0.extend(series.checkpoint(k));
                }
                let solution = series.step(&batch.apply(self, fields, k), options);
                if solution.is_err() {
                    failed = Some(k);
                }
                outcomes.push(solution.and_then(|s| read(k, &s)));
            }
            return Ok((outcomes, checkpoints));
        }
        for block in run_blocks(batch, |first, end| {
            let mut start: Option<Start> = None;
            (first..end)
                .map(|k| {
                    batch.live()?;
                    let net = batch.apply(self, fields, k);
                    let solution = if batch.independent {
                        net.solve_with(options)?
                    } else {
                        solve_step(&net, options, &mut start, None)?
                    };
                    read(k, &solution)
                })
                .collect::<Vec<_>>()
        }) {
            outcomes.extend(block);
        }
        batch.live()?;
        Ok((outcomes, Checkpoints::default()))
    }
}

/// Run a batch block by block, the results in input order.
pub(crate) fn run_blocks<T: Send>(batch: &Batch, run: impl Fn(usize, usize) -> T + Sync) -> Vec<T> {
    let available = std::thread::available_parallelism().map_or(1, std::num::NonZero::get);
    let (width, threads) = batch.work_layout(available);
    queue(batch.len().div_ceil(width), threads, |b| {
        let first = b * width;
        run(first, first.saturating_add(width).min(batch.len()))
    })
}

/// Run `jobs` jobs on up to `threads` threads, the results in order. If a thread cannot start,
/// the others still take every job.
pub(crate) fn queue<T: Send>(jobs: usize, threads: usize, run: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let results: Mutex<Vec<Option<T>>> = Mutex::new((0..jobs).map(|_| None).collect());
    let next = AtomicUsize::new(0);
    let worker = || {
        loop {
            let i = next.fetch_add(1, Ordering::Relaxed);
            if i >= jobs {
                break;
            }
            let result = run(i);
            if let Some(slot) = results.lock().unwrap_or_else(PoisonError::into_inner).get_mut(i) {
                *slot = Some(result);
            }
        }
    };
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
    // Every job ran: the calling thread works until none is left.
    results.into_inner().unwrap_or_else(PoisonError::into_inner).into_iter().flatten().collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::prelude::*;

    #[test]
    fn bounded_workers_and_replay() -> Result<(), Error> {
        let cases = Batch::new(65).threads(usize::MAX);
        assert_eq!(cases.work_layout(8), (BLOCK, 2));
        let outcomes = vec![Ok(()); 65];
        assert_eq!(cases.replay_start(&outcomes, 63)?, 0);
        let cases = cases.independent();
        assert_eq!(cases.work_layout(8), (9, 8));
        assert_eq!(cases.replay_start(&outcomes, 63)?, 63);
        assert_eq!(cases.replay_start(&outcomes, 64)?, 64);
        assert_eq!(Batch::new(0).independent().work_layout(8), (1, 0));
        assert_eq!(Batch::new(1).independent().work_layout(8), (1, 1));
        assert_eq!(Batch::new(4).independent().threads(2).work_layout(8), (2, 2));
        Ok(())
    }

    #[test]
    fn slow_first_block_keeps_only_worker_local_readings() -> Result<(), Error> {
        let mut net = Network::new();
        let [a, b] = net.junctions();
        net.add(Feed::new(a, bar(3.), celsius(70.)));
        net.add(Pipe::new(a, b, m(200.), mm(80.)));
        net.add(Sink::new(b, kg_per_s(2.)));
        for threads in [1, 3, 8] {
            let active = AtomicUsize::new(0);
            let peak = AtomicUsize::new(0);
            let batch = Batch::new(BLOCK * 10).threads(threads);
            let (readings, _) = net.map_batch(&batch, &[], &Options::default(), false, |k, s| {
                let table = s.table(Kind::Junction);
                peak.fetch_max(active.fetch_add(1, Ordering::Relaxed) + 1, Ordering::Relaxed);
                if k == 0 {
                    std::thread::sleep(std::time::Duration::from_millis(5));
                }
                assert_eq!(table.rows(), 2);
                drop(table);
                active.fetch_sub(1, Ordering::Relaxed);
                Ok(k)
            })?;
            assert!(peak.load(Ordering::Relaxed) <= threads);
            assert!(readings.into_iter().eq((0..batch.len()).map(Ok)));
        }
        Ok(())
    }
}
