//! The lowest supply temperature: per scenario of a batch, the lowest temperature of the
//! searched plants between a floor and a ceiling at which every consumer that draws heat gets
//! its required supply temperature and differential pressure, and what sets it.
//!
//! A minimum assumes that increasing supply preserves service. Contradictory observed
//! trials fail the search. An unserved ceiling reports a shortfall at that setting.
//! Each scenario is a root search on the plant temperature: the smallest temperature margin
//! (supply reaching a station less its requirement) first, then the smallest pressure margin
//! above that. Both are bracketed by regula falsi with the Illinois modification (Dowell, M. &
//! Jarratt, P. (1971), A modified regula falsi method for computing the root of an equation,
//! BIT 11, 168–174): with fixed flows a station's supply is affine in the plant temperature
//! (the exact pipe solution), so the first estimate lands within the tolerance, and the
//! bracket keeps the search safe where flows follow the temperature. Every estimate is tried
//! half a tolerance above, and when served, one tolerance below: the answer is a solve that
//! serves every station next to a solve one tolerance lower that does not (or the floor).
//! A trial at which a station cannot work (its return above its supply) does not serve it.
//! In a time series, the previous answer can accelerate the next search.
//!
//! Each scenario is a steady state: the curve is a planning bound, not a setpoint schedule
//! (transport delays and storage are not modelled). The default reuses starts within a block. [`Batch::independent`] starts each
//! search without the preceding answer or flow state.
#![deny(clippy::indexing_slicing)]

use crate::batch::Batch;
use crate::error::{ElementRef, Error, Kind, NotConverged, Problem, Stage};
use crate::model::{ConsumerId, Network, PlantId};
use crate::results::{Solution, Summary};
use crate::service::{Service, ServiceReport, eligible};
use crate::solve::{Options, Start, boils, solve};
use crate::units::{Kelvin, KelvinDelta, ZERO_CELSIUS};

/// The most solves one scenario's search may take before it ends in an error.
pub const MAX_SOLVES: u32 = 64;

/// The finest tolerance a search accepts, K.
const FINEST: f64 = 1e-6;

/// The widest range between floor and ceiling a search accepts, K.
const WIDEST: f64 = 1000.0;

/// What to search: the floor and ceiling of the plants' supply temperature, the tolerance and
/// the plants that move.
///
/// ```
/// use pipegrid::prelude::*;
/// use pipegrid::{Batch, SetBy, SupplySearch};
///
/// let mut net = Network::new();
/// let [s, r, a, b] = net.junctions();
/// net.add(Plant::with_lift(r, s, bar(6.0), bar(2.0), celsius(90.0)));
/// net.add(Pipe::new(s, a, m(800.0), mm(80.0)).heat_loss(w_per_mk(0.3)));
/// net.add(Pipe::new(b, r, m(800.0), mm(80.0)));
/// let home = net.add(Consumer::with_temperature_drop(a, b, kw(200.0), k(25.0)).min_supply(celsius(65.0)));
///
/// let search = SupplySearch::new(celsius(50.0), celsius(95.0));
/// let curve = net.lowest_supply(&Batch::new(1), &search, &Options::default())?;
/// let point = curve.point(0).unwrap().as_ref().unwrap();
/// assert!((66.6..66.7).contains(&point.supply.celsius()));
/// assert_eq!(point.set_by, SetBy::Supply(home));
/// # Ok::<(), Error>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct SupplySearch {
    /// The lowest temperature the plants may supply.
    pub floor: Kelvin,
    /// The highest temperature the plants can supply.
    pub ceiling: Kelvin,
    /// The answer is at most this much above the lowest temperature that serves (default
    /// 0.01 K, at least 10⁻⁶ K).
    pub tolerance: KelvinDelta,
    /// The plants that supply the searched temperature (default: every plant in service);
    /// the others keep their own.
    pub plants: Option<Vec<PlantId>>,
}

impl SupplySearch {
    /// A search between `floor` and `ceiling` with a tolerance of 0.01 K, moving every plant in
    /// service.
    #[must_use]
    pub fn new(floor: Kelvin, ceiling: Kelvin) -> SupplySearch {
        SupplySearch { floor, ceiling, tolerance: KelvinDelta(0.01), plants: None }
    }

    /// With `tolerance`.
    #[must_use]
    pub fn tolerance(mut self, tolerance: KelvinDelta) -> SupplySearch {
        self.tolerance = tolerance;
        self
    }

    /// Moving only `plants`.
    #[must_use]
    pub fn plants(mut self, plants: &[PlantId]) -> SupplySearch {
        self.plants = Some(plants.to_vec());
        self
    }

    /// Every problem of the settings for `net`.
    fn check(&self, net: &Network) -> Result<(), Error> {
        let mut problems = Vec::new();
        let mut push = |field: &'static str, rule: String, fix: &str| {
            problems.push(Problem { element: ElementRef::network(), field, rule, fix: fix.into() });
        };
        let (lo, hi, tol) = (self.floor.0, self.ceiling.0, self.tolerance.0);
        for (field, v) in [("floor_c", lo), ("ceiling_c", hi)] {
            if !(v.is_finite() && v > 0.0) {
                push(
                    field,
                    format!("must be above absolute zero, is {v} K"),
                    "give a temperature in °C above −273.15",
                );
            }
        }
        if lo.is_finite() && hi.is_finite() {
            if lo >= hi {
                push(
                    "ceiling_c",
                    format!(
                        "must be above the floor, is {:.2} °C ≤ {:.2} °C",
                        hi - ZERO_CELSIUS,
                        lo - ZERO_CELSIUS
                    ),
                    "give a ceiling above the floor",
                );
            } else if hi - lo > WIDEST {
                push(
                    "ceiling_c",
                    format!("is {:.0} K above the floor, more than {WIDEST} K", hi - lo),
                    "narrow the range",
                );
            }
        }
        if !(tol.is_finite() && tol >= FINEST) {
            push(
                "tolerance_k",
                format!("must be at least {FINEST} K, is {tol}"),
                "give a tolerance of 0.01 K or so",
            );
        }
        if let Some(plants) = &self.plants {
            if plants.is_empty() {
                push(
                    "plants",
                    "names no plant".into(),
                    "name the plants to search, or leave the list out for all",
                );
            }
            let mut seen = vec![false; net.plants.len()];
            for p in plants {
                match seen.get_mut(p.0) {
                    None => push(
                        "plants",
                        format!("names plant {}, but the network has {}", p.0, net.plants.len()),
                        "give ids of existing plants",
                    ),
                    Some(s) if *s => {
                        push("plants", format!("names plant {} twice", p.0), "name each plant once");
                    }
                    Some(s) => *s = true,
                }
            }
        }
        if problems.is_empty() { Ok(()) } else { Err(Error::Invalid(problems)) }
    }
}

impl SupplySearch {
    /// A profile that sets the supply temperature the search sets too.
    fn check_profiles(&self, batch: &Batch) -> Result<(), Error> {
        let moves = |id: usize| self.plants.as_ref().is_none_or(|p| p.contains(&PlantId(id)));
        let problems: Vec<Problem> = batch
            .profiles()
            .iter()
            .filter(|p| p.kind == Kind::Plant && p.field == "supply_c")
            .flat_map(|p| p.ids.iter().copied().filter(|&id| moves(id)))
            .map(|id| Problem {
                element: ElementRef::new(Kind::Plant, id, None),
                field: "supply_c",
                rule: "has a profile, but the search sets it".into(),
                fix: "drop the profile, or name only the other plants to search".into(),
            })
            .collect();
        if problems.is_empty() { Ok(()) } else { Err(Error::Invalid(problems)) }
    }
}

/// What sets a scenario's lowest supply temperature.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SetBy {
    /// Every requirement is met at the floor.
    Floor,
    /// This consumer's required supply temperature.
    Supply(ConsumerId),
    /// A tolerance lower the network cannot be operated at all, such as a consumer whose supply
    /// falls to its fixed return temperature, or a flow whose pressure drop exceeds what the
    /// plant holds: the consumer at fault, if it is one.
    Infeasible(Option<ConsumerId>),
    /// This consumer's minimum differential pressure.
    DifferentialPressure(ConsumerId),
}

/// One scenario's answer.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SupplyPoint {
    /// The lowest supply temperature that serves every consumer, within the tolerance.
    pub supply: Kelvin,
    /// The floor or the cause of failure one tolerance lower, clamped to the floor.
    pub set_by: SetBy,
    /// The solves the search took.
    pub solves: u32,
    /// The planner's summary at `supply`.
    pub summary: Summary,
    /// Consumer checks at the accepted temperature. The lower trial determines [`Self::set_by`].
    pub service: Service,
}

/// The lowest supply temperature of every scenario, or the error that says why there is none.
#[derive(Clone, Debug)]
pub struct SupplyCurve {
    network: Network,
    batch: Batch,
    search: SupplySearch,
    options: Options,
    fields: Vec<crate::batch::Field>,
    points: Vec<Result<SupplyPoint, Error>>,
}

impl SupplyCurve {
    /// The number of scenarios.
    #[must_use]
    pub fn len(&self) -> usize {
        self.points.len()
    }

    /// Whether there are no scenarios.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    /// The number of scenarios without an answer.
    #[must_use]
    pub fn failed(&self) -> usize {
        self.points.iter().filter(|p| p.is_err()).count()
    }

    /// Every scenario's answer or error.
    #[must_use]
    pub fn points(&self) -> &[Result<SupplyPoint, Error>] {
        &self.points
    }

    /// Scenario `k`'s answer or error.
    #[must_use]
    pub fn point(&self, k: usize) -> Option<&Result<SupplyPoint, Error>> {
        self.points.get(k)
    }

    /// Scenario `k`'s lowest supply temperature, if it has one.
    #[must_use]
    pub fn supply(&self, k: usize) -> Option<Kelvin> {
        self.point(k).and_then(|p| p.as_ref().ok()).map(|p| p.supply)
    }

    /// Scenario `k`'s error, if it has no answer.
    #[must_use]
    pub fn error(&self, k: usize) -> Option<&Error> {
        self.point(k).and_then(|p| p.as_ref().err())
    }

    /// Service at the accepted temperatures, preserving failed scenarios without replay.
    #[must_use]
    pub fn service(&self) -> ServiceReport {
        ServiceReport::from_hours(
            self.points.iter().map(|p| p.as_ref().map(|p| p.service).map_err(Clone::clone)).collect(),
        )
    }

    /// The search's settings.
    #[must_use]
    pub fn search(&self) -> &SupplySearch {
        &self.search
    }

    /// Return every table for the served trial. Replay the block through `k` or just
    /// the requested search for independent scenarios.
    ///
    /// # Errors
    /// The scenario's error; [`Error::Unsupported`] for `k` out of range.
    pub fn solution(&self, k: usize) -> Result<Solution, Error> {
        let first = self.batch.replay_start(&self.points, k)?;
        let (mut start, mut hint, mut answer) = (None, None, None);
        for i in first..=k {
            let net = self.batch.apply(&self.network, &self.fields, i);
            let mut hour = Hour::new(&net, &self.search, &self.options, &mut start, hint);
            if i == k {
                hour.capture = self.supply(k).map(|t| (t, &mut answer));
            }
            hint = Some(hour.search()?.supply.0);
        }
        answer.ok_or_else(|| Error::Unsupported { what: "supply replay missed the recorded trial".into() })
    }
}

impl Network {
    /// The lowest supply temperature of every scenario of `batch`: see [`SupplySearch`]. A
    /// scenario that cannot be served at the ceiling, or not solved, keeps its error; the
    /// others are answered. A minimum assumes that raising the temperature preserves
    /// service. Contradictory observed trials produce a search error.
    ///
    /// # Errors
    /// [`Error::Invalid`] with every problem of the settings or the profiles,
    /// [`Error::Limit`] above the scenario limit, [`Error::Unsupported`] for a gas network;
    /// nothing is solved then.
    pub fn lowest_supply(
        &self,
        batch: &Batch,
        search: &SupplySearch,
        options: &Options,
    ) -> Result<SupplyCurve, Error> {
        if self.fluid.gas_properties().is_some() {
            return Err(Error::Unsupported { what: "a supply temperature in a gas network".into() });
        }
        if batch.time_step.is_some() {
            return Err(Error::Unsupported {
                what:
                    "a lowest supply temperature with a time step: each hour's answer would depend on every \
                       earlier one; check a schedule with check_service instead"
                        .into(),
            });
        }
        let fields = batch.check(self)?;
        search.check(self)?;
        crate::validate::options(options)?;
        search.check_profiles(batch)?;
        let points = crate::batch::run_blocks(batch, |first, end| {
            let (mut start, mut hint): (Option<Start>, Option<f64>) = (None, None);
            (first..end)
                .map(|k| {
                    batch.live()?;
                    let net = batch.apply(self, &fields, k);
                    let result = crate::validate::validate(&net)
                        .and_then(|()| Hour::new(&net, search, options, &mut start, hint).search());
                    if batch.independent || result.is_err() {
                        start = None;
                        hint = None;
                    } else {
                        hint = result.as_ref().ok().map(|p| p.supply.0);
                    }
                    result
                })
                .collect::<Vec<_>>()
        })
        .into_iter()
        .flatten()
        .collect();
        batch.live()?;
        Ok(SupplyCurve {
            network: self.clone(),
            batch: batch.clone(),
            search: search.clone(),
            options: *options,
            fields,
            points,
        })
    }
}

/// The plants a search moves in `net`: the chosen ones in service, else every one in service.
fn searched(net: &Network, search: &SupplySearch) -> Vec<usize> {
    let on = |i: &usize| net.plants.get(*i).is_some_and(|p| p.in_service);
    match &search.plants {
        Some(p) => p.iter().map(|p| p.0).filter(on).collect(),
        None => (0..net.plants.len()).filter(on).collect(),
    }
}

/// Whether a margin serves: non-negative (an unknown one does not).
fn serves(margin: f64) -> bool {
    margin >= 0.0
}

/// The outcome of one trial temperature.
#[derive(Clone)]
struct Trial {
    t: f64,
    /// The smallest temperature margin (K) and pressure margin (Pa): `+∞` without such a
    /// requirement, `NaN` when the trial gave no value.
    margin_t: f64,
    margin_p: f64,
    /// Summary and checks from the same solve, or why the network cannot work at `t`.
    outcome: Result<(Summary, Service), Error>,
}

impl Trial {
    fn served(&self) -> bool {
        self.margin_t >= 0.0 && self.margin_p >= 0.0
    }

    /// Too hot for the pressure: the one failure that a lower temperature cures.
    fn boils(&self) -> bool {
        self.outcome.as_ref().is_err_and(boils)
    }
}

/// One scenario's search.
struct Hour<'a> {
    net: Network,
    search: &'a SupplySearch,
    options: &'a Options,
    start: &'a mut Option<Start>,
    plants: Vec<usize>,
    /// During replay only, retain the recorded trial.
    capture: Option<(Kelvin, &'a mut Option<Solution>)>,
    lowest_served: Option<f64>,
    highest_miss: Option<f64>,
    solves: u32,
    /// The previous scenario's answer.
    hint: Option<f64>,
}

impl<'a> Hour<'a> {
    fn new(
        net: &Network,
        search: &'a SupplySearch,
        options: &'a Options,
        start: &'a mut Option<Start>,
        hint: Option<f64>,
    ) -> Hour<'a> {
        Hour {
            plants: searched(net, search),
            net: net.clone(),
            search,
            options,
            start,
            capture: None,
            lowest_served: None,
            highest_miss: None,
            solves: 0,
            hint,
        }
    }

    fn consumer(&self, i: usize) -> ElementRef {
        ElementRef::new(Kind::Consumer, i, self.net.consumers.get(i).and_then(|c| c.name.as_deref()))
    }

    fn unresolved(&self) -> Error {
        let hi = self.lowest_served.unwrap_or(self.search.ceiling.0);
        let lo = self.highest_miss.unwrap_or(self.search.floor.0);
        Error::NotConverged(Box::new(NotConverged {
            stage: Stage::Search,
            iterations: self.solves,
            residual: (hi - lo).abs(),
            tolerance: self.search.tolerance.0,
            unit: "K",
            worst: None,
        }))
    }

    fn trial(&mut self, t: f64) -> Result<Trial, Error> {
        if self.solves >= MAX_SOLVES {
            return Err(self.unresolved());
        }
        let at = self.evaluate(t)?;
        if at.served() {
            self.lowest_served = Some(self.lowest_served.map_or(t, |hi| hi.min(t)));
        } else if !at.boils() {
            self.highest_miss = Some(self.highest_miss.map_or(t, |lo| lo.max(t)));
        }
        if matches!((self.highest_miss, self.lowest_served), (Some(lo), Some(hi)) if lo >= hi) {
            return Err(self.unresolved());
        }
        Ok(at)
    }

    fn evaluate(&mut self, t: f64) -> Result<Trial, Error> {
        self.solves += 1;
        for &i in &self.plants {
            if let Some(p) = self.net.plants.get_mut(i) {
                p.supply_temperature = Kelvin(t);
            }
        }
        let warm = self.start.take();
        let had = warm.is_some();
        let result = match solve(&self.net, self.options, warm, None) {
            Err(_) if had => solve(&self.net, self.options, None, None),
            r => r,
        };
        let solution = match result {
            Ok((solution, end)) => {
                *self.start = Some(end);
                solution
            }
            // A network that cannot work at this temperature is not served by it.
            Err(e @ Error::Infeasible { .. }) => {
                return Ok(Trial { t, margin_t: f64::NAN, margin_p: f64::NAN, outcome: Err(e) });
            }
            Err(e) => return Err(e),
        };
        let service = solution.service()?;
        let temp = service.temperature.worst;
        let dp = service.pressure.worst;
        let trial = Trial {
            t,
            margin_t: temp.map_or(f64::INFINITY, |w| w.margin.0),
            margin_p: dp.map_or(f64::INFINITY, |w| w.margin.0),
            outcome: Ok((solution.summary, service)),
        };
        if let Some((wanted, slot)) = &mut self.capture {
            if wanted.0.to_bits() == t.to_bits() && trial.served() {
                **slot = Some(solution);
            }
        }
        Ok(trial)
    }

    /// What a trial that does not serve says: its temperature shortfall first.
    fn set_by(&self, lo: &Trial) -> Result<SetBy, Error> {
        match &lo.outcome {
            Err(Error::Infeasible { element, .. }) => {
                Ok(SetBy::Infeasible((element.kind == Kind::Consumer).then_some(ConsumerId(element.index))))
            }
            Err(e) => Err(e.clone()),
            Ok((_, checks)) => {
                if let Some(w) = checks.temperature.worst.filter(|w| w.margin.0 < 0.) {
                    Ok(SetBy::Supply(w.consumer))
                } else if let Some(w) = checks.pressure.worst.filter(|w| w.margin.0 < 0.) {
                    Ok(SetBy::DifferentialPressure(w.consumer))
                } else {
                    Err(self.unresolved())
                }
            }
        }
    }

    fn point(&self, hi: &Trial, set_by: SetBy) -> Result<SupplyPoint, Error> {
        let (summary, service) = hi.outcome.clone()?;
        if !hi.served() {
            return Err(self.unresolved());
        }
        Ok(SupplyPoint { supply: Kelvin(hi.t), set_by, solves: self.solves, summary, service })
    }

    /// The scenario's answer.
    fn search(mut self) -> Result<SupplyPoint, Error> {
        if self.plants.is_empty() {
            return Err(Error::Infeasible {
                element: ElementRef::network(),
                message: "no plant to search is in service".into(),
                fix: "put a plant in service, or search plants that are".into(),
            });
        }
        let (floor, ceiling, tol) = (self.search.floor.0, self.search.ceiling.0, self.search.tolerance.0);
        if !self.net.consumers.iter().any(eligible) {
            let at = self.trial(floor)?;
            if at.served() {
                return self.point(&at, SetBy::Floor);
            }
        }
        // A useful first estimate, never a feasibility bound. Surroundings or
        // another source can raise the temperature above the plant setting.
        let lowest = self
            .net
            .consumers
            .iter()
            .filter(|c| eligible(c))
            .filter_map(|c| c.min_supply.map(|v| v.0))
            .fold(floor, f64::max);
        let lowest = if lowest < ceiling { lowest } else { floor };
        // The previous scenario's answer first: neighbouring hours lie close.
        let (mut served, mut unserved) = (None, None);
        if let Some(h) = self.hint.filter(|&h| h - tol > lowest && h < ceiling) {
            let at = self.trial(h)?;
            if at.served() {
                let below = self.trial(h - tol)?;
                if !below.served() {
                    return self.point(&at, self.set_by(&below)?);
                }
                served = Some(below);
            } else if !at.boils() {
                unserved = Some(at);
            }
        }
        let ceil = if let Some(at) = served {
            at
        } else {
            let mut at = self.trial(ceiling)?;
            if at.boils() {
                at = self.below_boiling(unserved.as_ref().map_or(lowest, |lo| lo.t), at)?;
            }
            if !at.served() {
                // Numerical failures and contradictory evidence must surface.
                self.trial(floor)?;
                return Err(self.unserved(&at));
            }
            at
        };
        let lo = if let Some(at) = unserved {
            at
        } else {
            let at = self.trial(lowest)?;
            if !at.served() {
                at
            } else if lowest <= floor {
                return self.point(&at, SetBy::Floor);
            } else {
                let below = self.trial((lowest - tol).max(floor))?;
                if !below.served() {
                    return self.point(&at, self.set_by(&below)?);
                }
                // Served below the highest requirement (heat from the surroundings): from
                // the floor.
                let at_floor = self.trial(floor)?;
                if at_floor.served() {
                    return self.point(&at_floor, SetBy::Floor);
                }
                at_floor
            }
        };
        // The temperature requirements, then the pressure requirements above them.
        let (mut hi, mut lo) = if lo.margin_t >= 0.0 {
            (lo.clone(), lo)
        } else {
            self.boundary(lo, ceil.clone(), |t| t.margin_t)?
        };
        if hi.margin_p < 0.0 {
            (hi, lo) = self.boundary(hi, ceil, |t| t.margin_p)?;
        }
        let below = (hi.t - tol).max(floor);
        if lo.t.to_bits() != below.to_bits() {
            lo = self.trial(below)?;
        }
        if lo.served() {
            return Err(self.unresolved());
        }
        self.point(&hi, self.set_by(&lo)?)
    }

    /// A temperature that serves between `lo` and a ceiling at which the water boils. Too cold
    /// and too hot close in on it from both sides.
    fn below_boiling(&mut self, lo: f64, boiling: Trial) -> Result<Trial, Error> {
        let (mut lo, mut hi) = (lo, boiling);
        let at = self.trial(lo)?;
        if at.served() || at.boils() {
            return Ok(at);
        }
        while hi.t - lo > self.search.tolerance.0 {
            let at = self.trial(f64::midpoint(lo, hi.t))?;
            if at.served() {
                return Ok(at);
            }
            if at.boils() {
                hi = at;
            } else {
                lo = at.t;
            }
        }
        Ok(hi)
    }

    /// The boundary between `lo` (whose `margin` is negative or unknown) and `hi` (non-negative)
    /// to the tolerance: the last trial that serves and the one a tolerance below it.
    fn boundary(
        &mut self,
        lo: Trial,
        hi: Trial,
        margin: impl Fn(&Trial) -> f64,
    ) -> Result<(Trial, Trial), Error> {
        let tol = self.search.tolerance.0;
        let (mut lo, mut hi) = (lo, hi);
        // Illinois: the margins used for the next estimate; an end kept twice is halved.
        let (mut f_lo, mut f_hi) = (margin(&lo), margin(&hi));
        let mut kept: i8 = 0;
        // Halving instead when the bracket did not shrink by half in two steps.
        let mut stalls = 0;
        while hi.t - lo.t > tol * (1.0 + 1e-9) {
            let before = hi.t - lo.t;
            let estimate = if f_lo.is_finite() && f_hi.is_finite() && f_hi > f_lo && stalls < 2 {
                lo.t + before * (-f_lo / (f_hi - f_lo))
            } else {
                f64::midpoint(lo.t, hi.t)
            };
            // Half a tolerance above the estimate, inside the bracket.
            let t = (estimate + 0.5 * tol).min(hi.t - 0.5 * tol).max(lo.t + tol).min(hi.t);
            let at = self.trial(t)?;
            if margin(&at) >= 0.0 {
                f_hi = margin(&at);
                hi = at;
                if kept == 1 {
                    f_lo *= 0.5;
                }
                kept = 1;
                // One tolerance below: the boundary is closed when that does not serve.
                let below = t - tol;
                if below > lo.t + 1e-9 * tol {
                    let under = self.trial(below)?;
                    if !serves(margin(&under)) {
                        return Ok((hi, under));
                    }
                    f_hi = margin(&under);
                    hi = under;
                }
            } else {
                f_lo = margin(&at);
                lo = at;
                if kept == -1 {
                    f_hi *= 0.5;
                }
                kept = -1;
            }
            stalls = if hi.t - lo.t > 0.5 * before { stalls + 1 } else { 0 };
            if stalls > 2 {
                stalls = 0;
            }
        }
        Ok((hi, lo))
    }

    /// The error of a scenario not served at the ceiling: the largest temperature shortfall,
    /// else the largest pressure shortfall.
    fn unserved(&self, ceil: &Trial) -> Error {
        let checks = match &ceil.outcome {
            Err(e) => return e.clone(),
            Ok((_, checks)) => checks,
        };
        let c = ceil.t - ZERO_CELSIUS;
        if let Some(w) = checks.temperature.worst.filter(|w| w.margin.0 < 0.) {
            return Error::Infeasible {
                element: self.consumer(w.consumer.index()),
                message: format!(
                    "at the ceiling of {c:.2} °C the supply reaching it is {:.2} °C, below its requirement of {:.2} °C",
                    w.actual.celsius(),
                    w.required.celsius()
                ),
                fix: "raise the ceiling, insulate the pipes to it, or lower its requirement".into(),
            };
        }
        let Some(w) = checks.pressure.worst.filter(|w| w.margin.0 < 0.) else {
            return self.unresolved();
        };
        Error::Infeasible {
            element: self.consumer(w.consumer.index()),
            message: format!(
                "at the ceiling of {c:.2} °C its differential pressure is {:.3} bar, below its requirement of {:.3} bar",
                w.actual.bar(),
                w.required.bar()
            ),
            fix: "raise the plant's lift, enlarge the pipes to it, or lower its requirement".into(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::prelude::*;

    #[test]
    fn trial_limit_and_contradictions_are_search_errors() {
        let mut net = Network::new();
        let [s, r] = net.junctions();
        net.add(Plant::with_lift(r, s, bar(6.), bar(2.), celsius(80.)));
        net.add(Consumer::with_temperature_drop(s, r, kw(100.), k(20.)).min_supply(celsius(60.)));
        let search = SupplySearch::new(celsius(50.), celsius(90.));
        let options = Options::default();
        let mut start = None;
        let mut hour = Hour::new(&net, &search, &options, &mut start, None);
        hour.solves = MAX_SOLVES;
        assert!(
            matches!(hour.trial(celsius(80.).0),Err(Error::NotConverged(e)) if e.stage==Stage::Search && e.residual.is_finite() && e.iterations==MAX_SOLVES)
        );
        hour.solves = 0;
        hour.highest_miss = Some(celsius(85.).0);
        assert!(
            matches!(hour.trial(celsius(80.).0),Err(Error::NotConverged(e)) if e.stage==Stage::Search && e.residual>0.)
        );
    }
}
