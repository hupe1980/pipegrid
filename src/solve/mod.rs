//! Solving a network: hydraulics and temperatures, alternated until they agree.
//!
//! 1. Validation (every problem at once).
//! 2. Islands: the parts connected through pipes, open valves and pumps. A part with a fixed
//!    pressure (a feed or a plant) is solved; a part without one is unsupplied, which is an
//!    error if anything in it draws or delivers water.
//! 3. The coupling loop: fluid properties and consumer flows from the current temperatures →
//!    pressures and flows ([`hydraulic`]) → temperatures ([`thermal`]); until the
//!    temperatures are within the tolerance of the fixed point, estimated from how fast the
//!    changes shrink. Every loop has an iteration limit;
//!    reaching it is an error that says where.
//! 4. Physical checks of the result (temperatures in the fluid's range, absolute pressures
//!    above zero, consumers' supply above their return temperature) and the results.
//!
//! A gas network runs the same loop on the squared absolute pressure `P = p²`. For isothermal
//! steady flow with the compressibility `Z` taken at the pipe's mean pressure, the momentum
//! balance integrates to `P_from − P_to = (λ·L/D + ζ)·ṁ|ṁ|/(2·A²·ρ*)` with
//! `ρ* = M/(2·Z·R·T)` (Osiadacz, A.J. (1987), Simulation and Analysis of Gas Networks, Spon,
//! ch. 2; Menon, E.S. (2005), Gas Pipeline Hydraulics, CRC Press, ch. 2): the liquid law with
//! `ρ*` in place of `ρ`, so friction, line search and convexity carry over unchanged. The mean
//! pressure is `p_m = ⅔·(p₁ + p₂ − p₁·p₂/(p₁ + p₂))` (Menon 2005, ch. 2), the weight of the gas
//! column `2·p_m·ρ_m·g·Δz` (the first order of the exact exponential form, `dP/dz = −2·p·ρ·g`).
//! Where feeds and sources deliver different gases, the loop also mixes them ([`quality`]).
//! There is no temperature stage: the loop updates `Z`, `p_m` and `ρ_m` from the pressures
//! until the pressures are within the pressure tolerance of the fixed point.

pub(crate) mod hydraulic;
mod joint;
pub(crate) mod quality;
pub(crate) mod thermal;
pub(crate) mod transport;

use crate::error::{ElementRef, Error, Kind, NotConverged, Stage};
use crate::model::{
    ConsumerControl, ConsumerId, JunctionId, Network, Pipe, PipeId, PlantControl, SinkDemand,
};
use crate::results::{
    ConsumerResult, ExternalFlow, JunctionResult, PipeResult, PlantResult, PumpResult, Report, Solution,
    Summary, ValveResult,
};
use crate::units::{
    CubicMetresPerSecond, Kelvin, KelvinDelta, KilogramsPerSecond, MetresPerSecond, Pascals, Watts,
};
use hydraulic::{Column, Edge, Law};
use joint::{Arrival, Draw, Search, State, Tangent};
use quality::Blend;
use thermal::Transfer;
use transport::{Move, Water};

/// Standard gravity, m/s².
const G: f64 = 9.806_65;

/// Settings of a solve. The defaults need no tuning.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Options {
    /// Largest pressure residual of any branch at convergence, and largest pressure correction
    /// a junction's remaining mass imbalance would call for (default 1 mPa).
    pub pressure_tolerance: Pascals,
    /// Largest distance of any junction temperature from the coupling's fixed point, estimated
    /// from the last two changes (default 0.1 mK). Much finer is not meaningful: a junction next to a near-stagnant
    /// pipe in a mesh mixes in a flow that floating point resolves only to about 10⁻⁸ kg/s.
    pub temperature_tolerance: KelvinDelta,
    /// Iteration limit of each hydraulic solve (default 100).
    pub max_iterations: u32,
    /// Iteration limit of the coupling of hydraulics and temperatures (default 100). A step of
    /// a series with [`crate::Batch::time_step`] may take 20 times as many: water standing in
    /// the pipes settles slowly, and a step that fails ends the series. A steady state of a liquid
    /// may take 5 times as many: warm and cold water can drive each other in loops.
    pub max_coupling_iterations: u32,
}

impl Default for Options {
    fn default() -> Options {
        Options {
            pressure_tolerance: Pascals(1e-3),
            temperature_tolerance: KelvinDelta(1e-4),
            max_iterations: 100,
            max_coupling_iterations: 100,
        }
    }
}

impl Network {
    /// Solve with default options.
    ///
    /// # Errors
    ///
    /// [`Error::Invalid`] with every problem of the network; [`Error::Unsupplied`] when parts
    /// with demand have no pressure reference; [`Error::NotConverged`] when a stage does not
    /// reach its tolerance; [`Error::Infeasible`] when the network cannot work as specified.
    pub fn solve(&self) -> Result<Solution, Error> {
        self.solve_with(&Options::default())
    }

    /// Solve with `options`.
    ///
    /// # Errors
    ///
    /// As [`Network::solve`].
    pub fn solve_with(&self, options: &Options) -> Result<Solution, Error> {
        crate::validate::options(options)?;
        crate::validate::validate(self)?;
        solve(self, options, None, None).map(|(solution, _)| solution)
    }
}

/// Which element a hydraulic branch is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Of {
    Pipe(usize),
    Valve(usize),
    Pump(usize),
}

/// Union–find with path halving.
fn find(parent: &mut [usize], mut x: usize) -> usize {
    while let Some(&p) = parent.get(x) {
        if p == x {
            break;
        }
        let gp = parent.get(p).copied().unwrap_or(p);
        if let Some(slot) = parent.get_mut(x) {
            *slot = gp;
        }
        x = gp;
    }
    x
}

/// Per junction the root of the part it belongs to, connected by `pairs`, and whether that part
/// has a fixed pressure.
pub(crate) fn islands(
    pairs: impl Iterator<Item = (usize, usize)>,
    fixed: &[Option<f64>],
) -> (Vec<usize>, Vec<bool>) {
    let nj = fixed.len();
    let mut parent: Vec<usize> = (0..nj).collect();
    for (f, t) in pairs {
        let (a, b) = (find(&mut parent, f), find(&mut parent, t));
        if a != b {
            if let Some(slot) = parent.get_mut(a) {
                *slot = b;
            }
        }
    }
    let root: Vec<usize> = (0..nj).map(|j| find(&mut parent, j)).collect();
    let mut has_fixed = vec![false; nj];
    for (r, _) in root.iter().zip(fixed).filter(|(_, fx)| fx.is_some()) {
        if let Some(slot) = has_fixed.get_mut(*r) {
            *slot = true;
        }
    }
    let supplied = root.iter().map(|&r| has_fixed.get(r).copied().unwrap_or(false)).collect();
    (root, supplied)
}

/// A consumer's mass flow at inlet temperature `t_in`: its demand over the enthalpy drop.
fn consumer_flow(c: &crate::model::Consumer, t_in: f64, fluid: &crate::fluid::Fluid) -> f64 {
    let h = |t: f64| fluid.enthalpy(Kelvin(t));
    match c.control {
        ConsumerControl::TemperatureDrop(dt) => c.demand.0 / (h(t_in) - h(t_in - dt.0)),
        ConsumerControl::ReturnTemperature(tr) => c.demand.0 / (h(t_in) - h(tr.0.min(t_in - 1e-3))),
        ConsumerControl::MassFlow(m) => m.0,
    }
}

/// A consumer's outlet temperature as `a·T_in + b`, exact at `t_in`.
fn consumer_transfer(
    c: &crate::model::Consumer,
    mass: f64,
    t_in: f64,
    fluid: &crate::fluid::Fluid,
) -> (f64, f64) {
    match c.control {
        ConsumerControl::TemperatureDrop(dt) => (1.0, -dt.0),
        ConsumerControl::ReturnTemperature(tr) => (0.0, tr.0),
        ConsumerControl::MassFlow(_) => {
            if mass > 0.0 {
                let h_out = fluid.enthalpy(Kelvin(t_in)) - c.demand.0 / mass;
                let guess = Kelvin(t_in - c.demand.0 / (mass * fluid.heat_capacity(Kelvin(t_in))));
                (1.0, fluid.temperature_at(h_out, guess).0 - t_in)
            } else {
                (1.0, 0.0)
            }
        }
    }
}

/// How far a consumer may cool water during a time step: to its surroundings, or as far as the
/// steady state does in a network so cool that its heat pumps take water below them.
fn coolest(c: &crate::model::Consumer, supply: f64, ambient: f64, fluid: &crate::fluid::Fluid) -> f64 {
    let drop = match c.control {
        ConsumerControl::TemperatureDrop(dt) => dt.0,
        ConsumerControl::ReturnTemperature(_) => return ambient,
        ConsumerControl::MassFlow(m) => c.demand.0 / (m.0 * fluid.heat_capacity(Kelvin(supply))),
    };
    if supply - drop >= ambient {
        return ambient;
    }
    let freezing = fluid.range().map_or(0.0, |(lo, _)| lo.0);
    (supply.min(ambient) - drop).max(freezing)
}

/// A consumer during a time step, when the water reaching it may have cooled for hours: it
/// draws no more than its maximum flow and cools nothing below `floor` ([`coolest`]).
/// Returns the flow it wants at `t_in`, infinite when nothing limits it.
fn step_flow(c: &crate::model::Consumer, t_in: f64, floor: f64, fluid: &crate::fluid::Fluid) -> f64 {
    let limit = c.max_flow.map_or(f64::INFINITY, |m| m.0);
    let wanted = match c.control {
        // The flow for the full drop, taken where the drop fits.
        ConsumerControl::TemperatureDrop(dt) => consumer_flow(c, t_in.max(floor + dt.0), fluid),
        ConsumerControl::ReturnTemperature(tr) if t_in - tr.0 <= 1e-3 => f64::INFINITY,
        _ => consumer_flow(c, t_in, fluid),
    };
    wanted.min(limit)
}

/// [`consumer_transfer`] during a time step.
fn step_transfer(
    c: &crate::model::Consumer,
    mass: f64,
    t_in: f64,
    floor: f64,
    fluid: &crate::fluid::Fluid,
) -> (f64, f64) {
    let coldest = match c.control {
        ConsumerControl::ReturnTemperature(tr) => tr.0,
        _ => floor,
    };
    if t_in <= coldest {
        return (1.0, 0.0);
    }
    let (a, b) = consumer_transfer(c, mass, t_in, fluid);
    if a * t_in + b < coldest { (0.0, coldest) } else { (a, b) }
}

/// Whether a consumer draws water at all.
fn consumer_flows(c: &crate::model::Consumer) -> bool {
    c.in_service
        && match c.control {
            ConsumerControl::MassFlow(m) => m.0 > 0.0,
            _ => c.demand.0 > 0.0,
        }
}

fn junction_ref(net: &Network, j: usize) -> ElementRef {
    ElementRef::new(Kind::Junction, j, net.junctions.get(j).and_then(|x| x.name.as_deref()))
}

fn edge_ref(net: &Network, of: Of) -> ElementRef {
    match of {
        Of::Pipe(i) => ElementRef::new(Kind::Pipe, i, net.pipes.get(i).and_then(|x| x.name.as_deref())),
        Of::Valve(i) => ElementRef::new(Kind::Valve, i, net.valves.get(i).and_then(|x| x.name.as_deref())),
        Of::Pump(i) => ElementRef::new(Kind::Pump, i, net.pumps.get(i).and_then(|x| x.name.as_deref())),
    }
}

#[inline]
fn at(v: &[f64], i: usize) -> f64 {
    v.get(i).copied().unwrap_or(f64::NAN)
}

#[inline]
fn add(v: &mut [f64], i: usize, x: f64) {
    if let Some(slot) = v.get_mut(i) {
        *slot += x;
    }
}

/// Where a solve starts and ends: the flow of every active branch, the temperature of every
/// junction and the two linear systems. A batch starts a scenario from the previous
/// scenario's end: the flows and temperatures when the active branches are the same
/// elements, the systems (with their fill-reducing orderings) when they are built from the
/// same inputs; otherwise from cold.
#[derive(Default)]
pub(crate) struct Start {
    branches: Vec<Of>,
    q: Vec<f64>,
    t: Vec<f64>,
    /// Absolute pressures of a gas network (empty for a liquid).
    pa: Vec<f64>,
    /// The gases' mass shares at every junction (empty where one gas enters).
    shares: Vec<f64>,
    systems: Option<Box<Systems>>,
}

impl Start {
    /// A copy without the linear systems, which a solve rebuilds with the same bits.
    pub(crate) fn light(&self) -> Start {
        Start {
            branches: self.branches.clone(),
            q: self.q.clone(),
            t: self.t.clone(),
            pa: self.pa.clone(),
            shares: self.shares.clone(),
            systems: None,
        }
    }
}

/// The linear systems and what they were built from.
struct Systems {
    key: SystemsKey,
    hydraulic: hydraulic::System,
    thermal: thermal::System,
}

#[derive(PartialEq)]
struct SystemsKey {
    pairs: Vec<(usize, usize)>,
    ideal: Vec<bool>,
    fixed: Vec<bool>,
    supplied: Vec<bool>,
    couplings: Vec<(usize, usize)>,
}

/// What pipe `x` does at `flow` kg/s when water of `t_up` kelvin enters.
fn pipe_move(net: &Network, x: &Pipe, flow: f64, t_up: Kelvin) -> Move {
    Move {
        flow,
        ambient: x.ambient.map_or(net.ambient.0, |v| v.0),
        loss: x.heat_loss.0 * x.length.0 / net.fluid.heat_capacity(t_up),
    }
}

/// The water in the pipes of a steady `solution`, for steps of `dt` seconds. A pipe keeps this
/// mass for the whole series; its wall counts as water of the same heat capacity.
pub(crate) fn fill(solution: &Solution, dt: f64) -> Water {
    let net = &solution.network;
    let range = net.fluid.range();
    let props = |t: f64| Kelvin(range.map_or(t, |(lo, hi)| t.clamp(lo.0, hi.0)));
    let largest = solution.pipes.iter().flatten().fold(0.0_f64, |m, r| m.max(r.mass_flow.0.abs()));
    Water::steady(
        dt,
        net.pipes.iter().zip(&solution.pipes).map(|(x, r)| {
            let ta = x.ambient.map_or(net.ambient.0, |v| v.0);
            let (flow, t_in, t_out) = match r {
                Some(r) if r.mass_flow.0.abs() > NOISE * largest => {
                    (r.mass_flow.0, r.inlet_temperature.0, r.outlet_temperature.0)
                }
                _ => (0.0, ta, ta),
            };
            let mean = props(f64::midpoint(t_in, t_out));
            let per_metre = net.fluid.density(mean) * area(x.diameter.0)
                + x.wall_capacity.0 / net.fluid.heat_capacity(mean);
            (per_metre * x.length.0, pipe_move(net, x, flow, props(t_in)), t_in)
        }),
    )
}

/// Flows below this share of the largest one are round-off.
const NOISE: f64 = 1e-12;

/// Couplings after which a circulation without heat loss or inflow is not round-off.
const CIRCULATING: u32 = 4;

/// Couplings in a row below vacuum after which a gas network cannot carry its flows: by then the
/// pressure taken for the gas has fallen a thousandfold.
const VACUUM: u32 = 10;

/// Couplings after which repeating a steady solve gives way to a search for its fixed point.
const REPEATS: u32 = 20;

/// The standing water a junction holds during a search, as a flow in the measure of `usual`: some
/// 0.1 W per junction in a network of 250 mm pipes.
const TRACE: f64 = 1e-7;

/// Below this share of the largest flow a pipe between two gases holds some of both.
const STANDING: f64 = 1e-6;

/// A gas below this share of the best calorific value entering the network does not burn.
const POOR: f64 = 0.01;

/// Solve a validated network, from `start` when it fits the network. With `water` the result is
/// the mean over one time step, and the water has moved on when the solve succeeds.
///
/// A small consumer with a fixed return temperature draws more the colder its supply arrives,
/// and its supply arrives colder the less it draws: from a cold start the iteration can fall
/// into cooled-out water although the network works. A steady state that fails this way is
/// approached from a larger demand of these consumers, each solve starting from the last
/// (numerical continuation, Allgower, E. L. & Georg, K. (1990), Numerical Continuation
/// Methods, Springer, ch. 1). The answer is always a solve of `net` itself.
pub(crate) fn solve(
    net: &Network,
    options: &Options,
    start: Option<Start>,
    water: Option<&mut Water>,
) -> Result<(Solution, Start), Error> {
    let fresh = start.is_none() && water.is_none();
    let result = solve_from(net, options, start, water);
    let cooled = match &result {
        Err(Error::NotConverged(e)) => matches!(e.stage, Stage::Coupling),
        Err(Error::Infeasible { element, .. }) => element.kind == Kind::Consumer,
        _ => false,
    };
    let returns = |c: &crate::model::Consumer| matches!(c.control, ConsumerControl::ReturnTemperature(_));
    if !(fresh && cooled && net.consumers.iter().any(|c| consumer_flows(c) && returns(c))) {
        return result;
    }
    let scaled = |factor: f64| {
        let mut net = net.clone();
        for c in net.consumers.iter_mut().filter(|c| returns(c)) {
            c.demand.0 *= factor;
            c.max_flow = None;
        }
        net
    };
    // The smallest demand in this list that a cold start solves.
    let first = [2.0, 4.0, 16.0, 64.0, 256.0].iter().find_map(|&factor| {
        let (_, end) = solve_from(&scaled(factor), options, None, None).ok()?;
        Some((factor, end))
    });
    let Some((mut factor, mut end)) = first else { return result };
    // Down to the network's own demand, in smaller steps where one is too far.
    let mut step: f64 = 2.0;
    while step > SMALLEST_STEP {
        let next = factor / step;
        if next <= 1.0 {
            if let Ok(done) = solve_from(net, options, Some(end.light()), None) {
                return Ok(done);
            }
        } else if let Ok((_, reached)) = solve_from(&scaled(next), options, Some(end.light()), None) {
            (factor, end) = (next, reached);
            continue;
        }
        step = step.sqrt();
    }
    result
}

/// The demand's smallest ratio between two solves of a continuation.
const SMALLEST_STEP: f64 = 1.02;

#[allow(clippy::too_many_lines)]
fn solve_from(
    net: &Network,
    options: &Options,
    mut start: Option<Start>,
    water: Option<&mut Water>,
) -> Result<(Solution, Start), Error> {
    let nj = net.junctions.len();
    let fluid = &net.fluid;
    let ambient = net.ambient.0;
    // A gas network has the ground's temperature throughout.
    let mut gas = Blend::new(net, start.as_ref().map(|s| s.shares.as_slice()));
    let stepping = water.is_some();
    // A consumer that may go short for a while instead of failing the step.
    let limited = |c: &crate::model::Consumer| stepping && c.max_flow.is_some();

    // Fixed pressures and fixed injections (sinks, sources, mass-flow plants).
    let mut fixed: Vec<Option<f64>> = vec![None; nj];
    let mut external: Vec<(usize, f64)> = Vec::new();
    for f in net.feeds.iter().filter(|f| f.in_service) {
        if let Some(slot) = fixed.get_mut(f.junction.0) {
            *slot = Some(f.pressure.0);
        }
    }
    for p in net.plants.iter().filter(|p| p.in_service) {
        if let Some(slot) = fixed.get_mut(p.outlet.0) {
            *slot = Some(p.supply_pressure.0);
        }
        match p.control {
            PlantControl::Lift(lift) => {
                if let Some(slot) = fixed.get_mut(p.inlet.0) {
                    *slot = Some(p.supply_pressure.0 - lift.0);
                }
            }
            PlantControl::MassFlow(m) => external.push((p.inlet.0, -m.0)),
        }
    }
    for s in net.sinks.iter().filter(|s| s.in_service) {
        if let SinkDemand::MassFlow(m) = s.demand {
            external.push((s.junction.0, -m.0));
        }
    }
    // Gas customers that need power: their flow follows from the gas that reaches them. A gas
    // poorer than this is not taken to its limit of ever more flow; the result is checked.
    let customers: Vec<(usize, usize, f64)> = net
        .sinks
        .iter()
        .enumerate()
        .filter(|(_, s)| s.in_service)
        .filter_map(|(i, s)| match s.demand {
            SinkDemand::Power(p) if p.0 > 0.0 => Some((i, s.junction.0, p.0)),
            _ => None,
        })
        .collect();
    let richest = gas.as_ref().map_or(0.0, Blend::richest);
    if let (Some(&(i, _, _)), true) = (customers.first(), richest <= 0.0) {
        return Err(does_not_burn(net, i));
    }
    let customer_flow = |gas: &Blend, j: usize, power: f64| {
        if power == 0.0 {
            return 0.0;
        }
        let local = &gas.junction(j).local;
        power * local.normal_density / local.calorific_value.map_or(0.0, |h| h.0).max(POOR * richest)
    };
    for s in net.sources.iter().filter(|s| s.in_service) {
        external.push((s.junction.0, s.mass_flow.0));
    }
    let mut s_base = vec![0.0; nj];
    for &(j, m) in &external {
        add(&mut s_base, j, m);
    }
    // Gauge pressures refer to the atmosphere at each junction's elevation.
    let atm: Vec<f64> = net.junctions.iter().map(|j| crate::units::atmosphere(j.elevation).0).collect();
    // A gas network's potential: the squared absolute pressure.
    let top = fixed.iter().enumerate().fold(f64::NAN, |m, (j, v)| v.map_or(m, |v| m.max(v + at(&atm, j))));
    if gas.is_some() {
        for (j, v) in fixed.iter_mut().enumerate() {
            if let Some(v) = v {
                let a = *v + at(&atm, j);
                if a <= 0.0 {
                    return Err(below_vacuum(net, j, a));
                }
                *v = a * a;
            }
        }
    }

    // Branches and islands.
    let mut branches: Vec<(usize, usize, Of)> = Vec::new();
    for (i, p) in net.pipes.iter().enumerate().filter(|(_, p)| p.in_service) {
        branches.push((p.from.0, p.to.0, Of::Pipe(i)));
    }
    for (i, v) in net.valves.iter().enumerate().filter(|(_, v)| v.in_service && v.open) {
        branches.push((v.from.0, v.to.0, Of::Valve(i)));
    }
    for (i, p) in net.pumps.iter().enumerate().filter(|(_, p)| p.in_service) {
        branches.push((p.from.0, p.to.0, Of::Pump(i)));
    }
    let (root, supplied) = islands(branches.iter().map(|&(f, t, _)| (f, t)), &fixed);
    // Demand in unsupplied parts.
    let mut demand_at = vec![0.0; nj];
    for (j, m) in external {
        add(&mut demand_at, j, m.abs());
    }
    let ends = net.consumers.iter().filter(|c| consumer_flows(c)).flat_map(|c| [c.inlet.0, c.outlet.0]);
    let mut dead_roots: Vec<usize> = customers
        .iter()
        .map(|c| c.1)
        .chain(ends)
        .filter(|&j| !supplied.get(j).copied().unwrap_or(false))
        .filter_map(|j| root.get(j).copied())
        .collect();
    let mut demand_kg_per_s = 0.0;
    for (j, (&r, &d)) in root.iter().zip(&demand_at).enumerate() {
        if d > 0.0 && !supplied.get(j).copied().unwrap_or(false) {
            dead_roots.push(r);
            demand_kg_per_s += d;
        }
    }
    if let Some(blend) = &gas {
        for &(_, j, power) in customers.iter().filter(|c| !supplied.get(c.1).copied().unwrap_or(false)) {
            demand_kg_per_s += customer_flow(blend, j, power);
        }
    }
    for c in net.consumers.iter().filter(|c| consumer_flows(c)) {
        let unsupplied_end = !supplied.get(c.inlet.0).copied().unwrap_or(false)
            || !supplied.get(c.outlet.0).copied().unwrap_or(false);
        if unsupplied_end {
            demand_kg_per_s += consumer_flow(c, ambient + 50.0, fluid).abs();
        }
    }
    if !dead_roots.is_empty() {
        dead_roots.sort_unstable();
        dead_roots.dedup();
        let junctions = (0..nj)
            .filter(|&j| root.get(j).is_some_and(|r| dead_roots.binary_search(r).is_ok()))
            .map(|j| junction_ref(net, j))
            .collect();
        return Err(Error::Unsupplied { junctions, demand_kg_per_s });
    }

    // The two linear systems.
    let active: Vec<(usize, usize, Of)> =
        branches.into_iter().filter(|(f, _, _)| supplied.get(*f).copied().unwrap_or(false)).collect();
    let singular = |message: &str, fix: &str| Error::Infeasible {
        element: ElementRef::network(),
        message: message.into(),
        fix: fix.into(),
    };
    let pairs: Vec<(usize, usize)> = active.iter().map(|&(f, t, _)| (f, t)).collect();
    let ideal: Vec<bool> = active
        .iter()
        .map(|&(_, _, of)| match of {
            Of::Pipe(i) => net.pipes.get(i).is_some_and(|x| x.length.0 == 0.0 && x.loss_coefficient == 0.0),
            Of::Valve(i) => net.valves.get(i).is_some_and(|x| x.loss_coefficient == 0.0),
            Of::Pump(_) => false,
        })
        .collect();
    let mut row = vec![None; nj];
    let mut n_rows = 0;
    for (j, sup) in supplied.iter().enumerate() {
        if *sup {
            if let Some(slot) = row.get_mut(j) {
                *slot = Some(n_rows);
            }
            n_rows += 1;
        }
    }
    let mut couplings: Vec<(usize, usize)> = Vec::new();
    for &(f, t, _) in &active {
        couplings.push((t, f));
        couplings.push((f, t));
    }
    let mut return_control = false;
    for c in net.consumers.iter().filter(|c| consumer_flows(c)) {
        return_control |= matches!(c.control, ConsumerControl::ReturnTemperature(_));
        couplings.push((c.outlet.0, c.inlet.0));
    }
    // With more branches than free pressures, flow can redistribute between paths.
    // A single small secant update can precede a larger change in the mixing temperature.
    let confirm = return_control && active.len() + fixed.iter().flatten().count() > n_rows;
    let is_fixed: Vec<bool> = fixed.iter().map(Option::is_some).collect();
    let key = SystemsKey { pairs, ideal, fixed: is_fixed, supplied: supplied.clone(), couplings };
    let reused = start.as_mut().and_then(|s| s.systems.take()).filter(|s| s.key == key);
    let systems = if let Some(systems) = reused {
        systems
    } else {
        let SystemsKey { pairs, ideal, fixed, couplings, .. } = &key;
        let (pairs, ideal, couplings) = (pairs.as_slice(), ideal, couplings.as_slice());
        let hydraulic = hydraulic::System::new(pairs, ideal.clone(), fixed, &supplied).map_err(|e| match e {
            hydraulic::Build::TwoFixed(a, b) => Error::Infeasible {
                element: junction_ref(net, b),
                message: format!(
                    "its fixed pressure and the one at {} are joined by valves or zero-length pipes without loss",
                    junction_ref(net, a)
                ),
                fix:
                    "give one of the connecting valves or pipes a loss coefficient, or remove one fixed pressure"
                        .into(),
            },
            hydraulic::Build::Singular => {
                singular("the pressure equations cannot be set up", "report this network as a bug")
            }
        })?;
        let thermal = thermal::System::new(row, couplings).map_err(|_| {
            singular("the temperature equations cannot be set up", "report this network as a bug")
        })?;
        Box::new(Systems { key, hydraulic, thermal })
    };
    let (hsys, tsys) = (&systems.hydraulic, &systems.thermal);

    // Start: every junction at the hottest inflow temperature.
    let hottest = net
        .plants
        .iter()
        .filter(|p| p.in_service)
        .map(|p| p.supply_temperature.0)
        .chain(net.feeds.iter().filter(|f| f.in_service).filter_map(|f| f.temperature.map(|t| t.0)))
        .chain(net.sources.iter().filter(|s| s.in_service).filter_map(|s| s.temperature.map(|t| t.0)))
        .fold(f64::NAN, f64::max);
    let t0 = if hottest.is_finite() { hottest } else { ambient };
    // No water gets hotter than its hottest inflow or surroundings: a consumer returning at
    // that temperature or above cannot be served at all.
    let warmest = net.pipes.iter().filter_map(|p| p.ambient.map(|a| a.0)).fold(t0.max(ambient), f64::max);
    for (i, c) in net.consumers.iter().enumerate() {
        if let (true, ConsumerControl::ReturnTemperature(tr)) = (consumer_flows(c), c.control) {
            if warmest - tr.0 <= 1e-3 && !limited(c) {
                return Err(return_too_high(net, i, warmest, tr.0, stepping));
            }
        }
    }
    // Over a time step: each consumer's flow and outlet as its cold supply allows.
    let coolest = |c: &crate::model::Consumer| coolest(c, t0, ambient, fluid);
    let wants = |c: &crate::model::Consumer, t_in: f64| {
        if stepping { step_flow(c, t_in, coolest(c), fluid) } else { consumer_flow(c, t_in, fluid) }
    };
    let passes = |c: &crate::model::Consumer, m: f64, t_in: f64| {
        if stepping {
            step_transfer(c, m, t_in, coolest(c), fluid)
        } else {
            consumer_transfer(c, m, t_in, fluid)
        }
    };
    let mut t: Vec<f64> =
        (0..nj).map(|j| if supplied.get(j).copied().unwrap_or(false) { t0 } else { f64::NAN }).collect();
    let mut p = vec![f64::NAN; nj];
    // A gas's absolute pressures, from the highest fixed one.
    let mut pa: Vec<f64> = if gas.is_some() {
        supplied.iter().map(|&s| if s { top } else { f64::NAN }).collect()
    } else {
        Vec::new()
    };
    let mut q: Vec<f64> = active
        .iter()
        .map(|&(_, _, of)| match of {
            Of::Pipe(i) => net.pipes.get(i).map_or(0.0, |x| 100.0 * area(x.diameter.0)),
            Of::Valve(i) => net.valves.get(i).map_or(0.0, |x| 100.0 * area(x.diameter.0)),
            Of::Pump(i) => net.pumps.get(i).map_or(0.0, |x| 1000.0 * start_flow(&x.curve)),
        })
        .collect();
    // A warm start: the previous scenario's flows and temperatures, where it had them.
    let branches: Vec<Of> = active.iter().map(|&(_, _, of)| of).collect();
    if let Some(start) = start.filter(|s| s.branches == branches && s.q.len() == q.len() && s.t.len() == nj) {
        q.clone_from(&start.q);
        for ((tj, sj), sup) in t.iter_mut().zip(&start.t).zip(&supplied) {
            if *sup && sj.is_finite() {
                *tj = *sj;
            }
        }
        if start.pa.len() == pa.len() {
            for ((pj, sj), sup) in pa.iter_mut().zip(&start.pa).zip(&supplied) {
                if *sup && sj.is_finite() {
                    *pj = *sj;
                }
            }
        }
    }

    let mut settings = hydraulic::Settings {
        tolerance: options.pressure_tolerance.0,
        max_iterations: options.max_iterations,
    };
    // A gas's pressure tolerance in squared pressure: dP = 2·p·dp, at the lowest pressure.
    let squared =
        |pa: &[f64]| 2.0 * pa.iter().copied().filter(|v| v.is_finite()).fold(f64::INFINITY, f64::min);
    let mut residuals = Vec::new();
    // Stagnant water reaches its surroundings: a junction nothing flows into takes the mean
    // ambient temperature of its pipes. Fluid properties are evaluated inside the fluid's
    // range: a stagnant junction may lie outside it without anything flowing there.
    let range = fluid.range();
    let props = |t: f64| Kelvin(range.map_or(t, |(lo, hi)| t.clamp(lo.0, hi.0)));
    let mut stagnant = vec![0.0; nj];
    let mut pipes_at = vec![0.0; nj];
    for &(f, to, of) in &active {
        if let Some(x) = match of {
            Of::Pipe(i) => net.pipes.get(i),
            _ => None,
        } {
            let ta = x.ambient.map_or(ambient, |v| v.0);
            let mv = pipe_move(net, x, 0.0, props(ta));
            for (j, to_end) in [(f, false), (to, true)] {
                // Over a time step a still junction has the temperature of the water beside it.
                let beside = match (&water, of) {
                    (Some(w), Of::Pipe(i)) => w.standing(i, to_end, mv),
                    _ => None,
                };
                add(&mut stagnant, j, beside.unwrap_or(ta));
                add(&mut pipes_at, j, 1.0);
            }
        }
    }
    for (s, n) in stagnant.iter_mut().zip(&pipes_at) {
        *s = if *n > 0.0 { *s / n } else { ambient };
    }
    let mut still = vec![false; nj];

    let mut changes = Vec::new();
    let mut hydraulic_iterations = 0;
    let mut coupling = 0;
    let mut cflow = vec![0.0; net.consumers.len()];
    // Per consumer: the fraction of its plain flow update taken, and its last log flow and
    // update.
    let mut relax = vec![1.0; net.consumers.len()];
    let mut turns = vec![(f64::NAN, f64::NAN); net.consumers.len()];
    let mut injection = vec![0.0; nj];
    // Flows below this are round-off: a dead end's is zero up to its sign, and without any demand
    // all of them are. 0.1 m/s in the widest pipe stands for a flow of the network's size.
    let usual = net.pipes.iter().fold(0.0_f64, |m, x| m.max(100.0 * area(x.diameter.0)));
    let round_off = |q: &[f64]| NOISE * q.iter().fold(usual, |m, v| m.max(v.abs()));
    // The temperatures at which the branches are taken, and per junction the part of the way they
    // go to the new ones and the last such way. In a loop over a hill the densities drive a flow
    // that carries the temperatures they come from: full steps may go round in circles.
    let height = |j: usize| net.junctions.get(j).map_or(0.0, |x| x.elevation.0);
    let hilly = gas.is_none() && active.iter().any(|&(f, to, _)| height(f) - height(to) != 0.0);
    let max_couplings = options.max_coupling_iterations.saturating_mul(match (stepping, &gas) {
        (true, _) => 20,
        (_, None) => 5,
        _ => 1,
    });
    let mut law_t = t.clone();
    let mut pace: Vec<(f64, f64)> = vec![(1.0, 0.0); nj];
    // Couplings in a row in which a gas's pressure came out below vacuum.
    let mut vacuum = 0;
    let mut damped = false;
    let mut edges: Vec<Edge> = Vec::with_capacity(active.len());
    // Once repeating has not settled a steady state, the search for it, in which every junction
    // holds a trace of standing water: where a flow without heat loss reverses, the temperature
    // would jump, and no steady state need exist.
    let mut search: Option<Search> = None;
    let trace = TRACE * usual;
    let mut unsettled = None;
    let start_q = q.clone();
    loop {
        coupling += 1;
        // A search needs everything at the temperatures it chose.
        if let Some(search) = &search {
            law_t.clone_from(&search.x);
            t.clone_from(&search.x);
        }
        // Laws from the current temperatures.
        edges.clear();
        let largest = q.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        for (b, &(f, to, of)) in active.iter().enumerate() {
            let tm = props(f64::midpoint(at(&law_t, f), at(&law_t, to)));
            let dz = height(to) - height(f);
            // The density in the law and the elevation term: ρ and ρ·g·Δz for a liquid, less
            // the atmosphere's difference between the ends (the solve is in gauge pressure);
            // ρ* = M/(2·Z·R·T) and 2·p_m·ρ_m·g·Δz for a gas (in absolute pressure).
            let mut column = None;
            let (rho, c, mu) = if let Some(blend) = &gas {
                let g = &blend.branch(f, to, at(&q, b)).gas;
                let pm = mean_pressure(at(&pa, f), at(&pa, to));
                let z = g.compressibility(pm);
                if !(z.is_finite() && z > 0.0) {
                    return Err(no_gas(
                        &blend.branch(f, to, at(&q, b)).local.fluid,
                        edge_ref(net, of),
                        pm,
                        z,
                    ));
                }
                let rho_m = g.density(pm, z);
                let weight = |rho: f64| 2.0 * pm * rho * G * dz;
                let mut c = weight(rho_m);
                // Between two gases the column depends on the direction. Where the heavier gas is
                // below, neither direction may be consistent: the pipe then almost stands still.
                // Where the lighter one is, both may be: the present one stays. An ideal branch
                // has no law to stand still in: it holds the gas of its present direction.
                let ideal = hsys.ideal.get(b).copied().unwrap_or(false);
                if dz != 0.0 && !ideal && !blend.same(f, to) {
                    let end = |j: usize| {
                        let g = &blend.junction(j).gas;
                        weight(g.density(pm, g.compressibility(pm)))
                    };
                    let (entering, leaving) = (end(f), end(to));
                    if entering > leaving {
                        c = f64::midpoint(entering, leaving);
                        column = Some(Column { half: (entering - leaving) / 2.0, band: STANDING * largest });
                    }
                }
                (rho_m / (2.0 * pm), c, g.viscosity(pm, z))
            } else {
                let rho = fluid.density(tm);
                (rho, rho * G * dz + at(&atm, to) - at(&atm, f), fluid.viscosity(tm))
            };
            let law = law(net, of, rho, mu);
            edges.push(Edge { from: f, to, c, law, column, bounds: None });
        }
        // Consumer flows from the current temperatures. A consumer returning at a fixed
        // temperature draws more the colder its supply, and its supply cools the more slowly it
        // draws: at low load the plain update `m ← Q/(h(T_in) − h(T_r))` overshoots. Its flow
        // takes the secant step of that update on the logarithm of the flow (Wegstein, J.H.
        // (1958), Accelerating convergence of iterative processes, Comm. ACM 1(6), 9–13),
        // bounded to a factor of e² per step, else the plain update damped by half at each
        // turn. An iterate whose supply is not above the return asks for four times the flow.
        let mut s = s_base.clone();
        if let Some(blend) = &gas {
            for &(_, j, power) in &customers {
                add(&mut s, j, -customer_flow(blend, j, power));
            }
        }
        for (i, c) in net.consumers.iter().enumerate() {
            let m = if consumer_flows(c) {
                let t_in = at(&t, c.inlet.0);
                let prev = at(&cflow, i);
                match c.control {
                    ConsumerControl::ReturnTemperature(tr)
                        if search.is_none() && coupling > 1 && prev > 0.0 =>
                    {
                        let target =
                            if t_in - tr.0 > 1e-3 || limited(c) { wants(c, t_in) } else { 4.0 * prev };
                        let (x, step) = (crate::math::ln(prev), crate::math::ln(target / prev));
                        match (relax.get_mut(i), turns.get_mut(i)) {
                            (Some(w), Some((last_x, last_step))) => {
                                let slope = (step - *last_step) / (x - *last_x);
                                let secant = -step / slope;
                                let next = if secant.is_finite() && secant * step > 0.0 {
                                    x + secant.clamp(-2.0, 2.0)
                                } else {
                                    if step * *last_step < 0.0 {
                                        *w *= 0.5;
                                    }
                                    x + *w * step
                                };
                                (*last_x, *last_step) = (x, step);
                                crate::math::exp(next)
                            }
                            _ => target,
                        }
                    }
                    _ => wants(c, t_in),
                }
            } else {
                0.0
            };
            let m = if limited(c) { m.min(c.max_flow.map_or(m, |x| x.0)) } else { m };
            if let Some(slot) = cflow.get_mut(i) {
                *slot = m;
            }
            if m > 0.0 {
                add(&mut s, c.inlet.0, -m);
                add(&mut s, c.outlet.0, m);
            }
        }

        // In a gas network a squared-pressure residual ε is a pressure residual ε/(2·p).
        let scale = if gas.is_some() { squared(&pa) } else { 1.0 };
        settings.tolerance = options.pressure_tolerance.0 * scale;
        // A consumer whose supply is not above its return asks for ever more flow: when the
        // pressures then fail, that consumer is the cause.
        let outcome = hydraulic::solve(hsys, &edges, &fixed, &s, &mut q, &mut p, &settings);
        if let (Err(_), Some(search)) = (&outcome, &mut search) {
            // No flows at temperatures far from any solution.
            q.clone_from(&start_q);
            if coupling < max_couplings && search.fail() != State::Lost {
                changes.push(f64::INFINITY);
                continue;
            }
        }
        let outcome = outcome.map_err(|e| {
            if let Some(cause) = starved(net, &t, stepping) {
                return cause;
            }
            match e {
                hydraulic::Failure::NotConverged { iterations, residual, worst } => {
                    Error::NotConverged(Box::new(NotConverged {
                        stage: Stage::Hydraulic,
                        iterations,
                        residual: residual / scale,
                        tolerance: options.pressure_tolerance.0,
                        unit: "Pa",
                        worst: active.get(worst).map(|&(_, _, of)| edge_ref(net, of)),
                    }))
                }
                hydraulic::Failure::Singular => singular(
                    "the pressure equations are singular or diverge",
                    "check for loops of pumps or ideal connections between different fixed pressures",
                ),
            }
        })?;
        hydraulic_iterations += outcome.iterations;
        residuals.extend(outcome.residuals.iter().map(|r| r / scale));

        // Injections of fixed-pressure junctions: what balances them.
        injection.fill(0.0);
        for (b, &(f, to, _)) in active.iter().enumerate() {
            add(&mut injection, f, at(&q, b));
            add(&mut injection, to, -at(&q, b));
        }
        for ((inj, sj), fx) in injection.iter_mut().zip(&s).zip(&fixed) {
            *inj = if fx.is_some() { *inj - sj } else { 0.0 };
        }

        if let Some(blend) = &mut gas {
            // Absolute pressures from the squared ones; the change of the coupling.
            let mut change: f64 = 0.0;
            let mut worst = 0;
            let mut lowest = (0.0, None);
            for j in 0..nj {
                if !supplied.get(j).copied().unwrap_or(false) {
                    continue;
                }
                let sq = at(&p, j);
                let old = at(&pa, j);
                // A pressure below vacuum may be the compressibility's of a pressure far too high:
                // half of that next, and from then on half of every way.
                let new = if sq.is_nan() {
                    return Err(below_vacuum(net, j, sq));
                } else if sq <= 0.0 {
                    if sq <= lowest.0 {
                        lowest = (sq, Some(j));
                    }
                    0.5 * old
                } else if damped {
                    f64::midpoint(old, sq.sqrt())
                } else {
                    sq.sqrt()
                };
                let d = if damped { 2.0 } else { 1.0 } * (new - old).abs();
                if d.is_nan() || d > change {
                    change = d;
                    worst = j;
                }
                if let Some(slot) = pa.get_mut(j) {
                    *slot = new;
                }
            }
            if let (sq, Some(j)) = lowest {
                vacuum += 1;
                damped = true;
                if vacuum >= VACUUM || coupling >= max_couplings {
                    return Err(below_vacuum(net, j, -sq.abs().sqrt()));
                }
                changes.push(change);
                continue;
            }
            vacuum = 0;
            let error = fixed_point_distance(change, changes.last().copied());
            changes.push(change);
            // The gases follow the new flows.
            let mixing = if blend.mixes() {
                let flows = active.iter().zip(&q).map(|(&(f, to, _), &q)| (f, to, q));
                Some(blend.mix(net, tsys, flows, &injection).map_err(|_| {
                    singular("the gas mixtures cannot be computed", "report this network as a bug")
                })?)
            } else {
                None
            };
            let settled = mixing.as_ref().is_none_or(quality::Change::settled);
            if coupling > 1 && error <= options.pressure_tolerance.0 && settled {
                break;
            }
            if coupling >= max_couplings {
                if let Some(mixing) = mixing.filter(|_| error <= options.pressure_tolerance.0) {
                    return Err(Error::NotConverged(Box::new(NotConverged {
                        stage: Stage::Coupling,
                        iterations: coupling,
                        residual: mixing.largest.0,
                        tolerance: mixing.limit,
                        unit: "kg/s",
                        worst: Some(junction_ref(net, mixing.largest.1)),
                    })));
                }
                return Err(Error::NotConverged(Box::new(NotConverged {
                    stage: Stage::Coupling,
                    iterations: coupling,
                    residual: change,
                    tolerance: options.pressure_tolerance.0,
                    unit: "Pa",
                    worst: Some(junction_ref(net, worst)),
                })));
            }
            continue;
        }

        // Temperatures.
        let mut transfers = Vec::with_capacity(active.len() + net.consumers.len());
        let noise = round_off(&q);
        for (b, &(f, to, of)) in active.iter().enumerate() {
            let qb = at(&q, b);
            let (up, down) = if qb >= 0.0 { (f, to) } else { (to, f) };
            let mass = if qb.abs() > noise { qb.abs() } else { 0.0 };
            let (a, bb) = match of {
                Of::Pipe(i) => match net.pipes.get(i) {
                    Some(x) if mass > 0.0 => {
                        let mv = pipe_move(net, x, qb, props(at(&t, up)));
                        if let Some(w) = &water {
                            w.transfer(i, mv)
                        } else {
                            let a = crate::math::exp(-mv.loss / mass);
                            (a, mv.ambient * (1.0 - a))
                        }
                    }
                    _ => (1.0, 0.0),
                },
                Of::Valve(_) | Of::Pump(_) => (1.0, 0.0),
            };
            transfers.push(Transfer { up, down, mass, a, b: bb });
        }
        for (i, c) in net.consumers.iter().enumerate() {
            let m = at(&cflow, i);
            if m > 0.0 {
                let (a, b) = passes(c, m, at(&t, c.inlet.0));
                transfers.push(Transfer { up: c.inlet.0, down: c.outlet.0, mass: m, a, b });
            }
        }
        let mut inflows: Vec<(usize, f64, f64)> = Vec::new();
        // A source without a temperature enters at its junction's: it does not take part in
        // the junction's mixing.
        for src in net.sources.iter().filter(|s| s.in_service && s.mass_flow.0 > 0.0) {
            if let Some(ts) = src.temperature {
                inflows.push((src.junction.0, src.mass_flow.0, ts.0));
            }
        }
        for f in net.feeds.iter().filter(|f| f.in_service) {
            let m = at(&injection, f.junction.0);
            if let (true, Some(tf)) = (m > noise, f.temperature) {
                inflows.push((f.junction.0, m, tf.0));
            }
        }
        for pl in net.plants.iter().filter(|p| p.in_service) {
            let m = at(&injection, pl.outlet.0);
            if m > noise {
                inflows.push((pl.outlet.0, m, pl.supply_temperature.0));
            }
        }
        let entering = inflows.len();
        if search.is_some() {
            let traces = stagnant.iter().zip(&supplied).enumerate().filter(|(_, (_, supplied))| **supplied);
            inflows.extend(traces.map(|(j, (t, _))| (j, trace, *t)));
        }
        let mut t_new = t.clone();
        let solved =
            thermal::solve(tsys, &transfers, &inflows, &stagnant, fluid, &props, &mut t_new, &mut still);
        let Ok(heat) = solved else {
            // The first flows of a loop may still circulate within the pressure tolerance.
            if coupling < CIRCULATING {
                changes.push(f64::INFINITY);
                continue;
            }
            return Err(singular(
                "the temperatures are undetermined: water circulates in a loop without heat loss or inflow",
                "give a pipe in the loop a heat-loss coefficient or connect the loop to a plant",
            ));
        };
        if let Some(found) = &mut search {
            let point = Point {
                net,
                active: &active,
                edges: &edges,
                outcome: &outcome,
                q: &q,
                consumers: &cflow,
                t: &t,
                reached: &t_new,
                transfers: &transfers,
                inflows: &inflows,
                entering,
            };
            let balance = |b: usize, tm: f64| match active.get(b) {
                Some(&(f, to, of)) => {
                    let rho = fluid.density(props(tm));
                    let law = law(net, of, rho, fluid.viscosity(props(tm)));
                    law.eval(at(&q, b)).0 + rho * G * (height(to) - height(f))
                }
                None => 0.0,
            };
            let tangent = point.tangent(hsys, tsys, heat, &wants, &props, &balance);
            let state = found.next(&t_new, tangent.as_ref(), options.temperature_tolerance.0);
            let (mut change, mut worst) = (0.0, 0);
            for (j, (a, b)) in t_new.iter().zip(&t).enumerate() {
                if (a - b).abs() > change {
                    (change, worst) = ((a - b).abs(), j);
                }
            }
            changes.push(change);
            if state == State::Found {
                t = t_new;
                break;
            }
            if state == State::Searching && coupling < max_couplings {
                continue;
            }
            if let Some(cause) = unsettled {
                return Err(cause);
            }
            return Err(Error::NotConverged(Box::new(NotConverged {
                stage: Stage::Coupling,
                iterations: coupling,
                residual: change,
                tolerance: options.temperature_tolerance.0,
                unit: "K",
                worst: Some(junction_ref(net, worst)),
            })));
        }
        let mut change: f64 = 0.0;
        let mut worst = 0;
        for (j, (a, b)) in t_new.iter().zip(&t).enumerate() {
            if supplied.get(j).copied().unwrap_or(false) {
                let d = (a - b).abs();
                // A NaN change is the largest.
                if d.is_nan() || d > change {
                    change = d;
                    worst = j;
                }
            }
        }
        t = t_new;
        for (j, ((law, (part, last)), new)) in law_t.iter_mut().zip(&mut pace).zip(&t).enumerate() {
            let way = new - *law;
            if !way.is_finite() {
                continue;
            }
            // Still a gap where the branches were taken at other temperatures.
            if way.abs() > change {
                change = way.abs();
                worst = j;
            }
            *part = if hilly && way * *last < 0.0 && way.abs() > 0.5 * last.abs() {
                0.5 * *part
            } else {
                (1.1 * *part).min(1.0)
            };
            *last = way;
            *law = if *part < 1.0 { *law + *part * way } else { *new };
        }
        // The flows must be the ones the new temperatures call for: a consumer's gap, as the
        // supply temperature it amounts to (K), counts as a change.
        for (i, c) in net.consumers.iter().enumerate() {
            let m = at(&cflow, i);
            if let (true, ConsumerControl::ReturnTemperature(tr)) = (m > 0.0, c.control) {
                let t_in = at(&t, c.inlet.0);
                let gap = if limited(c) {
                    crate::math::ln(wants(c, t_in) / m).abs() * (t_in - tr.0).max(1.0)
                } else if t_in - tr.0 > 1e-3 {
                    crate::math::ln(wants(c, t_in) / m).abs() * (t_in - tr.0)
                } else {
                    f64::INFINITY
                };
                if gap.is_nan() || gap > change {
                    change = gap;
                    worst = c.inlet.0;
                }
            }
        }
        let previous = changes.last().copied();
        let mut error = fixed_point_distance(change, previous);
        if confirm && error.is_finite() {
            error = error.max(previous.unwrap_or(change));
        }
        changes.push(change);
        if coupling > 1 && error <= options.temperature_tolerance.0 {
            break;
        }
        if coupling >= max_couplings {
            if let Some(cause) = starved(net, &t, stepping) {
                return Err(cause);
            }
            return Err(Error::NotConverged(Box::new(NotConverged {
                stage: Stage::Coupling,
                iterations: coupling,
                residual: error,
                tolerance: options.temperature_tolerance.0,
                unit: "K",
                worst: Some(junction_ref(net, worst)),
            })));
        }
        if coupling >= REPEATS && gas.is_none() && !stepping {
            let all = |v: f64| t.iter().map(|x| if x.is_finite() { v } else { *x }).collect();
            let starts = vec![all(ambient), all(f64::midpoint(ambient, t0)), all(t0)];
            search = Some(Search::new(&law_t, starts));
            unsettled = starved(net, &t, stepping);
        }
    }

    // Every consumer returning at a fixed temperature gets a supply above it.
    for (i, c) in net.consumers.iter().enumerate() {
        if let (true, ConsumerControl::ReturnTemperature(tr)) = (at(&cflow, i) > 0.0, c.control) {
            let t_in = at(&t, c.inlet.0);
            if t_in - tr.0 <= 1e-3 && !limited(c) {
                return Err(return_too_high(net, i, t_in, tr.0, stepping));
            }
        }
        // A steady state cannot go short.
        if let Some(limit) = c.max_flow.filter(|x| !stepping && at(&cflow, i) > x.0 * (1.0 + 1e-9)) {
            return Err(Error::Infeasible {
                element: ElementRef::new(Kind::Consumer, i, c.name.as_deref()),
                message: format!(
                    "it needs {:.4} kg/s, more than its maximum flow of {} kg/s",
                    at(&cflow, i),
                    limit.0
                ),
                fix: "raise the supply temperature or the maximum flow, or lower the heat demand".into(),
            });
        }
    }

    // Every gas customer gets a gas that burns.
    if let Some(blend) = &gas {
        for &(i, j, _) in &customers {
            if blend.junction(j).local.calorific_value.is_none_or(|h| h.0 < POOR * richest) {
                return Err(does_not_burn(net, i));
            }
        }
    }

    // The law leaves out the gas's acceleration, which limits its speed to √(p/ρ) at a pipe's end
    // (isothermal flow: Shapiro, A.H. (1953), The Dynamics and Thermodynamics of Compressible Fluid
    // Flow, vol. 1, Ronald Press, ch. 6).
    if let Some(blend) = &gas {
        for (&(f, to, of), &qb) in active.iter().zip(&q) {
            let Of::Pipe(i) = of else { continue };
            let low = at(&pa, f).min(at(&pa, to));
            let g = &blend.branch(f, to, qb).gas;
            let rho = g.density(low, g.compressibility(low));
            let speed = net.pipes.get(i).map_or(0.0, |x| qb.abs() / (rho * area(x.diameter.0)));
            let limit = (low / rho).sqrt();
            if speed > limit {
                return Err(Error::Infeasible {
                    element: edge_ref(net, of),
                    message: format!(
                        "the gas would leave it at {speed:.0} m/s, faster than the {limit:.0} m/s a pipe can reach"
                    ),
                    fix: "raise the supply pressure, enlarge the pipe or reduce the demand".into(),
                });
            }
        }
    }

    // A gas's gauge pressures, and the compressibility model's range.
    if gas.is_some() {
        let limit = fluid.max_pressure();
        for (j, (pj, a)) in p.iter_mut().zip(&pa).enumerate() {
            if !supplied.get(j).copied().unwrap_or(false) {
                continue;
            }
            if let Some(lim) = limit.filter(|l| *a > l.0 * (1.0 + 1e-12)) {
                return Err(Error::Infeasible {
                    element: junction_ref(net, j),
                    message: format!(
                        "the absolute pressure would be {:.3} bar, above {} bar, the range of the {} compressibility",
                        a / 1e5,
                        lim.0 / 1e5,
                        fluid.name()
                    ),
                    fix: "lower the feed pressures".into(),
                });
            }
            *pj = a - at(&atm, j);
        }
    }

    // Physical checks.
    for j in 0..nj {
        if !supplied.get(j).copied().unwrap_or(false) {
            continue;
        }
        let (pj, tj) = (at(&p, j), at(&t, j));
        if !pj.is_finite() || !tj.is_finite() {
            return Err(singular("the solution is not finite", "report this network as a bug"));
        }
        if pj + at(&atm, j) < 0.0 {
            return Err(below_vacuum(net, j, pj + at(&atm, j)));
        }
        // Flow of boiling water is outside the model.
        if let Some(boil) = fluid.vapour_pressure(Kelvin(tj)).filter(|b| pj + at(&atm, j) < b.0) {
            return Err(Error::Infeasible {
                element: junction_ref(net, j),
                message: format!(
                    "{BOILS}: {:.3} bar absolute is below its vapour pressure of {:.3} bar at {:.2} °C",
                    (pj + at(&atm, j)) / 1e5,
                    boil.0 / 1e5,
                    tj - 273.15
                ),
                fix:
                    "raise the supply pressure, lower the temperature, enlarge the pipes or reduce the demand"
                        .into(),
            });
        }
        let out_of_range = !still.get(j).copied().unwrap_or(false)
            && match range {
                Some((lo, hi)) => tj < lo.0 - 1e-9 || tj > hi.0 + 1e-9,
                None => !fluid.valid_at(Kelvin(tj)),
            };
        if out_of_range {
            let (lo, hi) = range.map_or((f64::NAN, f64::NAN), |(a, b)| (a.celsius(), b.celsius()));
            return Err(Error::Infeasible {
                element: junction_ref(net, j),
                message: if range.is_some() {
                    format!(
                        "the temperature would be {:.2} °C, outside {lo}–{hi} °C, the range of the {} properties",
                        tj - 273.15,
                        fluid.name()
                    )
                } else {
                    format!("the fluid properties are not positive at {:.2} °C", tj - 273.15)
                },
                fix: "check supply, return and ambient temperatures and the heat demand".into(),
            });
        }
    }

    // Results.
    let mut junctions = vec![None; nj];
    for (j, slot) in junctions.iter_mut().enumerate() {
        if supplied.get(j).copied().unwrap_or(false) {
            *slot = Some(JunctionResult { pressure: Pascals(at(&p, j)), temperature: Kelvin(at(&t, j)) });
        }
    }
    let mut pipes = vec![None; net.pipes.len()];
    let mut valves = vec![None; net.valves.len()];
    let mut pumps = vec![None; net.pumps.len()];
    let mut summary = Summary::default();
    let noise = round_off(&q);
    // Per branch its flow; one that stands still has no direction.
    let flows: Vec<f64> = q.iter().map(|v| if v.abs() > noise { *v } else { 0.0 }).collect();
    // Over a time step: per pipe its move and the temperature entering it.
    let mut moves: Vec<(Move, f64)> = if water.is_some() {
        net.pipes
            .iter()
            .map(|x| {
                let ta = x.ambient.map_or(ambient, |v| v.0);
                (pipe_move(net, x, 0.0, props(ta)), ta)
            })
            .collect()
    } else {
        Vec::new()
    };
    for (b, &(f, to, of)) in active.iter().enumerate() {
        let qb = at(&flows, b);
        let (up, down) = if qb >= 0.0 { (f, to) } else { (to, f) };
        let tm = props(f64::midpoint(at(&t, f), at(&t, to)));
        // A gas's density and viscosity at the mean pressure.
        let local = gas.as_ref().map(|g| g.branch(f, to, qb));
        let (rho, mu) = if let Some(g) = local.map(|x| &x.gas) {
            let pm = mean_pressure(at(&pa, f), at(&pa, to));
            let z = g.compressibility(pm);
            (g.density(pm, z), g.viscosity(pm, z))
        } else {
            (fluid.density(tm), fluid.viscosity(tm))
        };
        let dp = at(&p, f) - at(&p, to);
        match of {
            Of::Pipe(i) => {
                let Some(x) = net.pipes.get(i) else { continue };
                let a = area(x.diameter.0);
                let re = 4.0 * qb.abs() / (core::f64::consts::PI * x.diameter.0 * mu);
                let t_in = at(&t, up);
                let mass = qb.abs();
                let t_out = if gas.is_some() {
                    t_in
                } else if mass > 0.0 {
                    let mv = pipe_move(net, x, qb, Kelvin(t_in));
                    if let Some(w) = &water {
                        if let Some(slot) = moves.get_mut(i) {
                            *slot = (mv, t_in);
                        }
                        let (a, b) = w.transfer(i, mv);
                        a * t_in + b
                    } else {
                        mv.ambient + (t_in - mv.ambient) * crate::math::exp(-mv.loss / mass)
                    }
                } else {
                    at(&t, down)
                };
                let heat_loss = if mass > 0.0 && gas.is_none() {
                    mass * (fluid.enthalpy(Kelvin(t_in)) - fluid.enthalpy(Kelvin(t_out)))
                } else {
                    0.0
                };
                summary.heat_loss.0 += heat_loss;
                let v = qb / (rho * a);
                if summary.max_velocity.is_none_or(|(_, m)| v.abs() > m.0) {
                    summary.max_velocity = Some((PipeId(i), MetresPerSecond(v.abs())));
                }
                if let Some(slot) = pipes.get_mut(i) {
                    *slot = Some(PipeResult {
                        mass_flow: KilogramsPerSecond(qb),
                        velocity: MetresPerSecond(v),
                        pressure_drop: Pascals(dp),
                        inlet_temperature: Kelvin(t_in),
                        outlet_temperature: Kelvin(t_out),
                        heat_loss: Watts(heat_loss),
                        reynolds: re,
                        friction_factor: crate::friction::factor(re, x.roughness.0 / x.diameter.0),
                        normal_volume_flow: local.map(|x| CubicMetresPerSecond(qb / x.local.normal_density)),
                    });
                }
            }
            Of::Valve(i) => {
                if let Some(slot) = valves.get_mut(i) {
                    *slot =
                        Some(ValveResult { mass_flow: KilogramsPerSecond(qb), pressure_drop: Pascals(dp) });
                }
            }
            Of::Pump(i) => {
                let power = qb / rho * (-dp);
                summary.pump_power.0 += power;
                if let Some(slot) = pumps.get_mut(i) {
                    *slot = Some(PumpResult {
                        mass_flow: KilogramsPerSecond(qb),
                        lift: Pascals(-dp),
                        power: Watts(power),
                    });
                }
            }
        }
    }
    // Closed valves between supplied junctions.
    for (i, v) in net.valves.iter().enumerate() {
        if v.in_service && !v.open {
            let both = supplied.get(v.from.0).copied().unwrap_or(false)
                && supplied.get(v.to.0).copied().unwrap_or(false);
            if both {
                if let Some(slot) = valves.get_mut(i) {
                    *slot = Some(ValveResult {
                        mass_flow: KilogramsPerSecond(0.0),
                        pressure_drop: Pascals(at(&p, v.from.0) - at(&p, v.to.0)),
                    });
                }
            }
        }
    }
    let mut plants = vec![None; net.plants.len()];
    for (i, pl) in net.plants.iter().enumerate() {
        if !pl.in_service || !supplied.get(pl.outlet.0).copied().unwrap_or(false) {
            continue;
        }
        let m = at(&injection, pl.outlet.0);
        // A circulation plant has no storage or make-up connection (Yan 2022,
        // Introduction to Engineering Thermodynamics, §5.2.2).
        let returned = match pl.control {
            PlantControl::Lift(_) => -at(&injection, pl.inlet.0),
            PlantControl::MassFlow(rate) => rate.0,
        };
        let tolerance = 1e-9 * m.abs().max(returned.abs()).max(1.0);
        if !returned.is_finite()
            || !m.is_finite()
            || (m - returned).abs() > tolerance
            || m.min(returned) < -tolerance
        {
            return Err(Error::Infeasible {
                element: ElementRef::new(Kind::Plant, i, pl.name.as_deref()),
                message: format!("plant returns {returned} kg/s and supplies {m} kg/s, expected equal forward flows"),
                fix: "check return connections, plant controls and external flows, or use a feed for one-way supply".into(),
            });
        }
        let (t_in, t_out) = (at(&t, pl.inlet.0), pl.supply_temperature.0);
        let rho = fluid.density(Kelvin(t_in));
        let (p_in, p_out) = (at(&p, pl.inlet.0), at(&p, pl.outlet.0));
        let heat = m * (fluid.enthalpy(Kelvin(t_out)) - fluid.enthalpy(Kelvin(t_in)));
        let power = m / rho * (p_out - p_in);
        summary.plant_heat.0 += heat;
        summary.pump_power.0 += power;
        if let Some(slot) = plants.get_mut(i) {
            *slot = Some(PlantResult {
                mass_flow: KilogramsPerSecond(m),
                inlet_pressure: Pascals(p_in),
                outlet_pressure: Pascals(p_out),
                inlet_temperature: Kelvin(t_in),
                outlet_temperature: Kelvin(t_out),
                heat: Watts(heat),
                pump_power: Watts(power),
            });
        }
    }
    // Steady boundary enthalpy flux Σ ṁ h (Yan 2022, Introduction to Engineering
    // Thermodynamics, §§5.2.2–3). Withdrawals carry the mixed junction temperature.
    // Opposing fluxes can dwarf their net. Neumaier (1974), Algorithm IV.
    let mut boundary = 0.0_f64;
    let mut correction = 0.0;
    let mut exchange = |j: usize, m: f64, inlet: Option<Kelvin>| {
        if m != 0.0 && supplied.get(j).copied().unwrap_or(false) {
            let local = Kelvin(at(&t, j));
            let temp = if m > 0.0 { inlet.unwrap_or(local) } else { local };
            let flux = m * fluid.enthalpy(temp);
            let sum = boundary + flux;
            correction +=
                if boundary.abs() >= flux.abs() { (boundary - sum) + flux } else { (flux - sum) + boundary };
            boundary = sum;
        }
    };
    if gas.is_none() {
        for src in net.sources.iter().filter(|s| s.in_service) {
            exchange(src.junction.0, src.mass_flow.0, src.temperature);
        }
        for sink in net.sinks.iter().filter(|s| s.in_service) {
            if let SinkDemand::MassFlow(m) = sink.demand {
                exchange(sink.junction.0, -m.0, None);
            }
        }
    }
    let is_supplied = |j: JunctionId| supplied.get(j.0).copied().unwrap_or(false);
    let feeds = net
        .feeds
        .iter()
        .enumerate()
        .map(|(i, f)| {
            (f.in_service && is_supplied(f.junction)).then(|| {
                let m = at(&injection, f.junction.0);
                if gas.is_none() {
                    exchange(f.junction.0, m, f.temperature);
                }
                // A feed takes the gas of its junction.
                let of = gas.as_ref().map(|g| if m < 0.0 { g.junction(f.junction.0) } else { g.feed(i) });
                ExternalFlow::new(m, of.map(|x| &x.local))
            })
        })
        .collect();
    let sinks = net
        .sinks
        .iter()
        .map(|x| {
            (x.in_service && is_supplied(x.junction)).then(|| {
                let of = gas.as_ref().map(|g| (g, &g.junction(x.junction.0).local));
                let m = match (x.demand, of) {
                    (SinkDemand::MassFlow(m), _) => m.0,
                    (SinkDemand::Power(p), Some((g, _))) => customer_flow(g, x.junction.0, p.0),
                    (SinkDemand::Power(_), None) => f64::NAN,
                };
                ExternalFlow::new(m, of.map(|x| x.1))
            })
        })
        .collect();
    let sources = net
        .sources
        .iter()
        .enumerate()
        .map(|(i, x)| {
            (x.in_service && is_supplied(x.junction))
                .then(|| ExternalFlow::new(x.mass_flow.0, gas.as_ref().map(|g| &g.source(i).local)))
        })
        .collect();
    summary.boundary_heat = gas.is_none().then_some(Watts(boundary + correction));
    let mut consumers = vec![None; net.consumers.len()];
    for (i, c) in net.consumers.iter().enumerate() {
        let both = supplied.get(c.inlet.0).copied().unwrap_or(false)
            && supplied.get(c.outlet.0).copied().unwrap_or(false);
        if !c.in_service || !both {
            continue;
        }
        let m = at(&cflow, i);
        let t_in = at(&t, c.inlet.0);
        let (a, b) = passes(c, m, t_in);
        let t_out = if m > 0.0 { a * t_in + b } else { t_in };
        let heat =
            if m > 0.0 { m * (fluid.enthalpy(Kelvin(t_in)) - fluid.enthalpy(Kelvin(t_out))) } else { 0.0 };
        let too_cold = range.map_or_else(|| !fluid.valid_at(Kelvin(t_out)), |(lo, _)| t_out < lo.0);
        if m > 0.0 && too_cold {
            return Err(Error::Infeasible {
                element: ElementRef::new(Kind::Consumer, i, c.name.as_deref()),
                message: format!(
                    "its return temperature would be {:.2} °C, below {}",
                    t_out - 273.15,
                    if range.is_some() { "freezing" } else { "the fluid's range" }
                ),
                fix: "raise its mass flow or lower its heat demand".into(),
            });
        }
        let dp = at(&p, c.inlet.0) - at(&p, c.outlet.0);
        summary.consumer_heat.0 += heat;
        // Round-off aside, only a time step leaves a demand unmet.
        if stepping && consumer_flows(c) && c.demand.0 - heat > 1e-6 * c.demand.0 {
            summary.unmet_heat.0 += c.demand.0 - heat;
        }
        if m > 0.0 && summary.worst_consumer.is_none_or(|(_, w)| dp < w.0) {
            summary.worst_consumer = Some((ConsumerId(i), Pascals(dp)));
        }
        if let Some(slot) = consumers.get_mut(i) {
            *slot = Some(ConsumerResult {
                mass_flow: KilogramsPerSecond(m),
                inlet_temperature: Kelvin(t_in),
                outlet_temperature: Kelvin(t_out),
                differential_pressure: Pascals(dp),
                heat: Watts(heat),
            });
        }
    }
    for (j, r) in junctions.iter().enumerate() {
        if let Some(r) = r {
            if summary.min_pressure.is_none_or(|(_, m)| r.pressure.0 < m.0) {
                summary.min_pressure = Some((JunctionId(j), r.pressure));
            }
        }
    }

    if summary.heat_residual().is_some_and(|r| !r.0.is_finite()) {
        return Err(singular("the heat balance is not finite", "check mass flows and fluid properties"));
    }
    // The water moves on. A pipe loses what enters it, less what leaves it and what stays.
    if let Some(w) = water {
        let h = |t: f64| fluid.enthalpy(props(t));
        for (i, &(mv, t_in)) in moves.iter().enumerate() {
            let stored = w.advance(i, mv, t_in, &h) / w.dt();
            summary.stored_heat.0 += stored;
            summary.heat_loss.0 -= stored;
            if let Some(r) = pipes.get_mut(i).and_then(Option::as_mut) {
                r.heat_loss.0 -= stored;
            }
        }
    }
    let mixes = gas.as_ref().is_some_and(Blend::mixes);
    let (gases, gas_at) = gas.as_ref().map(Blend::results).unwrap_or_default();
    let is_gas = gas.is_some();
    let shares = gas.map(Blend::shares).unwrap_or_default();
    let end = Start { branches, q, t, pa, shares, systems: Some(systems) };
    Ok((
        Solution {
            network: net.clone(),
            junctions,
            pipes,
            valves,
            pumps,
            plants,
            feeds,
            sinks,
            sources,
            gases,
            gas_at,
            consumers,
            summary,
            report: Report {
                version: env!("CARGO_PKG_VERSION"),
                method: if mixes {
                    "global gradient algorithm on squared pressures with exact line search; linear mixing system; fixed-point coupling of gas mixtures, compressibility and mean pressures"
                } else if is_gas {
                    "global gradient algorithm on squared pressures with exact line search; fixed-point coupling of compressibility and mean pressures"
                } else {
                    "global gradient algorithm with exact line search; linear temperature system; fixed-point coupling"
                },
                pressure_tolerance: options.pressure_tolerance.0,
                temperature_tolerance: if is_gas { f64::NAN } else { options.temperature_tolerance.0 },
                coupling_iterations: coupling,
                hydraulic_iterations,
                residuals,
                coupling_changes: changes,
            },
        },
        end,
    ))
}

/// The network at the temperatures `t`, which bring about the temperatures `reached`.
struct Point<'a> {
    net: &'a Network,
    active: &'a [(usize, usize, Of)],
    edges: &'a [Edge],
    outcome: &'a hydraulic::Outcome,
    q: &'a [f64],
    consumers: &'a [f64],
    t: &'a [f64],
    reached: &'a [f64],
    /// One per branch, then one per consumer that draws.
    transfers: &'a [Transfer],
    /// The first `entering` follow the flows, the others are traces of standing water.
    inflows: &'a [(usize, f64, f64)],
    entering: usize,
}

impl<'a> Point<'a> {
    /// How `reached` answers to `t`. `balance` is the pressure balance of a branch at a mean
    /// temperature, `wants` the draw of a consumer at its supply temperature.
    fn tangent(
        &self,
        hsys: &'a hydraulic::System,
        tsys: &'a thermal::System,
        heat: crate::linalg::Factor,
        wants: &dyn Fn(&crate::model::Consumer, f64) -> f64,
        props: &dyn Fn(f64) -> Kelvin,
        balance: &dyn Fn(usize, f64) -> f64,
    ) -> Option<Tangent<'a>> {
        // Laws and draws by central differences over 0.1 K: they are smooth in the temperature.
        let slope = |f: &dyn Fn(f64) -> f64, t: f64| (f(t + 0.05) - f(t - 0.05)) / 0.1;
        let mut enters = vec![0.0; self.t.len()];
        for x in self.transfers {
            add(&mut enters, x.down, x.mass);
        }
        for &(j, m, _) in self.inflows {
            add(&mut enters, j, m);
        }
        // Kelvin at `j` per kg/s more of water that arrives with `t`, itself `warms` by it.
        let gain = |j: usize, t: f64, warms: f64| match at(&enters, j) {
            m if m > 0.0 => (t - at(self.reached, j) + warms) / m,
            _ => 0.0,
        };
        let arrives = |x: &Transfer| x.a * at(self.reached, x.up) + x.b;
        let mut arrivals = Vec::with_capacity(self.active.len());
        let mut drive = Vec::with_capacity(self.active.len());
        for (b, (x, &(f, to, of))) in self.transfers.iter().zip(self.active).enumerate() {
            drive.push(slope(&|t| balance(b, t), f64::midpoint(at(self.t, f), at(self.t, to))));
            if x.mass <= 0.0 {
                continue;
            }
            // T_out = T_a + (T_in − T_a)·exp(−loss/ṁ): ṁ·dT_out/dṁ = (T_out − T_a)·loss/ṁ.
            let warms = match of {
                Of::Pipe(i) => self.net.pipes.get(i).map_or(0.0, |p| {
                    let mv = pipe_move(self.net, p, x.mass, props(at(self.t, x.up)));
                    (arrives(x) - mv.ambient) * mv.loss / x.mass
                }),
                _ => 0.0,
            };
            let along = 1.0_f64.copysign(at(self.q, b));
            arrivals.push(Arrival { branch: b, along, down: x.down, gain: gain(x.down, arrives(x), warms) });
        }
        let drawing = self.net.consumers.iter().zip(self.consumers).filter(|(_, m)| **m > 0.0);
        let draws = drawing.zip(self.transfers.iter().skip(self.active.len())).map(|((c, _), x)| Draw {
            inlet: x.up,
            outlet: x.down,
            slope: slope(&|t| wants(c, t), at(self.t, x.up)),
            gain: gain(x.down, arrives(x), 0.0),
        });
        Some(Tangent {
            ends: self.active.iter().map(|&(f, to, _)| (f, to)).collect(),
            flows: hydraulic::Response::new(hsys, self.edges, self.outcome)?,
            heat,
            rows: tsys,
            drive,
            draws: draws.collect(),
            arrivals,
            entries: self.inflows.iter().take(self.entering).map(|&(j, _, t)| (j, gain(j, t, 0.0))).collect(),
        })
    }
}

/// Estimate the distance to the fixed point from the last two changes. For contraction ratio
/// r = change / previous, it is at most change · r / (1 − r) (the a posteriori estimate of the
/// Banach fixed-point theorem, Kreyszig, E. (1978), Introductory Functional Analysis with
/// Applications, Wiley, Theorem 5.1-2). The observed ratio is an estimate, not a proof of contraction.
fn fixed_point_distance(change: f64, previous: Option<f64>) -> f64 {
    match previous {
        Some(previous) if change < previous => {
            let r = change / previous;
            change.max(change * r / (1.0 - r))
        }
        _ => change,
    }
}

/// The mean pressure of isothermal flow between absolute pressures `a` and `b`,
/// `⅔·(a + b − a·b/(a + b))` (Menon 2005, ch. 2).
fn mean_pressure(a: f64, b: f64) -> f64 {
    2.0 / 3.0 * (a + b - a * b / (a + b))
}

/// The mean pressure `p` of an element at which the gas has no compressibility factor.
fn no_gas(fluid: &crate::fluid::Fluid, element: ElementRef, p: f64, z: f64) -> Error {
    let bar = p / 1e5;
    if fluid.max_pressure().is_some() {
        return Error::Infeasible {
            element,
            message: format!("the {} would condense at its mean pressure of {bar:.3} bar", fluid.name()),
            fix: "lower the feed pressures or check the composition".into(),
        };
    }
    Error::Infeasible {
        element,
        message: format!(
            "the K number of the {} would be {z:.4} at its mean pressure {bar:.3} bar",
            fluid.name()
        ),
        fix: "check the gas's K number and the feed pressures".into(),
    }
}

/// Sink `i` needs power, and the gas that reaches it has none.
fn does_not_burn(net: &Network, i: usize) -> Error {
    Error::Infeasible {
        element: ElementRef::new(Kind::Sink, i, net.sinks.get(i).and_then(|x| x.name.as_deref())),
        message: "it needs power, and the gas reaching it does not burn".into(),
        fix: "check the compositions, or give the sink's mass flow".into(),
    }
}

const BOILS: &str = "the water would boil";

/// Whether a solve failed because its water is too hot for its pressure.
pub(crate) fn boils(e: &Error) -> bool {
    matches!(e, Error::Infeasible { message, .. } if message.starts_with(BOILS))
}

/// A junction whose absolute pressure `absolute` (Pa) is at or below vacuum.
fn below_vacuum(net: &Network, j: usize, absolute: f64) -> Error {
    Error::Infeasible {
        element: junction_ref(net, j),
        message: format!("the absolute pressure would be {:.3} bar, below vacuum", absolute / 1e5),
        fix: "raise the supply pressure or lift, enlarge the pipes or reduce the demand".into(),
    }
}

/// The first flowing consumer returning at a fixed temperature whose supply is not above it.
fn starved(net: &Network, t: &[f64], stepping: bool) -> Option<Error> {
    net.consumers.iter().enumerate().find_map(|(i, c)| match c.control {
        ConsumerControl::ReturnTemperature(tr)
            if consumer_flows(c) && !(stepping && c.max_flow.is_some()) =>
        {
            let t_in = at(t, c.inlet.0);
            (t_in - tr.0 <= 1e-3).then(|| return_too_high(net, i, t_in, tr.0, stepping))
        }
        _ => None,
    })
}

fn return_too_high(net: &Network, i: usize, t_in: f64, t_return: f64, stepping: bool) -> Error {
    let c = net.consumers.get(i);
    Error::Infeasible {
        element: ElementRef::new(Kind::Consumer, i, c.and_then(|c| c.name.as_deref())),
        message: format!(
            "the supply temperature reaching it, {:.2} °C, is not above its return temperature {:.2} °C",
            t_in - 273.15,
            t_return - 273.15
        ),
        fix: if stepping {
            "give it a maximum flow, which it draws until warm water arrives".into()
        } else {
            "raise the supply temperature, insulate the pipes to it, or lower its return temperature".into()
        },
    }
}

/// The law of a branch through which a fluid of density `rho` and viscosity `mu` flows.
fn law(net: &Network, of: Of, rho: f64, mu: f64) -> Law {
    match of {
        Of::Pipe(i) => {
            let (d, l, k, zeta) = net.pipes.get(i).map_or((1.0, 1.0, 0.0, 0.0), |x| {
                (x.diameter.0, x.length.0, x.roughness.0, x.loss_coefficient)
            });
            let a = area(d);
            Law::Pipe {
                c1: mu * l / (2.0 * rho * d * d * a),
                kappa: 4.0 / (core::f64::consts::PI * d * mu),
                rel: k / d,
                c2: zeta / (2.0 * rho * a * a),
            }
        }
        Of::Valve(i) => {
            let (d, zeta) = net.valves.get(i).map_or((1.0, 0.0), |x| (x.diameter.0, x.loss_coefficient));
            let a = area(d);
            Law::Valve { c2: zeta / (2.0 * rho * a * a) }
        }
        Of::Pump(i) => {
            let none = crate::model::PumpCurve::coefficients(0.0, 0.0, 0.0);
            Law::Pump { curve: net.pumps.get(i).map_or(none, |x| x.curve), rho }
        }
    }
}

fn area(d: f64) -> f64 {
    core::f64::consts::PI * d * d / 4.0
}

/// A volume flow on the falling part of a pump curve to start from.
fn start_flow(curve: &crate::model::PumpCurve) -> f64 {
    // Where the lift has fallen to half, if the curve gets there; else a small flow.
    let (a0, a1, a2) = (curve.a0, curve.a1, curve.a2);
    let half = 0.5 * a0;
    let v = if a2 < 0.0 {
        let disc = a1 * a1 + 4.0 * a2 * half;
        if disc >= 0.0 { (-a1 - disc.sqrt()) / (2.0 * a2) } else { f64::NAN }
    } else if a1 < 0.0 {
        -half / a1
    } else {
        f64::NAN
    };
    if v.is_finite() && v > 0.0 { v } else { 0.01 }
}
