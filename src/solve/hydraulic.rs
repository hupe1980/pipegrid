//! Pressures and mass flows: the Global Gradient Algorithm with an exact line search.
//!
//! Unknowns are the mass flow `q_b` of every branch (pipe, open valve, pump) and the pressure
//! `p_n` of every junction without a fixed pressure. Each branch obeys
//! `R_b(q_b) + c_b = p_from − p_to` (friction or pump law `R_b`, elevation term
//! `c_b = ρ·g·(z_to − z_from)`), each junction the mass balance `Eᵀq = s`. Newton's method on
//! that system, with the flows eliminated, needs one sparse symmetric positive definite solve
//! per iteration with the matrix `Eᵀ F⁻¹ E`, `F = diag(dR/dq)` (Todini, E. & Pilati, S.
//! (1988), "A gradient algorithm for the analysis of pipe networks", in Coulbeck & Orr (eds.),
//! Computer Applications in Water Supply, Vol. 1, pp. 1–20; Todini, E. & Rossman, L.A. (2013),
//! "Unified framework for deriving simultaneous equation algorithms for water distribution
//! networks", J. Hydraul. Eng. 139(5):511–526, doi:10.1061/(ASCE)HY.1943-7900.0000703).
//!
//! After the first step every iterate is mass-balanced, and the solution minimises the
//! convex content `C(q) = Σ_b ∫R_b + Σ_b (c_b − (E_f p_f)_b)·q_b` over balanced flows (Collins,
//! M., Cooper, L., Helgason, R., Kennington, J. & `LeBlanc`, L. (1978), "Solving the pipe
//! network analysis problem using optimization techniques", Management Science
//! 24(7):747–760, doi:10.1287/mnsc.24.7.747). Along the Newton direction `d` its derivative
//! `φ'(α) = Σ_b (R_b(q+αd) + c_b − (E_f p_f)_b)·d_b` is increasing, negative at 0; the step is
//! the full one when `φ'(1) ≤ 0`, else the root of `φ'` in (0, 1). Every step descends, so no
//! damping factor has to be chosen (in the spirit of Elhay, S., Piller, O., Deuerlein, J. &
//! Simpson, A.R. (2016), J. Water Resour. Plann. Manage. 142(2):04015047,
//! doi:10.1061/(ASCE)WR.1943-5452.0000578).
//!
//! A step that left little of the residual is repeated with the same factors (`CONTRACTS`).
//!
//! Three details control floating-point error:
//! - Branches without resistance (open valves without loss, zero-length pipes) have `F = 0`
//!   and cannot enter `Eᵀ F⁻¹ E`; their junctions are contracted into one pressure (see
//!   [`System`]). A small `F` elsewhere is floored at 10⁻⁹ of the largest.
//! - The linear system is solved for the pressure correction, with the right-hand side
//!   `s − Eᵀq + Eᵀ F⁻¹ (R + k − ΔP)`, which vanishes at the solution: on stiff branches the
//!   absolute form `Eᵀ F⁻¹ (R + k)` would cancel large terms.
//! - Convergence is judged in pressure: the largest branch residual and the largest pressure
//!   correction a junction's remaining mass imbalance calls for, `|imbalance| / (Eᵀ F⁻¹ E)_jj`,
//!   must both be within the tolerance. A junction behind a stiff branch cannot balance its
//!   mass more finely than its pressure resolves.

use crate::friction;
use crate::linalg::{Cholesky, Symmetric};
use crate::model::PumpCurve;

/// A start whose flows miss the balance of every junction by less than this share of them counts as
/// balanced: round-off.
const BALANCED: f64 = 1e-12;

/// The law of one branch, with its fluid properties fixed for one hydraulic solve.
#[derive(Clone, Debug)]
pub(crate) enum Law {
    /// `R = c1·φ(κ|q|)·q + c2·q|q|`.
    Pipe { c1: f64, kappa: f64, rel: f64, c2: f64 },
    /// `R = c2·q|q|`.
    Valve { c2: f64 },
    /// `R = −lift(q/ρ)`.
    Pump { curve: PumpCurve, rho: f64 },
    /// `R = c·q|q|^(n−1) + c2·q|q|`, linear below the flow `small`: a power law has no slope
    /// at zero flow (Elhay & Simpson 2011).
    Power { c: f64, n: f64, c2: f64, small: f64 },
    /// `R = −h0 + r·q^n` for a pump, `q ≥ 0`; below zero flow it goes on with its slope at the
    /// flow `small`.
    Lift { h0: f64, r: f64, n: f64, small: f64 },
    /// `R = −k/q` for a pump of constant power; below the flow `small` by its tangent there.
    ConstantPower { k: f64, small: f64 },
    /// `R = −lift(q)` through points of rising flow and falling lift, straight in between and
    /// beyond.
    Points(std::sync::Arc<[(f64, f64)]>),
    /// `R = max(least, c2·q|q|) + c·q`: a pressure drop of its own, whatever the flow.
    Drop { least: f64, c2: f64, c: f64 },
}

/// The slope against a one-way branch while its direction is being decided, Pa per kg/s.
const CLOSED: f64 = 1e9;
/// How far the law rises beyond a bound of a flow over a flow as large as the bound, Pa: 10 bar
/// pass it by 1e-6 of it, and round-off stays below 1 mPa.
const WALL: f64 = 1e12;

impl Law {
    /// `R(q)` and `dR/dq`.
    pub(crate) fn eval(&self, q: f64) -> (f64, f64) {
        match *self {
            Law::Pipe { c1, kappa, rel, c2 } => {
                PipeLaw { c1, kappa, c2 }.eval(q, friction::phi(kappa * q.abs(), rel))
            }
            Law::Valve { c2 } => (c2 * q * q.abs(), 2.0 * c2 * q.abs()),
            Law::Pump { curve, rho } => {
                let (lift, slope) = curve.lift(q / rho);
                (-lift, -slope / rho)
            }
            Law::Power { c, n, c2, small } => {
                PowerLaw { c, n, c2, small }.eval(q, crate::math::power(q.abs().max(small), n - 1.0))
            }
            Law::Lift { h0, r, n, small } => {
                let slope = r * crate::math::power(q.max(small), n - 1.0);
                (-h0 + slope * q, if q > small { n * slope } else { slope })
            }
            Law::ConstantPower { k, small } => {
                let x = q.max(small);
                let slope = k / (x * x);
                (-k / x + slope * (q - x), slope)
            }
            Law::Points(ref points) => {
                let i = points.partition_point(|x| x.0 <= q).clamp(1, points.len().max(2) - 1);
                match (points.get(i - 1), points.get(i)) {
                    (Some(a), Some(b)) => {
                        let slope = (a.1 - b.1) / (b.0 - a.0);
                        (-a.1 + slope * (q - a.0), slope)
                    }
                    _ => (f64::NAN, f64::NAN),
                }
            }
            Law::Drop { least, c2, c } => {
                let own = c2 * q * q.abs();
                if own > least { (own + c * q, 2.0 * c2 * q + c) } else { (least + c * q, c) }
            }
        }
    }
}

/// A [`Law::Pipe`].
#[derive(Clone, Copy)]
struct PipeLaw {
    c1: f64,
    kappa: f64,
    c2: f64,
}

impl PipeLaw {
    /// `R(q)` and `dR/dq` with `φ` and `dφ/dRe` at the Reynolds number `κ·|q|`.
    #[inline]
    fn eval(self, q: f64, (phi, dphi): (f64, f64)) -> (f64, f64) {
        let PipeLaw { c1, kappa, c2 } = self;
        (c1 * phi * q + c2 * q * q.abs(), c1 * (phi + kappa * q.abs() * dphi) + 2.0 * c2 * q.abs())
    }
}

/// A [`Law::Power`].
#[derive(Clone, Copy)]
struct PowerLaw {
    c: f64,
    n: f64,
    c2: f64,
    small: f64,
}

impl PowerLaw {
    /// `R(q)` and `dR/dq` with `power` = `max(|q|, small)^(n−1)`.
    #[inline]
    fn eval(self, q: f64, power: f64) -> (f64, f64) {
        let PowerLaw { c, n, c2, small } = self;
        let x = q.abs();
        let slope = c * power;
        let rising = if x > small { n * slope } else { slope };
        (slope * q + c2 * q * x, rising + 2.0 * c2 * x)
    }
}

/// The laws of all branches, those of pipes side by side: their friction factors and powers are
/// computed several at a time.
struct Laws<'a> {
    edges: &'a [Edge],
    /// The branches with a law of their own.
    others: Vec<usize>,
    powers: Vec<(usize, PowerLaw)>,
    exponents: Vec<f64>,
    pipes: Vec<(usize, PipeLaw)>,
    rough: Vec<f64>,
    x: Vec<f64>,
    slopes: Vec<f64>,
}

impl<'a> Laws<'a> {
    fn new(edges: &'a [Edge], ideal: &[bool]) -> Laws<'a> {
        let (mut others, mut powers, mut pipes, mut rough) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for (b, (e, _)) in edges.iter().zip(ideal).enumerate().filter(|(_, (_, ideal))| !**ideal) {
            match e.law {
                _ if e.bounds.is_some() || e.column.is_some() => others.push(b),
                Law::Pipe { c1, kappa, rel, c2 } => {
                    pipes.push((b, PipeLaw { c1, kappa, c2 }));
                    rough.push(rel);
                }
                Law::Power { c, n, c2, small } => {
                    powers.push((b, PowerLaw { c, n, c2, small }));
                }
                _ => others.push(b),
            }
        }
        let exponents = powers.iter().map(|(_, law)| law.n - 1.0).collect();
        let slopes = vec![0.0; pipes.len()];
        Laws { edges, others, powers, exponents, pipes, rough, x: Vec::new(), slopes }
    }

    /// `(R, dR/dq)` of every branch at the flow `q` gives it.
    fn eval(&mut self, out: &mut [(f64, f64)], q: impl Fn(usize) -> f64) {
        self.x.clear();
        self.x.extend(self.powers.iter().map(|&(b, law)| q(b).abs().max(law.small)));
        crate::math::powers(&mut self.x, &self.exponents);
        for (&(b, law), power) in self.powers.iter().zip(&self.x) {
            if let Some(slot) = out.get_mut(b) {
                *slot = law.eval(q(b), *power);
            }
        }
        self.x.clear();
        self.x.extend(self.pipes.iter().map(|&(b, law)| law.kappa * q(b).abs()));
        friction::phis(&mut self.x, &self.rough, &mut self.slopes);
        for ((&(b, law), phi), slope) in self.pipes.iter().zip(&self.x).zip(&self.slopes) {
            if let Some(slot) = out.get_mut(b) {
                *slot = law.eval(q(b), (*phi, *slope));
            }
        }
        for &b in &self.others {
            if let (Some(slot), Some(e)) = (out.get_mut(b), self.edges.get(b)) {
                *slot = e.eval(q(b));
            }
        }
    }
}

/// One branch as the solver sees it.
#[derive(Clone, Debug)]
pub(crate) struct Edge {
    pub from: usize,
    pub to: usize,
    /// Elevation term `ρ·g·(z_to − z_from)` in Pa.
    pub c: f64,
    pub law: Law,
    pub column: Option<Column>,
    pub bounds: Option<Bounds>,
}

/// The flows a branch lets pass. Beyond them its law is very steep, not infinite: it still
/// increases, so the content stays convex and which branches are at a bound is part of its one
/// minimum (Piller, O., Elhay, S., Deuerlein, J. & Simpson, A.R. (2020), J. Water Resour. Plann.
/// Manage. 146(4):04020009, doi:10.1061/(ASCE)WR.1943-5452.0001160).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Bounds {
    pub least: f64,
    pub most: f64,
    steep: f64,
}

impl Bounds {
    /// One direction only, `way` 1 or −1, while it is being decided which branches close.
    pub(crate) fn one_way(way: f64) -> Bounds {
        let (least, most) = if way > 0.0 { (0.0, f64::INFINITY) } else { (f64::NEG_INFINITY, 0.0) };
        Bounds { least, most, steep: CLOSED }
    }

    /// Flows from `least` to `most`, kept to about 1e-6 of `scale`.
    pub(crate) fn between(least: f64, most: f64, scale: f64) -> Bounds {
        Bounds { least, most, steep: WALL / scale }
    }
}

impl Edge {
    /// `R(q)` and `dR/dq`, with the column's part.
    fn eval(&self, q: f64) -> (f64, f64) {
        if let Some(b) = self.bounds.filter(|_| self.beyond(q)) {
            let bound = if q < b.least { b.least } else { b.most };
            return (self.law.eval(bound).0 + b.steep * (q - bound), b.steep);
        }
        let (r, slope) = self.law.eval(q);
        match self.column {
            Some(Column { half, band }) if q.abs() < band => (r + half * q / band, slope + half / band),
            Some(Column { half, .. }) => (r + half.copysign(q), slope),
            None => (r, slope),
        }
    }

    fn beyond(&self, q: f64) -> bool {
        self.bounds.is_some_and(|b| q < b.least || q > b.most)
    }
}

/// The part of the elevation term that depends on the flow direction, where a pipe up or down a
/// hill lies between two gases and holds the one that enters: `±half` (> 0), in between while
/// the pipe almost stands still, below a flow of `band`. It increases with the flow, so the
/// solution stays the minimum of a convex content.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Column {
    pub half: f64,
    pub band: f64,
}

/// No position in the matrix.
const NONE: u32 = u32::MAX;

/// The fixed structure of a hydraulic system.
///
/// Branches without resistance (open valves and zero-length pipes without a loss
/// coefficient) cannot enter `Eᵀ F⁻¹ E`: their `F` is zero. Their junctions are contracted into
/// one cluster that shares one pressure, offset by the elevation terms along the cluster's
/// spanning tree; their flows follow from the mass balance of the tree, leaves first. A loop of
/// such branches carries no circulation (its chords carry zero flow): any circulation would do.
pub(crate) struct System {
    /// Junction → cluster.
    cluster: Vec<usize>,
    /// Cluster → unknown index (`None`: fixed pressure or not supplied).
    unknown: Vec<Option<usize>>,
    /// Cluster → whether its pressure is fixed, held at the cluster's root junction.
    fixed: Vec<bool>,
    /// Cluster → root junction.
    root: Vec<usize>,
    /// Branch → no resistance.
    pub(crate) ideal: Vec<bool>,
    /// Ideal branches of the spanning trees, breadth first: (branch, the end farther from the root).
    tree: Vec<(usize, usize)>,
    pattern: Symmetric,
    entries: usize,
    /// Per branch: the positions of its entries, both diagonals (the unknowns of its ends) and the
    /// one between them; [`NONE`] where there is none.
    slots: Vec<[u32; 3]>,
}

/// Why a hydraulic system cannot be set up.
pub(crate) enum Build {
    /// Two fixed pressures joined by branches without resistance.
    TwoFixed(usize, usize),
    /// The sparsity analysis failed.
    Singular,
}

impl System {
    /// `edges` are the branches' (from, to) junctions, `ideal` marks branches without
    /// resistance, `fixed` the junctions of fixed pressure and `supplied` the ones to solve.
    pub(crate) fn new(
        edges: &[(usize, usize)],
        ideal: Vec<bool>,
        fixed: &[bool],
        supplied: &[bool],
    ) -> Result<System, Build> {
        let nj = fixed.len();
        // Components of the ideal branches; their root: the fixed junction, else the first.
        let mut parent: Vec<usize> = (0..nj).collect();
        for (&(f, t), _) in edges.iter().zip(&ideal).filter(|(_, i)| **i) {
            let (a, b) = (super::find(&mut parent, f), super::find(&mut parent, t));
            if a != b {
                let (lo, hi) = (a.min(b), a.max(b));
                set_index(&mut parent, hi, lo);
            }
        }
        let comp: Vec<usize> = (0..nj).map(|j| super::find(&mut parent, j)).collect();
        let mut root_of: Vec<Option<usize>> = vec![None; nj];
        for j in 0..nj {
            let c = comp.get(j).copied().unwrap_or(j);
            if fixed.get(j).copied().unwrap_or(false) {
                match root_of.get(c).copied().flatten() {
                    Some(r) if fixed.get(r).copied().unwrap_or(false) => {
                        return Err(Build::TwoFixed(r, j));
                    }
                    _ => set_index(&mut root_of, c, Some(j)),
                }
            } else if root_of.get(c).copied().flatten().is_none() {
                set_index(&mut root_of, c, Some(j));
            }
        }
        // Dense cluster ids in junction order.
        let mut id: Vec<Option<usize>> = vec![None; nj];
        let mut root = Vec::new();
        let mut cluster = vec![0; nj];
        for j in 0..nj {
            let c = comp.get(j).copied().unwrap_or(j);
            let k = if let Some(k) = id.get(c).copied().flatten() {
                k
            } else {
                set_index(&mut id, c, Some(root.len()));
                root.push(root_of.get(c).copied().flatten().unwrap_or(j));
                root.len() - 1
            };
            set_index(&mut cluster, j, k);
        }
        // Spanning trees, breadth first from each root.
        let mut adjacent: Vec<Vec<usize>> = vec![Vec::new(); nj];
        for (b, (&(f, t), _)) in edges.iter().zip(&ideal).enumerate().filter(|(_, (_, i))| **i) {
            if let Some(a) = adjacent.get_mut(f) {
                a.push(b);
            }
            if let Some(a) = adjacent.get_mut(t) {
                a.push(b);
            }
        }
        let mut seen = vec![false; nj];
        let mut tree = Vec::new();
        for &r in &root {
            set_index(&mut seen, r, true);
            let mut queue = std::collections::VecDeque::from([r]);
            while let Some(u) = queue.pop_front() {
                for &b in adjacent.get(u).map_or(&[][..], Vec::as_slice) {
                    let (f, t) = edges.get(b).copied().unwrap_or((u, u));
                    let v = if f == u { t } else { f };
                    if !seen.get(v).copied().unwrap_or(true) {
                        set_index(&mut seen, v, true);
                        tree.push((b, v));
                        queue.push_back(v);
                    }
                }
            }
        }
        // Unknowns: supplied clusters without a fixed pressure.
        let mut fixed_c = Vec::with_capacity(root.len());
        let mut unknown = Vec::with_capacity(root.len());
        let mut n_unknown = 0;
        for &r in &root {
            let fx = fixed.get(r).copied().unwrap_or(false);
            fixed_c.push(fx);
            if !fx && supplied.get(r).copied().unwrap_or(false) {
                unknown.push(Some(n_unknown));
                n_unknown += 1;
            } else {
                unknown.push(None);
            }
        }
        let mut entries: Vec<(usize, usize)> = (0..n_unknown).map(|i| (i, i)).collect();
        let mut slots = Vec::with_capacity(edges.len());
        for (&(f, t), &is_ideal) in edges.iter().zip(&ideal) {
            let (cf, ct) = (cluster.get(f).copied().unwrap_or(0), cluster.get(t).copied().unwrap_or(0));
            if is_ideal || cf == ct {
                slots.push([NONE; 3]);
                continue;
            }
            let uf = unknown.get(cf).copied().flatten();
            let ut = unknown.get(ct).copied().flatten();
            let slot = |u: Option<usize>| u.map_or(NONE, |i| i as u32);
            let mut s = [slot(uf), slot(ut), NONE];
            if let (Some(a), Some(b)) = (uf, ut) {
                s[2] = entries.len() as u32;
                entries.push((a, b));
            }
            slots.push(s);
        }
        let pattern = Symmetric::new(n_unknown, &entries).map_err(|_| Build::Singular)?;
        Ok(System {
            cluster,
            unknown,
            fixed: fixed_c,
            root,
            ideal,
            tree,
            pattern,
            entries: entries.len(),
            slots,
        })
    }
}

/// Settings of one hydraulic solve.
pub(crate) struct Settings {
    /// Largest branch residual and largest pressure correction a mass imbalance calls for, Pa.
    pub tolerance: f64,
    pub max_iterations: u32,
}

/// The outcome of a hydraulic solve.
pub(crate) struct Outcome {
    pub iterations: u32,
    /// Largest branch residual per iteration, Pa.
    pub residuals: Vec<f64>,
    /// The factors of the last matrix `Eᵀ F⁻¹ E`, none without unknowns, and its slopes `F`.
    factor: Option<Cholesky>,
    slopes: Vec<f64>,
}

/// How the pressures at `nodes` answer to a loss added to one branch, whatever its flow: `dp/dc_b`
/// by rows, for each of `branches`, by the linear system of the last iteration.
pub(crate) fn responses(sys: &System, at: &Outcome, nodes: &[usize], branches: &[usize]) -> Vec<Vec<f64>> {
    let Some(factor) = &at.factor else { return vec![vec![0.0; branches.len()]; nodes.len()] };
    let unknown = |j: &usize| {
        let c = sys.cluster.get(*j).copied()?;
        sys.unknown.get(c).copied().flatten()
    };
    let nodes: Vec<[(u32, f64); 2]> =
        nodes.iter().map(|j| [(unknown(j).map_or(NONE, |u| u as u32), 1.0), (NONE, 0.0)]).collect();
    let pushes: Vec<[(u32, f64); 2]> = (branches.iter())
        .map(|&b| {
            let [from, to, _] = sys.slots.get(b).copied().unwrap_or([NONE; 3]);
            let g = 1.0 / get(&at.slopes, b);
            [(from, g), (to, -g)]
        })
        .collect();
    sys.pattern.between(factor, &nodes, &pushes)
}

/// The answer of the flows to small changes, linearised at the last iteration of a solve.
pub(crate) struct Response<'a> {
    sys: &'a System,
    edges: &'a [Edge],
    slopes: &'a [f64],
    factor: Option<&'a Cholesky>,
}

impl<'a> Response<'a> {
    pub(crate) fn new(sys: &'a System, edges: &'a [Edge], at: &'a Outcome) -> Response<'a> {
        Response { sys, edges, slopes: &at.slopes, factor: at.factor.as_ref() }
    }

    /// The change of every branch's flow when `pushes` (Pa) are added to the branches' pressure
    /// balances and `s` (kg/s) to the injections, fixed pressures kept: `F·dq + push = E·dp`,
    /// `Eᵀdq = s`.
    pub(crate) fn flows(&self, pushes: &[f64], s: &[f64]) -> Vec<f64> {
        let sys = self.sys;
        let cl = |j: usize| sys.cluster.get(j).copied().unwrap_or(0);
        // Along a branch without resistance the pressure follows its push.
        let mut off = vec![0.0; s.len()];
        for &(b, v) in &sys.tree {
            if let Some(e) = self.edges.get(b) {
                let (u, sign) = if e.to == v { (e.from, 1.0) } else { (e.to, -1.0) };
                let x = get(&off, u) + sign * get(pushes, b);
                set(&mut off, v, x);
            }
        }
        let k: Vec<f64> = (self.edges.iter().zip(pushes))
            .map(|(e, push)| push + get(&off, e.from) - get(&off, e.to))
            .collect();
        let mut x = vec![0.0; sys.unknown.iter().flatten().count()];
        for (j, v) in s.iter().enumerate() {
            if let Some(u) = sys.unknown.get(cl(j)).copied().flatten() {
                add(&mut x, u, *v);
            }
        }
        let live = |b: usize| !sys.ideal.get(b).copied().unwrap_or(true);
        for (b, slots) in sys.slots.iter().enumerate().filter(|(b, _)| live(*b)) {
            let g = get(&k, b) / get(self.slopes, b);
            add(&mut x, slots[0] as usize, g);
            add(&mut x, slots[1] as usize, -g);
        }
        if let Some(factor) = self.factor {
            factor.solve_vec(&sys.pattern, &mut x);
        }
        let mut dq: Vec<f64> = (sys.slots.iter().enumerate())
            .map(|(b, slots)| {
                let p = |u: u32| get(&x, u as usize);
                if live(b) { (p(slots[0]) - p(slots[1]) - get(&k, b)) / get(self.slopes, b) } else { 0.0 }
            })
            .collect();
        tree_flows(sys, self.edges, s, &mut dq);
        dq
    }
}

/// Why a hydraulic solve stopped without converging.
pub(crate) enum Failure {
    /// Out of iterations: the last residual and the branch it is largest at.
    NotConverged { iterations: u32, residual: f64, worst: usize },
    /// The linear system could not be solved (or values became non-finite).
    Singular,
}

/// Newton's step is taken with the previous factors where it left less than this share of the
/// residual: the next one contracts as well, and costs no factorisation (the chord method, Kelley,
/// C.T. (1995), Iterative Methods for Linear and Nonlinear Equations, SIAM, ch. 5).
const CONTRACTS: f64 = 0.05;
/// A state whose residual is this share of the tolerance needs no further step to confirm it.
const SETTLED: f64 = 1e-3;

/// Solve for `q` (branch mass flows, in/out: the start point) and `p` (all junction
/// pressures, out) with the pressures `fixed` and the injections `s` (per junction, kg/s,
/// positive into the network).
pub(crate) fn solve(
    sys: &System,
    edges: &[Edge],
    fixed: &[Option<f64>],
    s: &[f64],
    q: &mut [f64],
    p: &mut [f64],
    settings: &Settings,
) -> Result<Outcome, Failure> {
    let nb = edges.len();
    let nc = sys.root.len();
    let n_unknown = sys.unknown.iter().flatten().count();
    let cl = |j: usize| sys.cluster.get(j).copied().unwrap_or(0);

    // Pressure offsets of the junctions below their cluster root: p_j = P_cluster − off_j.
    let mut off = vec![0.0; p.len()];
    for &(b, v) in &sys.tree {
        if let Some(e) = edges.get(b) {
            // p_from − p_to = c on a branch without resistance.
            let (u, sign) = if e.to == v { (e.from, 1.0) } else { (e.to, -1.0) };
            let x = get(&off, u) + sign * e.c;
            set(&mut off, v, x);
        }
    }
    // Cluster pressures (fixed ones known) and per branch the constant `c + off_f − off_t`.
    // Start from the given pressures where they are known (a warm start), else from zero.
    let mut pc: Vec<f64> = sys
        .fixed
        .iter()
        .zip(&sys.root)
        .map(|(&is_fixed, &r)| {
            let known = if is_fixed { fixed.get(r).copied().flatten() } else { Some(get(p, r)) };
            known.filter(|v| v.is_finite()).unwrap_or(0.0)
        })
        .collect();
    let k: Vec<f64> = edges.iter().map(|e| e.c + get(&off, e.from) - get(&off, e.to)).collect();
    let fixed_c = |c: usize| if sys.fixed.get(c).copied().unwrap_or(false) { get(&pc, c) } else { 0.0 };
    let fixed_term: Vec<f64> = edges.iter().map(|e| fixed_c(cl(e.from)) - fixed_c(cl(e.to))).collect();
    let mut sc = vec![0.0; nc];
    for (j, v) in s.iter().enumerate() {
        add(&mut sc, cl(j), *v);
    }
    let mut r = vec![0.0; nb];
    let mut f = vec![0.0; nb];
    let mut d = vec![0.0; nb];
    let mut values = vec![0.0; sys.entries];
    let mut rhs = vec![0.0; n_unknown];
    let mut diag = vec![0.0; n_unknown];
    let mut residuals = Vec::new();
    // A start that balances, such as the solution for the same demand, need not be balanced first.
    let mut balanced = imbalance(sys, edges, &sc, q, None) <= BALANCED;
    // The laws `(R, dR/dq)` at the present flows and at the full step. A step that is taken in
    // full needs no other evaluation.
    let mut laws = Laws::new(edges, &sys.ideal);
    let (mut present, mut full) = (vec![(0.0, 0.0); nb], vec![(0.0, 0.0); nb]);
    laws.eval(&mut present, |b| get(q, b));
    // The clusters at the ends of each branch, and whether its slope needs the floor.
    let ends: Vec<(u32, u32)> = edges.iter().map(|e| (cl(e.from) as u32, cl(e.to) as u32)).collect();
    let flat: Vec<bool> =
        edges.iter().map(|e| matches!(e.law, Law::Valve { .. } | Law::Pump { .. })).collect();
    let bounded: Vec<usize> =
        (edges.iter().enumerate()).filter(|(_, e)| e.bounds.is_some()).map(|(b, _)| b).collect();
    // Power laws whose flow is on its way to zero.
    let mut fades = vec![false; laws.powers.len()];
    // The factors of the last matrix, and whether the slopes `f` they belong to serve once more.
    let (mut factor, mut keep): (Option<Cholesky>, bool) = (None, false);

    for iteration in 1..=settings.max_iterations {
        let branches = present.iter().zip(&k).zip(&ends).zip(&sys.ideal);
        for (r, (((law, k), (from, to)), ideal)) in r.iter_mut().zip(branches) {
            if !ideal {
                let dp = get(&pc, *from as usize) - get(&pc, *to as usize);
                *r = law.0 + k - dp;
            }
        }
        if !keep {
            // The slopes and their floor (minor-loss-only branches and flat pump curves at zero
            // flow have dR/dq = 0).
            for ((f, law), ideal) in f.iter_mut().zip(&present).zip(&sys.ideal) {
                if !ideal {
                    *f = law.1;
                }
            }
            // The steepness beyond a bound says nothing about the network.
            let mut beyond =
                bounded.iter().filter(|&&b| edges.get(b).is_some_and(|e| e.beyond(get(q, b)))).peekable();
            let mut f_max: f64 = 0.0;
            for (b, fb) in f.iter().enumerate() {
                if beyond.next_if(|&&x| x == b).is_none() {
                    f_max = f_max.max(*fb);
                }
            }
            // A power law has no slope at zero flow: towards it Newton's step leaves the share
            // 1 − 1/n of the flow each time. The chord to zero, a slope as good for a descent, leaves
            // none.
            for (&(b, _), _) in laws.powers.iter().zip(&fades).filter(|(_, fades)| **fades) {
                if let (Some(f), Some(law)) = (f.get_mut(b), present.get(b)) {
                    *f = law.0 / get(q, b);
                }
            }
            let floor = (f_max * 1e-9).max(1e-12);
            for (fb, flat) in f.iter_mut().zip(&flat) {
                // The other laws have a slope at any flow, however much stiffer another branch is.
                let least = if *flat { floor } else { 1e-12 };
                // Also replaces NaN.
                if fb.is_nan() || *fb < least {
                    *fb = least;
                }
            }
        }

        // Assemble Eᵀ F⁻¹ E and s − Eᵀq + Eᵀ F⁻¹ (R + k − ΔP) over the clusters, and solve
        // for the correction of the unknown pressures. The increment form keeps the right-hand
        // side small near the solution: no cancellation of large terms on stiff branches.
        rhs.fill(0.0);
        for (c, u) in sys.unknown.iter().enumerate() {
            if let Some(u) = u {
                add(&mut rhs, *u, get(&sc, c));
            }
        }
        for ((([from, to, _], qb), fb), res) in sys.slots.iter().zip(q.iter()).zip(&f).zip(&r) {
            let push = -qb + res / fb;
            add(&mut rhs, *from as usize, push);
            add(&mut rhs, *to as usize, -push);
        }
        if !keep && n_unknown > 0 {
            values.fill(0.0);
            for ([from, to, between], fb) in sys.slots.iter().zip(&f) {
                let g = 1.0 / fb;
                add(&mut values, *from as usize, g);
                add(&mut values, *to as usize, g);
                add(&mut values, *between as usize, -g);
            }
            diag.copy_from_slice(values.get(..n_unknown).unwrap_or_default());
            factor = Some(sys.pattern.factor(&values).map_err(|_| Failure::Singular)?);
        }
        if let Some(factor) = &factor {
            factor.solve_vec(&sys.pattern, &mut rhs);
        }
        // Newton direction and its residual F·d = ΔP − R − k (Pa).
        let mut residual: f64 = 0.0;
        let mut worst = 0;
        // Subtract the correction before adding it to absolute pressures. Rounding
        // away a small increment there would amplify the flow error on a stiff branch.
        let branches = sys.slots.iter().zip(&r).zip(&f).zip(&sys.ideal);
        for (b, (d, ((([from, to, _], r), f), ideal))) in d.iter_mut().zip(branches).enumerate() {
            if *ideal {
                continue;
            }
            let rb = r - (get(&rhs, *from as usize) - get(&rhs, *to as usize));
            *d = -rb / f;
            if rb.abs() > residual {
                residual = rb.abs();
                worst = b;
            }
        }
        for (c, u) in sys.unknown.iter().enumerate() {
            if let Some(u) = u {
                add(&mut pc, c, get(&rhs, *u));
            }
        }

        if !residual.is_finite() || !pc.iter().all(|v| v.is_finite()) {
            return Err(Failure::Singular);
        }
        residuals.push(residual);

        // Within the tolerance the full step is round-off, and its law is not asked for.
        let last = residual <= settings.tolerance;
        let mut alpha = 1.0;
        if !last {
            laws.eval(&mut full, |b| get(q, b) + get(&d, b));
        }
        if balanced && !last {
            let slope = |laws: &[(f64, f64)]| -> f64 {
                let terms = laws.iter().zip(&k).zip(&fixed_term).zip(&d);
                terms.map(|(((law, k), known), d)| (law.0 + k - known) * d).sum()
            };
            let ends = (slope(&present), slope(&full));
            alpha = line_search(ends, |alpha| {
                laws.eval(&mut full, |b| get(q, b) + alpha * get(&d, b));
                slope(&full)
            });
        }
        for (qb, db) in q.iter_mut().zip(&d) {
            *qb += alpha * db;
        }
        for ((b, _), fades) in laws.powers.iter().zip(&mut fades) {
            let left = get(q, *b) / (get(q, *b) - alpha * get(&d, *b));
            *fades = left > 0.3 && left < 0.6;
        }
        // After the step the residual of every branch is what its law and its tangent, taken over the
        // whole step, differ by.
        let mut left = f64::INFINITY;
        if !last {
            let branches = full.iter().zip(&present).zip(f.iter().zip(&d)).zip(&sys.ideal);
            let each = branches.filter(|(_, ideal)| !**ideal);
            left = each
                .map(|(((new, old), (f, d)), _)| (new.0 - old.0 - f * d).abs())
                .fold(0.0, |a, v| if v > a || v.is_nan() { v } else { a });
        }
        keep = left <= CONTRACTS * residual;
        let done = left <= SETTLED * settings.tolerance;
        if done {
            set(&mut residuals, iteration as usize - 1, left);
        }
        let converged = (done || last) && imbalance(sys, edges, &sc, q, Some(&diag)) <= settings.tolerance;
        if converged || iteration == settings.max_iterations {
            finish(sys, edges, s, q, p, &pc, &off);
            if converged {
                return Ok(Outcome { iterations: iteration, residuals, factor, slopes: f });
            }
            return Err(Failure::NotConverged { iterations: iteration, residual, worst });
        }
        balanced = true;
        if last {
            laws.eval(&mut present, |b| get(q, b));
        } else {
            core::mem::swap(&mut present, &mut full);
        }
    }
    Err(Failure::NotConverged { iterations: 0, residual: f64::INFINITY, worst: 0 })
}

/// Junction pressures from the cluster pressures, and the flows of the branches without
/// resistance.
fn finish(sys: &System, edges: &[Edge], s: &[f64], q: &mut [f64], p: &mut [f64], pc: &[f64], off: &[f64]) {
    for (j, pj) in p.iter_mut().enumerate() {
        let c = sys.cluster.get(j).copied().unwrap_or(0);
        if sys.fixed.get(c).copied().unwrap_or(false) || sys.unknown.get(c).copied().flatten().is_some() {
            *pj = get(pc, c) - get(off, j);
        }
    }
    tree_flows(sys, edges, s, q);
}

/// Flows of the branches without resistance: each tree branch carries what its far end does
/// not balance, leaves first; chords carry none.
fn tree_flows(sys: &System, edges: &[Edge], s: &[f64], q: &mut [f64]) {
    let mut excess = s.to_vec();
    for (b, e) in edges.iter().enumerate() {
        if sys.ideal.get(b).copied().unwrap_or(false) {
            set(q, b, 0.0);
        } else {
            add(&mut excess, e.from, -get(q, b));
            add(&mut excess, e.to, get(q, b));
        }
    }
    for &(b, v) in sys.tree.iter().rev() {
        if let Some(e) = edges.get(b) {
            let x = get(&excess, v);
            let (u, flow) = if e.from == v { (e.to, x) } else { (e.from, -x) };
            set(q, b, flow);
            add(&mut excess, u, x);
            set(&mut excess, v, 0.0);
        }
    }
}

/// The step length along the Newton direction: the root of `dphi`, the content's derivative along
/// it, which is `g0` at no step and `g1` at the full one. `dphi` is asked last at the length returned.
fn line_search((g0, g1): (f64, f64), mut dphi: impl FnMut(f64) -> f64) -> f64 {
    if g0.is_nan() || g0 >= 0.0 || g1 <= 0.0 || !g1.is_finite() {
        return 1.0;
    }
    // Illinois regula falsi on [0, 1] until |φ'| ≤ 1 % of |φ'(0)|.
    let (mut a, mut ga, mut b, mut gb) = (0.0, g0, 1.0, g1);
    let mut side = 0;
    for _ in 0..40 {
        let c = (a * gb - b * ga) / (gb - ga);
        let gc = dphi(c);
        if gc.abs() <= 0.01 * g0.abs() {
            return c;
        }
        if gc < 0.0 {
            a = c;
            ga = gc;
            if side == -1 {
                gb *= 0.5;
            }
            side = -1;
        } else {
            b = c;
            gb = gc;
            if side == 1 {
                ga *= 0.5;
            }
            side = 1;
        }
    }
    let c = f64::midpoint(a, b);
    dphi(c);
    c
}

/// The largest pressure correction the remaining mass imbalance of an unknown cluster calls
/// for, `|imbalance_c| / (Eᵀ F⁻¹ E)_cc`, in Pa. Mass balance is judged in pressure units: a
/// junction behind a stiff branch cannot balance more finely than its pressure resolves.
/// Without the diagonal, the largest imbalance as a share of the flows at its cluster.
fn imbalance(sys: &System, edges: &[Edge], sc: &[f64], q: &[f64], diag: Option<&[f64]>) -> f64 {
    let cl = |j: usize| sys.cluster.get(j).copied().unwrap_or(0);
    let mut net: Vec<f64> = sc.iter().map(|v| -v).collect();
    let mut flows: Vec<f64> = if diag.is_none() { sc.iter().map(|v| v.abs()).collect() } else { Vec::new() };
    for (b, e) in edges.iter().enumerate().filter(|(b, _)| !sys.ideal.get(*b).copied().unwrap_or(true)) {
        let qb = get(q, b);
        add(&mut net, cl(e.from), qb);
        add(&mut net, cl(e.to), -qb);
        if diag.is_none() {
            add(&mut flows, cl(e.from), qb.abs());
            add(&mut flows, cl(e.to), qb.abs());
        }
    }
    let share = |c: usize, u: usize, v: f64| match diag {
        Some(diag) => v.abs() / get(diag, u),
        None if v == 0.0 => 0.0,
        None => v.abs() / get(&flows, c),
    };
    let each = sys.unknown.iter().zip(&net).enumerate();
    each.filter_map(|(c, (u, v))| u.map(|u| share(c, u, *v)))
        .fold(0.0, |a, v| if v > a || v.is_nan() { v } else { a })
}

fn set_index<T>(v: &mut [T], i: usize, x: T) {
    if let Some(slot) = v.get_mut(i) {
        *slot = x;
    }
}

#[inline]
fn get(v: &[f64], i: usize) -> f64 {
    v.get(i).copied().unwrap_or(0.0)
}

#[inline]
fn set(v: &mut [f64], i: usize, x: f64) {
    if let Some(slot) = v.get_mut(i) {
        *slot = x;
    }
}

#[inline]
fn add(v: &mut [f64], i: usize, x: f64) {
    if let Some(slot) = v.get_mut(i) {
        *slot += x;
    }
}
