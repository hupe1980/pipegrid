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
use crate::linalg::Pattern;
use crate::model::PumpCurve;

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
}

/// The slope against a one-way branch while its direction is being decided, Pa per kg/s.
const CLOSED: f64 = 1e9;

impl Law {
    /// `R(q)` and `dR/dq`.
    pub(crate) fn eval(&self, q: f64) -> (f64, f64) {
        match *self {
            Law::Pipe { c1, kappa, rel, c2 } => {
                let re = kappa * q.abs();
                let (phi, dphi) = friction::phi(re, rel);
                (c1 * phi * q + c2 * q * q.abs(), c1 * (phi + re * dphi) + 2.0 * c2 * q.abs())
            }
            Law::Valve { c2 } => (c2 * q * q.abs(), 2.0 * c2 * q.abs()),
            Law::Pump { curve, rho } => {
                let (lift, slope) = curve.lift(q / rho);
                (-lift, -slope / rho)
            }
            Law::Power { c, n, c2, small } => {
                let x = q.abs();
                let slope = c * crate::math::pow(x.max(small), n - 1.0);
                let rising = if x > small { n * slope } else { slope };
                (slope * q + c2 * q * x, rising + 2.0 * c2 * x)
            }
            Law::Lift { h0, r, n, small } => {
                let slope = r * crate::math::pow(q.max(small), n - 1.0);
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
    /// The only direction the branch lets water pass, `1.0` or `-1.0`. Against it the law is
    /// very steep, not infinite: it still increases, so the content stays convex and which
    /// one-way branches close is part of its one minimum (flow bounds: Piller, O., Elhay, S.,
    /// Deuerlein, J. & Simpson, A.R. (2020), J. Water Resour. Plann. Manage. 146(4):04020009,
    /// doi:10.1061/(ASCE)WR.1943-5452.0001160).
    pub one_way: Option<f64>,
}

impl Edge {
    /// `R(q)` and `dR/dq`, with the column's part.
    fn eval(&self, q: f64) -> (f64, f64) {
        if self.one_way.is_some_and(|way| q * way < 0.0) {
            return (self.law.eval(0.0).0 + CLOSED * q, CLOSED);
        }
        let (r, slope) = self.law.eval(q);
        match self.column {
            Some(Column { half, band }) if q.abs() < band => (r + half * q / band, slope + half / band),
            Some(Column { half, .. }) => (r + half.copysign(q), slope),
            None => (r, slope),
        }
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
    pattern: Pattern,
    entries: usize,
    /// Per branch: (from diagonal, to diagonal, from-to, to-from) entry positions.
    slots: Vec<[Option<usize>; 4]>,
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
                slots.push([None; 4]);
                continue;
            }
            let uf = unknown.get(cf).copied().flatten();
            let ut = unknown.get(ct).copied().flatten();
            let mut s = [uf, ut, None, None];
            if let (Some(a), Some(b)) = (uf, ut) {
                s[2] = Some(entries.len());
                entries.push((a, b));
                s[3] = Some(entries.len());
                entries.push((b, a));
            }
            slots.push(s);
        }
        let pattern = Pattern::new(n_unknown, &entries).map_err(|_| Build::Singular)?;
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
}

/// Why a hydraulic solve stopped without converging.
pub(crate) enum Failure {
    /// Out of iterations: the last residual and the branch it is largest at.
    NotConverged { iterations: u32, residual: f64, worst: usize },
    /// The linear system could not be solved (or values became non-finite).
    Singular,
}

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
    let live = |b: usize| !sys.ideal.get(b).copied().unwrap_or(true);

    let mut r = vec![0.0; nb];
    let mut f = vec![0.0; nb];
    let mut d = vec![0.0; nb];
    let mut values = vec![0.0; sys.entries];
    let mut rhs = vec![0.0; n_unknown];
    let mut diag = vec![0.0; n_unknown];
    let mut residuals = Vec::new();
    let mut balanced = false;

    for iteration in 1..=settings.max_iterations {
        // Branch laws and the floor on F (minor-loss-only branches and flat pump curves at
        // zero flow have dR/dq = 0).
        let mut f_max: f64 = 0.0;
        for (b, e) in edges.iter().enumerate().filter(|(b, _)| live(*b)) {
            let (rb, fb) = e.eval(get(q, b));
            let dp = get(&pc, cl(e.from)) - get(&pc, cl(e.to));
            set(&mut r, b, rb + get(&k, b) - dp);
            set(&mut f, b, fb);
            if fb < CLOSED || e.one_way.is_none() {
                f_max = f_max.max(fb);
            }
        }
        let floor = (f_max * 1e-9).max(1e-12);
        for fb in &mut f {
            // Also replaces NaN.
            if fb.is_nan() || *fb < floor {
                *fb = floor;
            }
        }

        // Assemble Eᵀ F⁻¹ E and s − Eᵀq + Eᵀ F⁻¹ (R + k − ΔP) over the clusters, and solve
        // for the correction of the unknown pressures. The increment form keeps the right-hand
        // side small near the solution: no cancellation of large terms on stiff branches.
        values.fill(0.0);
        rhs.fill(0.0);
        for (c, u) in sys.unknown.iter().enumerate() {
            if let Some(u) = u {
                add(&mut rhs, *u, get(&sc, c));
            }
        }
        for (b, _) in edges.iter().enumerate().filter(|(b, _)| live(*b)) {
            let (qb, fb) = (get(q, b), get(&f, b));
            let g = 1.0 / fb;
            let res = get(&r, b);
            let [sf, st, sft, stf] = sys.slots.get(b).copied().unwrap_or([None; 4]);
            if let Some(i) = sf {
                add(&mut values, i, g);
                add(&mut rhs, i, -qb + g * res);
            }
            if let Some(i) = st {
                add(&mut values, i, g);
                add(&mut rhs, i, qb - g * res);
            }
            if let Some(x) = sft {
                add(&mut values, x, -g);
            }
            if let Some(x) = stf {
                add(&mut values, x, -g);
            }
        }
        diag.copy_from_slice(values.get(..n_unknown).unwrap_or_default());
        if n_unknown > 0 {
            let factor = sys.pattern.factor(&values).map_err(|_| Failure::Singular)?;
            factor.solve_vec(&mut rhs);
        }
        // Newton direction and its residual F·d = ΔP − R − k (Pa).
        let mut residual: f64 = 0.0;
        let mut worst = 0;
        // Subtract the correction before adding it to absolute pressures. Rounding
        // away a small increment there would amplify the flow error on a stiff branch.
        for (b, slots) in sys.slots.iter().enumerate().filter(|(b, _)| live(*b)) {
            let [from, to, _, _] = *slots;
            let correction = |u: Option<usize>| u.map_or(0.0, |i| get(&rhs, i));
            let rb = get(&r, b) - (correction(from) - correction(to));
            set(&mut d, b, -rb / get(&f, b));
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

        let alpha = if balanced { line_search(edges, q, &d, &k, &fixed_term, &sys.ideal) } else { 1.0 };
        for (qb, db) in q.iter_mut().zip(&d) {
            *qb += alpha * db;
        }
        let converged = balanced
            && residual <= settings.tolerance
            && imbalance(sys, edges, &sc, q, &diag) <= settings.tolerance;
        if converged || iteration == settings.max_iterations {
            finish(sys, edges, s, q, p, &pc, &off);
            if converged {
                return Ok(Outcome { iterations: iteration, residuals });
            }
            return Err(Failure::NotConverged { iterations: iteration, residual, worst });
        }
        balanced = true;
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

/// The step length along `d` from `q`: the root of the content's directional derivative.
fn line_search(edges: &[Edge], q: &[f64], d: &[f64], k: &[f64], fixed_term: &[f64], ideal: &[bool]) -> f64 {
    let dphi = |alpha: f64| -> f64 {
        edges
            .iter()
            .enumerate()
            .filter(|(b, _)| !ideal.get(*b).copied().unwrap_or(true))
            .map(|(b, e)| {
                let db = get(d, b);
                (e.eval(get(q, b) + alpha * db).0 + get(k, b) - get(fixed_term, b)) * db
            })
            .sum()
    };
    let g0 = dphi(0.0);
    let g1 = dphi(1.0);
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
    f64::midpoint(a, b)
}

/// The largest pressure correction the remaining mass imbalance of an unknown cluster calls
/// for, `|imbalance_c| / (Eᵀ F⁻¹ E)_cc`, in Pa. Mass balance is judged in pressure units: a
/// junction behind a stiff branch cannot balance more finely than its pressure resolves.
fn imbalance(sys: &System, edges: &[Edge], sc: &[f64], q: &[f64], diag: &[f64]) -> f64 {
    let cl = |j: usize| sys.cluster.get(j).copied().unwrap_or(0);
    let mut net: Vec<f64> = sc.iter().map(|v| -v).collect();
    for (b, e) in edges.iter().enumerate().filter(|(b, _)| !sys.ideal.get(*b).copied().unwrap_or(true)) {
        add(&mut net, cl(e.from), get(q, b));
        add(&mut net, cl(e.to), -get(q, b));
    }
    sys.unknown.iter().zip(&net).filter_map(|(u, v)| u.map(|u| v.abs() / get(diag, u))).fold(0.0, f64::max)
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
