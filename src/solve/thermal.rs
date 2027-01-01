//! Temperatures for fixed mass flows: one sparse linear system.
//!
//! Along a pipe with heat-loss coefficient U′ per metre and surroundings at `T_a`, the steady
//! energy balance `ṁ·c_p·dT/dx` = −U′·(T − `T_a`) gives the outlet temperature
//! `T_out = T_a + (T_in − T_a)·exp(−U′·L/(ṁ·c_p))` (Frederiksen, S. & Werner, S. (2013),
//! District Heating and Cooling, Studentlitteratur, ch. 5), exact for constant properties
//! along the pipe. Every element passes temperature on affinely, `T_out = a·T_in + b`: a pipe
//! as above, a valve or pump unchanged, a consumer by its control. A junction mixes what flows
//! into it at constant enthalpy, `M·h(T_j) = Σ ṁ_b·h(T_b)`, with `h(T)` linearised around the
//! previous temperatures, `h(T) ≈ h(T₀) + c_p(T₀)·(T − T₀)`: the equations stay linear, and at
//! the fixed point of the coupling iteration the mixing conserves enthalpy. In a closed
//! circuit plant heat equals consumer heat plus pipe losses. A supplied junction nothing flows into holds
//! stagnant water, which in steady state has reached its surroundings: it takes the given
//! stagnation temperature (the mean ambient temperature of its pipes). With the
//! flows fixed these are linear equations in the junction temperatures, solved at once by
//! sparse LU, which also covers circulations without a fixed temperature in them.

use crate::fluid::Fluid;
use crate::linalg::{Factor, Pattern, Singular};
use crate::units::Kelvin;

/// A transfer from an upstream junction into a downstream junction: `T = a·T_up + b`,
/// carried by `mass` kg/s (≥ 0).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Transfer {
    pub up: usize,
    pub down: usize,
    pub mass: f64,
    pub a: f64,
    pub b: f64,
}

/// The fixed structure of the temperature system over the supplied junctions.
pub(crate) struct System {
    /// Junction → row.
    row: Vec<Option<usize>>,
    pattern: Pattern,
    entries: usize,
    /// (row, column, entry position) of the possible couplings (both directions of every
    /// branch, consumer inlet → outlet), sorted for binary search.
    lookup: Vec<(usize, usize, usize)>,
}

impl System {
    pub(crate) fn new(row: Vec<Option<usize>>, couplings: &[(usize, usize)]) -> Result<System, Singular> {
        let n = row.iter().flatten().count();
        let mut off: Vec<(usize, usize)> = couplings
            .iter()
            .filter_map(|&(down, up)| {
                Some((row.get(down).copied().flatten()?, row.get(up).copied().flatten()?))
            })
            .filter(|(rd, ru)| rd != ru)
            .collect();
        off.sort_unstable();
        off.dedup();
        let lookup: Vec<(usize, usize, usize)> =
            off.iter().enumerate().map(|(k, &(rd, ru))| (rd, ru, n + k)).collect();
        let mut entries: Vec<(usize, usize)> = (0..n).map(|i| (i, i)).collect();
        entries.extend(off);
        let pattern = Pattern::new(n, &entries)?;
        Ok(System { row, pattern, entries: entries.len(), lookup })
    }

    /// The row of junction `j`; `None` when unsupplied.
    pub(crate) fn row(&self, j: usize) -> Option<usize> {
        self.row.get(j).copied().flatten()
    }

    /// The number of rows.
    pub(crate) fn size(&self) -> usize {
        self.row.iter().flatten().count()
    }

    /// Where the matrix holds what row `down` takes from row `up`.
    fn entry(&self, down: usize, up: usize) -> Option<usize> {
        if down == up {
            return Some(down);
        }
        let i = self.lookup.binary_search_by_key(&(down, up), |&(a, b, _)| (a, b)).ok()?;
        self.lookup.get(i).map(|x| x.2)
    }

    /// A balance `Σ inflow · (x_j − x_up) = 0` for every row, still without a flow.
    pub(crate) fn rows(&self) -> Rows<'_> {
        Rows { sys: self, values: vec![0.0; self.entries] }
    }
}

/// Balances of a quantity that junctions mix by mass, the same matrix for every right-hand side.
pub(crate) struct Rows<'a> {
    sys: &'a System,
    values: Vec<f64>,
}

impl Rows<'_> {
    /// `mass` flows from junction `up` to junction `down`.
    pub(crate) fn flow(&mut self, up: usize, down: usize, mass: f64) {
        if let (Some(d), Some(u)) = (self.sys.row(down), self.sys.row(up)) {
            self.inflow(d, mass);
            if let Some(k) = self.sys.entry(d, u) {
                add(&mut self.values, k, -mass);
            }
        }
    }

    /// `mass` enters row `r` from outside.
    pub(crate) fn inflow(&mut self, r: usize, mass: f64) {
        add(&mut self.values, r, mass);
    }

    /// Solve for every right-hand side (what enters from outside), in place.
    pub(crate) fn solve(mut self, rhs: &mut [Vec<f64>]) -> Result<(), Singular> {
        // Each row divided by its diagonal: junctions with little flow weigh as much as others.
        let n = self.sys.size();
        let diagonal: Vec<f64> = self.values.iter().take(n).copied().collect();
        let scale = |r: usize| diagonal.get(r).copied().unwrap_or(f64::NAN);
        for (r, v) in self.values.iter_mut().take(n).enumerate() {
            *v /= scale(r);
        }
        for &(down, _, k) in &self.sys.lookup {
            if let Some(v) = self.values.get_mut(k) {
                *v /= scale(down);
            }
        }
        let factor = self.sys.pattern.factor(&self.values)?;
        for rhs in rhs {
            for (r, v) in rhs.iter_mut().enumerate() {
                *v /= scale(r);
            }
            factor.solve_vec(rhs);
            if !rhs.iter().all(|v| v.is_finite()) {
                return Err(Singular);
            }
        }
        Ok(())
    }
}

/// Junction temperatures (kelvin, per junction; in: the linearisation point, out: the new
/// temperatures; unsupplied junctions keep their value) from transfers and fixed-temperature
/// inflows `(junction, mass, temperature)`; junctions nothing flows into take `stagnant` (per
/// junction) and are marked in `still`. Returns the factorised matrix. `props` maps a temperature to the one the fluid's
/// properties are evaluated at.
#[allow(clippy::too_many_arguments)]
pub(crate) fn solve(
    sys: &System,
    transfers: &[Transfer],
    inflows: &[(usize, f64, f64)],
    stagnant: &[f64],
    fluid: &Fluid,
    props: &dyn Fn(f64) -> Kelvin,
    t: &mut [f64],
    still: &mut [bool],
) -> Result<Factor, Singular> {
    // h(T₀) and c_p(T₀) of the linearised enthalpy h(T) ≈ h₀ + c·(T − T₀). Beyond the range of the
    // properties the enthalpy goes on with the heat capacity at its end: an iterate may lie there.
    let lin = |t0: f64| {
        let near = props(t0);
        let c = fluid.heat_capacity(near);
        (fluid.enthalpy(near) + c * (t0 - near.0), c)
    };
    let n = sys.row.iter().flatten().count();
    let mut inflow = vec![0.0; n];
    for tr in transfers {
        if let Some(r) = sys.row.get(tr.down).copied().flatten() {
            add(&mut inflow, r, tr.mass);
        }
    }
    for &(j, m, _) in inflows {
        if let Some(r) = sys.row.get(j).copied().flatten() {
            add(&mut inflow, r, m);
        }
    }
    // Each row divided by M·c_p(T₀_j), so its diagonal is 1.
    let mut values = vec![0.0; sys.entries];
    let mut rhs = vec![0.0; n];
    for v in values.iter_mut().take(n) {
        *v = 1.0;
    }
    let mut scale = vec![0.0; n];
    for (j, r) in sys.row.iter().enumerate() {
        if let Some(r) = *r {
            let total = inflow.get(r).copied().unwrap_or(0.0);
            let none = total <= 0.0;
            if none {
                if let Some(x) = rhs.get_mut(r) {
                    *x = stagnant.get(j).copied().unwrap_or(f64::NAN);
                }
            } else {
                // M·(h₀_j + c_j·(T_j − T₀_j)) = Σ inflows: the constant −M·h₀_j + M·c_j·T₀_j.
                let t0 = t.get(j).copied().unwrap_or(f64::NAN);
                let (h0, c0) = lin(t0);
                if let Some(x) = scale.get_mut(r) {
                    *x = total * c0;
                }
                add(&mut rhs, r, (c0 * t0 - h0) / c0);
            }
            if let Some(s) = still.get_mut(j) {
                *s = none;
            }
        }
    }
    // Each inflow ṁ·(h₀_b + c_b·(a·T_up + b − T₀_b)), linearised at T₀_b = a·T₀_up + b.
    for tr in transfers {
        let (Some(rd), Some(ru)) =
            (sys.row.get(tr.down).copied().flatten(), sys.row.get(tr.up).copied().flatten())
        else {
            continue;
        };
        let x = scale.get(rd).copied().unwrap_or(0.0);
        if x <= 0.0 || tr.mass <= 0.0 {
            continue;
        }
        let t0 = tr.a * t.get(tr.up).copied().unwrap_or(f64::NAN) + tr.b;
        let (h0, c0) = lin(t0);
        let w = tr.mass * c0 * tr.a / x;
        if let Some(k) = sys.entry(rd, ru) {
            add(&mut values, k, -w);
        }
        add(&mut rhs, rd, tr.mass * (h0 - c0 * t0 + c0 * tr.b) / x);
    }
    for &(j, m, temp) in inflows {
        if let Some(r) = sys.row.get(j).copied().flatten() {
            let x = scale.get(r).copied().unwrap_or(0.0);
            if x > 0.0 && m > 0.0 {
                add(&mut rhs, r, m * lin(temp).0 / x);
            }
        }
    }
    let factor = sys.pattern.factor(&values)?;
    factor.solve_vec(&mut rhs);
    if !rhs.iter().all(|v| v.is_finite()) {
        return Err(Singular);
    }
    for (j, r) in sys.row.iter().enumerate() {
        if let (Some(r), Some(slot)) = (r, t.get_mut(j)) {
            *slot = rhs.get(*r).copied().unwrap_or(f64::NAN);
        }
    }
    Ok(factor)
}

#[inline]
fn add(v: &mut [f64], i: usize, x: f64) {
    if let Some(slot) = v.get_mut(i) {
        *slot += x;
    }
}
