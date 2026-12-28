//! Which gas is where, when feeds and sources deliver gases of their own.
//!
//! In steady flow a pipe holds the gas that enters it, and a junction the mixture of what flows
//! in: with the mass shares `w_g` of the gases that enter the network, `M·w_g(j) = Σ ṁ_b·w_g(b)`
//! (Kazi, S.R. et al. (2022), Modeling and optimization of steady flow of natural gas and
//! hydrogen mixtures in pipeline networks, arXiv:2212.00961). For given flows that is a linear system with one right-hand side
//! per gas, solved at once by sparse LU; the coupling loop repeats it with the flows, each time
//! going on from the old shares by a factor of the change that the last two changes call for
//! (Irons, B.M. & Tuck, R.C. (1969), A version of the Aitken accelerator for computer iteration,
//! Int. J. Numer. Methods Eng. 1(3):275–277); the last step takes the mixture itself. For
//! trees the steady state is unique; for meshes that is not proven (Kazi et al. 2022).
//!
//! Gas nothing moves takes on its neighbours' mixture by diffusion. Every branch therefore also
//! exchanges [`NOISE`] of the largest flow in both directions: that decides where nothing flows
//! and is below round-off everywhere else.
//!
//! A pipe up a hill between two gases weighs what the gas that enters weighs. With the heavier
//! gas below there may be no direction whose column fits: the pipe then stands almost still with
//! some of both ([`super::hydraulic::Column`]). With the lighter gas below both directions may
//! fit, and the network has more than one steady state.

use std::collections::HashMap;

use super::{NOISE, add, at};
use crate::fluid::{Fluid, GasAt};
use crate::gerg::{Fractions, molar_mass};
use crate::linalg::Singular;
use crate::model::Network;
use crate::results::LocalGas;
use crate::solve::thermal::System;

/// Shares are kept in steps of this size: junctions with the same mixture share its properties.
const STEP: f64 = 1e-10;

/// The gases have settled when none of them changes its flow through a junction by more than
/// this share of the largest flow.
const SETTLED: f64 = 1e-9;

/// How far mixing got.
pub(crate) struct Change {
    /// The largest change of a gas's flow through a junction, kg/s, and the junction.
    pub largest: (f64, usize),
    /// What it may be, kg/s.
    pub limit: f64,
}

impl Change {
    pub fn settled(&self) -> bool {
        self.largest.0 <= self.limit
    }
}

/// A mixture with its properties at the ground's temperature.
pub(crate) struct Mixture {
    pub gas: GasAt,
    pub local: LocalGas,
}

impl Mixture {
    fn new(net: &Network, fluid: Fluid) -> Option<Mixture> {
        Some(Mixture { gas: fluid.gas_at(net.ambient)?, local: LocalGas::new(fluid) })
    }
}

/// The gas at every junction.
pub(crate) struct Blend {
    /// The mixtures met so far; the first ones are the gases that enter.
    mixtures: Vec<Mixture>,
    /// The mole fractions and molar mass of every gas that enters, when there are several.
    entering: Vec<(Fractions, f64)>,
    /// Which gas every feed and source delivers.
    feeds: Vec<usize>,
    sources: Vec<usize>,
    /// Mass shares, `entering.len()` per junction.
    shares: Vec<f64>,
    /// Junction → mixture.
    at: Vec<usize>,
    known: HashMap<Vec<i64>, usize>,
    /// The last change of every share, as a flow, and the factor of it taken.
    last: Vec<f64>,
    factor: f64,
}

impl Blend {
    /// The gases of `net`; `None` for a liquid. Every junction starts with `start`, shares of an
    /// earlier solve, or with the first feed's gas.
    pub fn new(net: &Network, start: Option<&[f64]>) -> Option<Blend> {
        net.fluid.gas_properties()?;
        let mut fluids: Vec<&Fluid> = Vec::new();
        let mut feeds = Vec::with_capacity(net.feeds.len());
        for x in &net.feeds {
            feeds.push(entry(net, &mut fluids, x.fluid.as_ref(), x.in_service));
        }
        let mut sources = Vec::with_capacity(net.sources.len());
        for x in &net.sources {
            sources.push(entry(net, &mut fluids, x.fluid.as_ref(), x.in_service && x.mass_flow.0 > 0.0));
        }
        if fluids.is_empty() {
            fluids.push(&net.fluid);
        }
        let entering: Vec<(Fractions, f64)> = if fluids.len() > 1 {
            fluids.iter().filter_map(|x| x.fractions()).map(|x| (x, molar_mass(&x))).collect()
        } else {
            Vec::new()
        };
        let mixtures =
            fluids.into_iter().map(|x| Mixture::new(net, x.clone())).collect::<Option<Vec<_>>>()?;
        let nj = net.junctions.len();
        let n = entering.len();
        let mut blend = Blend {
            known: (0..n)
                .map(|g| ((0..n).map(|i| if i == g { steps(1.0) } else { 0 }).collect(), g))
                .collect(),
            shares: (0..nj * n).map(|i| if i % n == 0 { 1.0 } else { 0.0 }).collect(),
            at: vec![0; nj],
            mixtures,
            entering,
            feeds,
            sources,
            last: Vec::new(),
            factor: 1.0,
        };
        if let Some(start) = start.filter(|s| s.len() == blend.shares.len() && blend.mixes()) {
            blend.shares.copy_from_slice(start);
            blend.look_up(net);
        }
        Some(blend)
    }

    /// Whether more than one gas enters.
    pub fn mixes(&self) -> bool {
        !self.entering.is_empty()
    }

    pub fn shares(self) -> Vec<f64> {
        self.shares
    }

    fn mixture(&self, i: usize) -> &Mixture {
        // The first mixture exists by construction, and every index is one of the list.
        #[allow(clippy::indexing_slicing)]
        self.mixtures.get(i).unwrap_or(&self.mixtures[0])
    }

    /// The gas at junction `j`.
    pub fn junction(&self, j: usize) -> &Mixture {
        self.mixture(self.at.get(j).copied().unwrap_or(0))
    }

    /// Whether two junctions hold the same gas.
    pub fn same(&self, a: usize, b: usize) -> bool {
        self.at.get(a) == self.at.get(b)
    }

    /// The gas in a branch that carries `q` from `from` to `to`.
    pub fn branch(&self, from: usize, to: usize, q: f64) -> &Mixture {
        self.junction(if q < 0.0 { to } else { from })
    }

    /// The gas that feed `i` delivers.
    pub fn feed(&self, i: usize) -> &Mixture {
        self.mixture(self.feeds.get(i).copied().unwrap_or(0))
    }

    /// The gas that source `i` delivers.
    pub fn source(&self, i: usize) -> &Mixture {
        self.mixture(self.sources.get(i).copied().unwrap_or(0))
    }

    /// The highest calorific value of a gas that enters, J/m³; 0 when none burns.
    pub fn richest(&self) -> f64 {
        let entering = self.entering.len().max(1);
        self.mixtures
            .iter()
            .take(entering)
            .filter_map(|x| x.local.calorific_value)
            .fold(0.0, |m, h| m.max(h.0))
    }

    /// The mixture at every junction, for the results: the distinct ones and which is where.
    pub fn results(&self) -> (Vec<LocalGas>, Vec<usize>) {
        let mut place: HashMap<usize, usize> = HashMap::new();
        let mut gases = Vec::new();
        let at = self
            .at
            .iter()
            .map(|&i| {
                *place.entry(i).or_insert_with(|| {
                    gases.push(self.mixture(i).local.clone());
                    gases.len() - 1
                })
            })
            .collect();
        (gases, at)
    }

    /// Mix for the flows `branches` (from, to, kg/s) and `injection` (kg/s into every feed's
    /// junction).
    pub fn mix(
        &mut self,
        net: &Network,
        sys: &System,
        branches: impl Iterator<Item = (usize, usize, f64)> + Clone,
        injection: &[f64],
    ) -> Result<Change, Singular> {
        let n = self.entering.len();
        let largest = branches.clone().fold(0.0_f64, |m, (_, _, q)| m.max(q.abs()));
        let exchange = if largest > 0.0 { NOISE * largest } else { 1.0 };
        let mut rows = sys.rows();
        let mut rhs = vec![vec![0.0; sys.size()]; n - 1];
        let mut through = vec![0.0; net.junctions.len()];
        for (from, to, q) in branches {
            let (up, down) = if q < 0.0 { (to, from) } else { (from, to) };
            rows.flow(up, down, q.abs() + exchange);
            rows.flow(down, up, exchange);
            add(&mut through, down, q.abs());
        }
        let mut enter = |j: usize, m: f64, gas: usize| {
            if let Some(r) = sys.row(j) {
                rows.inflow(r, m);
                add(&mut through, j, m);
                if let Some(rhs) = gas.checked_sub(1).and_then(|g| rhs.get_mut(g)) {
                    add(rhs, r, m);
                }
            }
        };
        for (i, x) in net.feeds.iter().enumerate().filter(|(_, x)| x.in_service) {
            enter(x.junction.0, at(injection, x.junction.0).max(0.0) + exchange, at_index(&self.feeds, i));
        }
        for (i, x) in net.sources.iter().enumerate().filter(|(_, x)| x.in_service) {
            enter(x.junction.0, x.mass_flow.0, at_index(&self.sources, i));
        }
        rows.solve(&mut rhs)?;

        // The mixtures, and what they change: the first gas makes up the rest.
        let mut mixed = self.shares.clone();
        for (j, new) in mixed.chunks_exact_mut(n).enumerate() {
            let Some(r) = sys.row(j) else { continue };
            for (slot, x) in new.iter_mut().skip(1).zip(&rhs) {
                *slot = at(x, r);
            }
            round(new);
        }
        let flows: Vec<f64> = mixed
            .iter()
            .zip(&self.shares)
            .enumerate()
            .map(|(i, (new, old))| (new - old) * at(&through, i / n))
            .collect();
        let mut change = Change { largest: (0.0, 0), limit: SETTLED * largest };
        for (i, d) in flows.iter().enumerate() {
            if d.abs() > change.largest.0 {
                change.largest = (d.abs(), i / n);
            }
        }
        if change.settled() {
            self.shares = mixed;
            self.last.clear();
            self.factor = 1.0;
        } else {
            let (mut turn, mut size) = (0.0, 0.0);
            for (new, old) in flows.iter().zip(&self.last) {
                turn += old * (new - old);
                size += (new - old) * (new - old);
            }
            let factor = -self.factor * turn / size;
            self.factor = if factor.is_finite() { factor.clamp(0.1, 10.0) } else { 1.0 };
            for (shares, mixed) in self.shares.chunks_exact_mut(n).zip(mixed.chunks_exact(n)) {
                for (old, new) in shares.iter_mut().zip(mixed) {
                    *old += self.factor * (new - *old);
                }
                round(shares);
            }
            self.last = flows;
        }
        self.look_up(net);
        self.forget();
        Ok(change)
    }

    /// Drop the mixtures of earlier iterations once they outnumber the junctions.
    fn forget(&mut self) {
        let entering = self.entering.len();
        if self.mixtures.len() <= entering + 2 * self.at.len() {
            return;
        }
        let mut used = vec![false; self.mixtures.len()];
        for i in (0..entering).chain(self.at.iter().copied()) {
            if let Some(u) = used.get_mut(i) {
                *u = true;
            }
        }
        // The new place of every mixture that stays.
        let mut kept = 0;
        let place: Vec<Option<usize>> = used
            .iter()
            .map(|&u| {
                kept += usize::from(u);
                u.then(|| kept - 1)
            })
            .collect();
        let new = |i: usize| place.get(i).copied().flatten();
        let mut old = 0;
        self.mixtures.retain(|_| {
            old += 1;
            new(old - 1).is_some()
        });
        self.known.retain(|_, i| {
            let stays = new(*i);
            *i = stays.unwrap_or(0);
            stays.is_some()
        });
        for i in &mut self.at {
            *i = new(*i).unwrap_or(0);
        }
    }

    /// Find or make the mixture of every junction's shares.
    fn look_up(&mut self, net: &Network) {
        let n = self.entering.len();
        for (shares, slot) in self.shares.chunks_exact(n).zip(&mut self.at) {
            let key: Vec<i64> = shares.iter().map(|w| steps(*w)).collect();
            if let Some(&i) = self.known.get(&key) {
                *slot = i;
                continue;
            }
            // Mole fractions from mass shares: a gas brings w/M mol per kg.
            let mut x: Fractions = [0.0; 18];
            for (w, (fractions, molar_mass)) in shares.iter().zip(&self.entering) {
                for (x, f) in x.iter_mut().zip(fractions) {
                    *x += w / molar_mass * f;
                }
            }
            let sum: f64 = x.iter().sum();
            let fluid = Fluid::blend(x.map(|v| v / sum));
            if let Some(mixture) = Mixture::new(net, fluid) {
                self.mixtures.push(mixture);
                *slot = self.mixtures.len() - 1;
                self.known.insert(key, *slot);
            }
        }
    }
}

/// The place of a feed's or source's gas in `fluids`, where it is added when new. One that
/// delivers nothing brings no gas.
fn entry<'a>(net: &'a Network, fluids: &mut Vec<&'a Fluid>, own: Option<&'a Fluid>, active: bool) -> usize {
    if !active {
        return 0;
    }
    let same = |a: &Fluid, b: &Fluid| a.gas_properties() == b.gas_properties();
    let gas = own.filter(|own| !same(own, &net.fluid)).unwrap_or(&net.fluid);
    fluids.iter().position(|x| same(x, gas)).unwrap_or_else(|| {
        fluids.push(gas);
        fluids.len() - 1
    })
}

/// Bring one junction's shares into 0 to 1 and to multiples of [`STEP`]; they add up to 1.
fn round(shares: &mut [f64]) {
    let Some((first, others)) = shares.split_first_mut() else { return };
    let mut rest = 1.0;
    for w in others {
        *w = ((w.clamp(0.0, rest)) / STEP).round() * STEP;
        rest = (rest - *w).max(0.0);
    }
    *first = if rest < STEP / 2.0 { 0.0 } else { rest };
}

#[allow(clippy::cast_possible_truncation)]
fn steps(share: f64) -> i64 {
    (share / STEP).round() as i64
}

fn at_index(v: &[usize], i: usize) -> usize {
    v.get(i).copied().unwrap_or(0)
}
