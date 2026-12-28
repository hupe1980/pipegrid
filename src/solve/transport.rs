//! The water in the pipes over time: plug flow, exact for flows held constant during a step.
//!
//! Hydraulics settle within a step and water keeps its order in a pipe (Benonysson, A. (1991),
//! Dynamic Modelling and Operational Optimization of District Heating Systems, DTU; van der
//! Heijde, B. et al. (2017), Energy Conversion and Management 151:158–169,
//! doi:10.1016/j.enconman.2017.08.072). A pipe holds [`Parcel`]s whose temperature along the
//! pipe is `base + swing·exp(−e)`, `e` linear in position. Cooling towards surroundings at
//! `T_a` with rate `k = U′·L/(M·c_p)`, splitting and entering all keep that form, so a pipe is
//! not discretised in space or time. Where streams meet, and where one pipe hands over to the
//! next, the water passes on as its mean over the step.
//!
//! The flow-weighted mean temperature leaving during a step is affine in the entering one,
//! `T_out = a·T_in + b`, the form of a steady element ([`super::thermal`]). With constant
//! inputs it is the steady exponential.
//!
//! A pipe wall at the water's temperature slows a front by its share of the heat capacity and
//! leaves the steady state unchanged: it counts as extra water mass.

use std::collections::VecDeque;

use crate::math::{exp, exp_m1};

/// Parcels a pipe may hold. Beyond it, the neighbours that differ least merge.
const MAX_PARCELS: usize = 512;

/// Water in order from the pipe's `from` end to its `to` end.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Parcel {
    mass: f64,
    /// K.
    base: f64,
    /// K; the excess over `base` at exponent 0.
    swing: f64,
    /// Exponents (≥ 0) at the two ends; linear in between.
    from: f64,
    to: f64,
}

impl Parcel {
    fn mean(&self) -> f64 {
        self.base + self.swing * mean_exp(self.from, self.to)
    }

    fn uniform(mass: f64, t: f64) -> Parcel {
        Parcel { mass, base: t, swing: 0.0, from: 0.0, to: 0.0 }
    }

    /// Cooling by the factor `keep` towards `ta`.
    fn cool(&mut self, ta: f64, keep: f64) {
        self.base = ta + (self.base - ta) * keep;
        self.swing *= keep;
    }
}

/// The mean of `exp(−e)` for `e` from `p` to `q`, both ≥ 0.
fn mean_exp(p: f64, q: f64) -> f64 {
    let d = (q - p).abs();
    exp(-p.min(q)) * if d < 1e-8 { 1.0 - d / 2.0 } else { -exp_m1(-d) / d }
}

/// What one pipe does during a step.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Move {
    /// kg/s, positive from `from` to `to`; 0 for standing water.
    pub flow: f64,
    /// Temperature of the surroundings, K.
    pub ambient: f64,
    /// `U′·L/c_p`, kg/s: the exponent of a residence time t is `loss·t/M`.
    pub loss: f64,
}

/// The water in one pipe.
#[derive(Clone, Debug, Default)]
struct Contents {
    /// kg, with the wall's share.
    mass: f64,
    parcels: VecDeque<Parcel>,
}

impl Contents {
    /// The parcel `i` places from the outlet, seen with the outlet at its `to` end.
    fn nth_leaving(&self, i: usize, forward: bool) -> Option<Parcel> {
        if forward {
            self.parcels.len().checked_sub(i + 1).and_then(|k| self.parcels.get(k)).copied()
        } else {
            self.parcels.get(i).map(|p| Parcel { from: p.to, to: p.from, ..*p })
        }
    }

    /// `T_out = a·T_in + b` over a step of `dt` seconds.
    fn transfer(&self, mv: Move, dt: f64) -> (f64, f64) {
        let leaving = mv.flow.abs() * dt;
        if self.mass <= 0.0 || leaving <= 0.0 {
            return (1.0, 0.0);
        }
        // Exponent per kg waiting ahead of the water: it leaves after mass/flow seconds.
        let per_kg = mv.loss / (self.mass * mv.flow.abs());
        let (mut gone, mut sum) = (0.0, 0.0);
        for i in 0..self.parcels.len() {
            let Some(p) = self.nth_leaving(i, mv.flow > 0.0) else { break };
            let take = p.mass.min(leaving - gone);
            if take <= 0.0 {
                break;
            }
            let share = take / p.mass;
            let (first, last) = (per_kg * gone, per_kg * (gone + take));
            let cut = p.to + (p.from - p.to) * share;
            sum += take
                * (mv.ambient
                    + (p.base - mv.ambient) * mean_exp(first, last)
                    + p.swing * mean_exp(p.to + first, cut + last));
            gone += take;
        }
        // What passes the whole pipe within the step.
        let through = if leaving > self.mass { 1.0 - self.mass / leaving } else { 0.0 };
        let kept = through * exp(-per_kg * self.mass);
        (kept, sum / leaving + (through - kept) * mv.ambient)
    }

    /// Advance by `dt` seconds with water entering at `t_in`.
    fn advance(&mut self, mv: Move, t_in: f64, dt: f64) {
        if self.mass <= 0.0 {
            return;
        }
        let rate = mv.loss / self.mass;
        let keep = exp(-rate * dt);
        let entering = mv.flow.abs() * dt;
        let forward = mv.flow > 0.0;
        // Out at the outlet.
        let mut rest = entering;
        while rest > 0.0 {
            let Some(p) = (if forward { self.parcels.back_mut() } else { self.parcels.front_mut() }) else {
                break;
            };
            if p.mass <= rest {
                rest -= p.mass;
                if forward {
                    self.parcels.pop_back();
                } else {
                    self.parcels.pop_front();
                }
            } else {
                let share = rest / p.mass;
                if forward {
                    p.to += (p.from - p.to) * share;
                } else {
                    p.from += (p.to - p.from) * share;
                }
                p.mass -= rest;
                rest = 0.0;
            }
        }
        for p in &mut self.parcels {
            p.cool(mv.ambient, keep);
        }
        if entering > 0.0 {
            // In at the inlet: the first of it has been cooling longest.
            let mass = entering.min(self.mass);
            let oldest = rate * dt * (mass / entering);
            let (from, to) = if forward { (0.0, oldest) } else { (oldest, 0.0) };
            let new = Parcel { mass, base: mv.ambient, swing: t_in - mv.ambient, from, to };
            if forward {
                self.parcels.push_front(new);
            } else {
                self.parcels.push_back(new);
            }
            if self.parcels.len() > MAX_PARCELS {
                self.merge();
            }
        }
    }

    /// Merge the neighbours whose mixing moves the least heat, a quarter of them at a time.
    fn merge(&mut self) {
        let mut cost: Vec<(f64, usize)> = self
            .parcels
            .iter()
            .zip(self.parcels.iter().skip(1))
            .enumerate()
            .map(|(i, (a, b))| (a.mass * b.mass / (a.mass + b.mass) * (a.mean() - b.mean()).abs(), i))
            .collect();
        cost.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let mut joined = vec![false; self.parcels.len() + 1];
        for &(_, i) in cost.iter().take(MAX_PARCELS / 4) {
            // Pairs do not overlap: neither neighbour is part of another pair.
            let free = |j: usize| !joined.get(j).copied().unwrap_or(true);
            if free(i) && free(i + 1) && (i == 0 || free(i - 1)) {
                if let Some(slot) = joined.get_mut(i) {
                    *slot = true;
                }
            }
        }
        let old = std::mem::take(&mut self.parcels);
        let mut old = old.into_iter().enumerate();
        while let Some((i, a)) = old.next() {
            let pair = joined.get(i).copied().unwrap_or(false);
            match if pair { old.next() } else { None } {
                Some((_, b)) => {
                    let mass = a.mass + b.mass;
                    let t = (a.mass * a.mean() + b.mass * b.mean()) / mass;
                    self.parcels.push_back(Parcel::uniform(mass, t));
                }
                None => self.parcels.push_back(a),
            }
        }
    }

    /// Σ mass·h(T), J, with `h` the specific enthalpy.
    fn heat(&self, h: &dyn Fn(f64) -> f64) -> f64 {
        self.parcels.iter().map(|p| p.mass * h(p.mean())).sum()
    }

    /// The temperature at one end of the pipe.
    fn end(&self, to: bool) -> Option<f64> {
        let p = if to { self.parcels.back() } else { self.parcels.front() }?;
        Some(p.base + p.swing * exp(-(if to { p.to } else { p.from })))
    }
}

/// The water in every pipe of a network, and the length of a step.
#[derive(Clone, Debug)]
pub(crate) struct Water {
    dt: f64,
    pipes: Vec<Contents>,
}

impl Water {
    /// The steady state: per pipe its mass (kg, wall included), move and inlet temperature.
    pub(crate) fn steady(dt: f64, pipes: impl Iterator<Item = (f64, Move, f64)>) -> Water {
        let pipes = pipes
            .map(|(mass, mv, t_in)| {
                let whole = if mv.flow == 0.0 {
                    Parcel::uniform(mass, mv.ambient)
                } else {
                    let end = mv.loss / mv.flow.abs();
                    let (from, to) = if mv.flow > 0.0 { (0.0, end) } else { (end, 0.0) };
                    Parcel { mass, base: mv.ambient, swing: t_in - mv.ambient, from, to }
                };
                Contents { mass, parcels: if mass > 0.0 { VecDeque::from([whole]) } else { VecDeque::new() } }
            })
            .collect();
        Water { dt, pipes }
    }

    /// Seconds per step.
    pub(crate) fn dt(&self) -> f64 {
        self.dt
    }

    /// `T_out = a·T_in + b` of pipe `i` over the next step.
    pub(crate) fn transfer(&self, i: usize, mv: Move) -> (f64, f64) {
        self.pipes.get(i).map_or((1.0, 0.0), |c| c.transfer(mv, self.dt))
    }

    /// Advance pipe `i` by one step; returns the heat its contents gained, J.
    pub(crate) fn advance(&mut self, i: usize, mv: Move, t_in: f64, h: &dyn Fn(f64) -> f64) -> f64 {
        let dt = self.dt;
        self.pipes.get_mut(i).map_or(0.0, |c| {
            let before = c.heat(h);
            c.advance(mv, t_in, dt);
            c.heat(h) - before
        })
    }

    /// The mean temperature over the next step of the water standing at the `from` or `to` end of
    /// pipe `i`; `None` for a pipe without volume.
    pub(crate) fn standing(&self, i: usize, to: bool, mv: Move) -> Option<f64> {
        let c = self.pipes.get(i)?;
        Some(mv.ambient + (c.end(to)? - mv.ambient) * mean_exp(0.0, mv.loss / c.mass * self.dt))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const TA: f64 = 283.0;

    fn mv(flow: f64) -> Move {
        Move { flow, ambient: TA, loss: 0.3 }
    }

    fn filled(mass: f64, flow: f64, t_in: f64) -> Contents {
        Water::steady(1.0, [(mass, mv(flow), t_in)].into_iter()).pipes.remove(0)
    }

    fn mass(c: &Contents) -> f64 {
        c.parcels.iter().map(|p| p.mass).sum()
    }

    /// Constant inputs reproduce `T_a + (T_in − T_a)·e^(−loss/flow)` for any step length.
    #[test]
    fn steady_inputs_stay_steady() {
        for flow in [2.0, -2.0] {
            for dt in [1.0, 37.0, 50.0, 1e4] {
                let mut c = filled(100.0, flow, 350.0);
                for _ in 0..200 {
                    let (a, b) = c.transfer(mv(flow), dt);
                    let expected = TA + 67.0 * exp(-0.3 / 2.0);
                    assert!((a * 350.0 + b - expected).abs() < 1e-10, "{flow} {dt}");
                    c.advance(mv(flow), 350.0, dt);
                    assert!((mass(&c) - 100.0).abs() < 1e-9);
                }
            }
        }
    }

    /// 100 kg at 2 kg/s: a step at the inlet reaches the outlet after exactly 50 s.
    #[test]
    fn a_front_arrives_after_its_travel_time() {
        let mut c = filled(100.0, 2.0, 350.0);
        let cooled = exp(-0.15);
        for k in 0..12 {
            let (a, b) = c.transfer(mv(2.0), 8.0);
            // Seconds of the step after the front has arrived.
            let warm = (8.0 * f64::from(k + 1) - 50.0).clamp(0.0, 8.0) / 8.0;
            let expected = TA + (67.0 + 10.0 * warm) * cooled;
            assert!((a * 360.0 + b - expected).abs() < 1e-10, "step {k}");
            c.advance(mv(2.0), 360.0, 8.0);
        }
    }

    /// Water that turns round has cooled for the whole time it was in the pipe.
    #[test]
    fn reversed_water_keeps_its_age() {
        let mut c = filled(100.0, 2.0, TA);
        c.advance(mv(2.0), 350.0, 10.0); // 20 kg in at `from`, 0–10 s old
        c.advance(mv(0.0), f64::NAN, 30.0); // stands
        let (a, b) = c.transfer(mv(-2.0), 10.0); // the last in is the first out
        assert!(a.abs() < 1e-15);
        // Age on leaving: 30 s for the last drop in, 50 s for the first.
        let rate = 0.3 / 100.0;
        assert!((b - (TA + 67.0 * mean_exp(30.0 * rate, 50.0 * rate))).abs() < 1e-10);
    }

    #[test]
    fn a_long_step_flushes_the_pipe() {
        let mut c = filled(100.0, 2.0, 350.0);
        c.advance(mv(2.0), 320.0, 500.0);
        assert_eq!(c.parcels.len(), 1);
        assert!((c.end(true).unwrap_or(0.0) - (TA + 37.0 * exp(-0.15))).abs() < 1e-10);
        let (a, _) = c.transfer(mv(2.0), 500.0);
        assert!((a - 0.9 * exp(-0.15)).abs() < 1e-12);
    }

    /// Slow pipes stay bounded, keep their mass and heat, and keep a front sharp.
    #[test]
    fn parcels_merge_without_losing_heat() {
        let slow = Move { flow: 0.01, ambient: TA, loss: 0.0 };
        let mut c = Water::steady(1.0, [(100.0, slow, 320.0)].into_iter()).pipes.remove(0);
        let mut expected = 100.0 * 320.0;
        for k in 0..12_000 {
            let t_in = if k < 9500 { 320.0 } else { 350.0 } + 0.1 * f64::from(k % 7);
            let (a, b) = c.transfer(slow, 1.0);
            expected += 0.01 * (t_in - (a * t_in + b));
            c.advance(slow, t_in, 1.0);
            assert!(c.parcels.len() <= MAX_PARCELS);
        }
        assert!((c.heat(&|t| t) - expected).abs() < 1e-6 * expected);
        assert!((mass(&c) - 100.0).abs() < 1e-9);
        let blurred: f64 =
            c.parcels.iter().filter(|p| (325.0..345.0).contains(&p.mean())).map(|p| p.mass).sum();
        assert!(blurred < 1.0, "{blurred} kg of 100 between the two temperatures");
    }
}
