//! The flows and temperatures of a steady liquid network at once.
//!
//! The coupling in [`super`] takes the branches and consumers at the temperatures `x` of the
//! junctions and returns the temperatures `G(x)` that the resulting flows bring about. Repeating
//! that need not settle: in a loop over a hill the densities drive a flow that carries the
//! temperatures they come from. [`Search`] finds the fixed point as the root of `G(x) − x`.
//!
//! **Newton's method** solves `(I − G′)·d = G(x) − x`. `G′·v` needs no matrix of its own:
//! temperatures `v` change the pressure balance of every branch and the draw of every consumer, the
//! last hydraulic factorisation turns that into flows, and the last thermal one the flows into
//! temperatures. The system is solved by GMRES (Saad, Y. & Schultz, M.H. (1986), SIAM J. Sci. Stat.
//! Comput. 7(3):856–869, doi:10.1137/0907058; within Newton's method Knoll, D.A. & Keyes, D.E.
//! (2004), J. Comput. Phys. 193(2):357–397, doi:10.1016/j.jcp.2003.08.010). It takes few
//! directions, because temperatures act on each other only through the flows around loops and the
//! draws of consumers.
//!
//! **Where Newton's steps do not come closer**, a path leads from a problem whose solution `a` is
//! known to the network's own: the solutions `x` of `x = λ·G(x) + (1 − λ)·a` from `λ = 0` to 1. The
//! temperatures of a network lie between bounds, so the path from almost every `a` arrives (Chow,
//! S.N., Mallet-Paret, J. & Yorke, J.A. (1978), Finding zeroes of maps: homotopy methods that are
//! constructive with probability one, Math. Comp. 32:887–899, doi:10.1090/S0025-5718-1978-0492046-9).
//! It may turn back in `λ` on its way, so it is followed by its length, with a step along the tangent
//! and Newton's method across it (Allgower, E.L. & Georg, K. (1990), Numerical Continuation Methods,
//! Springer, ch. 2 and 6). `G` has kinks where a flow reverses. The sign of `det(I − λ·G′)` gives the
//! direction beyond one (ibid., §2.1); the angle to the last tangent would not.

use super::hydraulic::Response;
use super::thermal::System;
use crate::linalg::Factor;

/// GMRES stops at this share of the right-hand side: for a step, and for a tangent, whose
/// determinant needs every direction in which temperatures act on each other.
const STEP: f64 = 1e-3;
const TANGENT: f64 = 1e-9;
/// Directions GMRES keeps at most.
const DIRECTIONS: usize = 100;
/// Newton's method ends where a quarter of its step comes no closer.
const LEAST_PART: f64 = 0.25;
/// Points taken from one start of a path.
const POINTS: u32 = 300;
/// First step along a path, as a share of the way from `a` to `G(a)`, and the least one.
const FIRST: f64 = 0.1;
const LEAST: f64 = 1e-7;
/// How close to the path a point must be, as a share of the same way.
const CLOSE: f64 = 1e-4;
/// Steps of Newton's method across the path before a shorter step along it.
const ACROSS: u32 = 8;

/// How water arriving at a junction changes its temperature with the flow of a branch.
pub(super) struct Arrival {
    pub branch: usize,
    /// 1 where the branch flows along its direction, else −1.
    pub along: f64,
    pub down: usize,
    /// Kelvin per kg/s.
    pub gain: f64,
}

/// A consumer whose draw depends on its supply temperature.
pub(super) struct Draw {
    pub inlet: usize,
    pub outlet: usize,
    /// kg/s per kelvin at the inlet.
    pub slope: f64,
    /// Kelvin at the outlet per kg/s.
    pub gain: f64,
}

/// `G` linearised at the last temperatures.
pub(super) struct Tangent<'a> {
    pub ends: Vec<(usize, usize)>,
    pub flows: Response<'a>,
    pub heat: Factor,
    pub rows: &'a System,
    /// Per branch: Pa of its pressure balance per kelvin of its mean temperature.
    pub drive: Vec<f64>,
    pub draws: Vec<Draw>,
    pub arrivals: Vec<Arrival>,
    /// Water from outside: (junction, kelvin per kg/s).
    pub entries: Vec<(usize, f64)>,
}

impl Tangent<'_> {
    /// `G′·v`, per junction.
    fn apply(&self, v: &[f64]) -> Vec<f64> {
        let nj = v.len();
        let pushes: Vec<f64> = (self.ends.iter().zip(&self.drive))
            .map(|(&(f, t), d)| d * f64::midpoint(at(v, f), at(v, t)))
            .collect();
        let mut draws = vec![0.0; nj];
        for d in &self.draws {
            let m = d.slope * at(v, d.inlet);
            add(&mut draws, d.inlet, -m);
            add(&mut draws, d.outlet, m);
        }
        let dq = self.flows.flows(&pushes, &draws);
        let mut by = vec![0.0; nj];
        for a in &self.arrivals {
            add(&mut by, a.down, a.gain * a.along * at(&dq, a.branch));
        }
        for d in &self.draws {
            add(&mut by, d.outlet, d.gain * d.slope * at(v, d.inlet));
        }
        if !self.entries.is_empty() {
            let mut out: Vec<f64> = draws.iter().map(|m| -m).collect();
            for (&(f, t), q) in self.ends.iter().zip(&dq) {
                add(&mut out, f, *q);
                add(&mut out, t, -q);
            }
            for &(j, gain) in &self.entries {
                add(&mut by, j, gain * at(&out, j));
            }
        }
        let mut x = vec![0.0; self.rows.size()];
        for (j, b) in by.iter().enumerate() {
            if let Some(slot) = self.rows.row(j).and_then(|r| x.get_mut(r)) {
                *slot = *b;
            }
        }
        self.heat.solve_vec(&mut x);
        (0..nj).map(|j| self.rows.row(j).map_or(0.0, |r| at(&x, r))).collect()
    }

    /// `d` with `(I − part·G′)·d = r` to `exact` of `r`, and a number of the sign of the matrix's
    /// determinant; `None` where they are not finite.
    fn solve(&self, r: &[f64], part: f64, exact: f64) -> Option<(Vec<f64>, f64)> {
        let size = norm(r);
        if size == 0.0 {
            return Some((vec![0.0; r.len()], 1.0));
        }
        let mut basis: Vec<Vec<f64>> = vec![r.iter().map(|x| x / size).collect()];
        // The columns of the triangular matrix, the rotations that made them and the right-hand side.
        let mut columns: Vec<Vec<f64>> = Vec::new();
        let mut turns: Vec<(f64, f64)> = Vec::new();
        let mut rhs = vec![size];
        let mut det = 1.0;
        while let (Some(v), true) = (basis.last(), columns.len() < DIRECTIONS) {
            let mut w: Vec<f64> = v.iter().zip(self.apply(v)).map(|(v, g)| v - part * g).collect();
            let mut h: Vec<f64> = Vec::with_capacity(basis.len() + 1);
            for b in &basis {
                let part = dot(b, &w);
                for (w, b) in w.iter_mut().zip(b) {
                    *w -= part * b;
                }
                h.push(part);
            }
            let rest = norm(&w);
            for (i, &(c, s)) in turns.iter().enumerate() {
                let (a, b) = (at(&h, i), h.get(i + 1).copied().unwrap_or(0.0));
                if let Some(x) = h.get_mut(i) {
                    *x = c * a + s * b;
                }
                if let Some(x) = h.get_mut(i + 1) {
                    *x = c * b - s * a;
                }
            }
            let last = h.last_mut()?;
            det = *last;
            let long = (*last * *last + rest * rest).sqrt();
            if !(long.is_finite() && long > 0.0) {
                return None;
            }
            let (c, s) = (*last / long, rest / long);
            *last = long;
            turns.push((c, s));
            columns.push(h);
            let g = rhs.pop()?;
            rhs.extend([c * g, -s * g]);
            if (s * g).abs() <= exact * size {
                break;
            }
            basis.push(w.iter().map(|x| x / rest).collect());
        }
        // Back substitution.
        let n = columns.len();
        let mut y = rhs;
        y.truncate(n);
        for (k, column) in columns.iter().enumerate().rev() {
            let yk = at(&y, k) / at(column, k);
            for (y, a) in y.iter_mut().zip(column).take(k) {
                *y -= a * yk;
            }
            if let Some(slot) = y.get_mut(k) {
                *slot = yk;
            }
        }
        let mut d = vec![0.0; r.len()];
        for (b, y) in basis.iter().zip(&y) {
            for (d, b) in d.iter_mut().zip(b) {
                *d += y * b;
            }
        }
        d.iter().all(|x| x.is_finite()).then_some((d, det))
    }
}

/// The search for the fixed point. The caller computes `G` at [`Search::x`] and calls
/// [`Search::next`], until that says it is found.
pub(super) struct Search {
    /// The temperatures to take the network at, per junction.
    pub x: Vec<f64>,
    /// Temperatures to start paths from, the last one first.
    starts: Vec<Vec<f64>>,
    way: Way,
}

enum Way {
    /// A first point.
    Fresh,
    /// Newton's method at `from + part·step`, where `gap` was the distance at `from`.
    Newton {
        from: Vec<f64>,
        step: Vec<f64>,
        gap: f64,
        part: f64,
    },
    Path(Path),
}

struct Path {
    a: Vec<f64>,
    share: f64,
    /// The length by which `λ` is measured, K; 0 until `G(a)` is known.
    scale: f64,
    /// The last point on the path, the tangent there in `x` and in `λ`, and the step from it.
    from: Vec<f64>,
    from_share: f64,
    along: Vec<f64>,
    along_share: f64,
    step: f64,
    /// Steps taken across, and the distance before the last one.
    across: u32,
    last: f64,
    points: u32,
}

/// What a search is at.
#[derive(PartialEq)]
pub(super) enum State {
    Searching,
    /// `x` is within the tolerance of the fixed point.
    Found,
    /// No start is left.
    Lost,
}

impl Search {
    /// From the temperatures `x`; `starts` are the ones paths begin at if need be.
    pub(super) fn new(x: &[f64], starts: Vec<Vec<f64>>) -> Search {
        Search { x: x.to_vec(), starts, way: Way::Fresh }
    }

    /// The next point after `g = G(x)`, whose derivative is `tangent`.
    pub(super) fn next(&mut self, g: &[f64], tangent: Option<&Tangent<'_>>, tolerance: f64) -> State {
        let gap = difference(g, &self.x);
        let size = norm(&gap);
        let Some(tangent) = tangent else { return self.fail() };
        match &mut self.way {
            Way::Newton { gap: last, part, .. } if size > (1.0 - 1e-4 * *part) * *last => self.fail(),
            Way::Fresh | Way::Newton { .. } => {
                let Some((step, _)) = tangent.solve(&gap, 1.0, STEP) else { return self.fail() };
                if largest(&step).max(largest(&gap)) <= tolerance {
                    return State::Found;
                }
                let from = self.x.clone();
                go(&mut self.x, &from, &step, 1.0);
                self.way = Way::Newton { from, step, gap: size, part: 1.0 };
                State::Searching
            }
            Way::Path(path) => match path.next(&mut self.x, g, tangent) {
                Some(true) => {
                    self.way = Way::Fresh;
                    self.next(g, Some(tangent), tolerance)
                }
                Some(false) => State::Searching,
                None => self.restart(),
            },
        }
    }

    /// The network has no solution at `x`, or none closer.
    pub(super) fn fail(&mut self) -> State {
        match &mut self.way {
            Way::Newton { from, step, part, .. } if *part > LEAST_PART => {
                *part *= 0.5;
                go(&mut self.x, from, step, *part);
                State::Searching
            }
            Way::Newton { from, .. } => {
                let from = core::mem::take(from);
                self.begin(from)
            }
            Way::Path(path) => {
                if !path.shorten() {
                    return self.restart();
                }
                path.predict(&mut self.x);
                State::Searching
            }
            Way::Fresh => self.restart(),
        }
    }

    fn restart(&mut self) -> State {
        match self.starts.pop() {
            Some(a) => self.begin(a),
            None => State::Lost,
        }
    }

    fn begin(&mut self, a: Vec<f64>) -> State {
        self.x.clone_from(&a);
        self.way = Way::Path(Path {
            share: 0.0,
            scale: 0.0,
            from: a.clone(),
            from_share: 0.0,
            along: Vec::new(),
            along_share: 1.0,
            step: FIRST,
            across: 0,
            last: f64::INFINITY,
            points: 0,
            a,
        });
        State::Searching
    }
}

impl Path {
    /// The next point after `g = G(x)`: true at the end of the path, `None` where it is lost.
    fn next(&mut self, x: &mut [f64], g: &[f64], tangent: &Tangent<'_>) -> Option<bool> {
        self.points += 1;
        // Behind its start the path leads nowhere.
        if self.points > POINTS || self.from_share < 0.0 {
            return None;
        }
        let toward = difference(g, &self.a);
        if self.scale == 0.0 {
            self.scale = largest(&toward).max(1.0) * (g.len() as f64).sqrt();
        }
        let back = difference(&self.a, x);
        let miss: Vec<f64> = toward.iter().zip(&back).map(|(d, b)| self.share * d + b).collect();
        let size = norm(&miss);
        let (by_share, det) = tangent.solve(&toward, self.share, TANGENT)?;
        if size <= CLOSE * self.scale {
            if self.share >= 1.0 {
                return Some(true);
            }
            let long = (1.0 + dot(&by_share, &by_share) / (self.scale * self.scale)).sqrt();
            let along = 1.0_f64.copysign(det) / long;
            self.along = by_share.iter().map(|v| v / self.scale * along).collect();
            self.along_share = along;
            if self.across <= 2 {
                self.step *= 2.0;
            } else if self.across > 4 {
                self.step *= 0.7;
            }
            self.from.copy_from_slice(x);
            self.from_share = self.share;
            (self.across, self.last) = (0, f64::INFINITY);
            self.predict(x);
        } else if self.across >= ACROSS || (self.across > 1 && size > 0.7 * self.last) || size.is_nan() {
            if !self.shorten() {
                return None;
            }
            self.predict(x);
        } else {
            self.last = size;
            self.across += 1;
            let (step, _) = tangent.solve(&miss, self.share, STEP)?;
            let share = if self.share >= 1.0 {
                0.0
            } else {
                -dot(&self.along, &step) / (self.along_share * self.scale + dot(&self.along, &by_share))
            };
            for ((x, d), s) in x.iter_mut().zip(&step).zip(&by_share) {
                *x += d + s * share;
            }
            self.share += share;
        }
        Some(false)
    }

    /// A step along the tangent, not beyond the end.
    fn predict(&mut self, x: &mut [f64]) {
        let rest = (1.0 - self.from_share) / self.along_share;
        let last = rest > 0.0 && rest <= self.step;
        let step = if last { rest } else { self.step };
        self.share = if last { 1.0 } else { self.from_share + step * self.along_share };
        go(x, &self.from, &self.along, step * self.scale);
    }

    fn shorten(&mut self) -> bool {
        self.step *= 0.25;
        (self.across, self.last) = (0, f64::INFINITY);
        self.step >= LEAST && !self.along.is_empty()
    }
}

/// `x = from + part·step`.
fn go(x: &mut [f64], from: &[f64], step: &[f64], part: f64) {
    for ((x, from), d) in x.iter_mut().zip(from).zip(step) {
        *x = from + part * d;
    }
}

/// `a − b`, 0 where a junction without supply has no temperature.
fn difference(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(a, b)| if a.is_finite() && b.is_finite() { a - b } else { 0.0 }).collect()
}

/// The largest value without its sign.
pub(super) fn largest(v: &[f64]) -> f64 {
    v.iter().fold(0.0, |m, x| if x.abs() > m || x.is_nan() { x.abs() } else { m })
}

/// The Euclidean length.
fn norm(v: &[f64]) -> f64 {
    dot(v, v).sqrt()
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn at(v: &[f64], i: usize) -> f64 {
    v.get(i).copied().unwrap_or(0.0)
}

fn add(v: &mut [f64], i: usize, x: f64) {
    if let Some(slot) = v.get_mut(i) {
        *slot += x;
    }
}
