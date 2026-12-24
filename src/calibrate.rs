//! Calibration: which roughness, heat loss and demand explain a few sensors.
//!
//! [`Network::calibrate`] fits one positive factor per [`Group`] by weighted least squares, the
//! residuals in units of each sensor's `sigma`. The method is Levenberg–Marquardt (Marquardt,
//! D.W. (1963), SIAM Journal on Applied Mathematics 11(2):431–441, doi:10.1137/0111030) on the
//! logarithms of the factors, with central differences. Standard errors come from
//! `(JᵀJ)⁻¹` at the solution (Bard, Y. (1974), Nonlinear Parameter Estimation, Academic Press,
//! ch. 7). [`Network::score`] compares any schedule with sensors without fitting, for weeks
//! that were kept back.
#![deny(clippy::indexing_slicing)]

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Mutex, PoisonError};

use crate::batch::Batch;
use crate::error::{ElementRef, Error, Kind, NotConverged, Problem, Stage};
use crate::math::{exp, ln};
use crate::model::{ConsumerId, Network, PipeId};
use crate::results::Values;
use crate::solve::Options;

/// Relative change of a factor for a central difference. Its truncation error is of the order
/// 10⁻⁴; the solver's tolerance adds about 5 mK per unit.
const DIFFERENCE: f64 = 0.01;
/// Largest change of a factor's logarithm in one iteration.
const STRIDE: f64 = 1.0;
/// Factors outside 1/100 to 100 mean the model is wrong, not the parameter.
const BOUND: f64 = 100.0;
const MAX_ITERATIONS: u32 = 50;
/// A group whose effect the other groups reproduce to this share (1 − R²) is not identifiable.
const DISTINCT: f64 = 1e-4;

/// Readings of one numeric result column of one element, one per scenario or time step.
#[derive(Clone, Debug, PartialEq)]
pub struct Sensor {
    /// The element's kind.
    pub kind: Kind,
    /// A numeric column of its result table, such as `t_in_c`, `p_bar` or `mdot_kg_per_s`.
    pub column: String,
    /// The element.
    pub id: usize,
    /// One reading per scenario in the column's unit; `NaN` where there is none.
    pub readings: Vec<f64>,
    /// The standard deviation of a reading's error, in the column's unit (> 0).
    pub sigma: f64,
}

impl Sensor {
    /// Readings of `column` at element `id`, each uncertain by `sigma`.
    #[must_use]
    pub fn new(kind: Kind, column: &str, id: usize, readings: Vec<f64>, sigma: f64) -> Sensor {
        Sensor { kind, column: column.into(), id, readings, sigma }
    }
}

/// What a [`Group`] scales.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Quantity {
    /// The heat-loss coefficient of pipes.
    HeatLoss,
    /// The roughness of pipes.
    Roughness,
    /// The heat demand of consumers, in the network and in the batch.
    Demand,
}

/// Elements that share one unknown factor.
#[derive(Clone, Debug, PartialEq)]
pub struct Group {
    /// The name in results and errors.
    pub name: String,
    /// What the factor multiplies.
    pub quantity: Quantity,
    /// The pipes or consumers.
    pub ids: Vec<usize>,
}

impl Group {
    /// One factor on the heat loss of `pipes`.
    #[must_use]
    pub fn heat_loss(name: &str, pipes: &[PipeId]) -> Group {
        Group::of(name, Quantity::HeatLoss, pipes.iter().map(|p| p.index()))
    }

    /// One factor on the roughness of `pipes`.
    #[must_use]
    pub fn roughness(name: &str, pipes: &[PipeId]) -> Group {
        Group::of(name, Quantity::Roughness, pipes.iter().map(|p| p.index()))
    }

    /// One factor on the heat demand of `consumers`.
    #[must_use]
    pub fn demand(name: &str, consumers: &[ConsumerId]) -> Group {
        Group::of(name, Quantity::Demand, consumers.iter().map(|c| c.index()))
    }

    fn of(name: &str, quantity: Quantity, ids: impl Iterator<Item = usize>) -> Group {
        Group { name: name.into(), quantity, ids: ids.collect() }
    }

    fn kind(&self) -> Kind {
        match self.quantity {
            Quantity::HeatLoss | Quantity::Roughness => Kind::Pipe,
            Quantity::Demand => Kind::Consumer,
        }
    }

    fn scale(&self, net: &mut Network, batch: &mut Batch, factor: f64) {
        for &id in &self.ids {
            match self.quantity {
                Quantity::HeatLoss => {
                    if let Some(p) = net.pipes.get_mut(id) {
                        p.heat_loss.0 *= factor;
                    }
                }
                Quantity::Roughness => {
                    if let Some(p) = net.pipes.get_mut(id) {
                        p.roughness.0 *= factor;
                    }
                }
                Quantity::Demand => {
                    if let Some(c) = net.consumers.get_mut(id) {
                        c.demand.0 *= factor;
                    }
                }
            }
        }
        if self.quantity == Quantity::Demand {
            batch.scale_demand(&self.ids, factor);
        }
    }
}

/// How far the model is from one sensor.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Score {
    /// The number of readings compared.
    pub readings: usize,
    /// Mean of model minus reading, in the column's unit.
    pub bias: f64,
    /// Mean absolute error.
    pub mae: f64,
    /// Root mean square error.
    pub rmse: f64,
    /// The scenario with the largest error, and model minus reading there.
    pub worst: (usize, f64),
}

/// The fitted factor of one group.
#[derive(Clone, Debug, PartialEq)]
pub struct Factor {
    /// The group's name.
    pub name: String,
    /// The factor.
    pub value: f64,
    /// Its standard error. It covers the sensors' noise; where the model misses the readings
    /// by more than that ([`Calibration::misfit`] above 1), it is widened by the misfit.
    pub std_error: f64,
}

/// The result of [`Network::calibrate`].
#[derive(Clone, Debug)]
pub struct Calibration {
    /// One factor per group, in order.
    pub factors: Vec<Factor>,
    /// The network with the factors applied.
    pub network: Network,
    /// Consumers and the factor on their demand.
    demand: Vec<(Vec<usize>, f64)>,
    /// The remaining error per sensor, in order.
    pub scores: Vec<Score>,
    /// Root mean square residual in units of sigma, per degree of freedom: about 1 when the
    /// model explains the readings to within the sensors' noise.
    pub misfit: f64,
    /// Iterations taken.
    pub iterations: u32,
}

impl Calibration {
    /// Apply the demand factors to the `heat_kw` profiles of any schedule for
    /// [`Calibration::network`]. Demand from the network itself or through `heat_factor` is
    /// corrected already.
    #[must_use]
    pub fn correct(&self, mut batch: Batch) -> Batch {
        for (consumers, factor) in &self.demand {
            batch.scale_demand(consumers, *factor);
        }
        batch
    }
}

/// Every problem of sensors and groups at once.
fn check(net: &Network, batch: &Batch, sensors: &[Sensor], groups: &[Group]) -> Result<(), Error> {
    let mut problems = Vec::new();
    let mut problem = |element: ElementRef, field: &'static str, rule: String, fix: &str| {
        problems.push(Problem { element, field, rule, fix: fix.into() });
    };
    let empty = crate::Solution::unsolved(&Network::with_fluid(net.fluid.clone()));
    for (n, s) in sensors.iter().enumerate() {
        let e = ElementRef::new(s.kind, s.id, None);
        if s.id >= net.count(s.kind) || matches!(s.kind, Kind::Network | Kind::Fluid) {
            problem(
                e.clone(),
                "sensor",
                format!("sensor {n} reads it, but it does not exist"),
                "give an existing element",
            );
        }
        let numeric = |c: &crate::Column| c.name == s.column && matches!(c.values, Values::F64(_));
        if !empty.table(s.kind).columns.iter().any(numeric) {
            let column = crate::error::escape(&s.column);
            problem(
                e.clone(),
                "sensor",
                format!("sensor {n} reads \"{column}\", not a numeric column of its table"),
                "use a result column such as t_in_c, p_bar or mdot_kg_per_s",
            );
        }
        if s.readings.len() != batch.len() {
            let rule = format!("sensor {n} has {} readings for {} scenarios", s.readings.len(), batch.len());
            problem(e.clone(), "sensor", rule, "give one reading per scenario, NaN where there is none");
        }
        if s.readings.iter().any(|r| r.is_infinite()) || s.readings.iter().all(|r| r.is_nan()) {
            let rule = format!("sensor {n} has an infinite reading or none at all");
            problem(e.clone(), "sensor", rule, "give finite readings");
        }
        if !(s.sigma.is_finite() && s.sigma > 0.0) {
            problem(
                e,
                "sensor",
                format!("sensor {n} has sigma {}", s.sigma),
                "give its standard deviation, above 0",
            );
        }
    }
    if sensors.is_empty() {
        problem(ElementRef::network(), "sensor", "there is none".into(), "give at least one sensor");
    }
    for (n, g) in groups.iter().enumerate() {
        let name = crate::error::escape(&g.name);
        if g.ids.is_empty() || groups.iter().take(n).any(|o| o.name == g.name) {
            let rule = format!("group \"{name}\" is empty or its name is taken");
            problem(
                ElementRef::network(),
                "group",
                rule,
                "give each group a name of its own and its elements",
            );
        }
        for (i, &id) in g.ids.iter().enumerate() {
            let taken = |o: &Group| o.quantity == g.quantity && o.ids.contains(&id);
            let repeated = g.ids.iter().take(i).any(|x| *x == id) || groups.iter().take(n).any(taken);
            if id >= net.count(g.kind()) || repeated {
                let rule =
                    format!("group \"{name}\" names it, but it does not exist or already has a factor");
                problem(
                    ElementRef::new(g.kind(), id, None),
                    "group",
                    rule,
                    "give each element once per quantity",
                );
            }
        }
    }
    if problems.is_empty() { Ok(()) } else { Err(Error::Invalid(problems)) }
}

impl Network {
    /// Compare a batch with sensors. Score a calibrated network on weeks that were not used
    /// for fitting, and with and without [`Batch::time_step`] to see what delays explain.
    ///
    /// # Errors
    /// [`Error::Invalid`] with every problem of the sensors or profiles, or the first error of
    /// a scenario that has a reading.
    pub fn score(&self, batch: &Batch, sensors: &[Sensor], options: &Options) -> Result<Vec<Score>, Error> {
        check(self, batch, sensors, &[])?;
        Ok(scores(&self.predict(batch, sensors, options)?, sensors))
    }

    /// Per sensor the model's value for every scenario.
    fn predict(&self, batch: &Batch, sensors: &[Sensor], options: &Options) -> Result<Vec<Vec<f64>>, Error> {
        let fields = batch.check(self)?;
        let mut kinds: Vec<Kind> = sensors.iter().map(|s| s.kind).collect();
        kinds.sort_unstable_by_key(|k| *k as u8);
        kinds.dedup();
        let (rows, _) = self.map_batch(batch, &fields, options, |_, solution| {
            let tables: Vec<_> = kinds.iter().map(|&k| (k, solution.table(k))).collect();
            let value = |s: &Sensor| {
                let table = &tables.iter().find(|(k, _)| *k == s.kind)?.1;
                match table.column(&s.column)? {
                    Values::F64(v) => v.get(s.id).copied(),
                    _ => None,
                }
            };
            Ok(sensors.iter().map(|s| value(s).unwrap_or(f64::NAN)).collect::<Vec<f64>>())
        })?;
        let mut out = vec![vec![f64::NAN; batch.len()]; sensors.len()];
        for (k, row) in rows.into_iter().enumerate() {
            let read = |s: &Sensor| s.readings.get(k).is_some_and(|r| !r.is_nan());
            match row {
                Ok(row) => {
                    for ((s, v), column) in sensors.iter().zip(row).zip(&mut out) {
                        if v.is_nan() && read(s) {
                            return Err(Error::Infeasible {
                                element: ElementRef::new(s.kind, s.id, None),
                                message: format!(
                                    "scenario {k} has a reading of its {}, but no result",
                                    s.column
                                ),
                                fix: "put it in service there or drop the reading".into(),
                            });
                        }
                        if let Some(slot) = column.get_mut(k) {
                            *slot = v;
                        }
                    }
                }
                Err(e) if sensors.iter().any(read) => return Err(e),
                Err(_) => {}
            }
        }
        Ok(out)
    }

    /// Fit one factor per group so that the batch explains the sensors.
    ///
    /// Use it with [`Batch::time_step`] when temperatures change: a steady model blames
    /// delays on the parameters. Then [`score`](Network::score) the result on readings that
    /// were kept back.
    ///
    /// ```
    /// use pipegrid::prelude::*;
    /// use pipegrid::{Batch, Group, Kind, Sensor};
    ///
    /// let mut net = Network::new();
    /// let [plant, home] = net.junctions();
    /// net.add(Feed::new(plant, bar(6.0), celsius(80.0)));
    /// let old = net.add(Pipe::new(plant, home, m(1000.0), mm(80.0)).heat_loss(w_per_mk(0.2)));
    /// net.add(Sink::new(home, kg_per_s(1.0)));
    ///
    /// // A thermometer at the home, ±0.1 K: the pipe loses more than the drawings say.
    /// let hours = Batch::new(3);
    /// let readings = [Sensor::new(Kind::Junction, "t_c", home.index(), vec![75.17, 75.25, 75.21], 0.1)];
    /// let fit = net.calibrate(&hours, &readings, &[Group::heat_loss("old pipe", &[old])], &Options::default())?;
    /// assert!((fit.factors[0].value - 1.48).abs() < 0.05);
    /// assert!(fit.factors[0].std_error < 0.05);
    /// assert!(fit.network[old].heat_loss.0 > 0.28);
    /// # Ok::<(), Error>(())
    /// ```
    ///
    /// # Errors
    /// As [`Network::score`]; [`Error::Infeasible`] naming a group the sensors cannot tell
    /// from the others, or whose factor leaves 1/100 to 100; [`Error::Limit`] when readings
    /// times groups exceed [`Limits::elements`](crate::Limits::elements);
    /// [`Error::NotConverged`] after 50 iterations.
    pub fn calibrate(
        &self,
        batch: &Batch,
        sensors: &[Sensor],
        groups: &[Group],
        options: &Options,
    ) -> Result<Calibration, Error> {
        check(self, batch, sensors, groups)?;
        let n = groups.len();
        let count = sensors.iter().flat_map(|s| &s.readings).filter(|r| !r.is_nan()).count();
        if n == 0 || count <= n {
            return Err(Error::Invalid(vec![Problem {
                element: ElementRef::network(),
                field: "group",
                rule: format!("{count} readings cannot fit {n} factors"),
                fix: "give at least one group and more readings than groups".into(),
            }]));
        }
        let cells = count.saturating_mul(n);
        crate::Limits::check("readings times groups", batch.limits.elements, cells)?;
        let apply = |x: &[f64]| {
            let (mut net, mut batch) = (self.clone(), batch.clone());
            for (g, &x) in groups.iter().zip(x) {
                g.scale(&mut net, &mut batch, exp(x));
            }
            (net, batch)
        };
        // Weighted residuals at log factors `x`.
        let residuals = |x: &[f64]| -> Result<Vec<f64>, Error> {
            let (net, batch) = apply(x);
            Ok(weighted(&net.predict(&batch, sensors, options)?, sensors))
        };
        let mut x = vec![0.0; n];
        let mut r = residuals(&x)?;
        let mut damping = 1e-3;
        for iteration in 1..=MAX_ITERATIONS {
            let points: Vec<Vec<f64>> = (0..2 * n)
                .map(|i| {
                    let mut p = x.clone();
                    if let Some(v) = p.get_mut(i / 2) {
                        *v += if i % 2 == 0 { DIFFERENCE } else { -DIFFERENCE };
                    }
                    p
                })
                .collect();
            let sides = parallel(&points, batch, &residuals)?;
            let jacobian: Vec<Vec<f64>> = sides
                .chunks_exact(2)
                .map(|pair| match pair {
                    [up, down] => up.iter().zip(down).map(|(a, b)| (a - b) / (2.0 * DIFFERENCE)).collect(),
                    _ => Vec::new(),
                })
                .collect();
            let normal: Vec<Vec<f64>> =
                jacobian.iter().map(|a| jacobian.iter().map(|b| dot(a, b)).collect()).collect();
            let gradient: Vec<f64> = jacobian.iter().map(|a| dot(a, &r)).collect();
            let cost = dot(&r, &r);
            let misfit = (cost / (count - n) as f64).sqrt();
            let errors = match standard_errors(&normal) {
                Ok(e) => e,
                Err(i) => return Err(indistinct(groups, i)),
            };
            // Shorten the step until the fit improves; at the minimum it is short already.
            let mut moved;
            loop {
                let step = damped_step(&normal, &gradient, damping);
                moved = step.iter().zip(&errors).fold(0.0_f64, |m, (s, e)| m.max((s / e).abs()));
                if moved.is_nan() || moved <= 1e-2 {
                    break;
                }
                let trial: Vec<f64> =
                    x.iter().zip(&step).map(|(x, s)| x + s.clamp(-STRIDE, STRIDE)).collect();
                // A trial network that cannot be solved is a step too far.
                match residuals(&trial) {
                    Ok(next) if dot(&next, &next) < cost => {
                        (x, r) = (trial, next);
                        damping = (damping / 10.0).max(1e-9);
                        break;
                    }
                    _ if damping < 1e9 => damping *= 10.0,
                    _ => break,
                }
            }
            if let Some(i) = x.iter().position(|v| v.abs() > ln(BOUND)) {
                let name = groups.get(i).map_or("", |g| &g.name);
                return Err(Error::Infeasible {
                    element: ElementRef::network(),
                    message: format!(
                        "the factor of group \"{}\" left 1/{BOUND} to {BOUND}",
                        crate::error::escape(name)
                    ),
                    fix: "check the sensors' units, their positions and the network's inputs".into(),
                });
            }
            // Within a hundredth of the standard error.
            if moved <= 1e-2 {
                let (network, batch) = apply(&x);
                let scores = scores(&network.predict(&batch, sensors, options)?, sensors);
                let demand = groups
                    .iter()
                    .zip(&x)
                    .filter(|(g, _)| g.quantity == Quantity::Demand)
                    .map(|(g, x)| (g.ids.clone(), exp(*x)))
                    .collect();
                let factors = groups
                    .iter()
                    .zip(x.iter().zip(&errors))
                    .map(|(g, (x, e))| Factor {
                        name: g.name.clone(),
                        value: exp(*x),
                        std_error: exp(*x) * e * misfit.max(1.0),
                    })
                    .collect();
                return Ok(Calibration { factors, network, demand, scores, misfit, iterations: iteration });
            }
        }
        Err(Error::NotConverged(Box::new(NotConverged {
            stage: Stage::Calibration,
            iterations: MAX_ITERATIONS,
            residual: (dot(&r, &r) / (count - n) as f64).sqrt(),
            tolerance: 1e-2,
            unit: "standard errors",
            worst: None,
        })))
    }
}

fn indistinct(groups: &[Group], i: usize) -> Error {
    Error::Infeasible {
        element: ElementRef::network(),
        message: format!(
            "the sensors cannot tell the factor of group \"{}\" from the others",
            groups.get(i).map_or(String::new(), |g| crate::error::escape(&g.name))
        ),
        fix: "join it with another group, leave it out, or add a sensor or a period in which it matters"
            .into(),
    }
}

/// Run `f` on every point. A series uses one thread, so points share the cores; otherwise the
/// batch itself does.
fn parallel(
    points: &[Vec<f64>],
    batch: &Batch,
    f: &(impl Fn(&[f64]) -> Result<Vec<f64>, Error> + Sync),
) -> Result<Vec<Vec<f64>>, Error> {
    let workers = if batch.time_step.is_some() { batch.workers().min(points.len()) } else { 1 };
    if workers <= 1 {
        return points.iter().map(|p| f(p)).collect();
    }
    let mut slots = Vec::new();
    slots.resize_with(points.len(), || Mutex::new(None));
    let next = AtomicUsize::new(0);
    let work = || {
        while let Some((p, slot)) = {
            let i = next.fetch_add(1, Ordering::Relaxed);
            points.get(i).zip(slots.get(i))
        } {
            let out = f(p);
            *slot.lock().unwrap_or_else(PoisonError::into_inner) = Some(out);
        }
    };
    std::thread::scope(|scope| {
        for _ in 1..workers {
            let _ = std::thread::Builder::new().spawn_scoped(scope, work);
        }
        work();
    });
    slots.into_iter().filter_map(|s| s.into_inner().unwrap_or_else(PoisonError::into_inner)).collect()
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// (model − reading)/sigma for every reading.
fn weighted(model: &[Vec<f64>], sensors: &[Sensor]) -> Vec<f64> {
    model
        .iter()
        .zip(sensors)
        .flat_map(|(m, s)| {
            m.iter().zip(&s.readings).filter(|(_, r)| !r.is_nan()).map(|(m, r)| (m - r) / s.sigma)
        })
        .collect()
}

fn scores(model: &[Vec<f64>], sensors: &[Sensor]) -> Vec<Score> {
    let one = |(m, s): (&Vec<f64>, &Sensor)| {
        let (mut count, mut sum, mut abs, mut square, mut worst) = (0, 0.0, 0.0, 0.0, (0, 0.0_f64));
        for (k, (m, r)) in m.iter().zip(&s.readings).enumerate().filter(|(_, (_, r))| !r.is_nan()) {
            let e = m - r;
            count += 1;
            sum += e;
            abs += e.abs();
            square += e * e;
            if count == 1 || e.abs() > worst.1.abs() {
                worst = (k, e);
            }
        }
        let n = f64::from(u32::try_from(count).unwrap_or(u32::MAX));
        Score { readings: count, bias: sum / n, mae: abs / n, rmse: (square / n).sqrt(), worst }
    };
    model.iter().zip(sensors).map(one).collect()
}

/// Cholesky factor of a symmetric matrix, lower rows; the first row whose pivot is at most
/// `least` of its diagonal entry fails (Golub, G.H. & Van Loan, C.F. (2013), Matrix
/// Computations, 4th ed., Johns Hopkins, §4.2). For a normal matrix that share is 1 − R² of
/// the column on the ones before it.
fn cholesky(a: &[Vec<f64>], least: f64) -> Result<Vec<Vec<f64>>, usize> {
    let mut l: Vec<Vec<f64>> = Vec::with_capacity(a.len());
    for (i, row) in a.iter().enumerate() {
        let mut new: Vec<f64> = Vec::with_capacity(i + 1);
        for (lj, &aij) in l.iter().zip(row) {
            let v = aij - dot(&new, lj);
            new.push(v / lj.last().copied().unwrap_or(f64::NAN));
        }
        let diagonal = row.get(i).copied().unwrap_or(f64::NAN);
        let pivot = diagonal - dot(&new, &new);
        // Also false for NaN.
        if !(diagonal > 0.0 && pivot > least * diagonal) {
            return Err(i);
        }
        new.push(pivot.sqrt());
        l.push(new);
    }
    Ok(l)
}

/// Solve `L·Lᵀ·x = b`.
fn cholesky_solve(l: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let mut y: Vec<f64> = Vec::with_capacity(b.len());
    for (row, &b) in l.iter().zip(b) {
        let v = b - dot(row, &y);
        y.push(v / row.last().copied().unwrap_or(f64::NAN));
    }
    let mut x = y;
    for (i, row) in l.iter().enumerate().rev() {
        let done =
            l.iter().zip(&x).skip(i + 1).map(|(r, x)| r.get(i).copied().unwrap_or(0.0) * x).sum::<f64>();
        if let Some(v) = x.get_mut(i) {
            *v = (*v - done) / row.last().copied().unwrap_or(f64::NAN);
        }
    }
    x
}

/// The standard errors of the log factors, or a group that is not identifiable: its effect is
/// a combination of the others', or it is too weak to know it to a factor of e.
fn standard_errors(normal: &[Vec<f64>]) -> Result<Vec<f64>, usize> {
    let l = cholesky(normal, DISTINCT)?;
    (0..normal.len())
        .map(|i| {
            let unit: Vec<f64> = (0..normal.len()).map(|j| if i == j { 1.0 } else { 0.0 }).collect();
            let e = cholesky_solve(&l, &unit).get(i).copied().unwrap_or(f64::NAN).sqrt();
            if e < 1.0 { Ok(e) } else { Err(i) }
        })
        .collect()
}

/// Marquardt's step: `(N + λ·diag N)·s = −g`.
fn damped_step(normal: &[Vec<f64>], gradient: &[f64], damping: f64) -> Vec<f64> {
    let mut a = normal.to_vec();
    for (i, row) in a.iter_mut().enumerate() {
        if let Some(d) = row.get_mut(i) {
            *d *= 1.0 + damping;
        }
    }
    let minus: Vec<f64> = gradient.iter().map(|g| -g).collect();
    cholesky(&a, 0.0).map_or_else(|_| vec![f64::NAN; minus.len()], |l| cholesky_solve(&l, &minus))
}
