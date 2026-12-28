//! Calibration against a twin: an invented network with hidden errors plays the real one.
//! It runs on a finer time step than the fitted model, and its readings carry noise.
#![allow(clippy::disallowed_methods, clippy::float_cmp)]

use std::time::Duration;

use pipegrid::prelude::*;
use pipegrid::{Batch, Group, Kind, Score, Sensor};

const STEP: usize = 900;
/// Steps of the twin per step of the model.
const FINER: usize = 3;
const DAY: usize = 86_400 / STEP;

/// Hidden factors: heat loss of the old street, roughness of the trunk, demand of the school.
const TRUTH: [f64; 3] = [1.45, 3.0, 0.8];

struct Town {
    net: Network,
    groups: Vec<Group>,
}

/// A trunk to a fork; a new street with a school, an old one with homes.
fn town(hidden: [f64; 3]) -> Town {
    let [loss, rough, demand] = hidden;
    let mut net = Network::with_fluid(Fluid::constant(980.0, 4e-4, 4180.0));
    let [s, f, a, b, rf, ra, rb, r] = net.junctions();
    net.add(Plant::with_lift(r, s, bar(6.0), bar(4.0), celsius(80.0)));
    let trunk =
        |x, y| Pipe::new(x, y, m(1800.0), mm(125.0)).heat_loss(w_per_mk(0.25)).roughness(mm(0.1 * rough));
    let trunks = [net.add(trunk(s, f)), net.add(trunk(rf, r))];
    let new = |x, y| Pipe::new(x, y, m(700.0), mm(80.0)).heat_loss(w_per_mk(0.18));
    net.add(new(f, a));
    net.add(new(ra, rf));
    let old = |x, y| Pipe::new(x, y, m(1400.0), mm(100.0)).heat_loss(w_per_mk(0.3 * loss));
    let olds = [net.add(old(f, b)), net.add(old(rb, rf))];
    let school = net.add(Consumer::with_temperature_drop(a, ra, kw(300.0 * demand), k(30.0)));
    net.add(Consumer::with_temperature_drop(b, rb, kw(400.0), k(25.0)));
    Town {
        net,
        groups: vec![
            Group::heat_loss("old street", &olds),
            Group::roughness("trunk", &trunks),
            Group::demand("school", &[school]),
        ],
    }
}

/// Inputs over `days`, each row held for `finer` steps. The second set of conditions is colder,
/// with a hotter plant, a deeper night setback and more demand.
fn schedule(days: usize, finer: usize, cold: bool, school: f64) -> Batch {
    let (base, setback, load) = if cold { (88.0, 14.0, 1.35) } else { (80.0, 8.0, 1.0) };
    let n = days * DAY;
    let hour = |k: usize| (k % DAY) as f64 * 24.0 / DAY as f64;
    let hold = |f: &dyn Fn(usize) -> f64| (0..n * finer).map(|k| f(k / finer)).collect::<Vec<_>>();
    let supply = hold(&|k| if (6.0..22.0).contains(&hour(k)) { base } else { base - setback });
    let school = hold(&|k| {
        let day = if (7.0..15.0).contains(&hour(k)) { 360.0 } else { 140.0 };
        day * load * school
    });
    let homes = hold(&|k| load * (330.0 + 140.0 * ((hour(k) - 7.0) * std::f64::consts::PI / 6.0).cos()));
    Batch::new(n * finer)
        .broadcast(Kind::Plant, "supply_c", &[0], supply)
        .broadcast(Kind::Consumer, "heat_kw", &[0], school)
        .broadcast(Kind::Consumer, "heat_kw", &[1], homes)
}

fn delayed(batch: Batch, finer: usize) -> Batch {
    batch.time_step(Duration::from_secs((STEP / finer) as u64))
}

/// Normally distributed numbers: `SplitMix64` (Steele et al. 2014) and Box–Muller (1958).
struct Noise(u64);

impl Noise {
    fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1_u64 << 53) as f64
    }

    fn normal(&mut self) -> f64 {
        let (u, v) = (1.0 - self.uniform(), self.uniform());
        (-2.0 * u.ln()).sqrt() * (std::f64::consts::TAU * v).cos()
    }
}

/// Four instruments: return temperature and flow at the plant, supply temperature at the homes,
/// pressure at the fork.
const PLACES: [(Kind, &str, usize, f64); 4] = [
    (Kind::Plant, "t_in_c", 0, 0.2),
    (Kind::Plant, "mdot_kg_per_s", 0, 0.05),
    (Kind::Consumer, "t_in_c", 1, 0.2),
    (Kind::Junction, "p_bar", 1, 0.01),
];

fn readings(days: usize, cold: bool, noise: &mut Noise) -> Vec<Sensor> {
    let run = town(TRUTH)
        .net
        .solve_batch(
            &delayed(schedule(days, FINER, cold, TRUTH[2]), FINER).keep(&PLACES.map(|p| p.0)),
            &Options::default(),
        )
        .unwrap();
    assert_eq!(run.failed(), 0);
    PLACES
        .iter()
        .map(|&(kind, column, id, sigma)| {
            let table = run.table(kind).unwrap();
            let mean = |k: usize| {
                (0..FINER).map(|i| table.get(column, k * FINER + i, id).unwrap()).sum::<f64>() / FINER as f64
            };
            let values = (0..days * DAY).map(|k| mean(k) + sigma * noise.normal()).collect();
            Sensor::new(kind, column, id, values, sigma)
        })
        .collect()
}

/// The hidden errors come back within three standard errors and 5 %, and a week under other
/// conditions, kept back from the fit, is explained at least twice as well as by a steady model
/// that was fitted to the same readings.
#[test]
fn hidden_errors_are_found_and_a_withheld_week_is_explained() {
    let mut noise = Noise(7);
    let options = Options::default();
    let fitted = readings(4, false, &mut noise);
    let withheld = readings(7, true, &mut noise);
    let Town { net, groups } = town([1.0; 3]);

    let days = schedule(4, 1, false, 1.0);
    let fit = net.calibrate(&delayed(days.clone(), 1), &fitted, &groups, &options).unwrap();
    for (f, truth) in fit.factors.iter().zip(TRUTH) {
        println!("{}: {:.4} ± {:.4}, hidden {truth}", f.name, f.value, f.std_error);
        assert!((f.value - truth).abs() <= 3.0 * f.std_error, "{f:?} against {truth}");
        assert!((f.value / truth - 1.0).abs() <= 0.05, "{f:?} against {truth}");
    }
    println!("misfit {:.3} after {} iterations", fit.misfit, fit.iterations);
    // Above 1: junctions mix the mean of a step, so fronts are sharper in the finer twin.
    assert!(fit.misfit < 1.5, "{}", fit.misfit);

    let cold = schedule(7, 1, true, 1.0);
    let week = delayed(fit.correct(cold.clone()), 1);
    let delayed: Vec<Score> = fit.network.score(&week, &withheld, &options).unwrap();
    let steady_fit = net.calibrate(&days, &fitted, &groups, &options).unwrap();
    let week = steady_fit.correct(cold);
    let steady = steady_fit.network.score(&week, &withheld, &options).unwrap();
    for (name, s) in [("delayed", &delayed[0]), ("steady", &steady[0])] {
        println!(
            "withheld return temperature, {name}: MAE {:.3} K, RMSE {:.3} K, worst {:.2} K",
            s.mae, s.rmse, s.worst.1
        );
    }
    assert_eq!(delayed[0].readings, 7 * DAY);
    assert!(delayed[0].rmse < 0.5, "sensor noise is 0.2 K: {:?}", delayed[0]);
    assert!(2.0 * delayed[0].rmse <= steady[0].rmse);
    assert!(2.0 * delayed[0].mae <= steady[0].mae);
}

fn problem(result: Result<pipegrid::Calibration, Error>) -> String {
    result.unwrap_err().to_string()
}

#[test]
fn groups_the_sensors_cannot_tell_apart_are_refused() {
    let mut noise = Noise(3);
    let readings = readings(1, false, &mut noise);
    let Town { net, groups } = town([1.0; 3]);
    let batch = delayed(schedule(1, 1, false, 1.0), 1);
    // Flows are fixed and the pressure sensor sits in the supply: the return's roughness shows
    // nowhere.
    let one =
        |name: &str, i: usize| Group { name: name.into(), ids: vec![groups[1].ids[i]], ..groups[1].clone() };
    let split = [one("supply", 0), one("return", 1)];
    let text = problem(net.calibrate(&batch, &readings, &split, &Options::default()));
    assert!(text.contains("hardly depend on the factor of group \"return\""), "{text}");
    // The two halves of the old street cool the same water, one after the other.
    let mut halved = net.clone();
    let half = halved.pipes[groups[0].ids[0]].clone();
    let middle = halved.add(Junction::default());
    halved.pipes[groups[0].ids[0]].to = middle;
    let second = halved.add(Pipe { from: middle, ..half });
    let halves = [
        Group { name: "first".into(), ids: vec![groups[0].ids[0]], ..groups[0].clone() },
        Group::heat_loss("second", &[second]),
    ];
    let text = problem(halved.calibrate(&batch, &readings, &halves, &Options::default()));
    assert!(text.contains("cannot tell the factor of group"), "{text}");
    // A demand has no influence where no sensor looks.
    let blind = [Sensor::new(Kind::Junction, "p_bar", 0, vec![10.0; DAY], 0.01)];
    let text = problem(net.calibrate(&batch, &blind, &groups[2..], &Options::default()));
    assert!(text.contains("hardly depend on the factor of group \"school\""), "{text}");
}

/// Readings that drift are fewer independent ones: the error bar grows, and white noise of the
/// same size leaves it alone.
#[test]
fn errors_that_last_widen_the_standard_error() {
    let mut noise = Noise(11);
    let Town { net, groups } = town([1.0; 3]);
    let batch = delayed(schedule(3, 1, false, 1.0), 1);
    let run = net.solve_batch(&batch, &Options::default()).unwrap();
    let truth: Vec<f64> =
        (0..batch.len()).map(|k| run.table(Kind::Plant).unwrap().get("t_in_c", k, 0).unwrap()).collect();
    let mut fit = |lasting: f64| {
        let mut drift = 0.0;
        let values = truth.iter().map(|t| {
            drift = lasting * drift + (1.0 - lasting * lasting).sqrt() * 0.2 * noise.normal();
            t + drift
        });
        let sensor = Sensor::new(Kind::Plant, "t_in_c", 0, values.collect(), 0.2);
        net.calibrate(&batch, &[sensor], &groups[..1], &Options::default()).unwrap().factors[0].clone()
    };
    let (white, red) = (fit(0.0), fit(0.95));
    assert!((white.value - 1.0).abs() < 3.0 * white.std_error, "{white:?}");
    assert!((red.value - 1.0).abs() < 3.0 * red.std_error, "{red:?}");
    assert!(red.std_error > 3.0 * white.std_error, "{white:?} {red:?}");
}

/// A first guess so far off that the readings hardly react to the factor is not a verdict on the
/// factor.
#[test]
fn a_weak_start_is_not_refused() {
    let Town { net, groups } = town([1.0; 3]);
    let batch = schedule(1, 1, false, 1.0);
    let run = net.solve_batch(&batch, &Options::default()).unwrap();
    let values = (0..DAY).map(|k| run.table(Kind::Plant).unwrap().get("t_in_c", k, 0).unwrap()).collect();
    let mut poor = net.clone();
    for id in &groups[0].ids {
        poor.pipes[*id].heat_loss.0 *= 0.02;
    }
    let sensor = Sensor::new(Kind::Plant, "t_in_c", 0, values, 1.0);
    let fit = poor.calibrate(&batch, &[sensor], &groups[..1], &Options::default()).unwrap();
    assert!((fit.factors[0].value - 50.0).abs() < 0.5, "{:?}", fit.factors);
}

#[test]
fn every_problem_of_sensors_and_groups_is_named() {
    let Town { net, groups } = town([1.0; 3]);
    let batch = schedule(1, 1, false, 1.0);
    let good = || vec![70.0; DAY];
    let sensors = [
        Sensor::new(Kind::Plant, "t_in_c", 9, good(), 0.1),
        Sensor::new(Kind::Plant, "colour\u{1b}", 0, good(), 0.1),
        Sensor::new(Kind::Plant, "t_in_c", 0, vec![70.0], 0.1),
        Sensor::new(Kind::Plant, "t_in_c", 0, vec![f64::NAN; DAY], 0.1),
        Sensor::new(Kind::Plant, "t_in_c", 0, good(), 0.0),
    ];
    let twice = [groups[0].clone(), groups[0].clone(), Group::demand("nobody", &[])];
    let Err(Error::Invalid(problems)) = net.calibrate(&batch, &sensors, &twice, &Options::default()) else {
        panic!("accepted")
    };
    let text = problems.iter().map(ToString::to_string).collect::<Vec<_>>().join("\n");
    for part in [
        "does not exist",
        "not a numeric column",
        "1 readings",
        "none at all",
        "sigma 0",
        "name is taken",
        "\"nobody\" is empty",
        "already has a factor",
    ] {
        assert!(text.contains(part), "{part} missing in\n{text}");
    }
    assert!(!text.contains('\u{1b}'));
    // No groups, or fewer readings than factors.
    let one = |n: usize| {
        let mut r = vec![f64::NAN; DAY];
        r[..n].fill(60.0);
        [Sensor::new(Kind::Plant, "t_in_c", 0, r, 0.1)]
    };
    for (n, groups) in [(9, &[][..]), (3, &groups[..])] {
        assert!(problem(net.calibrate(&batch, &one(n), groups, &Options::default())).contains("cannot fit"));
    }
}

/// A factor that runs away means that something else is wrong.
#[test]
fn a_runaway_factor_is_an_error() {
    let Town { net, groups } = town([1.0; 3]);
    let batch = schedule(1, 1, false, 1.0);
    // Readings above the supply temperature: no insulation explains them.
    let hot = [Sensor::new(Kind::Consumer, "t_in_c", 1, vec![95.0; DAY], 0.1)];
    let text = problem(net.calibrate(&batch, &hot, &groups[..1], &Options::default()));
    assert!(text.contains("old street"), "{text}");
}

/// Missing readings are skipped, and a scenario without any reading may fail.
#[test]
fn gaps_are_skipped() {
    let Town { net, .. } = town([1.0; 3]);
    let batch = schedule(1, 1, false, 1.0);
    let run = net.solve_batch(&batch, &Options::default()).unwrap();
    let table = run.table(Kind::Plant).unwrap();
    let mut values: Vec<f64> = (0..DAY).map(|k| table.get("t_in_c", k, 0).unwrap() + 0.5).collect();
    values[3] = f64::NAN;
    values[10] -= 2.0;
    let score = net
        .score(&batch, &[Sensor::new(Kind::Plant, "t_in_c", 0, values, 0.1)], &Options::default())
        .unwrap()[0];
    assert_eq!((score.readings, score.worst.0), (DAY - 1, 10));
    assert!((score.worst.1 - 1.5).abs() < 1e-9 && (score.bias + 0.5 - 2.0 / (DAY - 1) as f64).abs() < 1e-9);
}

#[test]
fn oversized_fits_are_refused_before_solving() {
    let Town { net, groups } = town([1.0; 3]);
    let limits = pipegrid::Limits { elements: 3 * DAY as u64 - 1, ..Default::default() };
    let batch = schedule(1, 1, false, 1.0).limits(limits);
    let sensor = [Sensor::new(Kind::Plant, "t_in_c", 0, vec![60.0; DAY], 0.1)];
    let text = problem(net.calibrate(&batch, &sensor, &groups, &Options::default()));
    assert!(text.contains("readings times groups"), "{text}");
}
