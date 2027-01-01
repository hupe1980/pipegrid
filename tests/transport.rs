//! Transport delays: [`Batch::time_step`] against the analytic plug-flow solution and
//! pandapipes' transient mode.
#![allow(clippy::disallowed_methods, clippy::float_cmp)]

use std::time::Duration;

use pipegrid::prelude::*;
use pipegrid::{Batch, BatchSolution, Kind, Property};

const CP: f64 = 4180.0;
const RHO: f64 = 980.0;

fn water() -> Fluid {
    Fluid::constant(RHO, 4e-4, CP)
}

/// Tonnes of water in a pipe.
fn mass(length: f64, diameter: f64) -> f64 {
    RHO * std::f64::consts::PI * diameter * diameter / 4.0 * length
}

fn column(run: &BatchSolution, kind: Kind, name: &str, row: usize) -> Vec<f64> {
    let t = run.table(kind).unwrap();
    (0..run.len()).map(|k| t.get(name, k, row).unwrap()).collect()
}

/// A plant, a supply pipe, a consumer and a return pipe.
fn loop_network(fluid: Fluid) -> Network {
    let mut net = Network::with_fluid(fluid);
    let [s, a, b, r] = net.junctions();
    net.add(Plant::with_lift(r, s, bar(6.0), bar(3.0), celsius(70.0)));
    net.add(Pipe::new(s, a, m(1500.0), mm(100.0)).heat_loss(w_per_mk(0.3)));
    net.add(Pipe::new(b, r, m(1500.0), mm(100.0)).heat_loss(w_per_mk(0.3)));
    net.add(Consumer::with_temperature_drop(a, b, kw(250.0), k(30.0)));
    net
}

/// The outlet over a step is the inlet one travel time earlier, cooled for that time, averaged
/// over the step: `T_out(t) = T_a + (T_in(t − τ) − T_a)·e^(−U′·L/(ṁ·c_p))`.
#[test]
fn arrival_and_cooling_are_exact() {
    for (dt, wall) in [(60, 0.0), (300, 0.0), (300, 5000.0), (3600, 0.0), (100_000, 0.0)] {
        let mut net = Network::with_fluid(water());
        let [a, b] = net.junctions();
        net.add(Feed::new(a, bar(6.0), celsius(70.0)));
        net.add(Pipe::new(a, b, m(2000.0), mm(125.0)).heat_loss(w_per_mk(0.4)).wall_capacity(j_per_mk(wall)));
        net.add(Sink::new(b, kg_per_s(4.0)));
        let inlet = |step: usize| if step == 0 { 70.0 } else { 70.0 + 15.0 * (step as f64 * 0.7).sin() };
        let n = 60;
        let run = net
            .solve_batch(
                &Batch::new(n)
                    .broadcast(Kind::Feed, "temperature_c", &[0], (0..n).map(inlet).collect())
                    .keep(&[Kind::Junction])
                    .time_step(Duration::from_secs(dt)),
                &Options::default(),
            )
            .unwrap();
        let dt = dt as f64;
        let travel = (mass(2000.0, 0.125) + wall * 2000.0 / CP) / 4.0;
        let kept = (-0.4 * 2000.0 / (4.0 * CP)).exp();
        // The integral of the inlet temperature up to `t`; step 0 has always been.
        let integral = |t: f64| {
            if t < dt {
                return 70.0 * t;
            }
            let whole = (t / dt).floor() as usize;
            (0..whole).map(|k| inlet(k) * dt).sum::<f64>() + inlet(whole) * (t - whole as f64 * dt)
        };
        for (k, t) in column(&run, Kind::Junction, "t_c", b.index()).into_iter().enumerate().skip(1) {
            let (from, to) = (k as f64 * dt - travel, (k + 1) as f64 * dt - travel);
            let mean = (integral(to) - integral(from)) / dt;
            let expected = 10.0 + (mean - 10.0) * kept;
            assert!((t - expected).abs() < 1e-9 * 70.0, "dt {dt}, step {k}: {t} against {expected}");
        }
    }
}

#[test]
fn constant_inputs_stay_at_the_steady_state() {
    for fluid in [water(), Fluid::water()] {
        let net = loop_network(fluid);
        let steady = net.solve().unwrap();
        let batch = Batch::new(40).keep(&[Kind::Junction]).time_step(Duration::from_secs(700));
        let run = net.solve_batch(&batch, &Options::default()).unwrap();
        for j in 0..4 {
            let t = steady.junction(JunctionId::from_index(j)).unwrap().temperature.celsius();
            for got in column(&run, Kind::Junction, "t_c", j) {
                assert!((got - t).abs() < 2e-4, "{got} against {t}");
            }
        }
        assert!(run.summary(39).unwrap().stored_heat.0.abs() < 1.0);
    }
}

/// A closed loop under changing supply, demand, surroundings and outages: every step balances,
/// and the reported loss is what the parcels give off.
#[test]
fn heat_balances_every_step() {
    let net = loop_network(water());
    let n = 300;
    let wave =
        |a: f64, b: f64, w: f64| -> Vec<f64> { (0..n).map(|k| a + b * (f64::from(k) * w).sin()).collect() };
    let demand = (0..n).map(|k| if k % 50 > 40 { 0.0 } else { 150.0 + f64::from(k % 7) * 20.0 }).collect();
    let run = net
        .solve_batch(
            &Batch::new(n as usize)
                .broadcast(Kind::Plant, "supply_c", &[0], wave(75.0, 8.0, 0.1))
                .broadcast(Kind::Network, "ambient_c", &[0], wave(8.0, 4.0, 0.03))
                .broadcast(Kind::Consumer, "heat_kw", &[0], demand)
                .keep(&[Kind::Pipe])
                .time_step(Duration::from_secs(300)),
            &Options::default(),
        )
        .unwrap();
    assert_eq!(run.failed(), 0);
    let (mut stored, mut moved) = (0.0, 0.0_f64);
    for k in 0..run.len() {
        let s = run.summary(k).unwrap();
        assert!(s.heat_residual().unwrap().0.abs() < 1e-3, "step {k}: {:?}", s.heat_residual());
        assert!(s.heat_loss.0 > 0.0, "step {k} loses {:?}", s.heat_loss);
        // U′·L·(T − T_a) for water between 20 and 90 °C and surroundings of 4 to 12 °C.
        assert!(s.heat_loss.0 < 0.3 * 3000.0 * 86.0);
        stored += s.stored_heat.0 * 300.0;
        moved = moved.max(s.stored_heat.0.abs());
    }
    assert!(moved > 20e3, "the pipes store and release heat: {moved} W");
    // No more than the pipes can hold: 23 t of water through 60 K.
    assert!(stored.abs() < 2.0 * mass(1500.0, 0.1) * CP * 60.0);
}

/// Two feeds take turns, so the pipe between them reverses.
#[test]
fn a_reversed_pipe_returns_its_own_water() {
    let mut net = Network::with_fluid(water());
    let [a, b] = net.junctions();
    net.add(Feed::new(a, bar(5.0), celsius(80.0)));
    net.add(Pipe::new(a, b, m(1000.0), mm(100.0)));
    let end = net.add(Source::new(b, kg_per_s(0.0)).with_temperature(celsius(40.0)));
    let sink = net.add(Sink::new(b, kg_per_s(2.0)));
    // 10 steps out, then 10 back: 2 kg/s · 200 s · 10 = 4 t of the pipe's 7.7 t.
    let out = |k: i32| k == 0 || k > 10;
    let run = net
        .solve_batch(
            &Batch::new(21)
                .set(
                    Kind::Feed,
                    "temperature_c",
                    &[0],
                    (0..21).map(|k| if k == 0 { 80.0 } else { 60.0 }).collect(),
                )
                .set(
                    Kind::Sink,
                    "mdot_kg_per_s",
                    &[sink.index()],
                    (0..21).map(|k| if out(k) && k > 0 { 0.0 } else { 2.0 }).collect(),
                )
                .set(
                    Kind::Source,
                    "mdot_kg_per_s",
                    &[end.index()],
                    (0..21).map(|k| if out(k) && k > 0 { 2.0 } else { 0.0 }).collect(),
                )
                .keep(&[Kind::Junction, Kind::Pipe])
                .time_step(Duration::from_secs(200)),
            &Options::default(),
        )
        .unwrap();
    assert_eq!(run.failed(), 0);
    let back = column(&run, Kind::Pipe, "t_out_c", 0);
    let flow = column(&run, Kind::Pipe, "mdot_kg_per_s", 0);
    assert!(flow[5] > 0.0 && flow[15] < 0.0);
    // The 60 °C water that went in last comes back first, all of it.
    assert!(back[11..21].iter().all(|t| (t - 60.0).abs() < 1e-9), "{back:?}");
}

#[test]
fn a_failed_step_ends_the_series() {
    let net = loop_network(water());
    let supply = (0..6).map(|k| if k == 3 { 20.0 } else { 70.0 }).collect();
    let mut net2 = net.clone();
    net2.consumers[0] = Consumer::with_return_temperature(
        JunctionId::from_index(1),
        JunctionId::from_index(2),
        kw(250.0),
        celsius(40.0),
    );
    let batch = Batch::new(6)
        .broadcast(Kind::Plant, "supply_c", &[0], supply)
        .time_step(Duration::from_secs(100_000));
    let run = net2.solve_batch(&batch, &Options::default()).unwrap();
    assert_eq!((0..6).map(|k| run.ok(k)).collect::<Vec<_>>(), [true, true, true, false, false, false]);
    assert!(matches!(run.error(3), Some(Error::Infeasible { .. })));
    for k in 4..6 {
        assert_eq!(run.error(k), Some(&Error::Interrupted { step: 3 }));
        assert!(run.solution(k).is_err());
    }
    assert!(run.error(4).unwrap().to_string().starts_with("step 3 failed"));
}

#[test]
fn impossible_combinations_are_refused() {
    let hour = Duration::from_secs(3600);
    let net = loop_network(water());
    let options = Options::default();
    let refused = |r: Result<BatchSolution, Error>| r.unwrap_err().to_string();
    assert!(refused(net.solve_batch(&Batch::new(2).time_step(Duration::ZERO), &options)).contains("is zero"));
    assert!(
        refused(net.solve_batch(&Batch::new(2).independent().time_step(hour), &options))
            .contains("independent")
    );
    let search = SupplySearch::new(celsius(50.0), celsius(90.0));
    let e = net.lowest_supply(&Batch::new(2).time_step(hour), &search, &options).unwrap_err();
    assert!(e.to_string().contains("check_service"));
    let mut gas = Network::with_fluid(Fluid::methane());
    let [a, b] = gas.junctions();
    gas.add(Feed::gas(a, bar(0.05)));
    gas.add(Pipe::new(a, b, m(300.0), mm(100.0)));
    assert!(refused(gas.solve_batch(&Batch::new(2).time_step(hour), &options)).contains("gas"));
    let mut bad = net.clone();
    bad.pipes[0].wall_capacity = j_per_mk(-1.0);
    assert!(bad.solve().unwrap_err().to_string().contains("wall_capacity_j_per_mk"));
}

/// Replays match the stored rows bit by bit, before and after kept states.
#[test]
fn replay_and_service_agree_with_the_run() {
    let mut net = loop_network(Fluid::water());
    net.consumers[0].min_supply = Some(celsius(66.0));
    let n = 600;
    let supply: Vec<f64> = (0..n).map(|k| 72.0 + 8.0 * (f64::from(k) * 0.05).sin()).collect();
    let batch = Batch::new(n as usize)
        .broadcast(Kind::Plant, "supply_c", &[0], supply)
        .time_step(Duration::from_secs(600));
    let options = Options::default();
    let run = net.solve_batch(&batch.clone().keep(&[Kind::Consumer]), &options).unwrap();
    let inlet = column(&run, Kind::Consumer, "t_in_c", 0);
    for k in [0, 1, 255, 256, 257, 511, 512, 599] {
        let replay = run.solution(k).unwrap();
        let t = replay.consumer(ConsumerId::from_index(0)).unwrap().inlet_temperature.celsius();
        assert_eq!(t.to_bits(), inlet[k].to_bits(), "step {k}");
        assert_eq!(replay.summary(), run.summary(k).unwrap());
    }
    let report = net.check_service(&batch, &options).unwrap();
    assert_eq!(report.violated, inlet.iter().filter(|t| **t < 66.0).count());
    assert!(report.violated > 0);
}

/// Standing water cools in place and its junctions show it.
#[test]
fn standing_water_cools_towards_the_ground() {
    let net = loop_network(water());
    let demand = (0..50).map(|k| if k == 0 { 250.0 } else { 0.0 }).collect();
    let batch = Batch::new(50)
        .broadcast(Kind::Consumer, "heat_kw", &[0], demand)
        .keep(&[Kind::Junction])
        .time_step(Duration::from_secs(3600));
    let run = net.solve_batch(&batch, &Options::default()).unwrap();
    assert_eq!(run.failed(), 0);
    let t = column(&run, Kind::Junction, "t_c", 1);
    let rate = 0.3 * 1500.0 / (mass(1500.0, 0.1) * CP);
    // The mean over the first hour, from the temperature the flow left there.
    let cooled = rate * 3600.0;
    let first = 10.0 + (t[0] - 10.0) * (1.0 - (-cooled).exp()) / cooled;
    assert!((t[1] - first).abs() < 1e-6, "{} against {first}", t[1]);
    for k in 2..50 {
        let expected = 10.0 + (t[1] - 10.0) * (-rate * 3600.0 * (k - 1) as f64).exp();
        assert!((t[k] - expected).abs() < 1e-6, "hour {k}: {} against {expected}", t[k]);
    }
}

/// Temperature-dependent properties keep the balance too.
#[test]
fn variable_properties_balance() {
    let table = Property::Table(vec![(273.15, 4210.0), (323.15, 4180.0), (373.15, 4215.0)]);
    let net = loop_network(Fluid::custom("water", Property::Constant(RHO), Property::Constant(4e-4), table));
    let supply = (0..100).map(|k| 70.0 + f64::from(k % 20)).collect();
    let batch =
        Batch::new(100).broadcast(Kind::Plant, "supply_c", &[0], supply).time_step(Duration::from_secs(300));
    let run = net.solve_batch(&batch, &Options::default()).unwrap();
    for k in 0..100 {
        let r = run.summary(k).unwrap().heat_residual().unwrap().0;
        assert!(r.abs() < 0.1, "step {k}: {r} W");
    }
}

/// After a night without demand the supply arrives cold: consumers go short, say so, and
/// recover; the series goes on.
#[test]
fn a_cold_start_goes_short_and_recovers() {
    for control in 0..2 {
        let mut net = Network::new();
        let [s, a, b, r] = net.junctions();
        net.add(Plant::with_lift(r, s, bar(6.0), bar(3.0), celsius(75.0)));
        net.add(Pipe::new(s, a, m(400.0), mm(50.0)).heat_loss(w_per_mk(0.3)));
        net.add(Pipe::new(b, r, m(400.0), mm(50.0)).heat_loss(w_per_mk(0.3)));
        let c = if control == 0 {
            Consumer::with_temperature_drop(a, b, kw(60.0), k(30.0))
        } else {
            Consumer::with_return_temperature(a, b, kw(60.0), celsius(40.0))
        };
        let id = net.add(c.max_flow(kg_per_s(0.8)));
        let demand: Vec<f64> = (0..200).map(|k| if (5..150).contains(&k) { 0.0 } else { 60.0 }).collect();
        let batch = Batch::new(200)
            .broadcast(Kind::Consumer, "heat_kw", &[0], demand)
            .time_step(Duration::from_secs(600));
        let run = net.solve_batch(&batch, &Options::default()).unwrap();
        assert_eq!(run.failed(), 0, "{:?}", run.error(150));
        let unmet = |k: usize| run.summary(k).unwrap().unmet_heat.kw();
        assert!(unmet(4) == 0.0 && unmet(149) == 0.0 && unmet(150) > 20.0 && unmet(199) == 0.0);
        for k in 0..200 {
            let s = run.summary(k).unwrap();
            assert!(s.heat_residual().unwrap().0.abs() < 5.0, "{k}: {:?}", s.heat_residual());
            assert!(k < 150 || (s.consumer_heat.kw() + s.unmet_heat.kw() - 60.0).abs() < 1e-3);
        }
        let first = *run.solution(150).unwrap().consumer(id).unwrap();
        assert!(first.outlet_temperature >= celsius(10.0) && first.mass_flow.0 <= 0.8);

        // Without a limit a fixed return draws whatever flushes the pipe within the step.
        net.consumers[0].max_flow = None;
        let run = net.solve_batch(&batch, &Options::default()).unwrap();
        assert_eq!(run.failed(), 0);
        let flushing = run.solution(150).unwrap().consumer(id).unwrap().mass_flow.0;
        assert_eq!(flushing > 0.8, control == 1, "{flushing} kg/s");

        // A steady state cannot go short.
        net.consumers[0].max_flow = Some(kg_per_s(0.1));
        assert!(net.solve().unwrap_err().to_string().contains("maximum flow of 0.1 kg/s"));
    }
}

/// pandapipes' transient mode (`oracle/transient.py`): a tree with a smooth supply swing and two
/// flow changes, 60 rows of ten minutes, 8 junctions. Its first-order scheme smears fronts, so
/// its runs must close in on pipegrid as they are refined, and their extrapolation must agree
/// within twice the change its last refinement still made.
#[test]
fn pandapipes_transient_converges_to_pipegrid() {
    /// Our steps per row.
    const FINER: usize = 10;
    let v: serde_json::Value = serde_json::from_str(include_str!("data/transient/tree.json")).unwrap();
    let numbers = |x: &serde_json::Value| -> Vec<f64> {
        x.as_array().unwrap().iter().map(|n| n.as_f64().expect("a missing sample")).collect()
    };
    let hold = |rows: Vec<Vec<f64>>| -> Vec<f64> { rows.into_iter().flat_map(|r| r.repeat(FINER)).collect() };
    let net = Network::from_pandapipes_json(v["network"].as_str().unwrap()).unwrap();
    let supply = hold(numbers(&v["supply_k"]).iter().map(|t| vec![t - 273.15]).collect());
    let flows = hold(v["mdot_kg_per_s"].as_array().unwrap().iter().map(numbers).collect());
    let rows = supply.len() / FINER;
    let batch = Batch::new(supply.len())
        .broadcast(Kind::Plant, "supply_c", &[0], supply)
        .set(Kind::Consumer, "mdot_kg_per_s", &[0, 1], flows)
        .keep(&[Kind::Junction])
        .time_step(Duration::from_secs_f64(v["step_s"].as_f64().unwrap() / FINER as f64));
    let run = net.solve_batch(&batch, &Options::default()).unwrap();
    assert_eq!(run.failed(), 0);
    let table = run.table(Kind::Junction).unwrap();
    let ours = |k: usize, j: usize| {
        (0..FINER).map(|i| table.get("t_c", k * FINER + i, j).unwrap()).sum::<f64>() / FINER as f64 + 273.15
    };
    // Largest and mean deviation, and where the largest is.
    let compare = |theirs: &serde_json::Value| {
        let theirs: Vec<Vec<f64>> = theirs.as_array().unwrap().iter().map(numbers).collect();
        assert!(theirs.len() == rows && rows == 60 && theirs.iter().all(|r| r.len() == 8));
        for j in 0..8 {
            let swing = theirs.iter().map(|r| r[j]).fold(f64::MIN, f64::max)
                - theirs.iter().map(|r| r[j]).fold(f64::MAX, f64::min);
            assert!(swing > 5.0, "junction {j} of the reference moves {swing} K only");
        }
        let (mut worst, mut sum) = ((0.0, 0, 0), 0.0);
        for (k, row) in theirs.iter().enumerate() {
            for (j, t) in row.iter().enumerate() {
                let off = (ours(k, j) - t).abs();
                assert!(off.is_finite());
                sum += off;
                if off > worst.0 {
                    worst = (off, k, j);
                }
            }
        }
        (worst, sum / (rows * 8) as f64)
    };
    let refined: Vec<_> = v["t_k"].as_array().unwrap().iter().map(compare).collect();
    let extrapolated = compare(&v["extrapolated_k"]);
    let tolerance = 2.0 * v["error_k"].as_f64().unwrap();
    for ((off, k, j), mean) in refined.iter().chain([&extrapolated]) {
        println!("largest {off:.3} K at row {k}, junction {j}; mean {mean:.4} K");
    }
    println!("tolerance {tolerance:.3} K");
    assert_eq!(refined.len(), 3);
    for w in refined.windows(2) {
        assert!(w[1].1 < 0.6 * w[0].1 && w[1].0.0 < 0.8 * w[0].0.0, "no convergence: {refined:?}");
    }
    assert!(tolerance < 0.3, "a reference this coarse proves nothing: {tolerance} K");
    assert!(extrapolated.0.0 <= tolerance, "{extrapolated:?} against {tolerance}");
}

/// Heat pumps at a network cooler than the ground take water further below it, as in the steady
/// state.
#[test]
fn cool_networks_deliver_over_a_time_step() {
    for supply in [8.0, 12.0] {
        let mut net = Network::new();
        let [s, a, b, r] = net.junctions();
        net.add(Plant::with_lift(r, s, bar(6.0), bar(2.0), celsius(supply)));
        for (x, y) in [(s, a), (b, r)] {
            net.add(Pipe::new(x, y, m(200.0), mm(100.0)).heat_loss(w_per_mk(0.5)));
        }
        net.add(Consumer::with_temperature_drop(a, b, kw(50.0), k(4.0)));
        let batch = Batch::new(6).time_step(Duration::from_secs(900)).keep(&[Kind::Consumer]);
        let run = net.solve_batch(&batch, &pipegrid::Options::default()).unwrap();
        for heat in column(&run, Kind::Consumer, "heat_kw", 0) {
            assert!((heat - 50.0).abs() < 1e-6, "{supply} °C: {heat} kW");
        }
    }
}
