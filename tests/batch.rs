//! Batches against single solves: the same results within the tolerances, the same bits for
//! any thread count, failures that stay in their scenario.
// Test inputs and references may use the platform's functions; the crate does not.
#![allow(clippy::disallowed_methods)]

use pipegrid::prelude::*;
use pipegrid::{BLOCK, Batch, BatchSolution, Kind, Limits};

/// A meshed heat network: supply and return rings, a plant, four consumers.
fn ring() -> Network {
    let mut net = Network::new();
    let s: [_; 5] = net.junctions();
    let r: [_; 5] = net.junctions();
    net.add(Plant::with_lift(r[0], s[0], bar(6.0), bar(3.0), celsius(80.0)));
    let pipe = |a, b| Pipe::new(a, b, m(250.0), mm(100.0)).heat_loss(w_per_mk(0.25));
    for i in 0..4 {
        net.add(pipe(s[i], s[i + 1]));
        net.add(pipe(r[i + 1], r[i]));
        net.add(Consumer::with_return_temperature(s[i + 1], r[i + 1], kw(150.0), celsius(45.0)));
    }
    net.add(pipe(s[4], s[0]));
    net.add(pipe(r[0], r[4]));
    net
}

/// `n` hours of demand for the four consumers and a supply temperature that follows them.
fn hours(n: usize) -> Batch {
    let demand: Vec<f64> = (0..n)
        .flat_map(|h| (0..4).map(move |c| 120.0 + 60.0 * ((h as f64) / 7.0 + f64::from(c)).sin()))
        .collect();
    let supply: Vec<f64> = (0..n).map(|h| 75.0 + 8.0 * ((h as f64) / 24.0).cos()).collect();
    Batch::new(n)
        .set(Kind::Consumer, "heat_kw", &[0, 1, 2, 3], demand)
        .set(Kind::Plant, "supply_c", &[0], supply)
        .keep(&[Kind::Junction, Kind::Pipe, Kind::Consumer, Kind::Plant])
}

fn columns(b: &BatchSolution) -> Vec<(&'static str, &'static str, Vec<u64>)> {
    b.tables()
        .iter()
        .flat_map(|t| {
            t.columns.iter().map(|c| (t.name, c.name, c.values.iter().map(|v| v.to_bits()).collect()))
        })
        .collect()
}

/// Every kept value of scenario `k` against the single solve of its network.
fn assert_matches_single(net: &Network, batch: &Batch, b: &BatchSolution, k: usize, exact: bool) {
    let single = batch.network(net, k).unwrap().solve().unwrap();
    for table in b.tables() {
        let full = single.table(table.kind);
        for column in &table.columns {
            let Some(pipegrid::Values::F64(values)) = full.column(column.name) else {
                panic!("{}", column.name)
            };
            let largest = values.iter().fold(0.0_f64, |m, v| if v.is_finite() { m.max(v.abs()) } else { m });
            for (row, want) in values.iter().enumerate() {
                let got = table.get(column.name, k, row).unwrap();
                if got.is_nan() && want.is_nan() {
                    continue;
                }
                if exact {
                    assert_eq!(got.to_bits(), want.to_bits(), "{} {} {k} {row}", table.name, column.name);
                } else {
                    let scale = match column.name {
                        n if n.ends_with("_bar") => 1e-6,
                        n if n.ends_with("_c") => 1e-3,
                        // Flows are fixed by the pressure tolerance relative to the largest.
                        _ => 1e-5 * largest.max(1.0),
                    };
                    assert!(
                        (got - want).abs() <= scale,
                        "{} {} {k} {row}: {got} vs {want}",
                        table.name,
                        column.name
                    );
                }
            }
        }
    }
}

#[test]
fn a_batch_equals_single_solves() {
    let net = ring();
    let batch = hours(150);
    let b = net.solve_batch(&batch, &Options::default()).unwrap();
    assert_eq!((b.len(), b.failed()), (150, 0));
    for k in 0..b.len() {
        // A block starts cold: exactly a single solve.
        assert_matches_single(&net, &batch, &b, k, k % BLOCK == 0);
    }
    let consumers = b.table(Kind::Consumer).unwrap();
    assert_eq!((consumers.scenarios, consumers.rows), (150, 4));
    assert_eq!(consumers.column("heat_kw").unwrap().len(), 600);
    let heat = b.summary(17).unwrap().consumer_heat.kw();
    let expected: f64 = (0..4).map(|c| 120.0 + 60.0 * (17.0 / 7.0 + f64::from(c)).sin()).sum();
    assert!((heat - expected).abs() < 1e-6 * expected, "{heat} {expected}");
}

#[test]
fn the_warm_start_saves_iterations() {
    let net = ring();
    let batch = hours(BLOCK);
    let b = net.solve_batch(&batch, &Options::default()).unwrap();
    let warm: u32 = (1..BLOCK).map(|k| b.scenario(k).unwrap().as_ref().unwrap().hydraulic_iterations).sum();
    let cold: u32 = (1..BLOCK)
        .map(|k| batch.network(&net, k).unwrap().solve().unwrap().report().hydraulic_iterations)
        .sum();
    assert!(warm < cold, "warm {warm}, cold {cold}");
}

#[test]
fn threads_do_not_change_a_bit() {
    let net = ring();
    let batch = hours(300);
    let one = net.solve_batch(&batch.clone().threads(1), &Options::default()).unwrap();
    for threads in [3, 8] {
        let many = net.solve_batch(&batch.clone().threads(threads), &Options::default()).unwrap();
        assert_eq!(columns(&one), columns(&many), "{threads} threads");
        for k in 0..one.len() {
            assert_eq!(one.scenario(k), many.scenario(k));
        }
    }
}

#[test]
fn gaps_are_named_instead_of_filled() {
    let net = ring();
    let nan = f64::NAN;
    let message = |batch: &Batch| net.batch_output_bytes(batch).unwrap_err().to_string();
    let gap = Batch::new(3).set(Kind::Consumer, "heat_kw", &[1, 0], vec![1., 1., 1., nan, 1., 1.]);
    let text = message(&gap);
    assert!(text.contains("consumer 0") && text.contains("heat_kw has no value in scenario 1"), "{text}");
    assert!(text.contains("set heat_factor there"), "{text}");
    let text = message(&Batch::new(2).broadcast(Kind::Network, "ambient_c", &[0], vec![nan, 8.]));
    assert!(text.contains("ambient_c has no value in scenario 0; fill the gap"), "{text}");
    // A choice of controls needs one of them in every scenario, for every element.
    let drops = Batch::new(3).broadcast(Kind::Consumer, "dt_k", &[0, 1, 2], vec![20., nan, nan]);
    let text = message(&drops.clone().broadcast(Kind::Consumer, "return_c", &[2, 1, 0], vec![nan, 45., nan]));
    assert!(text.contains("dt_k has no value in scenario 2"), "{text}");
    let text = message(&drops.clone().broadcast(Kind::Consumer, "return_c", &[0, 2], vec![nan, 45., 45.]));
    assert!(text.contains("consumer 1: `profile` dt_k has no value in scenario 1"), "{text}");
    net.batch_output_bytes(&drops.broadcast(Kind::Consumer, "return_c", &[2, 1, 0], vec![nan, 45., 45.]))
        .unwrap();
    // A profile of nothing is a mistake.
    let text = message(&Batch::new(1).broadcast(Kind::Consumer, "heat_kw", &[], vec![3.]));
    assert!(text.contains("consumer heat_kw names no element"), "{text}");
}

/// A cancelled run ends with its own error, from another thread too.
#[test]
fn a_run_can_be_cancelled() {
    let net = ring();
    for step in [None, Some(std::time::Duration::from_secs(60))] {
        let stop = pipegrid::Cancel::new();
        let mut batch = Batch::new(200_000).cancel_on(&stop);
        if let Some(step) = step {
            batch = batch.time_step(step);
        }
        let run = std::thread::scope(|scope| {
            let run = scope.spawn(|| net.solve_batch(&batch, &Options::default()));
            std::thread::sleep(std::time::Duration::from_millis(20));
            stop.cancel();
            run.join().unwrap()
        });
        assert_eq!(run.unwrap_err(), Error::Cancelled);
        assert_eq!(net.check_service(&batch, &Options::default()).unwrap_err(), Error::Cancelled);
    }
}

#[test]
fn a_failed_scenario_stays_local() {
    let net = ring();
    let mut supply = vec![80.0; 10];
    supply[5] = 40.0; // below the consumers' return temperature: infeasible
    let mut demand = vec![150.0; 10];
    demand[3] = -1.0; // invalid
    let batch = Batch::new(10)
        .set(Kind::Plant, "supply_c", &[0], supply)
        .set(Kind::Consumer, "heat_kw", &[2], demand)
        .keep(&[Kind::Junction, Kind::Consumer]);
    let b = net.solve_batch(&batch, &Options::default()).unwrap();
    assert_eq!(b.failed(), 2);
    let invalid = b.error(3).unwrap();
    assert_eq!(invalid.kind(), "invalid");
    assert_eq!(invalid.problems()[0].element.kind, Kind::Consumer);
    assert_eq!(invalid.problems()[0].field, "heat_kw");
    assert_eq!(b.error(5).unwrap(), &batch.network(&net, 5).unwrap().solve().unwrap_err());
    assert!(b.table(Kind::Junction).unwrap().get("p_bar", 5, 0).unwrap().is_nan());
    // After a failure the next scenario starts cold: exactly its single solve.
    assert_matches_single(&net, &batch, &b, 4, true);
    assert_matches_single(&net, &batch, &b, 6, true);
    for k in [0, 1, 2, 7, 8, 9] {
        assert_matches_single(&net, &batch, &b, k, false);
    }
}

#[test]
fn profile_problems_are_reported_together() {
    let net = ring();
    let batch = Batch::new(4)
        .set(Kind::Consumer, "heat", &[0], vec![1.0; 4])
        .set(Kind::Consumer, "heat_kw", &[9], vec![1.0; 4])
        .set(Kind::Plant, "supply_c", &[0], vec![80.0; 3])
        .set(Kind::Pipe, "in_service", &[0], vec![1.0, 0.0, 0.5, 1.0])
        .set(Kind::Junction, "elevation_m", &[0], vec![1.0; 4]);
    let e = net.solve_batch(&batch, &Options::default()).unwrap_err();
    let rules: Vec<String> = e.problems().iter().map(|p| p.rule.clone()).collect();
    assert_eq!(rules.len(), 5, "{rules:#?}");
    assert!(rules[0].contains("\"heat\""), "{}", rules[0]);
    assert!(e.problems()[0].fix.contains("heat_kw"));
    assert_eq!(e.problems()[0].element.kind, Kind::Network); // a problem of the whole profile
    assert!(rules[1].contains("network has 4"), "{}", rules[1]);
    assert!(rules[2].contains("3 values"), "{}", rules[2]);
    assert!(rules[3].contains("0.5 in scenario 2"), "{}", rules[3]);
    assert_eq!((e.problems()[3].element.kind, e.problems()[3].element.index), (Kind::Pipe, 0));
    assert!(e.problems()[4].fix.contains("no profile"));
    let limited = Batch::new(11).limits(Limits { scenarios: 10, ..Limits::default() });
    assert!(net.solve_batch(&limited, &Options::default()).unwrap_err().to_string().contains("10 scenarios"));
    assert!(net.solve_batch(&Batch::new(0), &Options::default()).unwrap().is_empty());
}

#[test]
fn wild_values_never_panic() {
    let net = ring();
    let wild = [f64::INFINITY, -f64::INFINITY, -1e300, 1e300, 0.0, -0.0, f64::MIN_POSITIVE];
    let n = wild.len() * 20;
    // Every tenth scenario is ordinary and must solve.
    let values = |offset: usize, ordinary: f64| {
        (0..n).map(|k| if k % 10 == 0 { ordinary } else { wild[(k + offset) % wild.len()] }).collect()
    };
    let batch = Batch::new(n)
        .set(Kind::Consumer, "heat_kw", &[0], values(0, 150.0))
        .set(Kind::Consumer, "mdot_kg_per_s", &[1], values(1, 1.0))
        .set(Kind::Plant, "supply_c", &[0], values(2, 80.0))
        .set(Kind::Plant, "lift_bar", &[0], values(3, 3.0))
        .set(Kind::Network, "ambient_c", &[0], values(4, 10.0))
        .set(Kind::Pipe, "ambient_c", &[3], values(5, 8.0))
        .threads(4);
    let b = net.solve_batch(&batch, &Options::default()).unwrap();
    assert_eq!(b.len(), n);
    assert!(b.failed() > 0, "{} failed", b.failed());
    assert!((0..n).step_by(10).all(|k| b.ok(k)));
}

#[test]
fn variants_switch_elements_off() {
    let net = ring();
    let pipes = net.pipes.len();
    let ids: Vec<usize> = (0..pipes).collect();
    // Scenario k takes pipe k out of service.
    let values: Vec<f64> =
        (0..pipes).flat_map(|k| (0..pipes).map(move |i| if i == k { 0.0 } else { 1.0 })).collect();
    let batch =
        Batch::new(pipes).set(Kind::Pipe, "in_service", &ids, values).keep(&[Kind::Pipe, Kind::Consumer]);
    let b = net.solve_batch(&batch, &Options::default()).unwrap();
    for k in 0..pipes {
        let mut edited = net.clone();
        edited.pipes[k].in_service = false;
        assert_eq!(batch.network(&net, k).unwrap(), edited);
        match edited.solve() {
            Ok(_) => assert_matches_single(&net, &batch, &b, k, false),
            Err(e) => assert_eq!(b.error(k), Some(&e)),
        }
    }
    // Both plant connections cut: the consumers have no supply.
    let cut = Batch::new(1).set(Kind::Plant, "in_service", &[0], vec![0.0]);
    let e = net.solve_batch(&cut, &Options::default()).unwrap();
    assert_eq!(e.error(0).unwrap().kind(), "unsupplied");
}

#[test]
fn any_scenario_solves_again_in_full() {
    let net = ring();
    let batch = hours(5);
    let b = net.solve_batch(&batch, &Options::default()).unwrap();
    let full = b.solution(3).unwrap();
    assert_eq!(full.tables().len(), 9);
    assert!(b.solution(9).is_err());
}

#[test]
fn projected_columns_match_full_tables_and_budget() {
    let net = ring();
    for n in [0, 63, 64, 65, 129] {
        let mut heat = vec![100.; n];
        if n > 64 {
            heat[64] = -1.;
        }
        let input = Batch::new(n).set(Kind::Consumer, "heat_kw", &[0], heat);
        let full = net
            .solve_batch(&input.clone().keep(&[Kind::Junction, Kind::Consumer]), &Options::default())
            .unwrap();
        let selection = input.columns(&[(Kind::Consumer, "dp_bar"), (Kind::Junction, "p_bar")]);
        let bytes = net.batch_output_bytes(&selection).unwrap();
        assert_eq!(bytes, (n * 14 * 8) as u64);
        for workers in [1, 3, 8] {
            let projected = net
                .solve_batch(&selection.clone().threads(workers).max_output_bytes(bytes), &Options::default())
                .unwrap();
            assert_eq!(projected.failed(), full.failed());
            for table in projected.tables() {
                assert_eq!(table.columns.len(), 1);
                let col = &table.columns[0];
                assert!(col.values.iter().map(|x| x.to_bits()).eq(
                    full.table(table.kind).unwrap().column(col.name).unwrap().iter().map(|x| x.to_bits())
                ));
            }
        }
        if bytes > 0 {
            assert!(
                matches!(net.solve_batch(&selection.max_output_bytes(bytes-1),&Options::default()),Err(Error::Limit{actual,..}) if actual==bytes)
            );
        }
    }
}

#[test]
fn selectors_are_checked_before_solving() {
    let net = ring();
    let b = Batch::new(1);
    let p = (Kind::Junction, "p_bar");
    for bad in [
        b.clone().columns(&[p, p]),
        b.clone().columns(&[p]).keep(&[]),
        b.clone().keep(&[]).columns(&[p]),
        b.clone().columns(&[(Kind::Pipe, "vdot_norm_m3_per_h")]),
        b.clone().columns(&[(Kind::Pipe, "bad\x1b")]),
    ] {
        let err = net.batch_output_bytes(&bad).unwrap_err();
        assert!(matches!(err, Error::Invalid(_)));
        assert!(!err.to_string().contains('\x1b'));
    }
    assert_eq!(net.batch_output_bytes(&b.clone().columns(&[])).unwrap(), 0);
    let huge =
        Batch::new(usize::MAX).limits(Limits { scenarios: u64::MAX, ..Limits::default() }).columns(&[p]);
    assert!(matches!(net.batch_output_bytes(&huge), Err(Error::Unsupported { .. })));
}

#[test]
fn pressure_forecast_and_empty_gas_tables() {
    let mut net = Network::new();
    let _: [_; 488] = net.junctions();
    let year = Batch::new(35_040).columns(&[(Kind::Junction, "p_bar")]);
    assert_eq!(net.batch_output_bytes(&year).unwrap(), 136_796_160);
    let mut gas = Network::with_fluid(Fluid::methane());
    let [a] = gas.junctions();
    gas.add(Feed::gas(a, bar(1.)));
    let batch = Batch::new(3).columns(&[(Kind::Pipe, "vdot_norm_m3_per_h")]);
    let result = gas.solve_batch(&batch, &Options::default()).unwrap();
    assert_eq!(result.table(Kind::Pipe).unwrap().column("vdot_norm_m3_per_h").unwrap().len(), 0);
    assert!(gas.batch_output_bytes(&Batch::new(1).columns(&[(Kind::Pipe, "t_in_c")])).is_err());
}

#[test]
fn shared_profiles_match_dense_rows() {
    let net = ring();
    let mut values = vec![100.0; BLOCK + 2];
    values[1] = 150.0;
    values[BLOCK] = -1.0;
    let ids = [2, 0];
    let dense = Batch::new(values.len())
        .set(Kind::Consumer, "heat_kw", &ids, values.iter().flat_map(|&v| [v, v]).collect())
        .threads(1);
    let shared = Batch::new(values.len()).broadcast(Kind::Consumer, "heat_kw", &ids, values).threads(3);
    assert_eq!(shared.profiles()[0].values.len(), shared.len());
    let run = |batch: &Batch| net.solve_batch(batch, &Options::default()).unwrap();
    let solution = run(&shared);
    assert_eq!(columns(&solution), columns(&run(&dense)));
    assert!(solution.solution(BLOCK).is_err());
    // Equal demands on a symmetric ring can sustain a small cross-flow from
    // the asymmetric preceding hour. A fresh cold solve can miss that branch.
    for k in [1, BLOCK + 1] {
        let replay = solution.solution(k).unwrap();
        assert_eq!(replay.summary(), solution.summary(k).unwrap());
        for table in solution.tables() {
            let full = replay.table(table.kind);
            for column in &table.columns {
                let Some(pipegrid::Values::F64(values)) = full.column(column.name) else { panic!() };
                for (i, v) in values.iter().enumerate() {
                    assert_eq!(table.get(column.name, k, i).unwrap().to_bits(), v.to_bits());
                }
            }
        }
    }
    assert!(run(&Batch::new(0).broadcast(Kind::Consumer, "heat_kw", &ids, vec![])).is_empty());
    let bad = Batch::new(2).broadcast(Kind::Pipe, "in_service", &ids, vec![1., 2.]);
    assert!(net.batch_output_bytes(&bad).unwrap_err().to_string().contains("scenario 1"));
    let short = Batch::new(2).broadcast(Kind::Consumer, "heat_kw", &ids, vec![1.]);
    assert!(net.batch_output_bytes(&short).unwrap_err().to_string().contains("one value per scenario"));
}

/// A small secant update on a heat ring can precede a larger mixing change.
/// Compare with the same warm branch at a much tighter coupling tolerance.
#[test]
fn return_control_confirms_the_temperature_on_a_mesh() {
    let mut net = ring();
    net.fluid = Fluid::constant(988.0, 0.00055, 4180.0);
    let batch = Batch::new(2)
        .broadcast(Kind::Consumer, "heat_kw", &[2, 0], vec![100.0, 150.0])
        .columns(&[(Kind::Junction, "t_c")]);
    let temperatures = |options: Options| {
        let run = net.solve_batch(&batch, &options).unwrap();
        run.table(Kind::Junction).unwrap().get("t_c", 1, 2).unwrap()
    };
    let default = Options::default();
    let reference = temperatures(Options { temperature_tolerance: k(1e-8), ..default });
    assert!((temperatures(default) - reference).abs() <= default.temperature_tolerance.0);
}

#[test]
fn independent_cases_match_standalone_solves() {
    let mut net = ring();
    net.fluid = Fluid::constant(988.0, 0.00055, 4180.0);
    net.consumers[1].min_supply = Some(celsius(78.4));
    let options = Options::default();
    let mut values = vec![100.0; BLOCK + 2];
    values[1] = 150.0;
    values[BLOCK] = -1.;
    let series = Batch::new(values.len()).broadcast(Kind::Consumer, "heat_kw", &[2, 0], values);
    let warm = net.check_service(&series, &options).unwrap();
    assert!(warm.hours[1].as_ref().unwrap().temperature.worst.unwrap().margin.0 < 0.);
    let cases = series.independent();
    let report = net.check_service(&cases, &options).unwrap();
    assert!(report.hours[1].as_ref().unwrap().temperature.worst.unwrap().margin.0 > 0.);
    let cases = cases.keep(&[Kind::Junction, Kind::Pipe, Kind::Consumer, Kind::Plant]);
    let one = net.solve_batch(&cases.clone().threads(1), &options).unwrap();
    let many = net.solve_batch(&cases.clone().threads(8), &options).unwrap();
    assert_eq!(columns(&one), columns(&many));
    for k in [0, 1, BLOCK - 1, BLOCK + 1] {
        assert_matches_single(&net, &cases, &many, k, true);
        let cold = cases.network(&net, k).unwrap().solve().unwrap();
        assert_eq!(report.hours[k], cold.service());
        assert_eq!(many.solution(k).unwrap().summary(), cold.summary());
    }
    assert_eq!(many.solution(BLOCK).unwrap_err(), many.error(BLOCK).unwrap().clone());
    assert!(many.solution(cases.len()).is_err());
}

#[test]
fn duplicate_field_targets() {
    let net = ring();
    let batch = Batch::new(1)
        .broadcast(Kind::Consumer, "heat_kw", &[2, 0], vec![100.])
        .set(Kind::Consumer, "heat_kw", &[1, 2], vec![10., 20.])
        .set(Kind::Pipe, "in_service", &[0], vec![0.5]);
    let e = batch.network(&net, 0).unwrap_err();
    assert_eq!(e.problems().len(), 2);
    assert!(e.problems().iter().any(|p| p.element.index == 2 && p.rule.contains("duplicate")));
    let empty = Batch::new(0).set(Kind::Consumer, "heat_kw", &[1, 1], vec![]);
    assert!(net.batch_output_bytes(&empty).is_err());
}

#[test]
fn alternate_controls_match_by_element() {
    let net = ring();
    let nan = f64::NAN;
    let base = Batch::new(2).set(Kind::Consumer, "return_c", &[2, 0], vec![45., nan, nan, 45.]).set(
        Kind::Consumer,
        "dt_k",
        &[0, 2],
        vec![20., nan, nan, 20.],
    );
    net.batch_output_bytes(&base).unwrap();
    let clash = base.broadcast(Kind::Consumer, "mdot_kg_per_s", &[0], vec![nan, 0.2]);
    let err = net.batch_output_bytes(&clash).unwrap_err();
    assert_eq!(err.problems().len(), 1);
    let p = &err.problems()[0];
    assert_eq!(p.element.index, 0);
    assert!(p.rule.contains("scenario 1") && p.rule.contains("return_c"));
    let plants = Batch::new(2).broadcast(Kind::Plant, "lift_bar", &[0], vec![2., nan]).broadcast(
        Kind::Plant,
        "mdot_kg_per_s",
        &[0],
        vec![1., nan],
    );
    assert!(net.batch_output_bytes(&plants).unwrap_err().to_string().contains("lift_bar"));
}

#[test]
fn shared_control_overlap_stays_compact() {
    let mut net = Network::new();
    let [a, b] = net.junctions();
    let ids: Vec<_> =
        (0..4096).map(|_| net.add(Consumer::with_temperature_drop(a, b, kw(10.), k(20.))).index()).collect();
    let n = 35_040;
    let mut returns = vec![f64::NAN; n];
    returns[n - 1] = 45.;
    let batch = Batch::new(n).broadcast(Kind::Consumer, "dt_k", &ids, vec![20.; n]).broadcast(
        Kind::Consumer,
        "return_c",
        &ids,
        returns,
    );
    let error = net.batch_output_bytes(&batch).unwrap_err();
    assert_eq!(error.problems().len(), 1);
    assert!(error.problems()[0].rule.contains("scenario 35039"));
}
