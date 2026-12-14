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
fn nan_keeps_the_network_value() {
    let net = ring();
    let batch = Batch::new(2).set(Kind::Consumer, "heat_kw", &[0], vec![f64::NAN, 300.0]);
    let b = net.solve_batch(&batch, &Options::default()).unwrap();
    let heat = b.table(Kind::Consumer).unwrap();
    assert!((heat.get("heat_kw", 0, 0).unwrap() - 150.0).abs() < 1e-6 * 150.0);
    assert!((heat.get("heat_kw", 1, 0).unwrap() - 300.0).abs() < 1e-6 * 300.0);
    assert_eq!(batch.network(&net, 0).unwrap(), net);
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
    let wild = [f64::INFINITY, -f64::INFINITY, f64::NAN, -1e300, 1e300, 0.0, -0.0, f64::MIN_POSITIVE];
    let n = wild.len() * 20;
    // Every tenth scenario keeps the network's values and must solve.
    let values = |offset: usize| {
        (0..n).map(|k| if k % 10 == 0 { f64::NAN } else { wild[(k + offset) % wild.len()] }).collect()
    };
    let batch = Batch::new(n)
        .set(Kind::Consumer, "heat_kw", &[0], values(0))
        .set(Kind::Consumer, "mdot_kg_per_s", &[1], values(1))
        .set(Kind::Plant, "supply_c", &[0], values(2))
        .set(Kind::Plant, "lift_bar", &[0], values(3))
        .set(Kind::Network, "ambient_c", &[0], values(4))
        .set(Kind::Pipe, "ambient_c", &[3], values(5))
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
