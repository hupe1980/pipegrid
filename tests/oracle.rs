//! pipegrid against pandapipes 0.19 and against the `OpenModelica` and STANET results that ship
//! with pandapipes' example networks. Fixtures: tests/data/oracle, written by
//! oracle/generate.py (`just oracle`).
//!
//! Against pandapipes, per junction and pipe:
//! - pressure within 1 mbar plus 0.04 % of the hydrostatic head ρ·g·|Δz| to the nearest
//!   fixed pressure: pandapipes takes g = 9.81 m/s², 0.034 % above the standard gravity
//!   gₙ = 9.80665 m/s² that pipegrid uses;
//! - temperature within 0.05 K;
//! - mass flow within 0.1 % of the largest flow, unless a pipe flows laminar: pandapipes'
//!   Colebrook model applies Colebrook at every Reynolds number, pipegrid Hagen–Poiseuille
//!   below 2000, and the flow split of a mesh follows;
//! - a gas's density, normal and at each pipe's mean pressure, within 0.01 %: a wrong one hides
//!   in the pressure tolerance of a low-pressure network.
//!
//! Against `OpenModelica` and STANET, pipegrid must be no further off than pandapipes: by at
//! most 1 mbar more in pressure (plus the same hydrostatic allowance), 0.1 K more in pipe
//! outlet temperature, and in velocity at most twice pandapipes' deviation or 5 mm/s more.
// Test inputs and references may use the platform's functions; the crate does not.
#![allow(clippy::disallowed_methods)]

mod common;

use std::path::Path;
use std::time::Instant;

use pipegrid::{Component, Fluid, JunctionId, Network, PipeId};
use serde_json::Value;

struct Case {
    name: String,
    /// pandapipes' calculation mode: "hydraulics" computes no temperatures.
    mode: String,
    net: Network,
    answer: Value,
    reference: Value,
}

/// Gas examples with a pump (a compressor), which pipegrid refuses.
const COMPRESSORS: [&str; 2] = ["gas_strand_pump_stanet", "gas_versatility_stanet"];

fn load(path: &Path) -> Case {
    let v: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let net = Network::from_pandapipes_json(v["network"].as_str().unwrap())
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    Case {
        name: v["case"].as_str().unwrap().into(),
        mode: v["mode"].as_str().unwrap().into(),
        net,
        answer: v["answer"].clone(),
        reference: v["reference"].clone(),
    }
}

fn cases() -> Vec<Case> {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/oracle");
    let mut paths: Vec<_> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "json"))
        .filter(|p| !COMPRESSORS.iter().any(|c| p.file_stem().is_some_and(|s| s == *c)))
        .collect();
    paths.sort();
    assert!(paths.len() >= 50, "oracle fixtures missing: run `just oracle`");
    paths.iter().map(|p| load(p)).collect()
}

fn list(v: &Value) -> Vec<Option<f64>> {
    v.as_array().map(|a| a.iter().map(Value::as_f64).collect()).unwrap_or_default()
}

/// Largest deviation over the entries both sides have.
fn worst(ours: &[Option<f64>], theirs: &[Option<f64>]) -> f64 {
    ours.iter().zip(theirs).filter_map(|(a, b)| Some((a.as_ref()? - b.as_ref()?).abs())).fold(0.0, f64::max)
}

/// 1 mbar plus 0.04 % of the hydrostatic head to the nearest fixed pressure, in bar.
fn pressure_tolerance(net: &Network) -> Vec<f64> {
    let fixed: Vec<f64> = net
        .feeds
        .iter()
        .map(|f| f.junction)
        .chain(net.plants.iter().flat_map(|p| [p.inlet, p.outlet]))
        .map(|j| net[j].elevation.0)
        .collect();
    net.junctions
        .iter()
        .map(|j| {
            let dz = fixed.iter().map(|z| (j.elevation.0 - z).abs()).fold(f64::INFINITY, f64::min);
            1e-3 + 4e-4 * 1000.0 * 9.81 * if dz.is_finite() { dz } else { 0.0 } / 1e5
        })
        .collect()
}

#[test]
fn agrees_with_pandapipes_and_references() {
    let mut failures = Vec::new();
    for c in cases() {
        let mut fail = |what: String| failures.push(format!("{}: {what}", c.name));
        let sol = match c.net.solve() {
            Ok(s) => s,
            Err(e) => {
                fail(e.to_string());
                continue;
            }
        };
        let (balance, scale) = common::imbalances(&sol);
        for (j, residual) in balance.iter().enumerate() {
            if residual.abs() > 1e-9 * scale.max(1.0) {
                fail(format!("mass imbalance at junction {j}: {residual} kg/s, scale {scale}"));
            }
        }
        if !c.net.fluid.is_gas() {
            let sum = sol.summary();
            let residual = sum.heat_residual().unwrap().0;
            let input = sum.plant_heat.0.abs() + sum.boundary_heat.unwrap().0.abs();
            // Gross boundary flows can cancel to nearly zero in an unheated network.
            let closed = c.net.feeds.is_empty() && c.net.sources.is_empty() && c.net.sinks.is_empty();
            let floor = if closed { 1e-8 } else { 1e-6 };
            let tolerance = (1e-8 * input).max(floor);
            if !residual.is_finite() || residual.abs() > tolerance {
                fail(format!("heat imbalance {residual} W exceeds {tolerance} W"));
            }
        }
        let nj = c.net.junctions.len();
        let np = c.net.pipes.len();
        let junction = |j: usize| JunctionId::from_index(j);
        let pipe = |i: usize| sol.pipe(PipeId::from_index(i));
        let p: Vec<_> =
            (0..nj).map(|j| sol.pressure(junction(j)).map(pipegrid::units::Pascals::bar)).collect();
        let t: Vec<_> = (0..nj).map(|j| sol.temperature(junction(j)).map(|x| x.0)).collect();
        let mdot: Vec<_> = (0..np).map(|i| pipe(i).map(|r| r.mass_flow.0)).collect();
        let v: Vec<_> = (0..np).map(|i| pipe(i).map(|r| r.velocity.0)).collect();
        let t_out: Vec<_> = (0..np).map(|i| pipe(i).map(|r| r.outlet_temperature.0)).collect();
        let laminar = (0..np).filter_map(pipe).any(|r| r.reynolds > 0.0 && r.reynolds < 2000.0);
        let ptol = pressure_tolerance(&c.net);
        let pp = |k: &str| list(&c.answer[k]);
        let reference = |k: &str| list(&c.reference[k]);

        // Against pandapipes.
        for (j, (a, b)) in p.iter().zip(pp("p_bar")).enumerate() {
            if let (Some(a), Some(b)) = (a, b) {
                if (a - b).abs() > ptol[j] {
                    fail(format!("junction {j}: p {a:.6} bar, pandapipes {b:.6} bar"));
                }
            }
        }
        let dt = if c.mode == "hydraulics" { 0.0 } else { worst(&t, &pp("t_k")) };
        if dt > 0.05 {
            fail(format!("temperature off pandapipes by {dt:.3} K"));
        }
        let largest = mdot.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
        let dm = worst(&mdot, &pp("pipe_mdot_kg_per_s"));
        if !laminar && dm > 1e-3 * largest {
            fail(format!("mass flow off pandapipes by {dm:.3e} kg/s (largest flow {largest:.3} kg/s)"));
        }

        if c.net.fluid.is_gas() {
            // Density as mass flow over volume flow, so that a different flow split cancels.
            let ratio = |m: Option<f64>, v: Option<f64>| Some(m? / v?).filter(|r| r.is_finite());
            let (m, vs, ns) = (pp("pipe_mdot_kg_per_s"), pp("pipe_v_m_per_s"), pp("pipe_vdot_norm_m3_per_s"));
            for i in 0..np {
                let Some(r) = pipe(i).filter(|r| r.mass_flow.0.abs() > 1e-6 * largest) else { continue };
                let area = std::f64::consts::PI / 4.0 * c.net[PipeId::from_index(i)].diameter.0.powi(2);
                let normal = r.normal_volume_flow.map(|n| n.0);
                for (what, ours, theirs) in [
                    ("mean", ratio(mdot[i], v[i]).map(|x| x / area), ratio(m[i], vs[i]).map(|x| x / area)),
                    ("normal", ratio(mdot[i], normal), ratio(m[i], ns[i])),
                ] {
                    if let (Some(a), Some(b)) = (ours, theirs) {
                        if (a / b - 1.0).abs() > 1e-4 {
                            fail(format!("pipe {i}: {what} density {a:.6} kg/m³, pandapipes {b:.6}"));
                        }
                    }
                }
            }
        }

        let dp = worst(&p, &pp("p_bar"));
        let elevated =
            c.net.junctions.iter().any(|j| (j.elevation.0 - c.net.junctions[0].elevation.0).abs() > 0.0);
        println!(
            "{:44} {:>5} junctions  pandapipes: {dp:.1e} bar, {:.1e} of the largest flow, {dt:.1e} K{}{}",
            c.name,
            nj,
            dm / largest.max(1e-300),
            if elevated { "  [elevation]" } else { "" },
            if laminar { "  [laminar]" } else { "" },
        );

        // Against OpenModelica or STANET: no further off than pandapipes.
        let hydrostatic = ptol.iter().fold(0.0_f64, |m, x| m.max(*x)) - 1e-3;
        let (ours, theirs) = (worst(&p, &reference("p_bar")), worst(&pp("p_bar"), &reference("p_bar")));
        if ours > theirs + 1e-3 + hydrostatic {
            fail(format!("pressure off the reference by {ours:.4} bar, pandapipes by {theirs:.4} bar"));
        }
        let (ours, theirs) =
            (worst(&v, &reference("v_m_per_s")), worst(&pp("pipe_v_m_per_s"), &reference("v_m_per_s")));
        if ours > (2.0 * theirs).max(theirs + 5e-3) {
            fail(format!("velocity off the reference by {ours:.4} m/s, pandapipes by {theirs:.4} m/s"));
        }
        let (ours, theirs) = (
            worst(&t_out, &reference("pipe_t_out_k")),
            worst(&pp("pipe_t_out_k"), &reference("pipe_t_out_k")),
        );
        if ours > theirs + 0.1 {
            fail(format!("outlet temperature off the reference by {ours:.3} K, pandapipes by {theirs:.3} K"));
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

/// pandapipes' gas examples with a pump are refused, naming the pump table.
#[test]
fn gas_compressors_are_refused() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/oracle");
    for name in COMPRESSORS {
        let v: Value =
            serde_json::from_str(&std::fs::read_to_string(dir.join(format!("{name}.json"))).unwrap())
                .unwrap();
        let e = Network::from_pandapipes_json(v["network"].as_str().unwrap()).unwrap_err();
        assert!(
            matches!(e, pipegrid::Error::Unsupported { ref what } if what.contains("\"pump\"")),
            "{name}: {e}"
        );
    }
}

/// pandapipes' circulation pumps of type "t" set a temperature and leave the pressure open.
#[test]
fn pumps_without_a_pressure_are_refused() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/oracle");
    let v: Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("heat_ring_deltat.json")).unwrap()).unwrap();
    let text = v["network"].as_str().unwrap().replace("NaN", "null");
    let mut net: Value = serde_json::from_str(&text).unwrap();
    let frame = &mut net["_object"]["circ_pump_pressure"]["_object"];
    let text = frame.as_str().unwrap();
    assert!(text.contains("\"auto\"") || text.contains("\"pt\""), "{text}");
    *frame = Value::String(text.replace("\"auto\"", "\"t\"").replace("\"pt\"", "\"t\""));
    let e = Network::from_pandapipes_json(&net.to_string()).unwrap_err();
    assert!(e.to_string().contains("of type \"t\""), "{e}");
}

/// A gas flows at one ground temperature: junction temperatures that differ are refused.
#[test]
fn gas_with_differing_junction_temperatures_is_refused() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/oracle");
    let v: Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("gas_one_pipe2_stanet.json")).unwrap())
            .unwrap();
    let mut net: Value = serde_json::from_str(v["network"].as_str().unwrap()).unwrap();
    let frame = &mut net["_object"]["junction"]["_object"];
    let text = frame.as_str().unwrap().replacen("283.149999999999977", "290.15", 1);
    *frame = Value::String(text);
    let e = Network::from_pandapipes_json(&net.to_string()).unwrap_err();
    assert!(matches!(e, pipegrid::Error::Unsupported { ref what } if what.contains("tfluid_k")), "{e}");
}

/// The 2,559-junction Schutterwald network solves in well under 100 ms (release builds).
#[test]
#[cfg_attr(debug_assertions, ignore = "timed in release builds: cargo test --release")]
fn schutterwald_is_fast() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/oracle");
    for name in ["schutterwald_water", "schutterwald_heat_stanet", "schutterwald_gas"] {
        let c = load(&dir.join(format!("{name}.json")));
        let _ = c.net.solve().unwrap();
        let start = Instant::now();
        let runs = 10;
        for _ in 0..runs {
            let _ = c.net.solve().unwrap();
        }
        let ms = start.elapsed().as_secs_f64() * 1e3 / f64::from(runs);
        println!("{name}: {ms:.1} ms");
        assert!(ms < 100.0, "{name}: {ms:.1} ms");
    }
}

/// A six-component natural gas costs less than three times the linear compressibility model.
#[test]
#[cfg_attr(debug_assertions, ignore = "timed in release builds: cargo test --release")]
fn schutterwald_gas_mixture_is_fast() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/oracle");
    let linear = load(&dir.join("schutterwald_gas.json")).net;
    let mut mixture = linear.clone();
    mixture.fluid = Fluid::mixture(
        "natural gas",
        &[
            (Component::Methane, 0.76),
            (Component::Ethane, 0.03),
            (Component::Propane, 0.005),
            (Component::Nitrogen, 0.003),
            (Component::CarbonDioxide, 0.002),
            (Component::Hydrogen, 0.2),
        ],
    );
    // The best of 20 runs each, alternating.
    let mut best = [f64::INFINITY; 2];
    for _ in 0..20 {
        for (net, best) in [&linear, &mixture].into_iter().zip(&mut best) {
            let start = Instant::now();
            let _ = net.solve().unwrap();
            *best = best.min(start.elapsed().as_secs_f64() * 1e3);
        }
    }
    println!("linear {:.2} ms, mixture {:.2} ms", best[0], best[1]);
    assert!(best[1] < 3.0 * best[0], "{best:?} ms");
}

/// The coupling converges geometrically to its tolerance, not by chance at a floating-point
/// noise floor: near-stagnant mesh pipes in Schutterwald carry flows resolved only to about
/// 10⁻⁸ kg/s.
#[test]
fn schutterwald_heat_couples_in_few_iterations() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/oracle");
    let c = load(&dir.join("schutterwald_heat_stanet.json"));
    let report = c.net.solve().unwrap().report().clone();
    assert!(report.coupling_iterations <= 6, "{:?}", report.coupling_changes);
    for w in report.coupling_changes.windows(2).skip(1) {
        assert!(w[1] < w[0], "{:?}", report.coupling_changes);
    }
}

/// A year of quarter-hours (35,040 scenarios) on Schutterwald with a heat-demand profile
/// (seasonal and daily swing around each consumer's design demand) and a supply temperature
/// that follows the season. On one thread, the batch
/// (warm starts, reused systems) against the same scenarios solved one by one from cold.
#[test]
#[cfg_attr(debug_assertions, ignore = "timed in release builds: cargo test --release")]
fn schutterwald_year_is_fast() {
    use pipegrid::{Batch, Kind, Options};
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/oracle");
    let net = load(&dir.join("schutterwald_heat_stanet.json")).net;
    let design: Vec<f64> = net.consumers.iter().map(|c| c.demand.0 / 1e3).collect();
    let ids: Vec<usize> = (0..design.len()).collect();
    let supply_c = net.plants[0].supply_temperature.0 - 273.15;
    let year = |scenarios: usize| {
        let season = |k: usize| 0.55 + 0.45 * (2.0 * std::f64::consts::PI * (k / 96) as f64 / 365.0).cos();
        let values: Vec<f64> = (0..scenarios)
            .flat_map(|k| {
                let hour = (k % 96) as f64 / 4.0;
                let daily = 1.0 + 0.25 * (2.0 * std::f64::consts::PI * (hour - 7.0) / 24.0).cos();
                design.iter().map(move |d| d * (season(k) * daily).max(0.05))
            })
            .collect();
        let supply: Vec<f64> = (0..scenarios).map(|k| supply_c - 10.0 * (1.0 - season(k))).collect();
        Batch::new(scenarios).set(Kind::Consumer, "heat_kw", &ids, values).set(
            Kind::Plant,
            "supply_c",
            &[0],
            supply,
        )
    };

    let batch = year(35_040);
    let start = Instant::now();
    let solved = net.solve_batch(&batch, &Options::default()).unwrap();
    let s = start.elapsed().as_secs_f64();
    assert_eq!(solved.failed(), 0);
    let threads = std::thread::available_parallelism().map_or(1, usize::from);
    println!("a year of quarter-hours: {s:.2} s on {threads} threads");
    assert!(s < 10.0, "{s:.2} s");

    let part = year(2_000).threads(1);
    let start = Instant::now();
    let _ = net.solve_batch(&part, &Options::default()).unwrap();
    let warm = start.elapsed().as_secs_f64();
    let start = Instant::now();
    for k in 0..part.len() {
        let _ = part.network(&net, k).unwrap().solve().unwrap();
    }
    let cold = start.elapsed().as_secs_f64();
    println!(
        "one thread, 2,000 scenarios: {warm:.2} s as a batch, {cold:.2} s one by one ({:.2}×)",
        cold / warm
    );
    // Measured 1.45×; the margin absorbs timing noise.
    assert!(cold >= 1.3 * warm, "batch {warm:.2} s vs one by one {cold:.2} s");
}

/// The lowest supply temperature for a year of hours on the Schutterwald heat network: every
/// consumer needs 60 °C, every fifth (domestic hot water) 65 °C, demand as in the timed year.
/// Its substations hold their mass flow, so the answer is the same every hour; the search still
/// brackets and closes it hour by hour.
#[test]
#[cfg_attr(debug_assertions, ignore = "timed in release builds: cargo test --release")]
fn schutterwald_supply_year_is_fast() {
    use pipegrid::{Batch, Kind, Options, SupplySearch};
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/oracle");
    let mut net = load(&dir.join("schutterwald_heat_stanet.json")).net;
    for (i, c) in net.consumers.iter_mut().enumerate() {
        c.min_supply = Some(pipegrid::units::celsius(if i % 5 == 0 { 65.0 } else { 60.0 }));
    }
    let design: Vec<f64> = net.consumers.iter().map(|c| c.demand.0 / 1e3).collect();
    let ids: Vec<usize> = (0..design.len()).collect();
    let values: Vec<f64> = (0..8760_u32)
        .flat_map(|k| {
            let season = 0.55 + 0.45 * (2.0 * std::f64::consts::PI * f64::from(k / 24) / 365.0).cos();
            let daily = 1.0 + 0.25 * (2.0 * std::f64::consts::PI * (f64::from(k % 24) - 7.0) / 24.0).cos();
            design.iter().map(move |d| d * (season * daily).max(0.05))
        })
        .collect();
    let batch = Batch::new(8760).set(Kind::Consumer, "heat_kw", &ids, values);
    let search = SupplySearch::new(pipegrid::units::celsius(55.0), pipegrid::units::celsius(95.0));
    let start = Instant::now();
    let curve = net.lowest_supply(&batch, &search, &Options::default()).unwrap();
    let s = start.elapsed().as_secs_f64();
    assert_eq!(curve.failed(), 0, "{:?}", curve.points().iter().find_map(|p| p.as_ref().err()));
    let solves: u32 = curve.points().iter().map(|p| p.as_ref().map_or(0, |p| p.solves)).sum();
    let per_hour = f64::from(solves) / 8760.0;
    let threads = std::thread::available_parallelism().map_or(1, usize::from);
    let (lo, hi) = curve
        .points()
        .iter()
        .filter_map(|p| p.as_ref().ok())
        .fold((f64::MAX, f64::MIN), |(a, b), p| (a.min(p.supply.celsius()), b.max(p.supply.celsius())));
    println!(
        "lowest supply for a year of hours: {s:.2} s on {threads} threads, {per_hour:.2} solves per hour, {lo:.2}–{hi:.2} °C"
    );
    assert!(s < 10.0, "{s:.2} s");
    assert!(per_hour <= 6.0, "{per_hour:.2} solves per hour");
}

/// Changing station requirements and fixed returns exercise different search boundaries.
#[test]
#[cfg_attr(debug_assertions, ignore = "timed in release builds")]
fn variable_service_year() {
    use pipegrid::prelude::*;
    use pipegrid::{Batch, Kind, SetBy};
    let mut net = Network::new();
    let [s, r] = net.junctions();
    net.add(Plant::with_lift(r, s, bar(6.), bar(3.), celsius(70.)));
    for _ in 0..2 {
        let [a, b] = net.junctions();
        net.add(Pipe::new(s, a, m(250.), mm(100.)).heat_loss(w_per_mk(0.25)));
        net.add(Pipe::new(b, r, m(250.), mm(100.)));
        net.add(Consumer::with_return_temperature(a, b, kw(150.), celsius(40.)).min_dp(bar(0.3)));
    }
    let n = 8760_u32;
    let demand = (0..n)
        .flat_map(|h| {
            let season = 1. + 0.3 * (std::f64::consts::TAU * f64::from(h) / 8760.).cos();
            let load = season * (150. + 30. * (std::f64::consts::TAU * f64::from(h) / 24.).cos());
            [load, load * 0.9]
        })
        .collect();
    let targets: Vec<_> = (0..n).flat_map(|h| if h % 24 < 12 { [68., 60.] } else { [60., 72.] }).collect();
    let batch = Batch::new(8760).set(Kind::Consumer, "heat_kw", &[0, 1], demand).set(
        Kind::Consumer,
        "min_supply_c",
        &[0, 1],
        targets.clone(),
    );
    let o = Options::default();
    let start = Instant::now();
    let curve = net.lowest_supply(&batch, &SupplySearch::new(celsius(55.), celsius(95.)), &o).unwrap();
    let elapsed = start.elapsed();
    assert_eq!(curve.failed(), 0);
    let mut trials = 0;
    for (h, point) in curve.points().iter().enumerate() {
        let point = point.as_ref().unwrap();
        assert_eq!(point.set_by, SetBy::Supply(ConsumerId::from_index(usize::from(h % 24 >= 12))));
        trials += point.solves;
    }
    assert!(curve.supply(0) < curve.supply(12));
    let start = Instant::now();
    let report = net.check_service(&batch, &o).unwrap();
    let service_time = start.elapsed();
    let full = net
        .solve_batch(&batch.columns(&[(Kind::Consumer, "t_in_c"), (Kind::Consumer, "dp_bar")]), &o)
        .unwrap();
    let consumers = full.table(Kind::Consumer).unwrap();
    assert_eq!(report.failed, 0);
    assert_eq!(report.temperature.violated, 4380);
    for (h, row) in report.hours.iter().enumerate() {
        let row = row.as_ref().unwrap();
        for (field, required, actual, index) in [
            (
                "t_in_c",
                &targets[h * 2..h * 2 + 2],
                row.temperature.worst.unwrap().margin.0,
                row.temperature.worst.unwrap().consumer.index(),
            ),
            (
                "dp_bar",
                &[0.3, 0.3][..],
                row.pressure.worst.unwrap().margin.bar(),
                row.pressure.worst.unwrap().consumer.index(),
            ),
        ] {
            let margin = |i: usize| consumers.get(field, h, i).unwrap() - required[i];
            assert_eq!(index, usize::from(margin(1) < margin(0)));
            assert!((actual - margin(index)).abs() < 1e-10);
        }
    }
    println!(
        "two-station changing year: search {elapsed:?}, {trials} trials, fixed service {service_time:?}"
    );
}

/// Transport delays over a year of hours on the 488-junction heat network.
#[test]
#[cfg_attr(debug_assertions, ignore = "timed in release builds")]
fn schutterwald_transport_year() {
    use pipegrid::prelude::*;
    use pipegrid::{Batch, Kind};
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/oracle");
    let net = load(&dir.join("schutterwald_heat_stanet.json")).net;
    let hours = 0..8760_u32;
    let season = |h: u32| (std::f64::consts::TAU * f64::from(h) / 8760.).cos();
    let load = hours.clone().map(|h| 0.6 + 0.3 * season(h) + if h % 24 < 6 { -0.1 } else { 0.05 }).collect();
    let supply = hours.map(|h| 80. + 5. * season(h) - if h % 24 < 6 { 8. } else { 0. }).collect();
    let batch = Batch::new(8760)
        .broadcast(Kind::Plant, "supply_c", &[0], supply)
        .broadcast(Kind::Consumer, "heat_factor", &(0..net.consumers.len()).collect::<Vec<_>>(), load)
        .columns(&[(Kind::Plant, "t_in_c")])
        .time_step(std::time::Duration::from_secs(3600));
    let start = Instant::now();
    let run = net.solve_batch(&batch, &Options::default()).unwrap();
    let elapsed = start.elapsed();
    println!("schutterwald, a year of transport delays: {elapsed:.2?}");
    assert_eq!(run.failed(), 0);
    let start = Instant::now();
    run.solution(8759).unwrap();
    println!("replay of the last hour: {:.2?}", start.elapsed());
    assert!(elapsed.as_secs_f64() < 60.0, "{elapsed:?}");
}
