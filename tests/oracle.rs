//! pipegrid against pandapipes 0.18 and against the `OpenModelica` and STANET results that ship
//! with pandapipes' example networks. Fixtures: tests/data/oracle, written by
//! oracle/generate.py (`just oracle`).
//!
//! Against pandapipes, per junction and pipe:
//! - pressure within 1 mbar plus 0.15 % of the hydrostatic head ρ·g·|Δz| to the nearest
//!   fixed pressure: pandapipes' hydrostatic term comes out 0.085 % below ρ·gₙ·Δz with the
//!   standard gravity gₙ = 9.80665 m/s² that pipegrid uses;
//! - temperature within 0.05 K;
//! - mass flow within 0.1 % of the largest flow, unless a pipe flows laminar: pandapipes'
//!   Colebrook model applies Colebrook at every Reynolds number, pipegrid Hagen–Poiseuille
//!   below 2000, and the flow split of a mesh follows.
//!
//! Against `OpenModelica` and STANET, pipegrid must be no further off than pandapipes: by at
//! most 1 mbar more in pressure (plus the same hydrostatic allowance), 0.1 K more in pipe
//! outlet temperature, and in velocity at most twice pandapipes' deviation or 5 mm/s more.

use std::path::Path;
use std::time::Instant;

use pipegrid::{JunctionId, Network, PipeId};
use serde_json::Value;

struct Case {
    name: String,
    /// pandapipes' calculation mode: "hydraulics" computes no temperatures.
    mode: String,
    net: Network,
    answer: Value,
    reference: Value,
}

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
        .collect();
    paths.sort();
    assert!(paths.len() >= 40, "oracle fixtures missing: run `just oracle`");
    paths.iter().map(|p| load(p)).collect()
}

fn list(v: &Value) -> Vec<Option<f64>> {
    v.as_array().map(|a| a.iter().map(Value::as_f64).collect()).unwrap_or_default()
}

/// Largest deviation over the entries both sides have.
fn worst(ours: &[Option<f64>], theirs: &[Option<f64>]) -> f64 {
    ours.iter().zip(theirs).filter_map(|(a, b)| Some((a.as_ref()? - b.as_ref()?).abs())).fold(0.0, f64::max)
}

/// 1 mbar plus 0.15 % of the hydrostatic head to the nearest fixed pressure, in bar.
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
            1e-3 + 1.5e-3 * 1000.0 * 9.81 * if dz.is_finite() { dz } else { 0.0 } / 1e5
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

/// The 2,559-junction Schutterwald network solves in well under 100 ms (release builds).
#[test]
#[cfg_attr(debug_assertions, ignore = "timed in release builds: cargo test --release")]
fn schutterwald_is_fast() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/oracle");
    for name in ["schutterwald_water", "schutterwald_heat_stanet"] {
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

/// The coupling converges geometrically to its tolerance, not by chance at a floating-point
/// noise floor: near-stagnant mesh pipes in Schutterwald carry flows resolved only to about
/// 10⁻⁸ kg/s.
#[test]
fn schutterwald_heat_couples_in_few_iterations() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/oracle");
    let c = load(&dir.join("schutterwald_heat_stanet.json"));
    let report = c.net.solve().unwrap().report().clone();
    assert!(report.coupling_iterations <= 6, "{:?}", report.temperature_changes);
    for w in report.temperature_changes.windows(2).skip(1) {
        assert!(w[1] < w[0], "{:?}", report.temperature_changes);
    }
}
