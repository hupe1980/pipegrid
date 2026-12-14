//! Gas networks: closed forms, balances, meshes, elevation, errors, validation, the
//! compressibility against NIST reference data, JSON and batches.
// Test inputs and references may use the platform's functions; the crate does not.
#![allow(clippy::disallowed_methods)]

/// The molar gas constant, J/(mol·K).
const R: f64 = 8.314_462_618;
use pipegrid::prelude::*;
use pipegrid::units::atmosphere;
use pipegrid::{Batch, Kind};

const G: f64 = 9.806_65;

fn close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * b.abs().max(1e-300)
}

fn area(d: f64) -> f64 {
    std::f64::consts::PI * d * d / 4.0
}

/// A feed and a pipe to an offtake.
fn one_pipe(fluid: Fluid, p: Pascals, mass: f64) -> (Network, JunctionId, JunctionId, PipeId) {
    let mut net = Network::with_fluid(fluid);
    let [a, b] = net.junctions();
    net.add(Feed::gas(a, p));
    let pipe = net.add(Pipe::new(a, b, m(2000.0), mm(100.0)));
    net.add(Sink::new(b, kg_per_s(mass)));
    (net, a, b, pipe)
}

/// SC-003: p₁² − p₂² = λ·L/D·ṁ²·Z·R·T/(M·A²), Z at the mean pressure.
#[test]
fn single_pipe_matches_the_closed_form() {
    for (fluid, mass) in
        [(Fluid::ideal_gas("ideal", 0.018, 1.1e-5), 0.3), (Fluid::methane(), 0.3), (Fluid::hydrogen(), 0.05)]
    {
        let (net, a, b, pipe) = one_pipe(fluid.clone(), bar(4.0), mass);
        let sol = net.solve().unwrap();
        let abs = |j| sol.pressure(j).unwrap().0 + atmosphere(m(0.0)).0;
        let (p1, p2) = (abs(a), abs(b));
        let r = sol.pipe(pipe).unwrap();
        let lambda = r.friction_factor.unwrap();
        let pm = 2.0 / 3.0 * (p1 + p2 - p1 * p2 / (p1 + p2));
        let t = net.ambient;
        let z = fluid.compressibility(Pascals(pm), t);
        let mm_ = fluid.molar_mass().unwrap();
        let exact = lambda * 2000.0 / 0.1 * mass * mass * z * R * t.0 / (mm_ * area(0.1).powi(2));
        assert!(close(p1 * p1 - p2 * p2, exact, 1e-6), "{}: {} vs {exact}", fluid.name(), p1 * p1 - p2 * p2);
        // Velocity at the mean density, normal volume flow at 0 °C and 1.01325 bar.
        let rho = fluid.gas_density(Pascals(pm), t);
        assert!(close(r.velocity.0, mass / (rho * area(0.1)), 1e-12));
        assert!(close(r.normal_volume_flow.unwrap().0, mass / fluid.normal_density(), 1e-12));
        assert!(r.heat_loss.0 == 0.0 && r.outlet_temperature == t);
    }
}

#[test]
fn a_mesh_balances_and_flows_both_ways() {
    // A ring of four pipes fed at one corner, offtakes at the others; the diagonal carries flow
    // against its drawn direction.
    let mut net = Network::with_fluid(Fluid::methane());
    let [a, b, c, d] = net.junctions();
    let feed = net.add(Feed::gas(a, bar(1.0)));
    for (x, y) in [(a, b), (b, c), (c, d), (d, a)] {
        net.add(Pipe::new(x, y, m(400.0), mm(80.0)));
    }
    let diagonal = net.add(Pipe::new(c, a, m(500.0), mm(50.0)));
    for (j, q) in [(b, 0.02), (c, 0.05), (d, 0.01)] {
        net.add(Sink::new(j, kg_per_s(q)));
    }
    let sol = net.solve().unwrap();
    assert!(close(sol.feed(feed).unwrap().mass_flow.0, 0.08, 1e-9));
    assert!(sol.pipe(diagonal).unwrap().mass_flow.0 < 0.0);
    assert!(sol.report().coupling_iterations <= 5, "{:?}", sol.report().coupling_changes);
    let t = sol.table(Kind::Pipe);
    assert!(t.column("vdot_norm_m3_per_h").is_some() && t.column("heat_loss_kw").is_none());
    assert!(sol.table(Kind::Feed).column("t_c").is_none());
}

/// Natural gas is lighter than air: without flow its gauge pressure rises with height, by
/// about `(ρ_air − ρ_gas)·g` per metre.
#[test]
fn gauge_pressure_rises_with_height() {
    let mut net = Network::with_fluid(Fluid::methane());
    let a = net.add(Junction::at(m(200.0)));
    let b = net.add(Junction::at(m(300.0)));
    net.add(Feed::gas(a, pa(5000.0)));
    net.add(Pipe::new(a, b, m(500.0), mm(100.0)));
    let sol = net.solve().unwrap();
    let (pa_, pb) = (sol.pressure(a).unwrap().0, sol.pressure(b).unwrap().0);
    let (abs_a, abs_b) = (pa_ + atmosphere(m(200.0)).0, pb + atmosphere(m(300.0)).0);
    // The law: P_a − P_b = 2·p_m·ρ_m·g·Δz.
    let pm = 2.0 / 3.0 * (abs_a + abs_b - abs_a * abs_b / (abs_a + abs_b));
    let rho = Fluid::methane().gas_density(Pascals(pm), net.ambient);
    let law = 2.0 * pm * rho * G * 100.0;
    assert!(close(abs_a * abs_a - abs_b * abs_b, law, 1e-6), "{} vs {law}", abs_a * abs_a - abs_b * abs_b);
    let air = atmosphere(m(200.0)).0 - atmosphere(m(300.0)).0;
    let rise = pb - pa_;
    assert!(close(rise, air - rho * G * 100.0, 1e-3), "{rise}");
    assert!(rise > 4.0e2, "{rise}");
}

#[test]
fn below_vacuum_names_the_junction() {
    let (net, _, b, _) = one_pipe(Fluid::methane(), bar(0.05), 2.0);
    match net.solve() {
        Err(Error::Infeasible { element, message, .. }) => {
            assert_eq!(element.index, b.index(), "{message}");
            assert!(message.contains("below vacuum"), "{message}");
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn above_the_compressibility_range_is_an_error() {
    let (net, _, _, _) = one_pipe(Fluid::methane(), bar(40.0), 0.3);
    match net.solve() {
        Err(Error::Infeasible { message, .. }) => assert!(message.contains("above 30 bar"), "{message}"),
        other => panic!("{other:?}"),
    }
    // An ideal gas has no such limit.
    let (net, _, _, _) = one_pipe(Fluid::ideal_gas("x", 0.016, 1.1e-5), bar(40.0), 0.3);
    assert!(net.solve().is_ok());
}

/// SR-004: every heat element in a gas network is a problem, all at once.
#[test]
fn heat_elements_are_problems_all_at_once() {
    let mut net = Network::with_fluid(Fluid::methane());
    let j: [_; 6] = net.junctions();
    net.add(Feed::new(j[0], bar(1.0), celsius(10.0)));
    net.add(Pipe::new(j[0], j[1], m(100.0), mm(100.0)).heat_loss(w_per_mk(0.3)));
    net.add(Pump::new(j[1], j[2], PumpCurve::coefficients(1e5, 0.0, -1e6)));
    net.add(Plant::with_lift(j[3], j[4], bar(1.0), bar(0.5), celsius(40.0)));
    net.add(Consumer::with_return_temperature(j[4], j[5], kw(10.0), celsius(30.0)));
    let Err(Error::Invalid(problems)) = net.solve() else { panic!("not invalid") };
    let fields: Vec<_> = problems.iter().map(|p| (p.element.kind, p.field)).collect();
    assert_eq!(
        fields,
        [
            (Kind::Pipe, "heat_loss_w_per_mk"),
            (Kind::Pump, "fluid"),
            (Kind::Plant, "fluid"),
            (Kind::Feed, "temperature_c"),
            (Kind::Consumer, "fluid"),
        ],
        "{problems:#?}"
    );
}

/// SR-002: no gas property makes validation or a solve panic or return NaN.
#[test]
fn wild_properties_are_problems() {
    let wild = [0.0, -1.0, f64::NAN, f64::INFINITY];
    let mut fluids = Vec::new();
    for v in wild {
        fluids.push((Fluid::ideal_gas("m", v, 1e-5), "molar_mass_g_per_mol"));
        fluids.push((Fluid::ideal_gas("v", 0.016, v), "viscosity_pa_s"));
        fluids.push((Fluid::real_gas("t", 0.016, 1e-5, Kelvin(v), bar(46.0), 0.0), "critical_temperature_k"));
        fluids.push((
            Fluid::real_gas("p", 0.016, 1e-5, Kelvin(190.0), Pascals(v), 0.0),
            "critical_pressure_bar",
        ));
        fluids.push((Fluid::linear_gas("z", 0.016, 1e-5, v, 0.0), "compressibility_linear_bar"));
    }
    fluids.push((Fluid::real_gas("w", 0.016, 1e-5, Kelvin(190.0), bar(46.0), f64::NAN), "acentric_factor"));
    for (fluid, field) in fluids {
        let (net, ..) = one_pipe(fluid, bar(1.0), 0.01);
        match net.solve() {
            Err(Error::Invalid(problems)) => {
                assert!(problems.iter().any(|p| p.field == field), "{field}: {problems:#?}");
            }
            other => panic!("{field}: {other:?}"),
        }
    }
    // A linear compressibility that falls to zero inside the network is an error, not a NaN.
    let (net, ..) = one_pipe(Fluid::linear_gas("z", 0.016, 1e-5, 1.0, -0.5 / 1e5), bar(2.0), 0.01);
    assert!(matches!(net.solve(), Err(Error::Infeasible { .. })));
    // The ground temperature lies in the gas range.
    let (mut net, ..) = one_pipe(Fluid::methane(), bar(1.0), 0.01);
    net.ambient = celsius(70.0);
    assert!(matches!(net.solve(), Err(Error::Invalid(p)) if p[0].field == "ambient_c"));
}

/// SC-002: the compressibility against the NIST reference equations (Lemmon et al., NIST
/// Chemistry `WebBook`, SRD 69: methane by Setzmann & Wagner 1991, hydrogen by Leachman et al.
/// 2009), 1 to 31 bar at 0, 15 and 30 °C, in `tests/data/nist_z.csv`.
#[test]
fn compressibility_matches_nist() {
    let csv = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/nist_z.csv")).unwrap();
    let mut worst = [0.0_f64; 2];
    for line in csv.lines().skip(1) {
        let f: Vec<&str> = line.split(',').collect();
        let (t, p, z): (f64, f64, f64) =
            (f[1].parse().unwrap(), f[2].parse().unwrap(), f[3].parse().unwrap());
        let (fluid, i) = if f[0] == "methane" { (Fluid::methane(), 0) } else { (Fluid::hydrogen(), 1) };
        let ours = fluid.compressibility(bar(p) + Pascals(0.0), Kelvin(t));
        worst[i] = worst[i].max((ours - z).abs() / z);
    }
    println!("largest deviation: methane {:.1e}, hydrogen {:.1e}", worst[0], worst[1]);
    assert!(worst[0] < 1e-3 && worst[1] < 5e-3, "{worst:?}");
}

#[test]
fn json_round_trips_every_gas() {
    for fluid in [
        Fluid::methane(),
        Fluid::hydrogen(),
        Fluid::ideal_gas("biogas", 0.0275, 1.3e-5),
        Fluid::real_gas("natural gas", 0.0181, 1.08e-5, Kelvin(198.0), bar(46.3), 0.02),
        Fluid::linear_gas("stanet", 0.0188, 1.19e-5, 1.0, -0.0022 / 1e5),
    ] {
        let (net, ..) = one_pipe(fluid, bar(1.0), 0.05);
        let back = Network::from_json(&net.to_json()).unwrap();
        assert_eq!(back, net);
    }
    let text = r#"{"format": "pipegrid", "version": 1, "fluid": "methane",
        "junctions": [{}, {"elevation_m": 10}],
        "pipes": [{"from": 0, "to": 1, "length_m": 300, "inner_diameter_mm": 100}],
        "feeds": [{"junction": 0, "pressure_bar": 0.05}],
        "sinks": [{"junction": 1, "mdot_kg_per_s": 0.01}]}"#;
    let sol = Network::from_json(text).unwrap().solve().unwrap();
    assert!(sol.pressure(JunctionId::from_index(1)).unwrap().0 > 0.0);
}

/// FR-008: a day of hourly offtakes, each hour the same as a single solve.
#[test]
fn batches_of_gas_scenarios_match_single_solves() {
    let mut net = Network::with_fluid(Fluid::hydrogen());
    let [a, b, c] = net.junctions();
    net.add(Feed::gas(a, bar(0.1)));
    net.add(Pipe::new(a, b, m(800.0), mm(100.0)));
    net.add(Pipe::new(b, c, m(600.0), mm(80.0)));
    net.add(Sink::new(b, kg_per_s(0.002)));
    net.add(Sink::new(c, kg_per_s(0.002)));
    let hours = 24;
    let mass: Vec<f64> =
        (0..hours).flat_map(|h| [0.001, 0.003].map(|m| m * (1.5 + (f64::from(h) / 4.0).sin()))).collect();
    let pressure: Vec<f64> = (0..hours).map(|h| 0.08 + 0.001 * f64::from(h)).collect();
    let batch = Batch::new(hours as usize)
        .set(Kind::Sink, "mdot_kg_per_s", &[0, 1], mass)
        .set(Kind::Feed, "pressure_bar", &[0], pressure)
        .keep(&[Kind::Junction, Kind::Pipe]);
    let solved = net.solve_batch(&batch, &Options::default()).unwrap();
    assert_eq!(solved.failed(), 0);
    let table = solved.table(Kind::Pipe).unwrap();
    for k in 0..hours as usize {
        let single = batch.network(&net, k).unwrap().solve().unwrap();
        for (i, row) in single.table(Kind::Pipe).column("vdot_norm_m3_per_h").into_iter().enumerate() {
            let pipegrid::Values::F64(v) = row else { unreachable!() };
            for (r, x) in v.iter().enumerate() {
                let y = table.get("vdot_norm_m3_per_h", k, r).unwrap();
                assert!(close(y, *x, 1e-9), "hour {k} pipe {r} ({i}): {y} vs {x}");
            }
        }
        let p = single.pressure(c).unwrap().bar();
        let q = solved.table(Kind::Junction).unwrap().get("p_bar", k, 2).unwrap();
        assert!((p - q).abs() < 1e-7, "hour {k}: {p} vs {q}");
    }
}
