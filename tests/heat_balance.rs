//! Steady mass and energy balances, Yan (2022), Introduction to Engineering
//! Thermodynamics, §§5.2.2–3. Constant heat capacity in J/(kg K).
use pipegrid::prelude::*;

fn network() -> Network {
    Network::with_fluid(Fluid::constant(1000., 0.001, 4200.))
}

#[test]
fn plant_requires_return() {
    let mut net = network();
    let [s, r] = net.junctions();
    net.add(Plant::with_lift(r, s, bar(6.), bar(2.), celsius(80.)));
    net.solve().unwrap();
    net.add(Sink::new(s, kg_per_s(1.)));
    let err = net.solve().unwrap_err().to_string();
    assert!(err.contains("plant") && err.contains("kg/s"), "{err}");
}

#[test]
fn plants_cannot_balance_each_other() {
    let mut net = network();
    let [a, b, c, d] = net.junctions();
    net.add(Plant::with_lift(b, a, bar(6.), bar(2.), celsius(80.)));
    net.add(Plant::with_lift(d, c, bar(6.), bar(2.), celsius(80.)));
    net.add(Sink::new(a, kg_per_s(1.)));
    net.add(Source::new(d, kg_per_s(1.)).with_temperature(celsius(40.)));
    assert!(matches!(net.solve(), Err(pipegrid::Error::Infeasible { .. })));
}

#[test]
fn reverse_plant() {
    let mut net = network();
    let [s, r] = net.junctions();
    net.add(Plant::with_lift(r, s, bar(6.), bar(2.), celsius(80.)));
    net.add(Source::new(s, kg_per_s(1.)).with_temperature(celsius(40.)));
    net.add(Sink::new(r, kg_per_s(1.)));
    assert!(matches!(net.solve(), Err(pipegrid::Error::Infeasible { .. })));
}

#[test]
fn prescribed_rate_requires_matching_supply() {
    let mut net = network();
    let [s, r] = net.junctions();
    net.add(Plant::with_mass_flow(r, s, bar(6.), kg_per_s(1.), celsius(80.)));
    net.add(Feed::new(r, bar(4.), celsius(40.)));
    net.add(Sink::new(s, kg_per_s(0.5)));
    assert!(matches!(net.solve(), Err(pipegrid::Error::Infeasible { .. })));
    net.add(Sink::new(s, kg_per_s(0.5)));
    net.solve().unwrap();
}

#[test]
fn open_heat_balance() {
    let mut net = network();
    let [s, r] = net.junctions();
    net.add(Plant::with_lift(r, s, bar(6.), bar(2.), celsius(80.)));
    net.add(Source::new(r, kg_per_s(1.)).with_temperature(celsius(40.)));
    net.add(Sink::new(s, kg_per_s(1.)));
    let sol = net.solve().unwrap();
    let sum = sol.summary();
    assert!((sum.boundary_heat.unwrap().0 + 168_000.).abs() < 1e-6);
    assert!((sum.plant_heat.0 - 168_000.).abs() < 1e-6);
    assert!(sum.heat_residual().unwrap().0.abs() < 1e-6);
}

#[test]
fn absorbing_feed_uses_local_temperature() {
    let mut net = network();
    let j = net.junction();
    net.add(Feed::new(j, bar(4.), celsius(10.)));
    net.add(Source::new(j, kg_per_s(1.)).with_temperature(celsius(65.)));
    net.add(Source::new(j, kg_per_s(0.5)));
    let mut off = Sink::new(j, kg_per_s(5.));
    off.in_service = false;
    net.add(off);
    let sol = net.solve().unwrap();
    assert!((sol.temperature(j).unwrap().celsius() - 65.).abs() < 1e-9);
    assert!(sol.summary().boundary_heat.unwrap().0.abs() < 1e-6);
}

#[test]
fn feed_pays_for_pipe_loss() {
    let mut net = network();
    let [a, b] = net.junctions();
    net.add(Feed::new(a, bar(4.), celsius(70.)));
    net.add(Pipe::new(a, b, m(100.), mm(80.)).heat_loss(w_per_mk(0.42)).ambient(celsius(10.)));
    net.add(Sink::new(b, kg_per_s(1.)));
    let sol = net.solve().unwrap();
    // Frederiksen & Werner (2013), District Heating and Cooling, ch. 5.
    let loss = 4200. * 60. * (1. - libm::exp(-0.01));
    assert!((sol.summary().boundary_heat.unwrap().0 - loss).abs() < 1e-6);
    assert!(sol.summary().heat_residual().unwrap().0.abs() < 1e-6);
}

#[test]
fn continuity_tolerance_scales_with_plant_rate() {
    for rate in [0.1_f64, 10.0] {
        let tolerance = 1e-9 * rate.max(1.0);
        for (error, accepted) in [(0.9 * tolerance, true), (1.1 * tolerance, false)] {
            let mut net = network();
            let [s, r] = net.junctions();
            net.add(Plant::with_lift(r, s, bar(6.), bar(2.), celsius(80.)));
            net.add(Source::new(r, kg_per_s(rate)).with_temperature(celsius(40.)));
            net.add(Sink::new(s, kg_per_s(rate + error)));
            assert_eq!(net.solve().is_ok(), accepted);
        }
    }
}
