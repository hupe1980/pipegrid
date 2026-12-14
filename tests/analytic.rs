//! pipegrid against closed-form solutions.
// Test inputs and references may use the platform's functions; the crate does not.
#![allow(clippy::disallowed_methods)]

use std::f64::consts::PI;

use pipegrid::prelude::*;
use pipegrid::units::atmosphere;

const RHO: f64 = 1000.0;
const MU: f64 = 1e-3;
const CP: f64 = 4200.0;
const G: f64 = 9.806_65;

fn fluid() -> Fluid {
    Fluid::constant(RHO, MU, CP)
}

fn close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * b.abs().max(1e-300)
}

/// Colebrook–White by fixed-point iteration on 1/√λ, independent of the crate's solver.
fn colebrook(re: f64, rel: f64) -> f64 {
    let mut s = 8.0_f64;
    for _ in 0..200 {
        s = -2.0 * (rel / 3.71 + 2.51 * s / re).log10();
    }
    1.0 / (s * s)
}

/// A feed at `p0` and a sink drawing `m` through one pipe: returns (Δp, solution, pipe id).
fn single(pipe: impl FnOnce(JunctionId, JunctionId) -> Pipe, mdot: f64) -> (f64, Solution, PipeId) {
    let mut net = Network::with_fluid(fluid());
    let [a, b] = net.junctions();
    net.add(Feed::new(a, bar(5.0), celsius(20.0)));
    let id = net.add(pipe(a, b));
    net.add(Sink::new(b, kg_per_s(mdot)));
    let sol = net.solve().unwrap();
    let dp = sol.pressure(a).unwrap().0 - sol.pressure(b).unwrap().0;
    (dp, sol, id)
}

#[test]
fn hagen_poiseuille() {
    // Laminar: Δp = 128·μ·L·ṁ / (π·ρ·D⁴).
    let (l, d, q) = (100.0, 0.05, 0.02);
    let (dp, sol, id) = single(|a, b| Pipe::new(a, b, m(l), m(d)), q);
    let exact = 128.0 * MU * l * q / (PI * RHO * d.powi(4));
    assert!(sol.pipe(id).unwrap().reynolds < 2000.0);
    assert!(close(dp, exact, 1e-9), "{dp} vs {exact}");
}

#[test]
fn colebrook_single_pipe() {
    let (l, d, k, q) = (1000.0, 0.1, 1e-4, 10.0);
    let (dp, sol, id) = single(|a, b| Pipe::new(a, b, m(l), m(d)).roughness(m(k)), q);
    let area = PI * d * d / 4.0;
    let v = q / (RHO * area);
    let re = RHO * v * d / MU;
    let exact = colebrook(re, k / d) * l / d * RHO * v * v / 2.0;
    let r = sol.pipe(id).unwrap();
    assert!(close(r.velocity.0, v, 1e-12));
    assert!(close(r.reynolds, re, 1e-12));
    assert!(close(dp, exact, 1e-9), "{dp} vs {exact}");
}

#[test]
fn smooth_pipe_is_the_zero_roughness_limit() {
    let (l, d, q) = (500.0, 0.08, 5.0);
    let (dp, _, _) = single(|a, b| Pipe::new(a, b, m(l), m(d)).roughness(m(0.0)), q);
    let v = q / (RHO * PI * d * d / 4.0);
    let exact = colebrook(RHO * v * d / MU, 0.0) * l / d * RHO * v * v / 2.0;
    assert!(close(dp, exact, 1e-9), "{dp} vs {exact}");
}

#[test]
fn minor_loss_adds_zeta_times_dynamic_pressure() {
    let (l, d, q, zeta) = (200.0, 0.1, 8.0, 3.5);
    let (with, _, _) = single(|a, b| Pipe::new(a, b, m(l), m(d)).loss_coefficient(zeta), q);
    let (without, _, _) = single(|a, b| Pipe::new(a, b, m(l), m(d)), q);
    let v = q / (RHO * PI * d * d / 4.0);
    assert!(close(with - without, zeta * RHO * v * v / 2.0, 1e-9));
}

#[test]
fn reverse_flow_is_a_negative_mass_flow() {
    // The pipe points against the flow.
    let (dp, sol, id) = single(|a, b| Pipe::new(b, a, m(300.0), m(0.1)), 4.0);
    let (dp_forward, _, _) = single(|a, b| Pipe::new(a, b, m(300.0), m(0.1)), 4.0);
    assert!(close(sol.pipe(id).unwrap().mass_flow.0, -4.0, 1e-12));
    assert!(close(dp, dp_forward, 1e-9));
}

#[test]
fn laminar_parallel_pipes_split_inversely_to_length() {
    // Laminar resistance is linear in flow and length: ṁ₁/ṁ₂ = L₂/L₁.
    let mut net = Network::with_fluid(fluid());
    let [a, b] = net.junctions();
    net.add(Feed::new(a, bar(3.0), celsius(20.0)));
    let p1 = net.add(Pipe::new(a, b, m(100.0), m(0.05)));
    let p2 = net.add(Pipe::new(a, b, m(300.0), m(0.05)));
    net.add(Sink::new(b, kg_per_s(0.04)));
    let sol = net.solve().unwrap();
    let (m1, m2) = (sol.pipe(p1).unwrap().mass_flow.0, sol.pipe(p2).unwrap().mass_flow.0);
    assert!(close(m1 / m2, 3.0, 1e-9), "{m1} / {m2}");
    assert!(close(m1 + m2, 0.04, 1e-12));
}

#[test]
fn exponential_heat_loss() {
    // T_out = T_a + (T_in − T_a)·exp(−U′·L/(ṁ·c_p)).
    let (l, u, q, t_in, t_a) = (2000.0, 0.5, 2.0, 353.15, 283.15);
    let mut net = Network::with_fluid(fluid());
    let [a, b] = net.junctions();
    net.add(Feed::new(a, bar(5.0), kelvin(t_in)));
    let id = net.add(Pipe::new(a, b, m(l), m(0.1)).heat_loss(w_per_mk(u)).ambient(kelvin(t_a)));
    net.add(Sink::new(b, kg_per_s(q)));
    let sol = net.solve().unwrap();
    let exact = t_a + (t_in - t_a) * (-u * l / (q * CP)).exp();
    assert!(close(sol.temperature(b).unwrap().0, exact, 1e-12));
    let r = sol.pipe(id).unwrap();
    assert!(close(r.heat_loss.0, q * CP * (t_in - exact), 1e-9));
}

#[test]
fn hydrostatics_without_flow() {
    let mut net = Network::with_fluid(fluid());
    let a = net.junction();
    let b = net.junction();
    net[b].elevation = m(-30.0);
    net.add(Feed::new(a, bar(2.0), celsius(20.0)));
    net.add(Pipe::new(a, b, m(100.0), m(0.1)));
    let sol = net.solve().unwrap();
    // Gauge pressure: the water column less the air column between the two heights.
    let air = atmosphere(m(-30.0)).0 - atmosphere(m(0.0)).0;
    assert!(close(sol.pressure(b).unwrap().0, bar(2.0).0 + RHO * G * 30.0 - air, 1e-12));
}

#[test]
fn ideal_valve_carries_flow_without_pressure_drop() {
    // Feed → pipe → valve without loss → sink, the valve's far end 10 m lower.
    let mut net = Network::with_fluid(fluid());
    let [a, b, c] = net.junctions();
    net[c].elevation = m(-10.0);
    net.add(Feed::new(a, bar(4.0), celsius(20.0)));
    net.add(Pipe::new(a, b, m(500.0), m(0.1)));
    let v = net.add(Valve::new(b, c, m(0.1)));
    net.add(Sink::new(c, kg_per_s(6.0)));
    let sol = net.solve().unwrap();
    let r = sol.valve(v).unwrap();
    assert!(close(r.mass_flow.0, 6.0, 1e-12));
    let rise = sol.pressure(c).unwrap().0 - sol.pressure(b).unwrap().0;
    let air = atmosphere(m(-10.0)).0 - atmosphere(m(0.0)).0;
    assert!(close(rise, RHO * G * 10.0 - air, 1e-9), "{rise}");
}

#[test]
fn loop_of_ideal_valves_solves() {
    // Three junctions joined in a ring by lossless valves: one pressure, no circulation.
    let mut net = Network::with_fluid(fluid());
    let [a, b, c, d] = net.junctions();
    net.add(Feed::new(a, bar(3.0), celsius(20.0)));
    net.add(Pipe::new(a, b, m(200.0), m(0.1)));
    let v1 = net.add(Valve::new(b, c, m(0.1)));
    let v2 = net.add(Valve::new(c, d, m(0.1)));
    let v3 = net.add(Valve::new(d, b, m(0.1)));
    net.add(Sink::new(c, kg_per_s(2.0)));
    net.add(Sink::new(d, kg_per_s(1.0)));
    let sol = net.solve().unwrap();
    let pb = sol.pressure(b).unwrap().0;
    assert!(close(sol.pressure(c).unwrap().0, pb, 1e-14) && close(sol.pressure(d).unwrap().0, pb, 1e-14));
    // Mass balance at c and d.
    let q = |v| sol.valve(v).unwrap().mass_flow.0;
    assert!((q(v1) - q(v2) - 2.0).abs() < 1e-12);
    assert!((q(v2) - q(v3) - 1.0).abs() < 1e-12);
}

#[test]
fn ring_closes_the_energy_balance() {
    // A plant, a meshed supply and return line, three consumers.
    let mut net = Network::new();
    let s: [JunctionId; 4] = net.junctions();
    let r: [JunctionId; 4] = net.junctions();
    let plant = net.add(Plant::with_lift(r[0], s[0], bar(6.0), bar(3.0), celsius(80.0)));
    for i in 0..3 {
        net.add(Pipe::new(s[i], s[i + 1], m(300.0), mm(100.0)).heat_loss(w_per_mk(0.3)));
        net.add(Pipe::new(r[i + 1], r[i], m(300.0), mm(100.0)).heat_loss(w_per_mk(0.3)));
        net.add(Consumer::with_return_temperature(
            s[i + 1],
            r[i + 1],
            kw(200.0 + 50.0 * i as f64),
            celsius(45.0),
        ));
    }
    net.add(Pipe::new(s[3], s[1], m(500.0), mm(65.0)).heat_loss(w_per_mk(0.3)));
    net.add(Pipe::new(r[1], r[3], m(500.0), mm(65.0)).heat_loss(w_per_mk(0.3)));
    let sol = net.solve().unwrap();
    let sum = sol.summary();
    assert!(close(sum.plant_heat.0, sum.consumer_heat.0 + sum.heat_loss.0, 1e-9));
    // The flows follow the supply temperatures of the last coupling step: the demand is met
    // to the coupling tolerance (0.1 mK of a 35 K cooling, a few 10⁻⁶).
    assert!(close(sum.consumer_heat.0, kw(750.0).0, 1e-5));
    let p = sol.plant(plant).unwrap();
    assert!(close(p.outlet_pressure.0 - p.inlet_pressure.0, bar(3.0).0, 1e-12));
}
