//! Routes through solved networks: hand-made branches and meshes, valves and pumps, gas, still
//! water, circulation, and every consumer of Schutterwald.

use pipegrid::prelude::*;
use pipegrid::{Kind, Table, Values};

fn numbers<'a>(t: &'a Table, name: &str) -> &'a [f64] {
    let Some(Values::F64(v)) = t.column(name) else { panic!("{name}") };
    v
}

fn ids<'a>(t: &'a Table, name: &str) -> &'a [i64] {
    let Some(Values::I64(v)) = t.column(name) else { panic!("{name}") };
    v
}

fn via(t: &Table) -> Vec<&str> {
    let Some(Values::Text(v)) = t.column("via") else { panic!("via") };
    v.iter().map(|x| x.as_deref().unwrap_or("")).collect()
}

/// A branch with a valve in the supply and a pump in the return: distances count pipes only,
/// and the ends are the plant and the consumer.
#[test]
fn a_consumer_has_a_supply_and_a_return_route() {
    let mut net = Network::new();
    let [s0, s1, s2, s3] = net.junctions();
    let [r0, r1, r2] = net.junctions();
    let plant = net.add(Plant::with_lift(r0, s0, bar(6.0), bar(1.0), celsius(80.0)));
    net.add(Pipe::new(s0, s1, m(200.0), mm(80.0)));
    net.add(Valve::new(s1, s2, mm(80.0)));
    net.add(Pipe::new(s3, s2, m(100.0), mm(65.0))); // drawn against the flow
    let house = net.add(Consumer::with_return_temperature(s3, r2, kw(200.0), celsius(45.0)));
    net.add(Pipe::new(r2, r1, m(300.0), mm(65.0)));
    net.add(Pump::new(r1, r0, PumpCurve::coefficients(bar(0.2).0, 0.0, 0.0)));
    let sol = net.solve().unwrap();

    let supply = sol.route_to(s3).unwrap();
    assert_eq!(ids(&supply, "junction"), [0, 1, 2, 3]);
    assert_eq!(numbers(&supply, "distance_m"), [0.0, 200.0, 200.0, 300.0]);
    assert_eq!(via(&supply), ["", "pipe", "valve", "pipe"]);
    assert_eq!(ids(&supply, "via_id"), [-1, 0, 0, 1]);

    let back = sol.route_from(r2).unwrap();
    assert_eq!(ids(&back, "junction"), [4, 5, 6]);
    assert_eq!(numbers(&back, "distance_m"), [0.0, 0.0, 300.0]);
    assert_eq!(via(&back), ["", "pump", "pipe"]);

    let (p, q) = (numbers(&supply, "p_bar"), numbers(&back, "p_bar"));
    assert_eq!(p[0], sol.plant(plant).unwrap().outlet_pressure.bar());
    assert_eq!(q[0], sol.plant(plant).unwrap().inlet_pressure.bar());
    let dp = sol.consumer(house).unwrap().differential_pressure.bar();
    assert!((p[3] - q[2] - dp).abs() < 1e-12);

    // Against the consumer the routes end at it.
    assert_eq!(ids(&sol.route_from(s1).unwrap(), "junction"), [3, 2, 1]);
    assert_eq!(ids(&sol.route_to(r1).unwrap(), "junction"), [6, 5]);
}

/// The wide way round carries more water than the short narrow pipe.
#[test]
fn a_mesh_follows_the_largest_flow() {
    let mut net = Network::new();
    let [a, b, c] = net.junctions();
    net.add(Feed::new(a, bar(3.0), celsius(70.0)));
    net.add(Pipe::new(a, c, m(100.0), mm(20.0)));
    net.add(Pipe::new(a, b, m(200.0), mm(100.0)));
    net.add(Pipe::new(b, c, m(200.0), mm(100.0)));
    net.add(Sink::new(c, kg_per_s(3.0)));
    let sol = net.solve().unwrap();
    let route = sol.route_to(c).unwrap();
    assert_eq!(ids(&route, "junction"), [0, 1, 2]);
    assert_eq!(numbers(&route, "distance_m"), [0.0, 200.0, 400.0]);
    assert_eq!(ids(&sol.route_from(a).unwrap(), "junction"), [2, 1, 0]);
}

/// A gas route starts at the station most of the gas comes from.
#[test]
fn a_gas_route_starts_at_its_station() {
    let mut net = Network::with_fluid(Fluid::methane());
    let [station, plant, town] = net.junctions();
    net.add(Feed::gas(station, bar(0.5)));
    net.add(Source::new(plant, kg_per_s(0.001)));
    net.add(Pipe::new(station, plant, m(500.0), mm(100.0)));
    net.add(Pipe::new(plant, town, m(500.0), mm(100.0)));
    net.add(Sink::new(town, kg_per_s(0.02)));
    let sol = net.solve().unwrap();
    assert_eq!(ids(&sol.route_to(town).unwrap(), "junction"), [0, 1, 2]);
}

/// No flow, no supply and no such junction.
#[test]
fn still_and_unsupplied_junctions() {
    let mut net = Network::new();
    let [a, b, end, island, far] = net.junctions();
    net.add(Feed::new(a, bar(3.0), celsius(70.0)));
    net.add(Pipe::new(a, b, m(100.0), mm(50.0)));
    net.add(Pipe::new(b, end, m(100.0), mm(50.0)));
    net.add(Sink::new(b, kg_per_s(1.0)));
    net.add(Pipe::new(island, far, m(100.0), mm(50.0)));
    let sol = net.solve().unwrap();
    assert_eq!(ids(&sol.route_to(end).unwrap(), "junction"), [2]);
    assert!(sol.route_to(island).is_none());
    assert!(sol.route_from(JunctionId::from_index(99)).is_none());
}

/// A pump that drives a ring: the route stops before it repeats a junction.
#[test]
fn circulating_water_ends_the_route() {
    let mut net = Network::new();
    let [a, b, c] = net.junctions();
    net.add(Feed::new(a, bar(3.0), celsius(70.0)));
    net.add(Pump::new(a, b, PumpCurve::coefficients(bar(0.5).0, 0.0, 0.0)));
    net.add(Pipe::new(b, c, m(100.0), mm(50.0)).heat_loss(w_per_mk(0.3)));
    net.add(Pipe::new(c, a, m(100.0), mm(50.0)).heat_loss(w_per_mk(0.3)));
    let sol = net.solve().unwrap();
    assert_eq!(ids(&sol.route_to(c).unwrap(), "junction"), [0, 1, 2]);
}

/// Every junction of two real networks: the rows join up, pressures and lengths agree.
#[test]
fn every_junction_of_schutterwald_has_a_route() {
    routes("schutterwald_heat_stanet", 900);
    routes("schutterwald_gas", 3500);
}

fn routes(name: &str, at_least: usize) {
    let path = format!("{}/tests/data/oracle/{name}.json", env!("CARGO_MANIFEST_DIR"));
    let case: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let net = Network::from_pandapipes_json(case["network"].as_str().unwrap()).unwrap();
    let sol = net.solve().unwrap();
    let mut routes = 0;
    for i in 0..net.junctions.len() {
        let id = JunctionId::from_index(i);
        for route in [sol.route_to(id), sol.route_from(id)].into_iter().flatten() {
            let (stops, p) = (ids(&route, "junction"), numbers(&route, "p_bar"));
            assert_eq!(stops[stops.len() - 1], i as i64);
            assert_eq!(p[p.len() - 1], sol.pressure(id).unwrap().bar());
            let mut length = 0.0;
            for ((kind, id), pair) in
                via(&route).iter().zip(ids(&route, "via_id")).skip(1).zip(stops.windows(2))
            {
                if *kind == Kind::Pipe.as_str() {
                    let pipe = &net.pipes[*id as usize];
                    let mut ends = [pipe.from.index() as i64, pipe.to.index() as i64];
                    ends.sort_unstable();
                    let mut pair = [pair[0], pair[1]];
                    pair.sort_unstable();
                    assert_eq!(ends, pair);
                    length += pipe.length.0;
                }
            }
            let d = numbers(&route, "distance_m");
            assert!((d[d.len() - 1] - length).abs() <= 1e-9 * length);
            routes += usize::from(stops.len() > 1);
        }
    }
    assert!(routes > at_least, "{name}: {routes}");
}
