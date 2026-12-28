//! What pipegrid refuses, and how it says so.
// Test inputs and references may use the platform's functions; the crate does not.
#![allow(clippy::disallowed_methods)]

use pipegrid::prelude::*;
use pipegrid::{Kind, Stage};

/// Feed → pipe → sink.
fn line() -> (Network, [JunctionId; 2]) {
    let mut net = Network::new();
    let [a, b] = net.junctions();
    net.add(Feed::new(a, bar(4.0), celsius(70.0)));
    net.add(Pipe::new(a, b, m(500.0), mm(100.0)));
    net.add(Sink::new(b, kg_per_s(3.0)));
    (net, [a, b])
}

#[test]
fn every_problem_is_reported_at_once() {
    let (mut net, [a, b]) = line();
    let ghost = JunctionId::from_index(99);
    net.add(Pipe::new(a, b, m(-1.0), mm(0.0)).named("bad"));
    net.add(Pipe::new(a, ghost, m(10.0), mm(50.0)));
    net.add(Consumer::with_temperature_drop(b, b, kw(10.0), k(20.0)));
    net.add(Pump::new(a, b, PumpCurve::coefficients(1e5, 1e3, 0.0)));
    let err = net.solve().unwrap_err();
    assert_eq!(err.kind(), "invalid");
    let fields: Vec<_> = err.problems().iter().map(|p| (p.element.kind, p.field)).collect();
    for expected in [
        (Kind::Pipe, "length_m"),
        (Kind::Pipe, "inner_diameter_mm"),
        (Kind::Pipe, "to"),
        (Kind::Consumer, "outlet"),
        (Kind::Pump, "lift_bar"),
    ] {
        assert!(fields.contains(&expected), "{expected:?} missing in {fields:?}");
    }
    let text = err.to_string();
    assert!(text.contains("pipe 1 \"bad\""), "{text}");
    assert!(err.problems().iter().all(|p| !p.fix.is_empty()));
}

#[test]
fn an_island_without_demand_is_unsupplied() {
    let (mut net, _) = line();
    let [c, d] = net.junctions();
    net.add(Pipe::new(c, d, m(100.0), mm(80.0)));
    let sol = net.solve().unwrap();
    assert!(sol.pressure(c).is_none() && sol.temperature(d).is_none());
}

#[test]
fn an_island_with_demand_is_an_error() {
    let (mut net, _) = line();
    let [c, d] = net.junctions();
    net.add(Pipe::new(c, d, m(100.0), mm(80.0)));
    net.add(Sink::new(d, kg_per_s(0.5)));
    match net.solve().unwrap_err() {
        Error::Unsupplied { junctions, demand_kg_per_s } => {
            let ids: Vec<_> = junctions.iter().map(|j| j.index).collect();
            assert_eq!(ids, vec![c.index(), d.index()]);
            assert!((demand_kg_per_s - 0.5).abs() < 1e-12);
        }
        e => panic!("{e}"),
    }
}

#[test]
fn a_return_temperature_above_the_supply_is_infeasible() {
    let mut net = Network::new();
    let [s, r] = net.junctions();
    let [s1, r1] = net.junctions();
    net.add(Plant::with_lift(r, s, bar(6.0), bar(2.0), celsius(60.0)));
    net.add(Pipe::new(s, s1, m(200.0), mm(80.0)));
    net.add(Pipe::new(r1, r, m(200.0), mm(80.0)));
    net.add(Consumer::with_return_temperature(s1, r1, kw(100.0), celsius(65.0)).named("house"));
    let err = net.solve().unwrap_err();
    assert_eq!(err.kind(), "infeasible");
    assert!(err.to_string().contains("consumer 0 \"house\""), "{err}");
}

#[test]
fn too_few_iterations_say_where_and_by_how_much() {
    let (net, _) = line();
    let options = Options { max_iterations: 1, ..Options::default() };
    match net.solve_with(&options).unwrap_err() {
        Error::NotConverged(nc) => {
            assert_eq!(nc.stage, Stage::Hydraulic);
            assert_eq!(nc.iterations, 1);
            assert!(nc.residual > nc.tolerance);
            assert_eq!(nc.worst.map(|w| w.kind), Some(Kind::Pipe));
        }
        e => panic!("{e}"),
    }
}

#[test]
fn below_vacuum_is_infeasible() {
    let (mut net, [_, b]) = line();
    net.add(Sink::new(b, kg_per_s(60.0)));
    let err = net.solve().unwrap_err();
    assert_eq!(err.kind(), "infeasible");
    assert!(err.to_string().contains("below vacuum"), "{err}");
}

#[test]
fn two_fixed_pressures_joined_without_loss_are_infeasible() {
    let mut net = Network::new();
    let [a, b] = net.junctions();
    net.add(Feed::new(a, bar(4.0), celsius(20.0)));
    net.add(Feed::new(b, bar(3.0), celsius(20.0)));
    net.add(Valve::new(a, b, mm(100.0)));
    let err = net.solve().unwrap_err();
    assert_eq!(err.kind(), "infeasible");
    assert!(err.to_string().contains("loss coefficient"), "{err}");
}

#[test]
fn json_round_trip_solves_the_same() {
    let mut net = Network::new();
    let [s, r, s1, r1] = net.junctions();
    net[s1].elevation = m(12.0);
    net.add(Plant::with_lift(r, s, bar(6.0), bar(2.5), celsius(75.0)).named("plant"));
    net.add(Pipe::new(s, s1, m(400.0), mm(100.0)).heat_loss(w_per_mk(0.25)).loss_coefficient(1.5));
    net.add(Pipe::new(r1, r, m(400.0), mm(100.0)).heat_loss(w_per_mk(0.25)).ambient(celsius(8.0)));
    net.add(Consumer::with_temperature_drop(s1, r1, kw(250.0), k(30.0)).named("block A"));
    net.add(Source::new(s1, kg_per_s(0.1)).with_temperature(celsius(60.0)));
    net.add(Sink::new(r1, kg_per_s(0.1)));
    let text = net.to_json();
    let back = Network::from_json(&text).unwrap();
    assert_eq!(back.to_json(), text);
    let (x, y) = (net.solve().unwrap(), back.solve().unwrap());
    assert_eq!(x.pressure(r1), y.pressure(r1));
    assert_eq!(x.temperature(r), y.temperature(r));
}

#[test]
fn json_names_the_unknown_field() {
    let text = r#"{"format": "pipegrid", "version": 1, "junctions": [{"elevation": 3}]}"#;
    let err = Network::from_json(text).unwrap_err();
    assert_eq!(err.kind(), "parse");
    assert!(err.to_string().contains("elevation"), "{err}");
}

#[test]
fn json_reports_invalid_values_with_their_field() {
    let text = r#"{"format": "pipegrid", "version": 1,
        "junctions": [{}, {}],
        "pipes": [{"from": 0, "to": 1, "length_m": 100, "inner_diameter_mm": -5}]}"#;
    let err = Network::from_json(text).unwrap_err();
    assert_eq!(err.problems().len(), 1);
    assert_eq!(err.problems()[0].field, "inner_diameter_mm");
}

#[test]
fn pandapipes_tables_pipegrid_does_not_model_are_refused() {
    let text = r#"{"_module": "pandapipes.pandapipes_net", "_class": "pandapipesNet", "_object": {
        "compressor": {"_module": "pandas.core.frame", "_class": "DataFrame", "orient": "split",
            "_object": "{\"columns\":[\"from_junction\",\"to_junction\",\"pressure_ratio\"],\"index\":[0],\"data\":[[0,1,1.5]]}"}}}"#;
    let err = Network::from_pandapipes_json(text).unwrap_err();
    assert_eq!(err.kind(), "unsupported");
    assert!(err.to_string().contains("compressor"), "{err}");
}

#[test]
fn control_characters_in_names_are_escaped() {
    let (mut net, [a, b]) = line();
    net.add(Pipe::new(a, b, m(0.0), mm(-1.0)).named("evil\u{1b}[2J"));
    let text = net.solve().unwrap_err().to_string();
    assert!(!text.contains('\u{1b}'), "{text}");
}

#[test]
fn one_element_uses_file_units_and_ids() {
    let (net, _) = line();
    let file: serde_json::Value = serde_json::from_str(&net.to_json()).unwrap();
    let mut copy = Network::new();
    for (kind, table) in
        [(Kind::Junction, "junctions"), (Kind::Pipe, "pipes"), (Kind::Feed, "feeds"), (Kind::Sink, "sinks")]
    {
        for i in 0..net.count(kind) {
            let text = net.element_json(kind, i).unwrap();
            assert_eq!(serde_json::from_str::<serde_json::Value>(&text).unwrap(), file[table][i]);
            assert_eq!(copy.add_json(kind, &text).unwrap(), i);
        }
    }
    assert_eq!(copy.to_json(), net.to_json());
    for (kind, i) in [(Kind::Network, 0), (Kind::Fluid, 0), (Kind::Junction, usize::MAX), (Kind::Consumer, 0)]
    {
        assert!(net.element_json(kind, i).is_err());
    }
}

/// Hot water at too low a pressure boils, which the model does not cover: an error, not a number.
#[test]
fn boiling_water_is_an_error() {
    let supply = |pressure: f64| {
        let mut net = Network::new();
        let [a, b] = net.junctions();
        net.add(Feed::new(a, bar(pressure), celsius(120.0)));
        net.add(Pipe::new(a, b, m(100.0), mm(80.0)));
        net.add(Sink::new(b, kg_per_s(1.0)));
        net.solve()
    };
    // Water boils at 120 °C below 1.987 bar absolute, 0.973 bar gauge.
    assert!(supply(1.1).is_ok());
    let e = supply(0.9).unwrap_err();
    assert!(matches!(e, Error::Infeasible { .. }) && e.to_string().contains("boil"), "{e}");
}
