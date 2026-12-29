//! What pipegrid refuses, and how it says so.
// Test inputs and references may use the platform's functions; the crate does not.
#![allow(clippy::disallowed_methods)]

use pipegrid::prelude::*;
use pipegrid::{Kind, Property, Stage};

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

/// Fits of falling curves whose linear part is round-off, and of a constant lift.
#[test]
fn fitted_pump_curves_are_not_refused_for_round_off() {
    for k in 1..=400 {
        let (h0, vmax) = (1e5 + 3711.0 * f64::from(k), 0.001 + 0.000_137 * f64::from(k));
        for share in [0.5, 0.0] {
            let points: Vec<_> = (0..5)
                .map(|i| vmax * f64::from(i) / 4.0)
                .map(|v| (CubicMetresPerSecond(v), Pascals(h0 * (1.0 - share * (v / vmax).powi(2)))))
                .collect();
            let (mut net, [a, b]) = line();
            net.add(Pump::new(a, b, PumpCurve::from_points(&points)));
            assert!(net.solve().is_ok(), "{k} {share}: {:?}", net.solve());
        }
    }
}

/// Beyond the flow at which a pump's lift is zero, it stays zero.
#[test]
fn a_pump_past_run_out_neither_lifts_nor_resists() {
    let mut net = Network::new();
    let [a, b, c] = net.junctions();
    net.add(Feed::new(a, bar(5.0), celsius(20.0)));
    net.add(Pump::new(a, b, PumpCurve::coefficients(1e5, 0.0, -1e5 / (0.01 * 0.01))));
    net.add(Pipe::new(b, c, m(10.0), mm(300.0)));
    net.add(Sink::new(c, kg_per_s(50.0)));
    let s = net.solve().unwrap();
    assert!((s.pressure(b).unwrap().bar() - 5.0).abs() < 1e-6, "{}", s.pressure(b).unwrap().bar());
}

/// At a sharp peak of the heat capacity a result delivers the demand; where the temperatures do
/// not settle there is none.
#[test]
#[allow(clippy::float_cmp)]
fn heat_is_delivered_across_a_peak_of_the_heat_capacity() {
    let cp = Property::Table(vec![
        (280.0, 4000.0),
        (320.0, 4000.0),
        (321.0, 50_000.0),
        (322.0, 4000.0),
        (360.0, 4000.0),
    ]);
    let fluid = Fluid::custom("slurry", Property::Constant(1000.0), Property::Constant(1e-3), cp);
    for demand in [20.0, 100.0, 150.0, 170.0, 200.0] {
        let mut net = Network::with_fluid(fluid.clone());
        let [a, b] = net.junctions();
        net.add(Plant::with_lift(b, a, bar(5.0), bar(1.0), Kelvin(350.0)));
        net.add(Consumer::with_mass_flow(a, b, kw(demand), kg_per_s(1.0)));
        let s = match net.solve() {
            Err(Error::NotConverged(_)) if demand == 150.0 => continue,
            result => result.unwrap(),
        };
        assert!(
            (s.summary().consumer_heat.kw() - demand).abs() < 1e-3,
            "{demand}: {}",
            s.summary().consumer_heat.kw()
        );
    }
}

/// A name that holds the class of a pandapipes file does not make it one.
#[test]
fn a_name_does_not_decide_the_format() {
    let (mut net, [a, _]) = line();
    net.junctions[a.index()].name = Some("pandapipesNet".into());
    assert!(Network::from_json(&net.to_json()).is_ok());
}

/// Cells of a pandapipes file that are not what their column holds.
#[test]
fn pandapipes_cells_are_not_guessed() {
    let file: serde_json::Value =
        serde_json::from_str(include_str!("data/oracle/water_one_pipe1_stanet.json")).unwrap();
    let text = file["network"].as_str().unwrap();
    let changed = |table: &str, change: &dyn Fn(&mut serde_json::Value, usize)| {
        let mut net: serde_json::Value = serde_json::from_str(text).unwrap();
        let mut frame: serde_json::Value =
            serde_json::from_str(net["_object"][table]["_object"].as_str().unwrap()).unwrap();
        let columns: Vec<String> = serde_json::from_value(frame["columns"].clone()).unwrap();
        let column = |name: &str| columns.iter().position(|c| c == name).unwrap();
        change(&mut frame["data"][0], column(if table == "sink" { "in_service" } else { "to_junction" }));
        net["_object"][table]["_object"] = frame.to_string().into();
        Network::from_pandapipes_json(&net.to_string())
    };
    assert!(changed("pipe", &|_, _| ()).is_ok());
    let e =
        changed("pipe", &|row, c| row[c] = serde_json::json!(row[c].as_f64().unwrap() + 0.5)).unwrap_err();
    assert!(e.to_string().contains("not in the junction table"), "{e}");
    let e = changed("sink", &|row, c| row[c] = "False".into()).unwrap_err();
    assert!(e.to_string().contains("not true or false"), "{e}");
    // Pipes without surroundings of their own take the file's.
    let mut net: serde_json::Value = serde_json::from_str(text).unwrap();
    net["_object"]["user_pf_options"] = serde_json::json!({"ambient_temperature": 273.15});
    let ambient = Network::from_pandapipes_json(&net.to_string()).unwrap().ambient;
    assert!((ambient.0 - 273.15).abs() < 1e-12);
}
