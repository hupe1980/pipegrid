//! Untrusted input: malformed files fail with an error, never a panic; limits hold; results
//! are deterministic.
// Test inputs and references may use the platform's functions; the crate does not.
#![allow(clippy::disallowed_methods)]

use std::path::Path;

use pipegrid::prelude::*;
use pipegrid::{Kind, Limits};

const PIPEGRID: &str = r#"{"format": "pipegrid", "version": 1,
  "junctions": [{}, {"elevation_m": 5}, {}, {}],
  "plants": [{"inlet": 2, "outlet": 0, "supply_pressure_bar": 6, "supply_c": 80, "lift_bar": 3}],
  "pipes": [
    {"from": 0, "to": 1, "length_m": 400, "inner_diameter_mm": 100, "heat_loss_w_per_mk": 0.3},
    {"from": 3, "to": 2, "length_m": 400, "inner_diameter_mm": 100, "heat_loss_w_per_mk": 0.3}],
  "consumers": [{"inlet": 1, "outlet": 3, "heat_kw": 300, "return_c": 45}]}"#;

fn pandapipes() -> String {
    let path =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/oracle/water_meshed_2valves_stanet.json");
    let v: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    v["network"].as_str().unwrap().to_owned()
}

/// Loading and, if that works, solving: an error is fine, a panic is not.
fn exercise(text: &str) {
    for net in [Network::from_json(text), Network::from_pandapipes_json(text)].into_iter().flatten() {
        let _ = net.solve();
    }
}

#[test]
fn malformed_input_is_an_error() {
    let deep = "[".repeat(100_000);
    let corpus = [
        "",
        "{",
        "null",
        "42",
        "\"pipegrid\"",
        &deep,
        r#"{"format": "pipegrid", "version": 2}"#,
        r#"{"format": "other", "version": 1}"#,
        r#"{"format": "pipegrid", "version": 1, "junctions": [{}], "pipes": [{"from": 0, "to": 7, "length_m": 1, "inner_diameter_mm": 1}]}"#,
        r#"{"format": "pipegrid", "version": 1, "junctions": [{}, {}], "pipes": [{"from": 0, "to": 1, "length_m": 1e400, "inner_diameter_mm": 1}]}"#,
        r#"{"format": "pipegrid", "version": 1, "junctions": [{}, {}], "pipes": [{"from": -1, "to": 1, "length_m": 1, "inner_diameter_mm": 1}]}"#,
        r#"{"_class": "pandapipesNet"}"#,
        r#"{"_class": "pandapipesNet", "_object": {"junction": {"_class": "DataFrame", "_object": "not json"}}}"#,
        r#"{"_class": "pandapipesNet", "_object": {"junction": {"_class": "DataFrame", "_object": "{\"columns\":[\"x\"],\"index\":[0],\"data\":[[1,2,3]]}"}}}"#,
    ];
    for text in corpus {
        let a = Network::from_json(text);
        let b = Network::from_pandapipes_json(text);
        assert!(a.is_err() && b.is_err(), "accepted: {text:.80}");
    }
}

/// What mutations insert: the bytes JSON is made of.
const BYTES: &[u8] = b"0123456789-.eE+,:{}[]\" ntrufalsNaI";

/// A small deterministic generator (`SplitMix64`) for byte mutations.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

#[test]
fn mutated_input_never_panics() {
    let mut rng = Rng(7);
    for base in [PIPEGRID.to_owned(), pandapipes()] {
        let bytes = base.as_bytes();
        for _ in 0..500 {
            let mut m = bytes.to_vec();
            for _ in 0..=rng.below(4) {
                let i = rng.below(m.len());
                match rng.below(3) {
                    0 => m[i] = BYTES[rng.below(BYTES.len())],
                    1 => {
                        m.remove(i);
                    }
                    _ => m.insert(i, BYTES[rng.below(BYTES.len())]),
                }
            }
            if let Ok(text) = String::from_utf8(m) {
                exercise(&text);
            }
        }
    }
}

#[test]
fn numbers_at_the_edges_are_refused_or_solved() {
    for value in ["0", "1e-300", "1e300", "-0", "5e-324"] {
        for field in ["length_m", "inner_diameter_mm", "heat_loss_w_per_mk"] {
            let text = PIPEGRID.replacen(
                &format!("\"{field}\": "),
                &format!("\"{field}\": {value}, \"x_{field}\": "),
                1,
            );
            // The duplicate is caught as an unknown field; the plain replacement is exercised too.
            exercise(&text);
            let plain = PIPEGRID.replacen(
                "\"length_m\": 400",
                &format!("\"{field}\": {value}, \"length_m\": 400"),
                1,
            );
            exercise(&plain);
        }
    }
}

#[test]
fn limits_are_enforced() {
    let small = Limits { bytes: 100, ..Limits::default() };
    let err = Network::from_json_with(PIPEGRID, &small).unwrap_err();
    assert_eq!(err.kind(), "limit");
    assert!(err.to_string().contains("limit of 100 bytes"), "{err}");
    let few = Limits { elements: 3, ..Limits::default() };
    for err in [
        Network::from_json_with(PIPEGRID, &few).unwrap_err(),
        Network::from_pandapipes_json_with(&pandapipes(), &few).unwrap_err(),
    ] {
        assert_eq!(err.kind(), "limit");
        assert!(err.to_string().contains("limit of 3 elements"), "{err}");
    }
}

#[test]
fn solving_is_deterministic() {
    let net = Network::from_json(PIPEGRID).unwrap();
    let csv = |s: &Solution| s.tables().iter().map(pipegrid::Table::to_csv).collect::<String>();
    let first = csv(&net.solve().unwrap());
    for _ in 0..5 {
        assert_eq!(csv(&net.solve().unwrap()), first);
    }
    let big = Network::from_pandapipes_json(&pandapipes()).unwrap();
    assert_eq!(csv(&big.solve().unwrap()), csv(&big.solve().unwrap()));
}

/// The net mass flow into every supplied junction, from the result tables.
fn imbalances(sol: &Solution) -> (Vec<f64>, f64) {
    let tables = sol.tables();
    let table = |name: &str| tables.iter().find(|t| t.name == name).unwrap();
    let ints = |t: &pipegrid::Table, c: &str| match t.column(c) {
        Some(pipegrid::Values::I64(v)) => v.iter().map(|&x| usize::try_from(x).unwrap()).collect::<Vec<_>>(),
        _ => panic!("{c}"),
    };
    let nums = |t: &pipegrid::Table, c: &str| match t.column(c) {
        Some(pipegrid::Values::F64(v)) => v.clone(),
        _ => panic!("{c}"),
    };
    let mut net = vec![0.0; table("junctions").rows()];
    let mut largest = 0.0_f64;
    for (name, from, to) in [
        ("pipes", "from", "to"),
        ("valves", "from", "to"),
        ("pumps", "from", "to"),
        ("plants", "inlet", "outlet"),
        ("consumers", "inlet", "outlet"),
    ] {
        let t = table(name);
        for ((a, b), q) in ints(t, from).into_iter().zip(ints(t, to)).zip(nums(t, "mdot_kg_per_s")) {
            if q.is_finite() {
                net[a] -= q;
                net[b] += q;
                largest = largest.max(q.abs());
            }
        }
    }
    for (name, sign) in [("feeds", 1.0), ("sources", 1.0), ("sinks", -1.0)] {
        let t = table(name);
        for (j, q) in ints(t, "junction").into_iter().zip(nums(t, "mdot_kg_per_s")) {
            if q.is_finite() {
                net[j] += sign * q;
            }
        }
    }
    (net, largest)
}

#[test]
fn solutions_are_finite_and_balanced() {
    for net in [Network::from_json(PIPEGRID).unwrap(), Network::from_pandapipes_json(&pandapipes()).unwrap()]
    {
        let sol = net.solve().unwrap();
        let tables = sol.tables();
        let supplied = match tables[0].column("supplied") {
            Some(pipegrid::Values::Bool(v)) => v.clone(),
            _ => panic!("supplied"),
        };
        for table in &tables {
            for column in &table.columns {
                if let pipegrid::Values::F64(v) = &column.values {
                    // Every value of a supplied junction or an element in service exists, except
                    // the friction factor of a pipe without flow.
                    let rows: Vec<bool> = match (table.name, column.name) {
                        ("junctions", _) => supplied.clone(),
                        ("pipes", "friction_factor") => match table.column("mdot_kg_per_s") {
                            Some(pipegrid::Values::F64(q)) => q.iter().map(|q| *q != 0.0).collect(),
                            _ => panic!("mdot"),
                        },
                        _ => vec![true; v.len()],
                    };
                    for (x, live) in v.iter().zip(rows) {
                        assert!(!x.is_infinite(), "{}.{} = {x}", table.name, column.name);
                        assert!(!live || x.is_finite(), "{}.{} = {x}", table.name, column.name);
                    }
                }
            }
        }
        let (imbalance, largest) = imbalances(&sol);
        for (j, d) in imbalance.iter().enumerate() {
            assert!(d.abs() <= 1e-9 * largest, "junction {j}: {d} kg/s of {largest}");
        }
    }
}

#[test]
fn the_report_says_how_the_solution_was_computed() {
    let sol = Network::from_json(PIPEGRID).unwrap().solve().unwrap();
    let report = sol.report();
    assert_eq!(report.version, env!("CARGO_PKG_VERSION"));
    assert!(report.method.contains("global gradient"), "{}", report.method);
    assert!(report.pressure_tolerance > 0.0 && report.temperature_tolerance > 0.0);
    assert!(report.coupling_iterations >= 1);
    assert_eq!(report.residuals.len(), report.hydraulic_iterations as usize);
    assert_eq!(report.coupling_changes.len(), report.coupling_iterations as usize);
}

#[test]
fn add_json_builds_the_same_network_as_a_file() {
    let file = r#"{"format":"pipegrid","version":1,
        "junctions":[{},{"elevation_m":2},{}],
        "pipes":[{"from":0,"to":1,"length_m":200,"inner_diameter_mm":80,"heat_loss_w_per_mk":0.3}],
        "valves":[{"from":1,"to":2,"diameter_mm":80}],
        "feeds":[{"junction":0,"pressure_bar":3,"temperature_c":70}],
        "sinks":[{"junction":2,"mdot_kg_per_s":2}]}"#;
    let mut net = Network::new();
    for j in [r"{}", r#"{"elevation_m":2}"#, r"{}"] {
        net.add_json(Kind::Junction, j).unwrap();
    }
    net.add_json(
        Kind::Pipe,
        r#"{"from":0,"to":1,"length_m":200,"inner_diameter_mm":80,"heat_loss_w_per_mk":0.3}"#,
    )
    .unwrap();
    net.add_json(Kind::Valve, r#"{"from":1,"to":2,"diameter_mm":80}"#).unwrap();
    net.add_json(Kind::Feed, r#"{"junction":0,"pressure_bar":3,"temperature_c":70}"#).unwrap();
    assert_eq!(net.add_json(Kind::Sink, r#"{"junction":2,"mdot_kg_per_s":2}"#).unwrap(), 0);
    assert_eq!(net.to_json(), Network::from_json(file).unwrap().to_json());
    assert_eq!(net.solve().unwrap(), Network::from_json(file).unwrap().solve().unwrap());
}

#[test]
fn add_json_refuses_bad_elements_and_adds_nothing() {
    let mut net = Network::new();
    net.add_json(Kind::Junction, "{}").unwrap();
    let unknown =
        net.add_json(Kind::Pipe, r#"{"from":0,"to":0,"length":1,"inner_diameter_mm":1}"#).unwrap_err();
    assert_eq!(unknown.kind(), "parse");
    assert!(unknown.to_string().contains("length"), "{unknown}");
    assert_eq!(net.add_json(Kind::Junction, "[").unwrap_err().kind(), "parse");
    assert_eq!(net.add_json(Kind::Fluid, "{}").unwrap_err().kind(), "unsupported");
    net.add_json(Kind::Junction, "{}").unwrap();
    net.add_json(Kind::Consumer, r#"{"inlet":0,"outlet":1,"heat_kw":10,"dt_k":30}"#).unwrap();
    let both = net
        .add_json(Kind::Consumer, r#"{"inlet":0,"outlet":1,"heat_kw":10,"dt_k":30,"return_c":40}"#)
        .unwrap_err();
    assert_eq!(both.problems().len(), 1);
    assert_eq!(both.problems()[0].element.index, 1);
    assert_eq!(net.len(), 3);
}
