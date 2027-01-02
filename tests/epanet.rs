//! Water networks against EPANET 2.3.5 (`oracle/water.py`, checked again in CI).
// Test inputs and references may use the platform's functions; the crate does not.
#![allow(clippy::disallowed_methods)]

use pipegrid::epanet::{Change, Inp, Options, Run};
use pipegrid::{Cancel, Error, Kind, Limits};

struct Case {
    run: Run,
    epanet: serde_json::Value,
}

fn case(name: &str) -> Case {
    let read = |ext: &str| {
        std::fs::read(format!("{}/tests/data/epanet/{name}.{ext}", env!("CARGO_MANIFEST_DIR"))).unwrap()
    };
    let inp = Inp::from_bytes(&read("inp")).unwrap();
    let run = inp.simulate().unwrap_or_else(|e| panic!("{name}: {e}"));
    Case { run, epanet: serde_json::from_slice(&read("json")).unwrap() }
}

fn row(v: &serde_json::Value, k: usize) -> Vec<f64> {
    v[k].as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect()
}

/// The largest deviations from EPANET up to `hours`: head in m, flow in L/s.
fn deviations(c: &Case, hours: u32) -> (f64, f64) {
    let texts = |key: &str| -> Vec<String> {
        c.epanet[key].as_array().unwrap().iter().map(|x| x.as_str().unwrap().to_owned()).collect()
    };
    assert_eq!(texts("nodes").len(), c.run.nodes.ids.len());
    assert_eq!(texts("links"), c.run.links.ids);
    let (mut head, mut flow) = ((0.0, String::new()), (0.0, String::new()));
    let times = c.epanet["times_s"].as_array().unwrap();
    assert_eq!(times.len(), c.run.nodes.times_s.len());
    for (k, t) in c.run.nodes.times_s.iter().enumerate() {
        assert_eq!(times[k].as_u64(), Some(u64::from(*t)));
        if *t > hours * 3600 {
            break;
        }
        for (id, h) in texts("nodes").iter().zip(row(&c.epanet["head_m"], k)) {
            let d = (c.run.node(id).unwrap().get("head_m", k).unwrap() - h).abs();
            if d.is_nan() || d > head.0 {
                head = (d, format!("node {id} at {} h: {h}", t / 3600));
            }
        }
        for (id, q) in texts("links").iter().zip(row(&c.epanet["flow_l_per_s"], k)) {
            let d = (c.run.link(id).unwrap().get("flow_l_per_s", k).unwrap() - q).abs();
            if d.is_nan() || d > flow.0 {
                flow = (d, format!("link {id} at {} h: {q}", t / 3600));
            }
        }
    }
    println!("head {:.5} m ({}), flow {:.5} L/s ({})", head.0, head.1, flow.0, flow.1);
    assert!(c.run.residual_m3().abs() < 1e-6 * c.run.drawn_m3.abs().max(1.0), "{}", c.run.residual_m3());
    (head.0, flow.0)
}

fn check(name: &str, hours: u32, head: f64, flow: f64) {
    let c = case(name);
    print!("{name}: {} steps, ", c.run.steps);
    let (h, q) = deviations(&c, hours);
    assert!(h <= head && q <= flow, "{name}: head {h} m of {head}, flow {q} L/s of {flow}");
}

#[test]
fn epanets_examples_over_a_day() {
    check("Net1", 24, 0.002, 0.05);
    check("Net2", 24, 0.002, 0.05);
    check("Net3", 24, 0.002, 0.05);
}

#[test]
fn check_valves_pumps_and_valves() {
    check("devices", 24, 0.005, 0.01);
}

#[test]
fn pressure_reducing_valves() {
    check("prv", 24, 0.001, 0.005);
    // Over the day a valve throttles, stands fully open and is closed by the pressure behind it.
    let run = case("prv").run;
    let at = |id: &str, k: usize| {
        let l = run.link(id).unwrap();
        [l.get("flow_l_per_s", k).unwrap(), l.get("headloss_m", k).unwrap(), l.get("open", k).unwrap()]
    };
    let outlet = |k: usize| run.node("A1").unwrap().get("head_m", k).unwrap();
    assert!((outlet(0) - (12.0 + 45.0)).abs() < 1e-4 && at("zone", 0)[1] > 1.0);
    assert!(outlet(12) < 12.0 + 70.0 && at("zone", 12)[0] > 1.0 && at("zone", 12)[1] < 0.1);
    let [flow, loss, open] = at("second", 20);
    assert!(flow == 0.0 && loss.abs() > 0.1 && open == 0.0, "{flow} {loss} {open}");
}

/// EPANET rounds 1 psi to 1/0.4333 ft of water, 0.05 % more than it is: a valve set to 55 psi holds
/// 20 mm more there. With that taken out, the answers agree as in metres.
#[test]
fn reducing_valves_set_in_psi() {
    check("prv_us", 24, 0.025, 0.05);
    let exact = 6_894.757_293_168 / 9_806.65;
    let mut t = text("prv_us");
    for psi in [55.0, 30.0, 90.0] {
        t = t.replace(&format!("PRV {psi}"), &format!("PRV {}", psi * 0.3048 / 0.4333 / exact));
    }
    let run = Inp::parse(&t).unwrap().simulate().unwrap();
    let (head, flow) = deviations(&Case { run, ..case("prv_us") }, 24);
    assert!(head < 0.001 && flow < 0.005, "{head} {flow}");
    // One valve throttles, one is closed and one stands fully open all day.
    let run = case("prv_us").run;
    for k in 0..run.nodes.times_s.len() {
        let at = |id: &str, column: &str| run.link(id).unwrap().get(column, k).unwrap();
        assert!(at("thr", "flow_l_per_s") > 1.0 && at("thr", "headloss_m") > 1.0);
        assert!(at("shut", "flow_l_per_s") == 0.0 && at("shut", "open") == 0.0);
        assert!(at("wide", "flow_l_per_s") > 1.0 && at("wide", "headloss_m") < 1.0);
    }
}

#[test]
fn every_control_valve() {
    check("valves", 24, 0.002, 0.01);
}

#[test]
fn rules_over_a_day() {
    check("rules", 24, 0.002, 0.01);
}

#[test]
fn demand_that_depends_on_pressure() {
    check("pressure", 24, 0.002, 0.01);
}

/// The largest deviation of a column from EPANET's answer under `key`, by id.
fn off(c: &Case, key: &str, get: impl Fn(&str, usize) -> f64) -> f64 {
    let ids = c.epanet[if key == "leakage_l_per_s" { "nodes" } else { "links" }].as_array().unwrap();
    let mut worst: f64 = 0.0;
    for k in 0..c.run.nodes.times_s.len() {
        for (id, v) in ids.iter().zip(row(&c.epanet[key], k)) {
            let d = (get(id.as_str().unwrap(), k) - v).abs();
            assert!(!d.is_nan(), "{key} {id} {k}");
            worst = worst.max(d);
        }
    }
    worst
}

/// EPANET takes 32.2 ft/s² for gravity, 0.08 % more than it is: 0.04 % more leakage, and 6 mm less
/// head far down the network. With that put in, the answers agree as elsewhere.
#[test]
fn leaks_over_a_day() {
    check("leaks", 24, 0.01, 0.015);
    let c = case("leaks");
    let mut inp = Inp::parse(&text("leaks")).unwrap();
    for pipe in ["P1", "P3", "P5", "P6", "P7", "P9", "P10"] {
        for field in ["area", "expansion"] {
            let value: f64 = inp.get("LEAKAGE", pipe, field).unwrap().unwrap().parse().unwrap();
            let more = value * (32.2_f64 * 0.3048 / 9.806_65).sqrt();
            inp.set("LEAKAGE", pipe, field, &more.to_string()).unwrap();
        }
    }
    let (head, flow) = deviations(&Case { run: inp.simulate().unwrap(), ..case("leaks") }, 24);
    assert!(head < 0.001 && flow < 0.001, "{head} {flow}");
    let at_nodes =
        off(&c, "leakage_l_per_s", |id, k| c.run.node(id).unwrap().get("leakage_l_per_s", k).unwrap());
    let of_pipes =
        off(&c, "link_leakage_l_per_s", |id, k| c.run.link(id).unwrap().get("leakage_l_per_s", k).unwrap());
    println!("leakage at nodes {at_nodes:.5} L/s, of pipes {of_pipes:.5} L/s");
    assert!(at_nodes < 0.005 && of_pipes < 0.005, "{at_nodes} {of_pipes}");
    // Both tables add up to the volume of the run, which balances (in `deviations`).
    let sum = |s: &pipegrid::epanet::Series| s.column("leakage_l_per_s").unwrap().iter().sum::<f64>();
    assert!((sum(&c.run.nodes) - sum(&c.run.links)).abs() < 1e-9);
    assert!(c.run.leaked_m3 > 1000.0 && c.run.leaked_m3 < c.run.drawn_m3, "{}", c.run.leaked_m3);
}

/// EPANET's constants give 0.044 % less power.
#[test]
fn pumping_energy_over_a_day() {
    check("energy", 24, 0.002, 0.01);
    let c = case("energy");
    let pumps = c.epanet["pumps"].as_object().unwrap();
    // EPANET gives pipes the power of their friction, which is none of the pumps'.
    let mut power: f64 = 0.0;
    for (i, id) in c.run.links.ids.iter().enumerate() {
        for k in 0..c.run.links.times_s.len() {
            let ours = c.run.link(id).unwrap().get("power_kw", k).unwrap();
            let v = if pumps.contains_key(id) { row(&c.epanet["power_kw"], k)[i] } else { 0.0 };
            power = power.max((ours - v).abs());
        }
    }
    assert!(power < 0.02, "{power}");
    assert_eq!(pumps.len(), c.run.pumps.len());
    let mut worst: f64 = 0.0;
    for p in &c.run.pumps {
        let e: Vec<f64> = pumps[&p.id].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
        for (ours, v) in [p.running_h, p.energy_kwh, p.peak_kw, p.cost].into_iter().zip(e) {
            worst = worst.max((ours - v).abs() / v.max(1e-9));
        }
        assert!(p.running_h == 0.0 || (0.2..0.8).contains(&p.efficiency), "{p:?}");
    }
    let charge = c.epanet["demand_charge"].as_f64().unwrap();
    worst = worst.max((c.run.demand_charge / charge - 1.0).abs());
    println!("power {power:.4} kW, hours, energy, peak and cost {:.3} %", worst * 100.0);
    assert!(worst < 1e-3, "{worst}");
    assert!(c.run.pumps[3].energy_kwh == 0.0 && c.run.pumps[3].efficiency.is_nan(), "never ran");
    let cost = c.run.pumps.iter().map(|p| p.cost).sum::<f64>() + c.run.demand_charge;
    assert!((c.run.cost() - cost).abs() < 1e-9 && c.run.energy_kwh() > 600.0);
    // The charge is price times highest power; EPANET multiplies by the price twice.
    let mut dear = Inp::parse(&text("energy")).unwrap();
    dear.set("ENERGY", "Demand Charge", "value", "5").unwrap();
    assert!((dear.simulate().unwrap().demand_charge - 5.0 * c.run.peak_kw).abs() < 1e-9);
}

/// `q = 0.6·√(2g)·(A·√h + m·h^1.5)` with the heads of the result, half of a pipe at either end.
#[test]
fn leaks_by_hand() {
    let si = |more: &str| {
        format!(
            "[JUNCTIONS]\n a 0 0\n b 10 2\n[RESERVOIRS]\n r 50\n s 40\n[PIPES]\n p r a 1000 300 120\n\
             q a b 500 200 120\n t r s 800 100 120\n[OPTIONS]\n Units LPS\n{more}"
        )
    };
    let hand = |h: f64, area: f64, more: f64, pipe_m: f64| {
        let h = h.max(0.0);
        0.6 * (2.0 * 9.806_65 * h).sqrt() * (area + more * h) * 1e-6 * pipe_m / 100.0 * 1e3
    };
    let run = Inp::parse(&si("[LEAKAGE]\n p 20 3\n q 100 0\n q 30 10\n")).unwrap().simulate().unwrap();
    let of = |run: &Run, id: &str, column: &str| run.node(id).unwrap().get(column, 0).unwrap();
    let (a, b) = (of(&run, "a", "head_m"), of(&run, "b", "head_m") - 10.0);
    // All of `p` at `a`, as its other end is a reservoir. The last line of `q` counts.
    let expected = [hand(a, 20.0, 3.0, 1000.0) + hand(a, 30.0, 10.0, 250.0), hand(b, 30.0, 10.0, 250.0)];
    for (id, e) in ["a", "b"].into_iter().zip(expected) {
        assert!((of(&run, id, "leakage_l_per_s") - e).abs() < 1e-6, "{id} {e}");
    }
    assert!((of(&run, "b", "demand_l_per_s") - 2.0 - expected[1]).abs() < 1e-6);
    let q = run.link("q").unwrap().get("leakage_l_per_s", 0).unwrap();
    assert!((q - hand(a, 30.0, 10.0, 250.0) - expected[1]).abs() < 1e-6, "{q}");
    // The same in US units: per 100 ft of pipe, and the expansion per ft of head.
    let ft = 1.0 / 0.3048;
    let (gpm, inch) = (0.06 / 3.785_411_784e-3, 1.0 / 25.4);
    let us = format!(
        "[JUNCTIONS]\n a 0 0\n b {} {}\n[RESERVOIRS]\n r {}\n[PIPES]\n p r a {} {} 120\n q a b {} {} 120\n\
         [LEAKAGE]\n p {} {}\n q {} {}\n",
        10.0 * ft,
        2.0 * gpm,
        50.0 * ft,
        1000.0 * ft,
        300.0 * inch,
        500.0 * ft,
        200.0 * inch,
        20.0 / ft,
        3.0 / ft / ft,
        30.0 / ft,
        10.0 / ft / ft,
    );
    let us = Inp::parse(&us).unwrap().simulate().unwrap();
    for id in ["a", "b"] {
        for column in ["head_m", "leakage_l_per_s"] {
            assert!((of(&us, id, column) - of(&run, id, column)).abs() < 1e-6, "{id} {column}");
        }
    }
    // Nothing enters through a leak above the water, and one between two tanks is a remark.
    let high = si("[LEAKAGE]\n q 30 10\n").replace("b 10 2", "b 55 0");
    let high = Inp::parse(&high).unwrap().simulate().unwrap();
    assert!(of(&high, "b", "leakage_l_per_s") == 0.0 && of(&high, "a", "leakage_l_per_s") > 1.0);
    let between = Inp::parse(&si("[LEAKAGE]\n t 30 10\n")).unwrap();
    let remark = between.remarks().pop().unwrap().to_string();
    assert!(remark.contains("leakage from pipe t between two tanks"), "{remark}");
    assert_eq!(between.simulate().unwrap().leaked_m3, 0.0);
    for wrong in ["p 1", "p -1 0", "p 1 -1", "gone 1 1", "p x 1"] {
        let e = Inp::parse(&si(&format!("[LEAKAGE]\n {wrong}\n"))).unwrap().simulate().unwrap_err();
        assert!(matches!(e, Error::Invalid(_)) && e.to_string().contains("(line 14)"), "{wrong}: {e}");
    }
}

#[test]
fn wrong_energy_lines_are_refused() {
    for (wrong, says) in [
        ("Global Price -1", "negative"),
        ("Global Efficiency 0", "positive"),
        ("Global Colour 3", "write GLOBAL"),
        ("Price 3", "write GLOBAL"),
        ("Pump gone Price 1", "does not exist"),
        ("Pump P1 Price 1", "no pump"),
        ("Pump main Efficiency gone", "does not exist"),
        ("Pump main Pattern gone", "does not exist"),
        ("Demand Charge x", "not a number"),
    ] {
        let t = text("energy").replace(" Global Price        250", &format!(" {wrong}"));
        let e = Inp::parse(&t).unwrap().simulate().unwrap_err().to_string();
        assert!(e.contains(says) && e.contains("(line 5"), "{wrong}: {e}");
    }
}

#[test]
fn full_empty_and_spilling_tanks() {
    check("tanks", 24, 0.002, 0.02);
}

/// EPANET rounds the constant of Manning's equation: 0.6 % less loss.
#[test]
fn chezy_manning() {
    check("manning", 24, 0.05, 0.25);
}

/// EPANET approximates Colebrook's equation, pipegrid solves it.
#[test]
fn darcy_weisbach() {
    check("darcy", 24, 0.03, 0.25);
}

const FILES: [&str; 14] = [
    "leaks", "energy", "Net1", "Net2", "Net3", "devices", "tanks", "prv", "prv_us", "valves", "rules",
    "pressure", "darcy", "manning",
];

fn text(name: &str) -> String {
    std::fs::read_to_string(format!("{}/tests/data/epanet/{name}.inp", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

/// A lake, a pipe and a town, with more sections after it.
fn small(more: &str) -> String {
    format!(
        "[JUNCTIONS]\n town 10 5\n[RESERVOIRS]\n lake 60\n[PIPES]\n main lake town 1000 150 120 0 Open ; laid 1978\n\
         [OPTIONS]\n Units LPS\n{more}\n"
    )
}

fn pressure(text: &str) -> f64 {
    Inp::parse(text).unwrap().simulate().unwrap().node("town").unwrap().get("p_bar", 0).unwrap()
}

#[test]
fn a_file_is_written_as_it_was_read() {
    for name in FILES {
        let t = text(name);
        assert_eq!(Inp::parse(&t).unwrap().to_string(), t);
    }
    // Latin-1, Windows line endings, an unknown section and text after the end.
    let bytes =
        b"[TITLE]\r\nM\xfcnchen\r\n[JUNCTIONS]\r\n1 0\r\n[NEWS]\r\n x ; y\r\n[END]\r\n[PIPES] left over";
    let mut inp = Inp::from_bytes(bytes).unwrap();
    assert_eq!(inp.to_bytes(), bytes);
    // A value Latin-1 cannot hold turns the file into UTF-8.
    inp.set("JUNCTIONS", "1", "elevation", "3").unwrap();
    assert!(std::str::from_utf8(&inp.to_bytes()).is_err());
    inp.set("JUNCTIONS", "1", "demand", "5").unwrap();
    inp.set("JUNCTIONS", "1", "pattern", "\u{3b1}").unwrap();
    assert!(String::from_utf8(inp.to_bytes()).unwrap().contains("M\u{fc}nchen"));
}

#[test]
fn a_changed_value_changes_nothing_else() {
    let mut inp = Inp::parse(&small("")).unwrap();
    let before = inp.simulate().unwrap();
    assert_eq!(inp.get("pipes", "main", "diameter").unwrap(), Some("150"));
    inp.set("PIPES", "main", "diameter", "200").unwrap();
    assert_eq!(inp.to_string(), small("").replace(" 150 ", " 200 "));
    let after = inp.simulate().unwrap();
    assert!(after.node("town").unwrap().get("p_bar", 0) > before.node("town").unwrap().get("p_bar", 0));
    // A longer value keeps the columns where there is room, a missing last one is added.
    let mut tank = Inp::parse("[TANKS]\n T   10     1  0 2 5 ; old\n[JUNCTIONS]\n").unwrap();
    tank.set("TANKS", "T", "elevation", "10.25").unwrap();
    tank.set("TANKS", "T", "min_volume", "0").unwrap();
    assert_eq!(tank.to_string(), "[TANKS]\n T   10.25  1  0 2 5  0 ; old\n[JUNCTIONS]\n");
    for (section, id, field, value) in [
        ("PIPES", "gone", "diameter", "1"),
        ("PIPES", "main", "colour", "1"),
        ("PATTERNS", "main", "x", "1"),
        ("PIPES", "main", "diameter", "1 ; 2"),
        ("PIPES", "main", "diameter", "1\n[END]"),
        ("PIPES", "main", "diameter", " "),
        ("RESERVOIRS", "town", "head", "1"),
    ] {
        let before = inp.clone();
        assert!(
            matches!(inp.set(section, id, field, value), Err(Error::Unsupported { .. })),
            "{section} {value}"
        );
        assert_eq!(inp, before);
    }
    let mut short = Inp::parse("[PIPES]\n p a b 1 2 100\n").unwrap();
    let e = short.set("PIPES", "p", "status", "Closed").unwrap_err().to_string();
    assert!(e.contains("set the fields before it first"), "{e}");
}

/// The lines that differ between two texts, as (before, after).
fn changed(before: &str, after: &str) -> Vec<(String, String)> {
    let (b, a): (Vec<&str>, Vec<&str>) = (before.lines().collect(), after.lines().collect());
    let same = b.iter().zip(&a).take_while(|(x, y)| x == y).count();
    let end = b.iter().rev().zip(a.iter().rev()).take_while(|(x, y)| x == y).count();
    let end = end.min(b.len().min(a.len()) - same);
    let (b, a) = (&b[same..b.len() - end], &a[same..a.len() - end]);
    (0..b.len().max(a.len()))
        .map(|i| [b, a].map(|t| t.get(i).copied().unwrap_or("").to_owned()).into())
        .collect()
}

#[test]
fn every_part_of_a_file_can_be_set() {
    let original = Inp::parse(&text("energy")).unwrap();
    for (section, id, field, value, before, after) in [
        ("PUMPS", "main", "speed", "0.99", " main    well  low   HEAD big", "  SPEED 0.99"),
        ("PUMPS", "main", "pattern", "flat", " main    well  low   HEAD big", "  PATTERN flat"),
        ("PUMPS", "booster", "head", "big", " booster town  high  HEAD small  PATTERN speed", ""),
        ("TIMES", "duration", "value", "48", " Duration            24:00", ""),
        ("TIMES", "Hydraulic Timestep", "value", "0:30", " Hydraulic Timestep  1:00", ""),
        ("OPTIONS", "Specific Gravity", "value", "1", " Specific Gravity 0.98", ""),
        ("ENERGY", "Global Price", "value", "0.3", " Global Price        250", ""),
        ("ENERGY", "GLOBAL EFFIC", "value", "80", " Global Efficiency   72", ""),
        ("STATUS", "night", "status", "Open", " night  Closed", ""),
        // A new line in a section there is, and in one there is not.
        ("STATUS", "P1", "status", "Open", "", " P1  Open"),
        ("TIMES", "start clocktime", "value", "7 AM", "", " Start Clocktime  7 AM"),
        ("OPTIONS", "Demand Multiplier", "value", "0.9", "", " Demand Multiplier  0.9"),
    ] {
        let mut inp = original.clone();
        let was = inp.get(section, id, field).unwrap().map(str::to_owned);
        inp.set(section, id, field, value).unwrap_or_else(|e| panic!("{section} {id}: {e}"));
        assert_eq!(inp.get(section, id, field).unwrap(), Some(value), "{section} {id}");
        let lines = changed(&original.to_string(), &inp.to_string());
        assert_eq!(lines.len(), 1, "{section} {id}: {lines:?}");
        assert_eq!(lines[0].0, before);
        assert!(was.is_some() == after.is_empty() && lines[0].1.ends_with(after), "{lines:?}");
        inp.simulate().unwrap_or_else(|e| panic!("{section} {id}: {e}"));
    }
    let mut inp = original.clone();
    for (section, id, field, value) in [
        ("EMITTERS", "town", "coefficient", "0.5"),
        ("LEAKAGE", "P3", "expansion", "2"),
        ("LEAKAGE", "P1", "area", "10"),
        ("LEAKAGE", "P1", "expansion", "1"),
    ] {
        inp.set(section, id, field, value).unwrap();
        assert_eq!(inp.get(section, id, field).unwrap(), Some(value));
    }
    let added = "[EMITTERS]\n town  0.5\n[LEAKAGE]\n P3  0  2\n P1  10  1\n[END]\n";
    assert!(inp.to_string().ends_with(added), "{inp}");
    // What was added is found by a file read anew, and lines moved by it still are.
    let (anew, run) = (Inp::parse(&inp.to_string()).unwrap().simulate().unwrap(), inp.simulate().unwrap());
    assert_eq!(anew.nodes.column("head_m"), run.nodes.column("head_m"));
    assert!(run.leaked_m3 > 0.0);
    // Windows line endings, and a last line without one.
    let mut dos = Inp::parse("[JUNCTIONS]\r\n a 0 1\r\n[PIPES]\r\n p r a 1 100 120").unwrap();
    dos.set("TIMES", "Duration", "value", "5").unwrap();
    dos.set("STATUS", "p", "status", "Closed").unwrap();
    let end = " p r a 1 100 120\r\n[TIMES]\r\n Duration  5\r\n[STATUS]\r\n p  Closed\r\n";
    assert!(dos.to_string().ends_with(end), "{dos:?}");
    // Errors leave the file as it was and say what there is.
    for (section, id, field, value, says) in [
        ("TIMES", "Length", "value", "1", "use one of Duration"),
        ("OPTIONS", "Units", "unit", "LPS", "use \"value\""),
        ("OPTIONS", "Units", "value", "LPS\n[END]", "the value"),
        ("OPTIONS", "Units", "value", "LPS ; x", "the value"),
        ("ENERGY", "Pump main", "value", "1", "use one of Global Efficiency"),
        ("LEAKAGE", "main", "area", "1", "has no line in PIPES"),
        ("EMITTERS", "T", "coefficient", "1", "has no line in JUNCTIONS"),
        ("PIPES", "gone", "length", "1", "without a line"),
        ("PUMPS", "main", "power", "5", "has a head instead"),
        ("PUMPS", "booster", "speed", "1", "has a pattern instead"),
        ("PUMPS", "spare", "speed", "1", "its line in STATUS replaces it"),
    ] {
        let mut inp = original.clone();
        let e = inp.set(section, id, field, value).unwrap_err().to_string();
        assert!(e.contains(says), "{section} {id}: {e}");
        assert_eq!(inp, original);
    }
    // Demands by category take the place of a junction's own.
    let mut both = Inp::parse(&small("[DEMANDS]\n town 3\n")).unwrap();
    assert!(both.set("JUNCTIONS", "town", "demand", "4").unwrap_err().to_string().contains("DEMANDS"));
    both.set("DEMANDS", "town", "demand", "4").unwrap();
    assert!(both.to_string().contains("[DEMANDS]\n town 4\n"));
    let mut two = Inp::parse(&small("[DEMANDS]\n town 3\n town 1\n")).unwrap();
    assert!(two.set("DEMANDS", "town", "demand", "4").unwrap_err().to_string().contains("has 2 lines"));
}

#[test]
fn what_is_not_calculated_is_said() {
    let remarks = Inp::parse(&text("Net1")).unwrap().remarks();
    let sections: Vec<&str> = remarks.iter().map(|r| r.section.as_str()).collect();
    for s in ["QUALITY", "REACTIONS", "REPORT"] {
        assert!(sections.contains(&s), "{s} not in {sections:?}");
    }
    assert!(remarks.iter().all(|r| !r.blocks));
    assert!(remarks.windows(2).all(|w| w[0].line <= w[1].line));
    for (more, says) in [
        (" Turbo 3", "an option pipegrid does not know"),
        ("[SURPRISE]\n town 1", "a section pipegrid does not know"),
        ("[ROUGHNESS]\n main 100", "roughness values"),
    ] {
        let inp = Inp::parse(&small(more)).unwrap();
        let blocking: Vec<String> =
            inp.remarks().iter().filter(|r| r.blocks).map(ToString::to_string).collect();
        assert_eq!(blocking.len(), 1, "{more}");
        assert!(blocking[0].contains(says), "{blocking:?}");
        let e = inp.simulate().unwrap_err();
        assert!(matches!(e, Error::Unsupported { .. }) && e.to_string().contains(says), "{e}");
    }
    let after = Inp::parse(&small("[END]\n[EMITTERS]\n town 1")).unwrap();
    let last = after.remarks().pop().unwrap();
    assert!(last.section == "END" && last.what.contains("after the end") && !last.blocks, "{last}");
    after.simulate().unwrap();
    for (more, extra) in [
        ("[TANKS]\n t 1 1 0 2 3 0 * NO zz", "zz"),
        ("[CONTROLS]\n LINK main OPEN IF NODE town ABOVE 3 junk", "junk"),
        ("[CONTROLS]\n LINK main OPEN AT CLOCKTIME 6 AM junk", "junk"),
        (" Units LPS more", "more"),
        ("[LEAKAGE]\n main 1 0 junk", "junk"),
        ("[ENERGY]\n Global Price 1 junk", "junk"),
    ] {
        let found = Inp::parse(&small(more)).unwrap().remarks();
        assert_eq!(found.len(), 1, "{more}: {found:?}");
        assert!(!found[0].blocks && found[0].what.ends_with(extra), "{found:?}");
    }
    // Text from the file cannot steer a terminal.
    let wild = Inp::parse(&small(" Bad\u{1b}[31m 3\n[VAL\u{1b}[3]\n x")).unwrap();
    assert_eq!(wild.remarks().len(), 2);
    assert!(wild.remarks().iter().all(|r| !format!("{}{}", r.section, r.what).contains('\u{1b}')));
    // Without effect: no emitter, a valve held open, a disabled control.
    for more in [
        "[EMITTERS]\n town 0",
        "[VALVES]\n v lake town 100 PSV 40 0\n[STATUS]\n v Open",
        "[CONTROLS]\n LINK main CLOSED AT TIME 0 DISABLED",
        " Demand Model DDA",
    ] {
        Inp::parse(&small(more)).unwrap().simulate().unwrap_or_else(|e| panic!("{more}: {e}"));
    }
}

#[test]
fn every_problem_is_reported_with_its_line() {
    let t = "[JUNCTIONS]\n a 1O 5\n a 10\n[TANKS]\n t 5 9 0 4 10 0\n[PIPES]\n p a b 100 -5 120\n q a a 1 1 1\n[PUMPS]\n u a t HEAD c\n\
             [CONTROLS]\n LINK p SOMETIMES\n[TIMES]\n Report Timestep 0\n Duration 1:75\n[OPTIONS]\n Units LPM\n Headloss X\n";
    let e = Inp::parse(t).unwrap().simulate().unwrap_err();
    let all = e.to_string();
    for says in [
        "`elevation` is \"1O\", not a number (line 2)",
        "`id` is used by another node (line 3)",
        "`initial_level` is outside the minimum to the maximum level (line 5)",
        "names the node \"b\", which does not exist (line 7)",
        "`diameter` must be a positive number (line 7)",
        "is the node it starts from (line 8)",
        "names the curve \"c\", which does not exist (line 10)",
        "is not a control (line 12)",
        "holds no time: Duration 1:75 (line 15)",
        "`headloss` is \"X\" (line 18)",
    ] {
        assert!(all.contains(says), "{says}\n{all}");
    }
}

#[test]
fn units_describe_the_same_network() {
    let reference = pressure(&small(""));
    for (unit, flow) in [("LPM", 300.0), ("MLD", 0.432), ("CMH", 18.0), ("CMD", 432.0), ("CMS", 0.005)] {
        let t = small("").replace("LPS", unit).replace("town 10 5", &format!("town 10 {flow}"));
        assert!((pressure(&t) - reference).abs() < 1e-9, "{unit}");
    }
    let ft = 1.0 / 0.3048;
    let cfs = 0.005 * ft * ft * ft;
    for (unit, flow) in [
        ("CFS", cfs),
        ("GPM", 0.3 / 3.785_411_784e-3),
        ("MGD", 432.0 / 3_785.411_784),
        ("IMGD", 432.0 / 4546.09),
        ("AFD", cfs * 86_400.0 / 43_560.0),
    ] {
        let t = format!(
            "[JUNCTIONS]\n town {} {flow}\n[RESERVOIRS]\n lake {}\n[PIPES]\n main lake town {} {} 120\n[OPTIONS]\n UNITS {unit}\n",
            10.0 * ft,
            60.0 * ft,
            1000.0 * ft,
            150.0 / 25.4
        );
        assert!((pressure(&t) - reference).abs() < 1e-9, "{unit} {}", pressure(&t));
    }
}

/// One pipe by hand: Hazen–Williams, §3.1 of the manual.
#[test]
fn one_pipe_by_hand() {
    let loss = 10.667 * 120f64.powf(-1.852) * 0.15f64.powf(-4.871) * 1000.0 * 0.005f64.powf(1.852);
    let head = pressure(&small("")) * 1e5 / 9806.65;
    assert!((head - (50.0 - loss)).abs() < 1e-3, "{head} {loss}");
}

/// Two old spellings in widely copied files.
#[test]
fn old_options_are_read() {
    let with = |options: &str| pressure(&small(&format!("[OPTIONS]\n {options}\n")));
    let expected = with("Units LPS");
    assert_eq!(with("Units SI"), expected);
    assert_eq!(with("Units LPS\n Specific Viscosity 1"), expected);
    let t = small("[OPTIONS]\n Specific Viscosity 2\n");
    assert!(matches!(Inp::parse(&t).unwrap().simulate(), Err(Error::Unsupported { .. })));
}

#[test]
fn times_are_read_in_every_form() {
    for (written, seconds) in [
        ("2", 7200),
        ("1.5", 5400),
        ("0:30", 1800),
        ("1:02:03", 3723),
        ("90 MIN", 5400),
        ("7200 SEC", 7200),
        ("2 DAYS", 172_800),
        ("3 hours", 10_800),
    ] {
        let t = small(&format!("[TIMES]\n Duration {written}\n Report Timestep 48:00"));
        let run = Inp::parse(&(t + "[CONTROLS]\n")).unwrap().simulate().unwrap();
        assert!((run.drawn_m3 - 0.005 * f64::from(seconds)).abs() < 1e-9, "{written}: {}", run.drawn_m3);
    }
    let day = |clock: &str| {
        let t = small(&format!(
            "[TIMES]\n Duration 48\n Start ClockTime 6 am\n[CONTROLS]\n LINK main 0 AT CLOCKTIME {clock}"
        ));
        Inp::parse(&t.replace("town 10 5", "town 10 0")).unwrap().simulate().unwrap().events[0].time_s
    };
    assert_eq!(
        [day("6 AM"), day("12 PM"), day("12 AM"), day("5:30 PM"), day("5")],
        [0, 21_600, 64_800, 41_400, 82_800]
    );
}

#[test]
fn water_is_neither_lost_nor_made() {
    for name in FILES {
        let run = Inp::parse(&text(name)).unwrap().simulate().unwrap();
        assert!(
            run.residual_m3().abs() < 1e-6 * run.drawn_m3.abs().max(1.0),
            "{name}: {}",
            run.residual_m3()
        );
        let ids = run.links.ids.len();
        for (i, q) in run.links.column("flow_l_per_s").unwrap().iter().enumerate() {
            let one_way = run.links.kinds[i % ids] == Kind::Pump;
            assert!(!one_way || *q >= -1e-3, "{name}: pump runs backwards");
        }
    }
    let run = Inp::parse(&text("tanks")).unwrap().simulate().unwrap();
    assert!(run.spilled_m3 > 100.0);
    assert!(
        run.events.iter().any(|e| e.change == Change::Full)
            && run.events.iter().any(|e| e.change == Change::Empty)
    );
}

#[test]
fn what_cannot_work_is_an_error_with_its_time() {
    let closes = small("[TIMES]\n Duration 5\n[CONTROLS]\n LINK main CLOSED AT TIME 2:30");
    let e = Inp::parse(&closes).unwrap().simulate().unwrap_err();
    assert_eq!(e.kind(), "unsupplied");
    assert!(e.to_string().starts_with("at 2:30:00: 1 junction carries demand"), "{e}");
    let thin = Inp::parse(&small("").replace(" 150 ", " 50 ")).unwrap().simulate().unwrap_err();
    assert!(thin.to_string().contains("below vacuum"), "{thin}");
    // Each control brings about the condition of the other.
    let fights = small(
        "[PIPES]\n thin lake town 1000 80 120\n[CONTROLS]\n LINK main CLOSED IF NODE town ABOVE 45\n LINK main OPEN IF NODE town BELOW 44",
    );
    let e = Inp::parse(&fights).unwrap().simulate().unwrap_err();
    assert!(e.to_string().contains("contradict each other"), "{e}");
}

/// A check valve that would run backwards closes, also where that cuts off a part without demand.
#[test]
fn one_way_links_close() {
    let t = small(
        "[JUNCTIONS]\n up 0 0\n[RESERVOIRS]\n low 20\n[PIPES]\n back town low 100 100 100 0 CV\n cv low up 100 100 100 0 CV\n on up town 100 100 100",
    );
    let run = Inp::parse(&t).unwrap().simulate().unwrap();
    let q = |id: &str| run.link(id).unwrap().get("flow_l_per_s", 0).unwrap();
    assert!(
        q("back") > 1.0 && q("cv") == 0.0 && q("on").abs() < 1e-6,
        "{} {} {}",
        q("back"),
        q("cv"),
        q("on")
    );
    assert_eq!(run.link("cv").unwrap().get("open", 0), Some(0.0));
}

/// Two check valves in a row that were closed open again when their piece in between has no
/// pressure of its own.
#[test]
fn closed_links_in_a_row_open_again() {
    let t = "[JUNCTIONS]\n a 0 0\n b 0 0\n[RESERVOIRS]\n left 20 turn\n right 15\n[PIPES]\n in left a 100 150 100 0 CV\n\
             out a b 100 150 100 0 CV\n end b right 100 150 100\n[PATTERNS]\n turn 0.5 1\n[TIMES]\n Duration 1\n[OPTIONS]\n Units LPS\n";
    let run = Inp::parse(t).unwrap().simulate().unwrap();
    let q = run.link("out").unwrap().values("flow_l_per_s").unwrap();
    assert!(q[0].abs() < 1e-6 && q[1] > 10.0, "{q:?}");
}

/// The lift of a pump of constant power has no bound as its flow falls: where its water has nowhere
/// to go it stands still, and what only it supplies has no pressure.
#[test]
fn constant_power_pumps_stand_still_before_a_dead_end() {
    let file = |demand: u32, lake: u32| {
        format!(
            "[JUNCTIONS]\n a 0 5\n dead 0 {demand}\n i 0 0\n o 0 0\n b 0 5\n[RESERVOIRS]\n low 30\n high {lake}\n\
             [PIPES]\n p low a 100 200 120\n p2 o b 100 200 120\n p3 high b 1000 100 120\n\
             [PUMPS]\n lone a dead POWER 5\n boost a i POWER 5\n\
             [VALVES]\n v i o 200 PRV 40 0\n[OPTIONS]\n Units LPS\n"
        )
    };
    let get = |demand, lake| {
        let run = Inp::parse(&file(demand, lake)).unwrap().simulate().unwrap();
        let q = |id| run.link(id).unwrap().get("flow_l_per_s", 0).unwrap();
        let h = |id| run.node(id).unwrap().get("head_m", 0).unwrap();
        ([q("lone"), q("boost"), q("v")], [h("dead"), h("o")])
    };
    // The zone behind the valve is above its pressure: it is closed, and its pump stands still.
    let (q, h) = get(0, 60);
    assert_eq!(q, [0.0; 3]);
    assert!(h[0].is_nan() && h[1] > 50.0);
    // The zone is below it: 5 kW lift the water, and the valve holds 40 m.
    let (q, h) = get(5, 35);
    assert!((q[0] - 5.0).abs() < 1e-6 && h[0] > 100.0, "{h:?}");
    assert!(q[1] > 5.0 && (q[1] - q[2]).abs() < 1e-6 && (h[1] - 40.0).abs() < 1e-3, "{q:?} {h:?}");
}

/// A valve behind `lake` and a town that draws 5 L/s.
fn reduced(units: &str, setting: &str, more: &str) -> String {
    format!(
        "[JUNCTIONS]\n in 0 0\n out 10 0\n town 10 5\n[RESERVOIRS]\n lake 60\n[PIPES]\n main lake in 1000 150 120\n\
         street out town 100 150 120\n[VALVES]\n v in out 150 PRV {setting}\n[OPTIONS]\n Units LPS\n{units}\n{more}\n"
    )
}

#[test]
fn a_reducing_valves_setting_is_a_pressure_in_the_files_unit() {
    let bar = |t: &str, k: usize| {
        Inp::parse(t).unwrap().simulate().unwrap().node("out").unwrap().get("p_bar", k).unwrap()
    };
    for (units, setting, expected) in [
        ("", "30", 30.0 * 0.098_066_5),
        (" Pressure kPa", "250", 2.5),
        (" Pressure psi", "40", 40.0 * 0.068_947_572_931_68),
        (" Specific Gravity 0.9", "30", 30.0 * 0.098_066_5),
    ] {
        assert!((bar(&reduced(units, setting, ""), 0) - expected).abs() < 1e-5, "{units} {setting}");
    }
    // [STATUS] and controls set it, open it fully and close it.
    let t = reduced(
        " Pressure bar",
        "9",
        "[STATUS]\n v 2\n[CONTROLS]\n LINK v 3 AT TIME 1\n LINK v OPEN AT TIME 2\n[TIMES]\n Duration 2",
    );
    assert!((bar(&t, 0) - 2.0).abs() < 1e-5 && (bar(&t, 1) - 3.0).abs() < 1e-5 && bar(&t, 2) > 4.0);
    let run = Inp::parse(&t).unwrap().simulate().unwrap();
    let changes: Vec<Change> = run.events.iter().map(|e| e.change).collect();
    assert!(matches!(changes[..], [Change::Set(p), Change::Opened] if (p - 3.0).abs() < 1e-9), "{changes:?}");
    // One held open reduces nothing.
    assert!(bar(&reduced("", "30", "[STATUS]\n v Open"), 0) > 4.0);
}

#[test]
fn reducing_valves_need_nodes_of_their_own() {
    for (more, says) in [
        ("[VALVES]\n w lake town 100 PRV 20", "`from` is a tank or reservoir"),
        ("[VALVES]\n w in out 100 PRV 20", "`to` is the outlet of another PRV"),
        ("[JUNCTIONS]\n end 0\n[VALVES]\n w out end 100 PRV 20", "`from` is the outlet of another PRV"),
        ("[VALVES]\n w in town 100 PRV", "`setting` is missing"),
    ] {
        let e = Inp::parse(&reduced("", "30", more)).unwrap().simulate().unwrap_err().to_string();
        assert!(e.contains(says), "{e}");
    }
    let held = "[VALVES]\n w in out 100 PRV 20\n[STATUS]\n w Closed";
    Inp::parse(&reduced("", "30", held)).unwrap().simulate().unwrap();
}

/// `lake` over `in`, a valve and `out` to a town that draws 5 L/s, with a second way `past`.
fn valve(kind: &str, more: &str) -> String {
    format!(
        "[JUNCTIONS]\n in 0 0\n out 0 0\n town 10 5\n[RESERVOIRS]\n lake 60\n[PIPES]\n main lake in 1000 150 120\n\
         street out town 100 150 120\n[VALVES]\n v in out 150 {kind}\n[OPTIONS]\n Units LPS\n{more}\n"
    )
}

const PAST: &str = "[PIPES]\n past lake town 1000 150 120";

fn message(text: &str) -> String {
    Inp::parse(text).unwrap().simulate().unwrap_err().to_string()
}

#[test]
fn every_valve_by_hand() {
    let flow_and_loss = |kind: &str, more: &str| {
        let run = Inp::parse(&valve(kind, more)).unwrap().simulate().unwrap();
        let v = run.link("v").unwrap();
        (v.get("flow_l_per_s", 0).unwrap(), v.get("headloss_m", 0).unwrap(), run)
    };
    let speed: f64 = 0.005 / (std::f64::consts::PI / 4.0 * 0.15 * 0.15);
    let own = |k: f64| k * speed * speed / (2.0 * 9.806_65);
    // One way only: 5 L/s pass, and the loss is the law of each.
    for (kind, more, loss) in [
        ("TCV 10 0", "", own(10.0)),
        ("PBV 7 0", "", 7.0),
        ("PBV 0 10", "", own(10.0)),
        ("GPV c", "[CURVES]\n c 0 0\n c 4 2\n c 6 6", 4.0),
        // Half open: (100 / 50)² of the minor loss, or 100 / 20 squared by its curve.
        ("PCV 50 10", "", own(40.0)),
        ("PCV 50 10 c", "[CURVES]\n c 0 0\n c 50 20\n c 100 100", own(250.0)),
        ("FCV 6 10", "", own(10.0)),
    ] {
        let (q, h, _) = flow_and_loss(kind, more);
        assert!((q - 5.0).abs() < 1e-6 && (h - loss).abs() < 1e-3, "{kind}: {q} L/s, {h} m for {loss}");
    }
    // With another way an FCV holds its flow, set to 0 it is closed.
    let (q, ..) = flow_and_loss("FCV 1.5 0", PAST);
    assert!((q - 1.5).abs() < 1e-4, "{q}");
    let (q, _, run) = flow_and_loss("FCV 0 0", PAST);
    assert!(q.abs() < 1e-6 && run.node("town").unwrap().get("p_bar", 0).unwrap() > 4.0, "{q}");
    // A PSV holds the pressure before it and passes what is left.
    let (q, _, run) = flow_and_loss("PSV 59.9 0", PAST);
    assert!(q > 0.1 && q < 2.4 && (run.node("in").unwrap().get("head_m", 0).unwrap() - 59.9).abs() < 1e-4);
    // Its setting is a pressure in the file's unit, that of an FCV a flow.
    let t = valve("PSV 5.87 0", PAST).replace("[OPTIONS]", "[OPTIONS]\n Pressure bar");
    let run = Inp::parse(&t).unwrap().simulate().unwrap();
    assert!((run.node("in").unwrap().get("p_bar", 0).unwrap() - 5.87).abs() < 1e-5);
}

#[test]
fn what_a_valve_cannot_do_is_an_error() {
    let e = message(&valve("FCV 3 0", ""));
    assert!(e.contains("valve 0 \"v\"") && e.contains("3.000 L/s") && e.contains("5.000 L/s"), "{e}");
    let e = message(&valve("PSV 80 0", ""));
    assert!(e.contains("cannot hold the pressure before it"), "{e}");
    for (kind, more, says) in [
        ("XYZ 1", "", "`type` is \"XYZ\" (line 11)"),
        ("GPV nowhere", "", "names the curve \"nowhere\""),
        ("GPV c", "[CURVES]\n c 0 5\n c 4 2", "names a curve that does not rise"),
        ("GPV c", "[CURVES]\n c 0 0\n c 4 2\n[STATUS]\n v 3", "(line 18)"),
        ("PCV 120", "", "`setting`"),
        ("PCV 50 0 c", "[CURVES]\n c 0 0\n c 50 120", "within 0 to 100 percent"),
        ("FCV -1", "", "`setting`"),
        ("PSV 30", "[VALVES]\n w in town 100 PSV 20", "`from` is the inlet of another PSV"),
        ("PSV 30", "[VALVES]\n w town in 100 PSV 20", "`to` is the inlet of another PSV"),
        ("PRV 30", "[VALVES]\n w out town 100 PSV 20", "`from` is the outlet of another PRV"),
    ] {
        let e = message(&valve(kind, more));
        assert!(e.contains(says), "{kind}: {e}");
    }
}

#[test]
fn outlets_follow_the_pressure() {
    let run = |t: &str| Inp::parse(t).unwrap().simulate().unwrap();
    let at = |r: &Run, c: &str| r.node("town").unwrap().get(c, 0).unwrap();
    // c·p^γ by hand, in every unit of pressure the same: c is the flow at 1 m.
    for option in ["", " Pressure kPa", " Pressure psi"] {
        let r = run(&small(&format!("{option}\n Emitter Exponent 0.6\n[EMITTERS]\n town 0.5")));
        let p = at(&r, "head_m") - 10.0;
        assert!((at(&r, "demand_l_per_s") - 5.0 - 0.5 * p.powf(0.6)).abs() < 1e-5, "{option}");
    }
    // Below the ground an emitter lets water in, unless that is switched off.
    let high = small("[EMITTERS]\n town 0.5").replace("town 10 5", "town 65 0");
    assert!(at(&run(&high), "demand_l_per_s") < -0.1);
    let shut = high.replace("[OPTIONS]", "[OPTIONS]\n Emitter Backflow NO");
    assert!(at(&run(&shut), "demand_l_per_s").abs() < 1e-6);
    // Too thin for its demand: an error that names the way out, and what arrives with it.
    let thin = small("[TIMES]\n Duration 2").replace(" 150 ", " 50 ");
    assert!(message(&thin).contains("DEMAND MODEL PDA"));
    let driven = thin.replace("[OPTIONS]", "[OPTIONS]\n Demand Model PDA\n Required Pressure 20");
    let r = run(&driven);
    let (p, q, less) = (at(&r, "head_m") - 10.0, at(&r, "demand_l_per_s"), at(&r, "missing_l_per_s"));
    assert!((q - 5.0 * (p / 20.0).sqrt()).abs() < 1e-5 && (q + less - 5.0).abs() < 1e-9, "{p} {q} {less}");
    assert!((r.missing_m3 - less * 7.2).abs() < 1e-6 && (r.drawn_m3 - q * 7.2).abs() < 1e-6);
    // Cut off, all of it is missing.
    let r = run(&format!("{driven}[STATUS]\n main Closed\n"));
    assert!(
        at(&r, "head_m").is_nan()
            && (at(&r, "missing_l_per_s") - 5.0).abs() < 1e-12
            && r.drawn_m3.abs() < 1e-12
    );
}

#[test]
fn rules_are_read_and_decide() {
    let run = |rules: &str| {
        let t = format!(
            "{PAST}\n[TIMES]\n Duration 4\n Rule Timestep 0:10\n Start ClockTime 6 AM\n[RULES]\n{rules}\n"
        );
        Inp::parse(&small(&t)).unwrap().simulate()
    };
    let changes = |rules: &str| -> Vec<(u32, String)> {
        let events = run(rules).unwrap_or_else(|e| panic!("{rules}: {e}")).events;
        events.iter().map(|e| (e.time_s, format!("{:?}", e.change))).collect()
    };
    let closed = |t: u32| vec![(t, "Closed".to_owned())];
    let then = "THEN PIPE past STATUS IS CLOSED";
    assert_eq!(changes(&format!("RULE a\nIF SYSTEM TIME >= 2:00\n{then}")), closed(7200));
    assert_eq!(changes(&format!("RULE a\nIF SYSTEM CLOCKTIME >= 7 AM\n{then}")), closed(3600));
    // OR binds more tightly than AND.
    let or =
        format!("IF NODE town PRESSURE > 1\nAND NODE town PRESSURE > 900\nOR SYSTEM TIME >= 1:00\n{then}");
    assert_eq!(changes(&format!("RULE a\n{or}")), closed(3600));
    // ELSE, and the higher priority of two.
    let e = "IF LINK main FLOW > 900\nTHEN PIPE main STATUS IS CLOSED\nELSE PIPE past STATUS IS CLOSED";
    assert_eq!(changes(&format!("RULE a\n{e}")), closed(600));
    let two = format!(
        "RULE a\n{e}\nPRIORITY 1\nRULE b\nIF SYSTEM TIME > 0\nTHEN PIPE past STATUS IS OPEN\nPRIORITY 2"
    );
    assert_eq!(changes(&two), []);
    for (rules, says) in [
        ("IF SYSTEM TIME > 1", "stands before the first RULE (line 16)"),
        (
            "RULE a\nIF NODE gone PRESSURE > 1\nTHEN PIPE past STATUS IS OPEN",
            "\"gone\", which does not exist (line 17)",
        ),
        ("RULE a\nIF NODE town COLOUR > 1\nTHEN PIPE past STATUS IS OPEN", "(line 17)"),
        ("RULE a\nIF SYSTEM TIME > 1\nTHEN PIPE past COLOUR IS OPEN", "(line 18)"),
        ("RULE a\nIF SYSTEM TIME > 1\nPRIORITY 3", "(line 18)"),
    ] {
        let e = run(rules).unwrap_err().to_string();
        assert!(e.contains(says), "{rules}: {e}");
    }
}

/// Pipes of 0.0001 mm stand for ones that are not there, in files for the choice of diameters.
#[test]
fn placeholder_pipes_carry_nothing() {
    let run = Inp::parse(&small("[PIPES]\n later lake town 1000 0.0001 120")).unwrap().simulate().unwrap();
    assert!(run.link("later").unwrap().get("flow_l_per_s", 0).unwrap().abs() < 1e-9);
}

/// One that must carry water is named, with what is wrong with it.
#[test]
fn a_pipe_too_thin_for_its_flow_is_named() {
    for formula in ["H-W", "D-W"] {
        let t = small(&format!(" Headloss {formula}")).replace(" 150 ", " 0.0001 ");
        let e = message(&t);
        assert!(e.contains("pipe 0 \"main\": is 0.0001 mm wide and has to carry 5 L/s"), "{e}");
    }
}

/// EPANET tells tanks and reservoirs apart by the columns of their lines, not by the section.
#[test]
fn tanks_and_reservoirs_go_by_their_columns() {
    let day = "[TIMES]\n Duration 3\n[PIPES]\n up town t 100 100 120\n";
    let usual = small(&format!("{day}[TANKS]\n t 40 5 0 10 8 0"));
    let swapped =
        usual.replace("[TANKS]", "[X]").replace("[RESERVOIRS]", "[TANKS]").replace("[X]", "[RESERVOIRS]");
    let run = |t: &str| Inp::parse(t).unwrap().simulate().unwrap();
    assert_eq!(run(&usual), run(&swapped));
    assert_eq!(run(&swapped).nodes.kinds, [Kind::Junction, Kind::Reservoir, Kind::Tank]);
    assert_eq!(Inp::parse(&swapped).unwrap().remarks(), []);
    assert!(message(&small("[TANKS]\n t 40 5 0")).contains("`max_level` is missing"));
}

/// A time step of 0 is EPANET's default, for the report that of the patterns.
#[test]
fn a_time_step_of_0_is_the_default() {
    let day = |steps: &str| {
        let t = small(&format!("[TIMES]\n Duration 3\n{steps}[PATTERNS]\n 1 1 2 3 1 2 1"));
        Inp::parse(&t).unwrap().simulate().unwrap()
    };
    let zeros = " Hydraulic Timestep 0\n Pattern Timestep 0:00\n Report Timestep 0\n Rule Timestep 0\n";
    assert_eq!(day(zeros), day(""));
    assert_eq!(day(" Pattern Timestep 0:30\n Report Timestep 0\n").nodes.times_s[..3], [0, 1800, 3600]);
}

/// Below vacuum is an error that names the worst junction, or on request an event for each one.
#[test]
fn below_vacuum_is_an_error_or_an_event() {
    let t = small(
        "[TIMES]\n Duration 3\n[PATTERNS]\n 1 1 1 9 9\n[JUNCTIONS]\n hill 40 1\n[PIPES]\n up town hill 100 150 120",
    );
    let inp = Inp::parse(&t).unwrap();
    let e = inp.simulate().unwrap_err().to_string();
    assert!(e.starts_with("at 2:00:00: junction 1 \"hill\": its pressure would be -"), "{e}");
    assert!(e.contains("below vacuum, as at 1 other junction;") && e.contains("allow_below_vacuum"), "{e}");
    let run = inp
        .simulate_with(&Options { allow_below_vacuum: true, ..Options::default() }, &Cancel::new())
        .unwrap();
    let events: Vec<_> =
        run.events.iter().map(|e| (e.time_s, e.element.name.as_deref().unwrap(), e.change)).collect();
    assert_eq!(events, [(7200, "town", Change::BelowVacuum), (7200, "hill", Change::BelowVacuum)]);
    assert!(run.node("hill").unwrap().get("p_bar", 3).unwrap() < -1.0);
    let bad = Options { pressure_tolerance: pipegrid::prelude::Pascals(f64::NAN), ..Options::default() };
    assert_eq!(inp.simulate_with(&bad, &Cancel::new()).unwrap_err().kind(), "unsupported");
}

/// Water that stands still above what the pressure carries leaves the place and nothing else.
#[test]
fn a_dry_hilltop_has_no_pressure() {
    let hill = "[JUNCTIONS]\n top 80 0\n[PIPES]\n up town top 100 100 120";
    let run = Inp::parse(&small(hill)).unwrap().simulate().unwrap();
    let p = |id: &str| run.node(id).unwrap().get("p_bar", 0).unwrap();
    assert!(p("top").is_nan() && (p("town") - pressure(&small(""))).abs() < 1e-9);
}

/// Random networks with every kind of valve, emitters and, in half of them, demand that depends on
/// pressure: each result meets every equation. `PIPEGRID_MESHES` sets how many.
#[test]
fn valves_and_outlets_on_random_meshes() {
    use std::fmt::Write as _;
    let mut seed = 23u64;
    let mut random = move |n: usize| {
        seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        (seed >> 33) as usize % n
    };
    let meshes = std::env::var("PIPEGRID_MESHES").map_or(2000, |v| v.parse().unwrap());
    let mut states = std::collections::BTreeMap::new();
    let [mut solved, mut refused, mut failed] = [0; 3];
    for mesh in 0..meshes {
        let (mut nodes, mut pipes, mut valves) = (String::new(), String::new(), String::new());
        let mut emitters = String::new();
        let driven = random(2) == 0;
        // The demands and elevations of the nodes in order, the emitters' coefficients.
        let mut list: Vec<(String, f64, f64, f64)> = Vec::new();
        let mut node = |id: String, z: usize, d: usize, c: usize| {
            let _ = writeln!(nodes, " {id} {z} {d}");
            if c > 0 {
                let _ = writeln!(emitters, " {id} 0.{c}");
            }
            list.push((id, z as f64, d as f64, c as f64 / 10.0));
        };
        let mut set = Vec::new();
        let zones = 2 + random(4);
        for z in 0..zones {
            for i in 0..4 {
                let c = if random(6) == 0 { 1 + random(4) } else { 0 };
                node(format!("z{z}n{i}"), random(8), random(5), c);
                let to = if i == 0 { 3 } else { random(i) };
                let (l, d) = (50 + random(500), 100 + random(150));
                let _ = writeln!(pipes, " p{z}{i} z{z}n{i} z{z}n{to} {l} {d} 120");
            }
            for _ in 0..if z == 0 { 0 } else { 1 + random(3) } {
                let (k, from, minor) = (set.len(), random(z), random(5));
                let (kind, setting) = match random(6) {
                    0 => ("PRV", 20 + random(40)),
                    1 => ("PSV", 20 + random(40)),
                    2 => ("PBV", random(25)),
                    3 => ("FCV", 1 + random(12)),
                    4 => ("TCV", random(300)),
                    _ => ("PCV", 20 + random(80)),
                };
                node(format!("i{k}"), random(6), 0, 0);
                node(format!("o{k}"), random(6), 0, 0);
                let _ = writeln!(
                    pipes,
                    " a{k} z{from}n{} i{k} 50 150 120\n b{k} o{k} z{z}n{} 50 150 120",
                    random(4),
                    random(4)
                );
                let _ = writeln!(valves, " v{k} i{k} o{k} 100 {kind} {setting} {minor}");
                set.push((kind, setting as f64, minor as f64));
            }
        }
        for k in 0..random(3) {
            let to = 1 + random(zones - 1);
            let _ = writeln!(pipes, " short{k} z0n{} z{to}n{} 800 100 120", 1 + k, random(4));
        }
        let model =
            if driven { " Demand Model PDA\n Required Pressure 25\n Minimum Pressure 5\n" } else { "" };
        let t = format!(
            "[JUNCTIONS]\n{nodes}[RESERVOIRS]\n lake {}\n[PIPES]\n{pipes} main lake z0n0 100 300 120\n[VALVES]\n{valves}[EMITTERS]\n{emitters}[OPTIONS]\n Units LPS\n{model}",
            60 + random(50)
        );
        let run = match Inp::parse(&t).unwrap().simulate() {
            Ok(run) => run,
            Err(e) if e.to_string().contains("did not converge") => {
                println!("{mesh}: {e}");
                if std::env::var("PIPEGRID_MESHES").is_ok() {
                    std::fs::write(std::env::temp_dir().join(format!("mesh{mesh}.inp")), &t).unwrap();
                }
                failed += 1;
                continue;
            }
            Err(Error::At { error, .. })
                if matches!(*error, Error::Infeasible { .. } | Error::Unsupplied { .. }) =>
            {
                refused += 1;
                continue;
            }
            Err(e) => panic!("{mesh}: {e}\n{t}"),
        };
        solved += 1;
        let node = |id: &str, column: &str| run.node(id).unwrap().get(column, 0).unwrap();
        // What each junction draws is what its pressure gives.
        for (id, z, d, c) in &list {
            let p = node(id, "head_m") - z;
            if p.is_nan() {
                continue;
            }
            let share = if driven { ((p - 5.0) / 20.0).clamp(0.0, 1.0).sqrt() } else { 1.0 };
            let expected = d * share + c * p.abs().sqrt().copysign(p);
            let drawn = node(id, "demand_l_per_s");
            // Next to its edge a square root is steep.
            assert!((drawn - expected).abs() < 2e-2, "{mesh} {id}: {drawn} for {expected} at {p} m\n{t}");
            if driven {
                assert!((node(id, "missing_l_per_s") - (d - d * share)).abs() < 2e-2, "{mesh} {id}");
            }
        }
        for (k, (kind, setting, minor)) in set.iter().enumerate() {
            let z = |id: &String| list.iter().find(|n| n.0 == *id).unwrap().1;
            let (i, o) = (format!("i{k}"), format!("o{k}"));
            let (inlet, outlet) = (node(&i, "head_m"), node(&o, "head_m"));
            if inlet.is_nan() || outlet.is_nan() {
                continue;
            }
            let q = run.link(&format!("v{k}")).unwrap().get("flow_l_per_s", 0).unwrap();
            let v = q / 1e3 / (std::f64::consts::PI * 0.0025);
            let own = |k: f64| k * v * v.abs() / (2.0 * 9.806_65);
            let loss = inlet - outlet;
            let (state, miss) = match *kind {
                "PRV" if q > 1e-5 => {
                    let left = inlet - own(*minor);
                    let most = z(&o) + setting;
                    (if left > most { "throttles" } else { "open" }, outlet - left.min(most))
                }
                "PRV" => ("closed", (inlet.min(z(&o) + setting) - outlet).max(0.0) + (-q - 1e-5).max(0.0)),
                "PSV" if q > 1e-5 => {
                    let least = z(&i) + setting;
                    let open = outlet + own(*minor);
                    (if open < least { "throttles" } else { "open" }, inlet - open.max(least))
                }
                "PSV" => ("closed", (inlet - outlet.max(z(&i) + setting)).max(0.0) + (-q - 1e-5).max(0.0)),
                "PBV" => {
                    ("open", loss - if *setting > 0.0 { own(*minor).max(*setting) } else { own(*minor) })
                }
                "FCV" if q > setting - 1e-4 => {
                    ("throttles", (own(*minor) - loss).max(0.0) + (q - setting - 1e-4).max(0.0))
                }
                "FCV" => ("open", loss - own(*minor)),
                "TCV" => ("open", loss - own(*setting)),
                _ => ("open", loss - own(minor * (100.0 / setting).powi(2))),
            };
            assert!(miss.abs() < 2e-3, "{mesh} v{k} {kind} {state}: misses {miss} m at {q} L/s\n{t}");
            *states.entry((*kind, state)).or_insert(0) += 1;
        }
    }
    println!("{solved} solved, {refused} impossible, {failed} not converged, {states:?}");
    assert!(states.len() == 11 || meshes < 2000, "{states:?}");
    assert!(states.values().all(|n| *n > 5) && failed * 1000 <= meshes, "{failed}");
}

/// On random meshes of pressure zones every valve throttles, is fully open or is closed as its
/// pressures demand, checked without EPANET.
#[test]
fn reducing_valves_on_random_meshes() {
    use std::fmt::Write as _;
    let mut seed = 11u64;
    let mut random = move |n: usize| {
        seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        (seed >> 33) as usize % n
    };
    let [mut throttling, mut open, mut closed, mut failed] = [0; 4];
    for mesh in 0..600 {
        let (mut nodes, mut pipes, mut valves) = (String::new(), String::new(), String::new());
        let mut settings = Vec::new();
        let zones = 2 + random(4);
        for z in 0..zones {
            for i in 0..4 {
                let _ = writeln!(nodes, " z{z}n{i} {} {}", random(8), random(4));
                let to = if i == 0 { 3 } else { random(i) };
                let _ = writeln!(
                    pipes,
                    " p{z}{i} z{z}n{i} z{z}n{to} {} {} 120",
                    50 + random(500),
                    100 + random(150)
                );
            }
            for _ in 0..if z == 0 { 0 } else { 1 + random(3) } {
                let (k, from, setting) = (settings.len(), random(z), 20 + random(40));
                let (elevation, minor) = (random(10), random(5));
                let _ = writeln!(nodes, " i{k} 0 0\n o{k} {elevation} 0");
                let _ = writeln!(
                    pipes,
                    " a{k} z{from}n{} i{k} 50 150 120\n b{k} o{k} z{z}n{} 50 150 120",
                    random(4),
                    random(4)
                );
                let _ = writeln!(valves, " v{k} i{k} o{k} 100 PRV {setting} {minor}");
                settings.push(((elevation + setting) as f64, minor as f64));
            }
        }
        if random(2) == 0 {
            let _ = writeln!(pipes, " short z0n1 z{}n2 800 100 120", zones - 1);
        }
        let t = format!(
            "[JUNCTIONS]\n{nodes}[RESERVOIRS]\n lake {}\n[PIPES]\n{pipes} main lake z0n0 100 300 120\n[VALVES]\n{valves}[OPTIONS]\n Units LPS\n",
            80 + random(30)
        );
        let run = match Inp::parse(&t).unwrap().simulate() {
            Ok(run) => run,
            Err(e) if e.to_string().contains("did not converge") => {
                failed += 1;
                continue;
            }
            Err(e) if e.to_string().contains("below vacuum") => continue,
            Err(e) => panic!("{mesh}: {e}\n{t}"),
        };
        assert!(run.residual_m3().abs() < 1e-9);
        for (k, (most, minor)) in settings.iter().enumerate() {
            let head = |id: String| run.node(&id).unwrap().get("head_m", 0).unwrap();
            let (inlet, outlet) = (head(format!("i{k}")), head(format!("o{k}")));
            let q = run.link(&format!("v{k}")).unwrap().get("flow_l_per_s", 0).unwrap();
            assert!(q > -1e-5, "{mesh} v{k}: {q}");
            let v = q / 1e3 / (std::f64::consts::PI * 0.0025);
            let left = inlet - minor * v * v / (2.0 * 9.806_65);
            if q > 1e-6 {
                assert!(
                    (outlet - left.min(*most)).abs() < 1e-3,
                    "{mesh} v{k}: {outlet}, {left}, {most}\n{t}"
                );
                *(if left > *most { &mut throttling } else { &mut open }) += 1;
            } else {
                assert!(outlet > left.min(*most) - 1e-3, "{mesh} v{k}: {outlet}, {left}, {most}\n{t}");
                closed += 1;
            }
        }
    }
    println!("{throttling} throttling, {open} open, {closed} closed, {failed} networks not converged");
    assert!(throttling > 300 && open > 50 && closed > 300 && failed <= 2);
}

#[test]
fn limits_and_cancelling() {
    let t = text("Net1");
    let with = |l: Limits| Inp::from_bytes_with(t.as_bytes(), &l).and_then(|i| i.simulate());
    let d = Limits::default();
    for l in [
        Limits { bytes: 100, ..d },
        Limits { elements: 5, ..d },
        Limits { scenarios: 5, ..d },
        Limits { result_bytes: 1000, ..d },
    ] {
        assert!(matches!(with(l), Err(Error::Limit { .. })));
    }
    let long = Inp::parse(&t.replace("24:00", "900000000")).unwrap().simulate().unwrap_err();
    assert!(matches!(long, Error::Limit { .. } | Error::Invalid(_)), "{long}");
    let stop = Cancel::new();
    stop.cancel();
    assert_eq!(Inp::parse(&t).unwrap().simulate_with(&Options::default(), &stop), Err(Error::Cancelled));
}

/// Files with words removed, doubled, swapped or replaced never panic.
#[test]
fn wild_files_never_panic() {
    let mut seed = 7u64;
    let mut random = |n: usize| {
        seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        (seed >> 33) as usize % n
    };
    let odd = [
        "", "-1", "0", "1e308", "NaN", "inf", "-0", "[", "\"", ";", "\u{0}", "CV", "OPEN", "2", "1e-300",
        "*", "[PIPES]",
    ];
    let limits = Limits { scenarios: 200, result_bytes: 10_000_000, ..Limits::default() };
    let mut solved = 0;
    let names = ["Net1", "devices", "tanks", "prv", "valves", "rules", "pressure", "leaks", "energy"];
    for name in names {
        let words: Vec<String> = text(name).split_inclusive([' ', '\n']).map(str::to_owned).collect();
        for _ in 0..300 {
            let mut w = words.clone();
            for _ in 0..=random(3) {
                let i = random(w.len());
                match random(3) {
                    0 => w[i] = format!("{} ", odd[random(odd.len())]),
                    1 => w[i] = words[random(words.len())].clone(),
                    _ => drop(w.remove(i)),
                }
            }
            let Ok(inp) = Inp::from_bytes_with(w.concat().as_bytes(), &limits) else { continue };
            assert_eq!(inp.to_string(), w.concat());
            let _ = inp.remarks();
            // An edit is found again, or an error changes nothing.
            let mut inp = inp;
            let (section, field) =
                [("LEAKAGE", "area"), ("ENERGY", "value"), ("STATUS", "status")][random(3)];
            let id = if section == "ENERGY" { "Global Price" } else { &words[random(words.len())] }.trim();
            match inp.set(section, id, field, "3") {
                Ok(()) => assert_eq!(inp.get(section, id, field).unwrap(), Some("3"), "{inp}"),
                Err(_) => assert_eq!(inp.to_string(), w.concat()),
            }
            // Also what the default refuses, with each junction named once.
            let options = Options { allow_below_vacuum: true, ..Options::default() };
            if let Ok(run) = inp.simulate_with(&options, &Cancel::new()) {
                solved += 1;
                let mut below: Vec<_> = (run.events.iter())
                    .filter(|e| e.change == Change::BelowVacuum)
                    .map(|e| e.element.index)
                    .collect();
                let events = below.len();
                below.sort_unstable();
                below.dedup();
                assert_eq!(events, below.len());
                assert!(run.residual_m3().abs() < 1e-3 * (1.0 + run.drawn_m3.abs() + run.supplied_m3.abs()));
            }
        }
    }
    println!("{solved} of 2700 solved");
    assert!(solved > 300);
}
