//! Water networks against EPANET 2.3.5 (`oracle/water.py`, checked again in CI).
// Test inputs and references may use the platform's functions; the crate does not.
#![allow(clippy::disallowed_methods)]

use pipegrid::epanet::{Change, Inp, Run};
use pipegrid::{Cancel, Error, Kind, Limits, Options};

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

const FILES: [&str; 7] = ["Net1", "Net2", "Net3", "devices", "tanks", "darcy", "manning"];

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

#[test]
fn what_is_not_calculated_is_said() {
    let remarks = Inp::parse(&text("Net1")).unwrap().remarks();
    let sections: Vec<&str> = remarks.iter().map(|r| r.section.as_str()).collect();
    for s in ["QUALITY", "REACTIONS", "ENERGY", "REPORT"] {
        assert!(sections.contains(&s), "{s} not in {sections:?}");
    }
    assert!(remarks.iter().all(|r| !r.blocks));
    assert!(remarks.windows(2).all(|w| w[0].line <= w[1].line));
    for (more, says) in [
        ("[VALVES]\n v lake town 100 PRV 40 0", "the PRV v"),
        ("[RULES]\n RULE 1", "rule-based controls"),
        ("[EMITTERS]\n town 0.5", "outflow that depends on pressure at town"),
        ("[LEAKAGE]\n main 0.1 0", "leakage from pipes at main"),
        (" Demand Model PDA", "demand that depends on pressure"),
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
        "[VALVES]\n v lake town 100 PRV 40 0\n[STATUS]\n v Open",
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
        "must be a positive time step (line 14)",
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
    for name in ["Net1", "devices", "tanks"] {
        let words: Vec<String> = text(name).split_inclusive([' ', '\n']).map(str::to_owned).collect();
        for _ in 0..400 {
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
            if let Ok(run) = inp.simulate() {
                solved += 1;
                assert!(run.residual_m3().abs() < 1e-3 * (1.0 + run.drawn_m3.abs() + run.supplied_m3.abs()));
            }
        }
    }
    println!("{solved} of 1200 solved");
    assert!(solved > 200);
}
