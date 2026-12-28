//! Gas quality: calorific values against published gases, mixing against hand-solved networks,
//! component balances, customers that draw power, errors, JSON and batches.
// Test inputs and references may use the platform's functions; the crate does not.
#![allow(clippy::disallowed_methods)]

use pipegrid::prelude::*;
use pipegrid::{Batch, Component, Kind, SinkDemand, Values};

use Component::{Butane, CarbonDioxide, Ethane, Hexane, Hydrogen, Methane, Nitrogen, Pentane, Propane};

fn close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * b.abs().max(1e-300)
}

fn natural_gas() -> Fluid {
    Fluid::mixture("Nordsee-H", &NORDSEE)
}

const NORDSEE: [(Component, f64); 8] = [
    (Methane, 0.8871),
    (Nitrogen, 0.0082),
    (CarbonDioxide, 0.0194),
    (Ethane, 0.0693),
    (Propane, 0.0125),
    (Butane, 0.0028),
    (Pentane, 0.0005),
    (Hexane, 0.0002),
];

/// Superior calorific value (kWh/m³) and normal density (kg/m³) of DVGW G 3/02/12, annex 7.10,
/// tables a to d: seven gases with 0, 2, 5 and 10 % hydrogen.
#[test]
fn calorific_values_match_published_gases() {
    // CH4, N2, CO2, C2H6, C3H8, n-C4H10, n-C5H12, n-C6H14 in %.
    type Row = ([f64; 8], [(f64, f64); 4]);
    let gases: [Row; 7] = [
        (
            [83.16, 10.08, 1.57, 4.04, 0.81, 0.23, 0.06, 0.05],
            [(10.344, 0.8341), (10.207, 0.8191), (10.001, 0.7967), (9.659, 0.7593)],
        ),
        (
            [88.71, 0.82, 1.94, 6.93, 1.25, 0.28, 0.05, 0.02],
            [(11.643, 0.8129), (11.479, 0.7984), (11.235, 0.7765), (10.827, 0.7402)],
        ),
        (
            [96.96, 0.86, 0.18, 1.37, 0.45, 0.15, 0.02, 0.01],
            [(11.186, 0.7423), (11.033, 0.7292), (10.802, 0.7095), (10.418, 0.6767)],
        ),
        (
            [90.07, 0.28, 0.60, 5.68, 2.19, 0.90, 0.22, 0.06],
            [(12.129, 0.8146), (11.956, 0.8000), (11.697, 0.7781), (11.265, 0.7416)],
        ),
        (
            [81.57, 0.69, 0.0, 13.38, 3.67, 0.69, 0.0, 0.0],
            [(12.893, 0.8652), (12.705, 0.8496), (12.422, 0.8261), (11.951, 0.7871)],
        ),
        (
            [91.28, 0.08, 0.0, 4.62, 2.62, 1.40, 0.0, 0.0],
            [(12.227, 0.8067), (12.052, 0.7923), (11.789, 0.7706), (11.352, 0.7346)],
        ),
        (
            [97.7, 0.08, 0.0, 1.8, 0.22, 0.2, 0.0, 0.0],
            [(11.292, 0.7358), (11.136, 0.7228), (10.902, 0.7034), (10.513, 0.6709)],
        ),
    ];
    let of = [Methane, Nitrogen, CarbonDioxide, Ethane, Propane, Butane, Pentane, Hexane];
    for (percent, expected) in gases {
        let sum: f64 = percent.iter().sum();
        for (h2, (h, rho)) in [0.0, 0.02, 0.05, 0.10].into_iter().zip(expected) {
            let mut x: Vec<_> = of.into_iter().zip(percent.map(|v| v / sum * (1.0 - h2))).collect();
            x.push((Hydrogen, h2));
            let gas = Fluid::mixture("x", &x);
            let got = (gas.calorific_value().unwrap().kwh_per_m3(), gas.normal_density());
            assert!(close(got.0, h, 1e-3) && close(got.1, rho, 1e-3), "{percent:?} {h2}: {got:?}, {h} {rho}");
        }
    }
    // Wobbe index of methane, 14.8 kWh/m³ (Cerbe & Lendt 2017, ch. 1).
    assert!(close(Fluid::methane().wobbe_index().unwrap().kwh_per_m3(), 14.85, 2e-3));
    // Without a composition there is no calorific value; a liquid has none of the three.
    let linear = Fluid::linear_gas("L", 0.8, 1e-5, 1.0, 0.0);
    assert!(linear.calorific_value().is_none() && linear.wobbe_index().is_none());
    assert!(close(linear.relative_density().unwrap(), 0.8 / 1.292_923, 1e-12));
    assert!(Fluid::water().relative_density().is_none());
}

/// Mole fraction of hydrogen in `h2` kg of hydrogen with `rest` kg of natural gas.
fn hydrogen_share(h2: f64, rest: f64) -> f64 {
    let n = h2 / Fluid::hydrogen().molar_mass().unwrap();
    n / (n + rest / natural_gas().molar_mass().unwrap())
}

/// a —— b —— c —— d with hydrogen at b, offtakes at b, c and d, and a dead end at c.
#[test]
fn a_tree_mixes_where_gases_meet() {
    let mut net = Network::with_fluid(natural_gas());
    let [a, b, c, d, dead] = net.junctions();
    let feed = net.add(Feed::gas(a, bar(0.8)));
    let source = net.add(Source::new(b, kg_per_s(0.004)).delivering(Fluid::hydrogen()));
    let ab = net.add(Pipe::new(a, b, m(800.0), mm(150.0)));
    // Laid against the flow.
    let bc = net.add(Pipe::new(c, b, m(500.0), mm(100.0)));
    net.add(Pipe::new(c, d, m(300.0), mm(80.0)));
    net.add(Pipe::new(c, dead, m(50.0), mm(50.0)));
    net.add(Sink::new(b, kg_per_s(0.03)));
    net.add(Sink::new(c, kg_per_s(0.05)));
    net.add(Sink::new(d, kg_per_s(0.02)));
    let sol = net.solve().unwrap();
    let share = hydrogen_share(0.004, 0.096);
    assert!(sol.gas(a).unwrap().fraction(Hydrogen) < 1e-9);
    for j in [b, c, d, dead] {
        let gas = sol.gas(j).unwrap();
        assert!(close(gas.fraction(Hydrogen), share, 1e-7), "{}", gas.fraction(Hydrogen));
    }
    // Each pipe carries its own gas: its pressure drop is the one of a network of that gas.
    let blend = sol.gas(c).unwrap().clone();
    let mut alone = Network::with_fluid(blend.clone());
    let [x, y] = alone.junctions();
    alone.add(Feed::gas(x, sol.pressure(b).unwrap()));
    let pipe = alone.add(Pipe::new(x, y, m(500.0), mm(100.0)));
    alone.add(Sink::new(y, kg_per_s(0.07)));
    let alone = alone.solve().unwrap();
    let (r, s) = (alone.pipe(pipe).unwrap(), sol.pipe(bc).unwrap());
    assert!(close(r.pressure_drop.0, -s.pressure_drop.0, 1e-6));
    assert!(close(r.velocity.0, -s.velocity.0, 1e-6));
    // Normal volumes and power are those of the gas that flows.
    let q = sol.pipe(ab).unwrap();
    assert!(close(q.normal_volume_flow.unwrap().0, q.mass_flow.0 / natural_gas().normal_density(), 1e-9));
    assert!(close(-s.normal_volume_flow.unwrap().0, 0.07 / blend.normal_density(), 1e-9));
    let h2 = sol.source(source).unwrap();
    assert!(close(h2.power.unwrap().kw(), 0.004 * 141_780.0, 1e-3), "{:?}", h2.power);
    // The energy that enters leaves: heats of combustion add up by mole.
    let out: f64 = net
        .sinks
        .iter()
        .enumerate()
        .map(|(i, _)| sol.sink(SinkId::from_index(i)).unwrap().power.unwrap().0)
        .sum();
    let into = h2.power.unwrap().0 + sol.feed(feed).unwrap().power.unwrap().0;
    assert!(close(out, into, 1e-7), "{out} {into}");
}

/// Two feeds of different gases at opposite corners of a ring.
#[test]
fn a_ring_balances_every_component() {
    let mut net = Network::with_fluid(natural_gas());
    let [a, b, c, d] = net.junctions();
    net.add(Feed::gas(a, bar(0.80)));
    net.add(Feed::gas(c, bar(0.80)).delivering(Fluid::hydrogen()));
    for (x, y, l) in [(a, b, 400.0), (b, c, 300.0), (c, d, 200.0), (d, a, 500.0), (b, d, 350.0)] {
        net.add(Pipe::new(x, y, m(l), mm(100.0)));
    }
    net.add(Sink::new(b, kg_per_s(0.05)));
    net.add(Sink::new(d, kg_per_s(0.03)));
    let sol = net.solve().unwrap();
    balances(&net, &sol);
    let (at_b, at_d) = (sol.gas(b).unwrap().fraction(Hydrogen), sol.gas(d).unwrap().fraction(Hydrogen));
    assert!(at_b > 0.01 && at_b < 0.99 && (at_b - at_d).abs() > 1e-3, "{at_b} {at_d}");
}

/// The mass share of hydrogen in a gas.
fn by_mass(gas: &Fluid) -> f64 {
    gas.fraction(Hydrogen) * Fluid::hydrogen().molar_mass().unwrap() / gas.molar_mass().unwrap()
}

/// Hydrogen in = hydrogen out at every junction, within 1e-9 of the largest flow.
fn balances(net: &Network, sol: &Solution) {
    let mut sum = vec![0.0; net.junctions.len()];
    let mut largest: f64 = 0.0;
    let share = |j: usize| by_mass(sol.gas(JunctionId::from_index(j)).unwrap());
    let own = |x: &Option<Fluid>| by_mass(x.as_ref().unwrap_or(&net.fluid));
    for (i, p) in net.pipes.iter().enumerate() {
        let q = sol.pipe(PipeId::from_index(i)).unwrap().mass_flow.0;
        let carried = q * share(if q < 0.0 { p.to.index() } else { p.from.index() });
        sum[p.from.index()] -= carried;
        sum[p.to.index()] += carried;
        largest = largest.max(q.abs());
    }
    for (i, x) in net.sinks.iter().enumerate() {
        sum[x.junction.index()] -=
            sol.sink(SinkId::from_index(i)).unwrap().mass_flow.0 * share(x.junction.index());
    }
    for (i, x) in net.sources.iter().enumerate() {
        sum[x.junction.index()] += sol.source(SourceId::from_index(i)).unwrap().mass_flow.0 * own(&x.fluid);
    }
    for (i, x) in net.feeds.iter().enumerate() {
        let q = sol.feed(FeedId::from_index(i)).unwrap().mass_flow.0;
        sum[x.junction.index()] += q * if q < 0.0 { share(x.junction.index()) } else { own(&x.fluid) };
    }
    for (j, s) in sum.iter().enumerate() {
        assert!(s.abs() <= 1e-9 * largest, "junction {j}: {s} of {largest}");
    }
}

/// Gas nothing moves is the mean of its neighbours'.
#[test]
fn still_gas_takes_its_neighbours_mixture() {
    let mut net = Network::with_fluid(natural_gas());
    let [a, x, y, b] = net.junctions();
    // Equal pressures: nothing flows between the two feeds.
    net.add(Feed::gas(a, bar(0.5)));
    net.add(Feed::gas(b, bar(0.5)).delivering(Fluid::hydrogen()));
    for (f, t) in [(a, x), (x, y), (y, b)] {
        net.add(Pipe::new(f, t, m(100.0), mm(100.0)));
    }
    let sol = net.solve().unwrap();
    let shares: Vec<f64> = [a, x, y, b].iter().map(|j| by_mass(sol.gas(*j).unwrap())).collect();
    assert!(shares.windows(2).all(|w| w[0] < w[1]), "{shares:?}");
    // The feeds count as one more neighbour each.
    for (got, want) in shares.iter().zip([0.2, 0.4, 0.6, 0.8]) {
        assert!((got - want).abs() < 1e-6, "{shares:?}");
    }
}

/// A feed that takes gas takes the junction's.
#[test]
fn a_feed_that_takes_gas_takes_the_mixture() {
    let mut net = Network::with_fluid(natural_gas());
    let [a, b] = net.junctions();
    net.add(Feed::gas(a, bar(1.0)).delivering(Fluid::hydrogen()));
    let out = net.add(Feed::gas(b, bar(0.5)));
    net.add(Pipe::new(a, b, m(100.0), mm(100.0)));
    let sol = net.solve().unwrap();
    assert!(close(sol.gas(b).unwrap().fraction(Hydrogen), 1.0, 1e-8));
    let r = sol.feed(out).unwrap();
    assert!(r.mass_flow.0 < 0.0);
    assert!(close(r.power.unwrap().0 / r.mass_flow.0, 141.78e6, 1e-3));
}

/// Customers get their power whatever gas arrives; the poorer the gas, the more of it.
#[test]
fn customers_get_their_power() {
    let build = |h2: f64| {
        let mut net = Network::with_fluid(natural_gas());
        let [a, b, c] = net.junctions();
        net.add(Feed::gas(a, bar(0.8)));
        net.add(Source::new(b, kg_per_s(h2)).delivering(Fluid::hydrogen()));
        net.add(Pipe::new(a, b, m(500.0), mm(150.0)));
        net.add(Pipe::new(b, c, m(500.0), mm(100.0)));
        net.add(Sink::with_power(c, kw(2000.0)));
        net
    };
    let vdot = |net: &Network| {
        let sol = net.solve().unwrap();
        balances(net, &sol);
        let r = *sol.sink(SinkId::from_index(0)).unwrap();
        assert!(close(r.power.unwrap().kw(), 2000.0, 1e-12));
        let into = sol.feed(FeedId::from_index(0)).unwrap().power.unwrap().0
            + sol.source(SourceId::from_index(0)).unwrap().power.unwrap().0;
        assert!(close(into, 2e6, 1e-7), "{into}");
        r.normal_volume_flow.unwrap().m3_per_h()
    };
    let plain = vdot(&build(0.0));
    assert!(close(plain, 2000.0 / natural_gas().calorific_value().unwrap().kwh_per_m3(), 1e-9));
    assert!(vdot(&build(0.002)) > 1.05 * plain);
}

/// The own gas of a feed that is the network's changes nothing, bit for bit.
#[test]
fn the_same_gas_twice_is_one_gas() {
    let build = |own: bool| {
        let mut net = Network::with_fluid(natural_gas());
        let [a, b] = net.junctions();
        let feed = Feed::gas(a, bar(0.8));
        net.add(if own { feed.delivering(Fluid::mixture("again", &NORDSEE)) } else { feed });
        // One that delivers nothing brings no gas.
        net.add(Source::new(b, kg_per_s(0.0)).delivering(Fluid::hydrogen()));
        net.add(Pipe::new(a, b, m(500.0), mm(100.0)));
        net.add(Sink::new(b, kg_per_s(0.05)));
        net.solve().unwrap()
    };
    let (one, two) = (build(false), build(true));
    assert_eq!(one.table(Kind::Junction), two.table(Kind::Junction));
    assert_eq!(one.table(Kind::Pipe), two.table(Kind::Pipe));
    assert_eq!(one.report().residuals, two.report().residuals);
    assert_eq!(two.gas(JunctionId::from_index(1)).unwrap().name(), "Nordsee-H");
}

#[test]
fn errors_say_what_is_wrong() {
    let nitrogen = Fluid::mixture("nitrogen", &[(Nitrogen, 1.0)]);
    let build = |fluid: Fluid, own: Fluid| {
        let mut net = Network::with_fluid(fluid);
        let [a, b] = net.junctions();
        net.add(Feed::gas(a, bar(0.8)).delivering(own));
        net.add(Pipe::new(a, b, m(500.0), mm(100.0)));
        net
    };
    // A gas of its own needs a composition, and so does the network's.
    let linear = Fluid::linear_gas("L", 0.8, 1e-5, 1.0, 0.0);
    for (net, want) in [
        (build(natural_gas(), linear.clone()), "feed 0: `fluid` is L, which has no composition to mix"),
        (build(linear, natural_gas()), "feed 0: `fluid` cannot mix with the network's fluid, L"),
        (build(natural_gas(), Fluid::water()), "feed 0: `fluid` is water, which has no composition to mix"),
        (
            build(natural_gas(), Fluid::mixture("x", &[(Methane, 0.5)])),
            "feed 0: `composition` adds up to 0.5, not to 1",
        ),
    ] {
        let message = net.solve().unwrap_err().to_string();
        assert!(message.contains(want), "{message}");
    }
    // Every junction keeps a share of every gas: their number is limited.
    let mut net = build(natural_gas(), natural_gas());
    for i in 0..65 {
        let x = f64::from(i) / 100.0;
        let gas = Fluid::mixture("x", &[(Methane, 1.0 - x), (Hydrogen, x)]);
        net.add(Source::new(JunctionId::from_index(0), kg_per_s(0.0)).delivering(gas));
    }
    assert!(net.solve().unwrap_err().to_string().contains("more than 64 different gases"));
    // Power needs a gas that burns: in the network, and where the customer is.
    let mut net = build(natural_gas(), nitrogen.clone());
    net.add(Sink::with_power(JunctionId::from_index(1), kw(100.0)));
    assert!(net.solve().unwrap_err().to_string().contains("does not burn"));
    net.add(Source::new(JunctionId::from_index(0), kg_per_s(1e-6)));
    assert!(net.solve().unwrap_err().to_string().contains("does not burn"));
    let mut net = Network::new();
    let [a] = net.junctions();
    net.add(Feed::new(a, bar(3.0), celsius(80.0)));
    net.add(Sink::with_power(a, kw(100.0)));
    assert!(
        net.solve().unwrap_err().to_string().contains("needs a calorific value, which water does not have")
    );
    // An unsupplied customer is an error.
    let mut net = build(natural_gas(), natural_gas());
    let [alone] = net.junctions();
    net.add(Sink::with_power(alone, kw(100.0)));
    assert!(matches!(net.solve(), Err(Error::Unsupplied { demand_kg_per_s, .. }) if demand_kg_per_s > 1e-3));
}

#[test]
fn json_and_batches_carry_gases_and_power() {
    let mut net = Network::with_fluid(natural_gas());
    let [a, b] = net.junctions();
    net.add(Feed::gas(a, bar(0.8)).delivering(Fluid::methane()));
    let source = net.add(Source::new(a, kg_per_s(0.001)).delivering(Fluid::hydrogen()));
    net.add(Pipe::new(a, b, m(500.0), mm(100.0)));
    let sink = net.add(Sink::with_power(b, kw(500.0)));
    let text = net.to_json();
    assert!(text.contains("\"power_kw\": 500"), "{text}");
    assert_eq!(Network::from_json(&text).unwrap(), net);
    let both = text.replace("\"power_kw\": 500", "\"mdot_kg_per_s\": 1.0, \"power_kw\": 500");
    let message = Network::from_json(&both).unwrap_err().to_string();
    assert!(message.contains("mdot_kg_per_s, power_kw"), "{message}");

    let solutions = Batch::new(3)
        .set(Kind::Source, "mdot_kg_per_s", &[source.index()], vec![0.0, 0.0005, 0.001])
        .set(Kind::Sink, "power_kw", &[sink.index()], vec![500.0, 400.0, 300.0]);
    let solutions = net.solve_batch(&solutions, &Options::default()).unwrap();
    let mut last = -1.0;
    for (i, kw) in [500.0, 400.0, 300.0].into_iter().enumerate() {
        let sol = solutions.solution(i).unwrap();
        assert!(close(sol.sink(sink).unwrap().power.unwrap().kw(), kw, 1e-12));
        let Some(Values::F64(h2)) = sol.table(Kind::Junction).column("hydrogen_fraction").cloned() else {
            panic!("no hydrogen column")
        };
        assert!(h2[b.index()] > last);
        last = h2[b.index()];
    }
}

/// Hydrogen injected in the middle of the 2,559-junction Schutterwald gas network: every
/// component balances, and customers get their power.
#[test]
fn schutterwald_with_hydrogen() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/oracle");
    let case: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("schutterwald_gas.json")).unwrap()).unwrap();
    let mut net = Network::from_pandapipes_json(case["network"].as_str().unwrap()).unwrap();
    net.fluid = natural_gas();
    let h = natural_gas().calorific_value().unwrap().0 / natural_gas().normal_density();
    let mut drawn = 0.0;
    for x in &mut net.sinks {
        if let SinkDemand::MassFlow(m) = x.demand {
            drawn += m.0;
            x.demand = SinkDemand::Power(Watts(m.0 * h));
        }
    }
    let middle = net.pipes[net.pipes.len() / 2].from;
    net.add(Source::new(middle, kg_per_s(0.02 * drawn)).delivering(Fluid::hydrogen()));
    let start = std::time::Instant::now();
    let sol = net.solve().unwrap();
    let ms = start.elapsed().as_secs_f64() * 1e3;
    println!(
        "schutterwald with hydrogen: {ms:.1} ms, {} coupling iterations",
        sol.report().coupling_iterations
    );
    assert!(cfg!(debug_assertions) || ms < 100.0, "{ms:.1} ms");
    balances(&net, &sol);
    let reached = (0..net.junctions.len())
        .filter(|&j| sol.gas(JunctionId::from_index(j)).is_some_and(|g| g.fraction(Hydrogen) > 1e-3))
        .count();
    println!("hydrogen reaches {reached} junctions");
    assert!(reached > 10 && reached < net.junctions.len());
}

/// Random meshes with up to four gases, customers in power and mass, and heights up to 60 m.
/// Where pipes between very different gases stand almost still on a hill the coupling may not
/// settle: that is an error, and rare.
#[test]
fn random_meshes_converge_and_balance() {
    let mut state = 7_u64;
    // SplitMix64 (Steele, Lea & Flood 2014).
    let mut random = move || {
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((z ^ (z >> 31)) >> 11) as f64 / (1_u64 << 53) as f64
    };
    let gases = [
        Fluid::hydrogen(),
        Fluid::mixture("biomethane", &[(Methane, 0.97), (CarbonDioxide, 0.03)]),
        Fluid::mixture("propane-air", &[(Propane, 0.5), (Nitrogen, 0.5)]),
    ];
    let (mut most, mut failed) = (0, Vec::new());
    for case in 0..120 {
        let n = 4 + (random() * 40.0) as usize;
        let mut net = Network::with_fluid(natural_gas());
        let ids: Vec<_> =
            (0..n).map(|_| net.add(Junction { elevation: m(random() * 60.0), name: None })).collect();
        for i in 1..n {
            let to = ids[(random() * i as f64) as usize];
            net.add(Pipe::new(ids[i], to, m(20.0 + 500.0 * random()), mm(50.0 + 150.0 * random())));
        }
        for _ in 0..n / 3 {
            let (a, b) = ((random() * n as f64) as usize, (random() * n as f64) as usize);
            if a != b {
                net.add(Pipe::new(ids[a], ids[b], m(20.0 + 500.0 * random()), mm(50.0 + 150.0 * random())));
            }
        }
        net.add(Feed::gas(ids[0], bar(4.0)));
        net.add(Feed::gas(ids[n - 1], bar(4.0)).delivering(gases[1].clone()));
        for gas in &gases {
            let at = ids[(random() * n as f64) as usize];
            net.add(Source::new(at, kg_per_s(0.01 * random())).delivering(gas.clone()));
        }
        for j in &ids {
            net.add(if random() < 0.5 {
                Sink::with_power(*j, kw(1000.0 * random()))
            } else {
                Sink::new(*j, kg_per_s(0.02 * random()))
            });
        }
        match net.solve() {
            Ok(sol) => {
                balances(&net, &sol);
                most = most.max(sol.report().coupling_iterations);
            }
            Err(Error::NotConverged(e)) => failed.push(format!("{case}: {e:?}")),
            Err(e) => panic!("{case}: {e}"),
        }
    }
    println!("at most {most} coupling iterations");
    assert!(failed.len() <= 1, "{}: {}", failed.len(), failed.join("\n"));
}

/// An open valve up a hill, methane below and hydrogen joining at the top: without resistance
/// it holds the gas that flows up, as with a trace of resistance.
#[test]
fn an_ideal_valve_holds_the_gas_that_enters() {
    let top = |zeta: f64| {
        let mut net = Network::with_fluid(Fluid::methane());
        let low = net.junction();
        let high = net.add(Junction::at(m(100.0)));
        net.add(Feed::gas(low, bar(50.0)));
        let mut valve = Valve::new(low, high, mm(300.0));
        valve.loss_coefficient = zeta;
        net.add(valve);
        net.add(Source::new(high, kg_per_s(0.5)).delivering(Fluid::hydrogen()));
        net.add(Sink::new(high, kg_per_s(2.0)));
        net.solve().unwrap().pressure(high).unwrap().bar()
    };
    assert!((top(0.0) - top(1e-6)).abs() < 1e-6, "{} {}", top(0.0), top(1e-6));
}

/// A customer without demand needs no gas that burns.
#[test]
fn no_power_is_no_flow() {
    let mut net = Network::with_fluid(Fluid::mixture("nitrogen", &[(Nitrogen, 1.0)]));
    let [a, b] = net.junctions();
    net.add(Feed::gas(a, bar(1.0)));
    net.add(Pipe::new(a, b, m(100.0), mm(100.0)));
    let sink = net.add(Sink::with_power(b, kw(0.0)));
    assert_eq!(net.solve().unwrap().sink(sink).unwrap().mass_flow.0, 0.0);
}
