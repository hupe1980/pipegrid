//! The same bits on every platform: solves that reach every elementary function the crate uses
//! give stored digests, natively and in WebAssembly (`just wasm`). A changed digest after a
//! change of method is expected; update it from the message. A digest that differs between two
//! platforms is a bug.

use pipegrid::prelude::*;
use pipegrid::{Batch, Component, Kind, SupplySearch};

/// FNV-1a over the bits of every value (Fowler, Noll & Vo 1991).
fn digest(values: impl IntoIterator<Item = f64>) -> u64 {
    values
        .into_iter()
        .flat_map(f64::to_le_bytes)
        .fold(0xcbf2_9ce4_8422_2325, |h, b| (h ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01b3))
}

fn check(name: &str, values: &[f64], expected: u64) {
    let found = digest(values.iter().copied());
    assert_eq!(
        found,
        expected,
        "{name}: digest {found:#018x}; first values {:?}",
        &values[..values.len().min(4)]
    );
}

fn pandapipes(file: &str) -> Network {
    let v: serde_json::Value = serde_json::from_str(file).unwrap();
    Network::from_pandapipes_json(v["network"].as_str().unwrap()).unwrap()
}

/// Every junction's pressure and temperature and every pipe's flow.
fn values(s: &Solution) -> Vec<f64> {
    let mut out = Vec::new();
    for kind in [Kind::Junction, Kind::Pipe] {
        // The quality of a gas has a digest of its own.
        let quality =
            ["hydrogen_fraction", "relative_density", "calorific_value_kwh_per_m3", "wobbe_index_kwh_per_m3"];
        for c in s.table(kind).columns.into_iter().filter(|c| !quality.contains(&c.name)) {
            if let pipegrid::Values::F64(v) = c.values {
                out.extend(v);
            }
        }
    }
    out
}

/// The Schutterwald heat network: exponential heat losses, water properties with powers,
/// Colebrook's logarithms, the sparse LU on 488 junctions.
#[test]
fn heat_network() {
    let net = pandapipes(include_str!("data/oracle/schutterwald_heat_stanet.json"));
    check("schutterwald heat", &values(&net.solve().unwrap()), 0x5f88_0fbd_c241_8e57);
}

/// The Schutterwald gas network: a linear K number, the atmosphere by height.
#[test]
fn gas_network() {
    let net = pandapipes(include_str!("data/oracle/schutterwald_gas.json"));
    check("schutterwald gas", &values(&net.solve().unwrap()), 0xf77b_60e2_a601_9329);
}

/// Natural gas with hydrogen at 70 bar: the GERG equation's powers, exponentials and root.
#[test]
fn gas_mixture() {
    let parts = [
        (Component::Methane, 0.76),
        (Component::Ethane, 0.03),
        (Component::Nitrogen, 0.01),
        (Component::Hydrogen, 0.2),
    ];
    let mut net = Network::with_fluid(Fluid::mixture("blend", &parts));
    let [a, b] = net.junctions();
    net.add(Feed::gas(a, bar(70.0)));
    net.add(Pipe::new(a, b, m(2000.0), mm(100.0)));
    net.add(Sink::new(b, kg_per_s(2.5)));
    check("gas mixture", &values(&net.solve().unwrap()), 0x215b_3d8a_e5f6_1427);
}

/// Hydrogen met halfway in a loop: the mixing system, calorific values by mole.
#[test]
fn gas_quality() {
    let parts = [(Component::Methane, 0.95), (Component::Ethane, 0.04), (Component::Nitrogen, 0.01)];
    let mut net = Network::with_fluid(Fluid::mixture("natural gas", &parts));
    let [a, b, c] = net.junctions();
    net.add(Feed::gas(a, bar(0.8)));
    net.add(Source::new(b, kg_per_s(0.002)).delivering(Fluid::hydrogen()));
    for (x, y) in [(a, b), (b, c), (c, a)] {
        net.add(Pipe::new(x, y, m(500.0), mm(80.0)));
    }
    net.add(Sink::with_power(c, kw(1500.0)));
    let sol = net.solve().unwrap();
    let mut all = values(&sol);
    for j in [a, b, c] {
        let gas = sol.gas(j).unwrap();
        all.extend([gas.fraction(Component::Hydrogen), gas.wobbe_index().unwrap().0]);
    }
    check("gas quality", &all, 0x4ed4_3875_ebb9_7f7b);
}

/// A day of the lowest supply temperature on the Schutterwald heat network, every consumer
/// needing 60 °C: warm starts, the search's arithmetic.
#[test]
fn supply_search() {
    let mut net = pandapipes(include_str!("data/oracle/schutterwald_heat_stanet.json"));
    for c in &mut net.consumers {
        c.min_supply = Some(celsius(60.0));
    }
    let ids: Vec<usize> = (0..net.consumers.len()).collect();
    let design: Vec<f64> = net.consumers.iter().map(|c| c.demand.0 / 1e3).collect();
    let demand: Vec<f64> =
        (0..24).flat_map(|h| design.iter().map(move |d| d * (0.4 + 0.025 * f64::from(h)))).collect();
    let batch = Batch::new(24).set(Kind::Consumer, "heat_kw", &ids, demand);
    let curve = net
        .lowest_supply(&batch, &SupplySearch::new(celsius(55.0), celsius(95.0)), &Options::default())
        .unwrap();
    let supply: Vec<f64> = (0..24).map(|k| curve.supply(k).unwrap().0).collect();
    check("supply search", &supply, 0x5758_1c0e_aff3_7475);
}

/// Six hours of transport delays in the Schutterwald heat network after a colder plant and a
/// change of flow: parcels split, merge and cool.
#[test]
fn transport_delays() {
    let net = pandapipes(include_str!("data/oracle/schutterwald_heat_stanet.json"));
    let factors = (0..24).map(|k| 1.0 - 0.02 * f64::from(k)).collect();
    let supply = (0..24).map(|k| if k < 4 { 85.0 } else { 75.0 }).collect();
    let batch = Batch::new(24)
        .broadcast(Kind::Plant, "supply_c", &[0], supply)
        .broadcast(Kind::Consumer, "heat_factor", &(0..net.consumers.len()).collect::<Vec<_>>(), factors)
        .time_step(std::time::Duration::from_secs(900));
    let run = net.solve_batch(&batch, &Options::default()).unwrap();
    check("transport delays", &values(&run.solution(23).unwrap()), 0x6a4c_262f_7db5_bc2a);
}

#[test]
fn projected_service_and_replay() {
    let mut net = Network::new();
    let [s, a, b, r] = net.junctions();
    net.add(Plant::with_lift(r, s, bar(6.), bar(3.), celsius(50.)));
    net.add(Pipe::new(s, a, m(1000.), mm(80.)).heat_loss(w_per_mk(1.)).ambient(celsius(80.)));
    net.add(Pipe::new(b, r, m(1000.), mm(80.)));
    net.add(Consumer::with_temperature_drop(a, b, kw(25.), k(25.)).min_supply(celsius(60.)));
    let batch = Batch::new(1);
    let options = Options::default();
    let curve = net.lowest_supply(&batch, &SupplySearch::new(celsius(50.), celsius(55.)), &options).unwrap();
    assert_eq!(curve.supply(0), Some(celsius(50.)));
    let report = net.check_service(&batch, &options).unwrap();
    let w = report.hours[0].as_ref().unwrap().temperature.worst.unwrap();
    let projected = batch.columns(&[(Kind::Consumer, "t_in_c")]).max_output_bytes(8);
    let results = net.solve_batch(&projected, &options).unwrap();
    let inlet = results.table(Kind::Consumer).unwrap().get("t_in_c", 0, 0).unwrap();
    assert_eq!(inlet.to_bits(), w.actual.celsius().to_bits());
    check("service", &[inlet, w.margin.0], 0xb542_d7f8_99c1_47fc);
}

#[test]
fn independent_gas_replay() {
    let net = pandapipes(include_str!("data/oracle/schutterwald_gas.json"));
    let options = Options::default();
    let cases = Batch::new(2).independent().columns(&[(Kind::Junction, "p_bar")]);
    let batch = net.solve_batch(&cases, &options).unwrap();
    let standalone = net.solve().unwrap();
    assert!(
        values(&batch.solution(1).unwrap())
            .into_iter()
            .map(f64::to_bits)
            .eq(values(&standalone).into_iter().map(f64::to_bits))
    );
    let p = batch.table(Kind::Junction).unwrap().column("p_bar").unwrap();
    let (a, b) = p.split_at(p.len() / 2);
    assert!(a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits()));
}

/// Enthalpy fluxes almost cancel across the Schutterwald water network.
#[test]
fn open_boundary_heat() {
    let net = pandapipes(include_str!("data/oracle/schutterwald_water.json"));
    let sol = net.solve().unwrap();
    let summary = sol.summary();
    let flux = summary.boundary_heat.unwrap().0;
    let residual = summary.heat_residual().unwrap().0;
    assert!(residual.abs() < 1e-6);
    check("open boundary heat", &[flux, residual], 0x8d9a_ebb6_f4fb_c401);
}

/// A day of EPANET's third example: Hazen–Williams powers, pump curves, tanks and controls.
#[test]
fn water_network() {
    let inp = pipegrid::epanet::Inp::parse(include_str!("data/epanet/Net3.inp")).unwrap();
    let run = inp.simulate().unwrap();
    let mut all = run.nodes.column("head_m").unwrap().to_vec();
    all.extend(run.links.column("flow_l_per_s").unwrap());
    check("water", &all, 0xbf5e_0f19_7577_fc74);
}
