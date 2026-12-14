//! The same bits on every platform: solves that reach every elementary function the crate uses
//! give stored digests, natively and in WebAssembly (`just wasm`). A changed digest after a
//! change of method is expected; update it from the message. A digest that differs between two
//! platforms is a bug.

use pipegrid::prelude::*;
use pipegrid::{Batch, Kind, SupplySearch};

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
        for c in s.table(kind).columns {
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
    check("schutterwald heat", &values(&net.solve().unwrap()), 0x1623_632e_b6f8_3ea7);
}

/// The Schutterwald gas network: real-gas compressibility (powers), the atmosphere by height.
#[test]
fn gas_network() {
    let net = pandapipes(include_str!("data/oracle/schutterwald_gas.json"));
    check("schutterwald gas", &values(&net.solve().unwrap()), 0xed45_8406_5306_a7c1);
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
    check("supply search", &supply, 0x7f68_14e2_ea98_3a75);
}
