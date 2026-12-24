//! Compressibility factors by the aga8 crate for `tests/data/gerg.csv`: every component, every
//! pair, and gases as they are distributed, at given temperature and molar density.

use aga8::composition::Composition;
use aga8::gerg2008::Gerg2008;

const NAMES: [&str; 18] = [
    "methane",
    "nitrogen",
    "carbon_dioxide",
    "ethane",
    "propane",
    "butane",
    "isobutane",
    "pentane",
    "isopentane",
    "hexane",
    "heptane",
    "octane",
    "hydrogen",
    "oxygen",
    "carbon_monoxide",
    "water",
    "helium",
    "argon",
];

/// Natural gases of ISO 12213-2:2006, annex C (gas 1, 3 and 6, rounded), and blends.
const GASES: [&[(usize, f64)]; 6] = [
    &[
        (0, 0.965),
        (1, 0.003),
        (2, 0.006),
        (3, 0.018),
        (4, 0.0045),
        (5, 0.001),
        (6, 0.001),
        (7, 0.0003),
        (8, 0.0005),
        (9, 0.0007),
    ],
    &[
        (0, 0.859),
        (1, 0.01),
        (2, 0.015),
        (3, 0.085),
        (4, 0.023),
        (5, 0.0035),
        (6, 0.0035),
        (7, 0.0005),
        (8, 0.0005),
    ],
    &[(0, 0.813), (1, 0.143), (2, 0.01), (3, 0.028), (4, 0.004), (5, 0.001), (6, 0.001)],
    &[(0, 0.76), (1, 0.01), (3, 0.03), (12, 0.2)],
    &[(0, 0.49), (3, 0.01), (12, 0.5)],
    &[(2, 0.02), (12, 0.97), (13, 0.005), (15, 0.005)],
];

fn composition(parts: &[(usize, f64)]) -> Composition {
    let x = |i: usize| parts.iter().filter(|p| p.0 == i).map(|p| p.1).sum();
    Composition {
        methane: x(0),
        nitrogen: x(1),
        carbon_dioxide: x(2),
        ethane: x(3),
        propane: x(4),
        n_butane: x(5),
        isobutane: x(6),
        n_pentane: x(7),
        isopentane: x(8),
        hexane: x(9),
        heptane: x(10),
        octane: x(11),
        hydrogen: x(12),
        oxygen: x(13),
        carbon_monoxide: x(14),
        water: x(15),
        helium: x(16),
        argon: x(17),
        ..Default::default()
    }
}

fn row(parts: &[(usize, f64)], t: f64, density: f64) {
    let mut g = Gerg2008::new();
    assert!(g.set_composition(&composition(parts)).is_ok(), "{parts:?}");
    (g.t, g.d) = (t, density);
    g.pressure();
    let names: Vec<_> = parts.iter().map(|(i, x)| format!("{}:{x}", NAMES[*i])).collect();
    println!("{},{t},{density},{:.12}", names.join(" "), g.z);
}

/// The check value of NIST's reference program for its 21-component gas (AGA 8 repository,
/// GERG2008.FOR: 400 K, 50 MPa).
fn check() {
    let mut g = Gerg2008::new();
    let gas = Composition {
        methane: 0.77824,
        nitrogen: 0.02,
        carbon_dioxide: 0.06,
        ethane: 0.08,
        propane: 0.03,
        isobutane: 0.0015,
        n_butane: 0.003,
        isopentane: 0.0005,
        n_pentane: 0.00165,
        hexane: 0.00215,
        heptane: 0.00088,
        octane: 0.00024,
        nonane: 0.00015,
        decane: 0.00009,
        hydrogen: 0.004,
        oxygen: 0.005,
        carbon_monoxide: 0.002,
        water: 0.0001,
        hydrogen_sulfide: 0.0025,
        helium: 0.007,
        argon: 0.001,
    };
    assert!(g.set_composition(&gas).is_ok());
    (g.t, g.d) = (400.0, 12.79828626082062);
    g.pressure();
    assert!((g.z - 1.174690666383717).abs() < 1e-10, "{}", g.z);
}

fn main() {
    check();
    println!("composition,t_k,density_mol_per_l,z");
    for i in 0..18 {
        for (t, d) in [(253.15, 0.05), (283.15, 1.0), (323.15, 12.0)] {
            row(&[(i, 1.0)], t, d);
        }
        for j in i + 1..18 {
            row(&[(i, 0.3), (j, 0.7)], 283.15, 5.0);
        }
    }
    for gas in GASES {
        for t in [253.15, 283.15, 323.15] {
            for d in [0.05, 1.0, 4.0, 9.0] {
                row(gas, t, d);
            }
        }
    }
}
