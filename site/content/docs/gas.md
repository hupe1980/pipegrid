+++
title = "Gas networks, natural gas and hydrogen blends"
description = "Calculate pressure drop and flow of natural gas, hydrogen and their blends up to 350 bar with the GERG-2008 equation of state, in Rust and Python."
weight = 28
+++

Give a gas analysis in mole fractions, or choose methane or hydrogen. The isothermal solver calculates junction
pressures, pipe pressure drops, velocities, mass flows and normal volume flows.
It handles loops, elevation and flow reversal.

## Rust

```rust
use pipegrid::prelude::*;
use pipegrid::Kind;

fn main() -> Result<(), Error> {
    let mut net = Network::with_fluid(Fluid::methane());
    net.ambient = celsius(8.0); // the ground temperature the gas flows at
    let [a, b, c] = net.junctions();
    net.add(Feed::gas(a, bar(0.05))); // a station holding 50 mbar
    net.add(Pipe::new(a, b, m(300.0), mm(100.0)));
    net.add(Pipe::new(b, c, m(200.0), mm(80.0)));
    net.add(Sink::new(b, kg_per_s(0.010)));
    net.add(Sink::new(c, kg_per_s(0.005)));

    let sol = net.solve()?;
    let p = sol.pressure(c).unwrap();
    assert!(p.bar() > 0.04 && p.bar() < 0.05);
    println!("{}", sol.table(Kind::Pipe).to_csv()); // mdot_kg_per_s, vdot_norm_m3_per_h, v_m_per_s, …
    Ok(())
}
```

## Python

```python
import pipegrid

net = pipegrid.Network(fluid="methane", ambient_c=8)
a, b, c = net.junctions(3)
net.feed(a, pressure_bar=0.05)
net.pipe(a, b, length_m=300, inner_diameter_mm=100)
net.pipe(b, c, length_m=200, inner_diameter_mm=80)
net.sink(b, mdot_kg_per_s=0.010)
net.sink(c, mdot_kg_per_s=0.005)
solution = net.solve()
print(solution.pipes["vdot_norm_m3_per_h"])
```

## What does 20 % hydrogen do to a pipeline?

Replace a fifth of the volume and compare at the same energy:

```python
import pipegrid


def pipeline(composition, energy_mw=3000):
    # Lower heating values, MJ/kg, and molar masses, g/mol.
    heating = {"methane": 50.0, "ethane": 47.5, "nitrogen": 0.0, "hydrogen": 120.0}
    molar = {"methane": 16.04, "ethane": 30.07, "nitrogen": 28.01, "hydrogen": 2.016}
    mass = sum(x * molar[c] for c, x in composition.items())
    mj_per_kg = sum(x * molar[c] * heating[c] for c, x in composition.items()) / mass
    net = pipegrid.Network(fluid={"composition": composition}, ambient_c=10)
    a, b = net.junctions(2)
    net.feed(a, pressure_bar=70)
    net.pipe(a, b, length_m=50_000, inner_diameter_mm=600)
    net.sink(b, mdot_kg_per_s=energy_mw / mj_per_kg)
    pipes = net.solve().pipes
    return round(float(pipes["dp_bar"][0]), 2), round(float(pipes["v_m_per_s"][0]), 2)


print(pipeline({"methane": 0.96, "ethane": 0.03, "nitrogen": 0.01}))  # (4.6, 3.82)
print(pipeline({"methane": 0.768, "ethane": 0.024, "nitrogen": 0.008, "hydrogen": 0.2}))  # (5.58, 4.83)
```

The pressure drop grows from 4.6 to 5.6 bar and the velocity by a quarter.

The components are methane, nitrogen, carbon_dioxide, ethane, propane, butane, isobutane,
pentane, isopentane, hexane, heptane, octane, hydrogen, oxygen, carbon_monoxide, water,
helium and argon. Fractions add up to 1 within 0.001 and are then scaled to 1. In Rust use
`Fluid::mixture("name", &[(Component::Methane, 0.8), (Component::Hydrogen, 0.2)])`.

Other gases are an object with `molar_mass_g_per_mol` and `viscosity_pa_s`: ideal, or with
`compressibility_linear_bar: [z0, slope]` for pandapipes' linear model. Feeds and sources
carry no temperature.

## The model

The flow is isothermal at the network's ground temperature, `ambient`: buried distribution
pipes bring the gas to the soil temperature over short distances. For isothermal steady
flow the momentum balance of a pipe integrates to

p₁² − p₂² = (λ·L/D + ζ) · ṁ|ṁ| · Z·R·T / (M·A²)

with absolute pressures, the friction factor λ as for liquids, the compressibility factor Z
at the pipe's mean pressure p_m = ⅔·(p₁ + p₂ − p₁p₂/(p₁ + p₂)) (Osiadacz 1987, ch. 2;
Menon 2005, ch. 2). It has the form of the liquid law in the squared pressure, so the solver
is the same: the global gradient algorithm on p², with a fixed-point loop that updates Z and
the mean pressures until the pressures are within the tolerance (1 mPa by default).
Elevation adds the weight of the gas column, 2·p_m·ρ_m·g·Δz.

Gauge pressures refer to the atmosphere at each junction's height above sea level (ISO 2533
standard atmosphere). Natural gas is lighter than air, so without flow its gauge pressure
rises with height, by about 0.05 mbar per metre.

### Compressibility and viscosity

| Gas | Compressibility factor Z | Range |
|---|---|---|
| `Fluid::mixture(…)`, `methane()`, `hydrogen()` | GERG-2008 equation of state (ISO 20765-2) | to 350 bar absolute |
| `Fluid::ideal_gas(…)` | Z = 1 | |
| `Fluid::linear_gas(…)` | Z = z₀ + k·p, pandapipes' and STANET's model | Z > 0 |

GERG-2008 is the reference equation for natural gas. Its authors state an uncertainty of
0.1 % in density up to 350 bar, including mixtures rich in hydrogen (Kunz et al. 2007,
§7.13). The viscosity combines the pure gases (Wilke 1950) with a density term (Jossi, Stiel &
Thodos 1962). [Verification](@/docs/verification.md#gas-properties) lists the deviations
from NIST data.

### Results

| Table | Columns |
|---|---|
| junctions | `p_bar` (gauge), `t_c` (the ground temperature) |
| pipes | `mdot_kg_per_s`, `vdot_norm_m3_per_h` (0 °C, 1.01325 bar), `v_m_per_s` (at the mean density), `dp_bar`, `reynolds`, `friction_factor` |
| valves | `mdot_kg_per_s`, `dp_bar` |
| feeds, sinks, sources | `mdot_kg_per_s`, `vdot_norm_m3_per_h` |

### Errors

- A pressure at or below vacuum: an error naming the junction (the network cannot carry the
  offtake at that feed pressure).
- A mixture above 350 bar absolute, a gas that would condense, a ground temperature outside
  −20 °C to 50 °C: errors that say so. The dew point is not computed, so check rich gases for
  liquids yourself.
- Plants, consumers, pumps, pipe heat loss, and feed or source temperatures in a gas network
  are problems, reported all at once with every other problem of the network.

## pandapipes gas networks

A pandapipes gas file loads with its own fluid model (see
[From pandapipes](@/docs/pandapipes.md)). On pandapipes' ten gas examples without a
compressor and on the 2,559-junction Schutterwald gas network, pipegrid's pressures agree
with pandapipes within 0.12 mbar, and are no further from STANET's reference values than
pandapipes'. The two examples with a pump are refused: compressors are not modelled. See
[Verification](@/docs/verification.md).

Schutterwald gas solves in 4 ms, against 16 ms for pandapipes.

## Not modelled

Compressors, pressure regulators and check valves; non-isothermal flow; gas quality tracking
(one composition per network); dew points. See [Model limits](@/docs/scope.md).

## Sources

- Osiadacz, A.J. (1987), *Simulation and Analysis of Gas Networks*, Spon, ch. 2.
- Menon, E.S. (2005), *Gas Pipeline Hydraulics*, CRC Press, ch. 2.
- Kunz, O. & Wagner, W. (2012), "The GERG-2008 wide-range equation of state for natural gases
  and other mixtures", J. Chem. Eng. Data 57(11):3032–3091.
- Kunz, O., Klimeck, R., Wagner, W. & Jaeschke, M. (2007), *The GERG-2004 Wide-Range Equation
  of State for Natural Gases and Other Mixtures*, [GERG TM15](https://www.gerg.eu/wp-content/uploads/2019/10/TM15.pdf).
- Lemmon, E.W., McLinden, M.O. & Friend, D.G., "Thermophysical Properties of Fluid Systems",
  NIST Chemistry WebBook, NIST Standard Reference Database 69.
- ISO 2533:1975, Standard Atmosphere.
