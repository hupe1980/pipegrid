+++
title = "Gas networks"
description = "Steady-state pressures and flows of natural-gas, methane and hydrogen distribution networks: real-gas compressibility checked against NIST, the pandapipes gas examples, Rust and Python."
weight = 27
+++

The same core that solves heat networks solves gas distribution networks: junctions,
pipes, valves, feeds (the stations that hold the pressure), and offtakes as sinks and
sources. Choose methane, hydrogen or a gas of your own, and get the pressure at every
junction and the mass flow, normal volume flow, velocity and pressure drop of every pipe.
Flow direction is a result; meshes, elevation and batches work as for heat networks.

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

In pipegrid JSON the fluid is `"methane"`, `"hydrogen"`, or an object:
`{"molar_mass_g_per_mol": 18.1, "viscosity_pa_s": 1.08e-5}` is an ideal gas; add
`critical_temperature_k`, `critical_pressure_bar` and `acentric_factor` for a real gas, or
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

### Compressibility

| Gas | Z | Against NIST, 1–31 bar, 0–30 °C |
|---|---|---|
| `Fluid::methane()` | virial equation, Abbott's correlation; T_c 190.564 K, p_c 45.992 bar, ω 0.01142 | within 0.1 % |
| `Fluid::hydrogen()` | the same with the quantum-corrected critical constants of Gunn, Chueh & Prausnitz (1966) | within 0.4 % |
| `Fluid::real_gas(…)` | virial equation from your critical constants (for a natural gas: pseudo-critical, mole-fraction weighted) | |
| `Fluid::ideal_gas(…)` | Z = 1 | |
| `Fluid::linear_gas(…)` | Z = z₀ + k·p, pandapipes' and STANET's model | |

The virial equation, Z = 1 + B(T)·p/(R·T) with B·p_c/(R·T_c) = B⁰ + ω·B¹ (Smith, Van Ness &
Abbott 2005, §3.7), is the accurate choice at distribution pressures; a solve with a virial
gas above 30 bar absolute is an error, never an extrapolation. The test suite checks it
against the NIST reference equations (Lemmon, McLinden & Friend, NIST Chemistry WebBook) at
42 points. The built-in viscosities follow NIST at 1 bar: 10.75 µPa·s for methane and
8.69 µPa·s for hydrogen at 15 °C, with their temperature dependence.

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
- A virial gas above 30 bar absolute, a ground temperature outside −20 °C to 50 °C, a
  compressibility factor that would fall to zero: errors that say so.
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

Compressors, pressure regulators and check valves; non-isothermal flow; the natural-gas
standards GERG-2008 and SGERG-88. These are transmission-network features; see
[Scope](@/docs/scope.md).

## Sources

- Osiadacz, A.J. (1987), *Simulation and Analysis of Gas Networks*, Spon, ch. 2.
- Menon, E.S. (2005), *Gas Pipeline Hydraulics*, CRC Press, ch. 2.
- Smith, J.M., Van Ness, H.C. & Abbott, M.M. (2005), *Introduction to Chemical Engineering
  Thermodynamics*, 7th ed., McGraw-Hill, §3.7.
- Gunn, R.D., Chueh, P.L. & Prausnitz, J.M. (1966), "Prediction of thermodynamic properties
  of dense gas mixtures containing one or more of the quantum gases", AIChE Journal
  12(5):937–941.
- Lemmon, E.W., McLinden, M.O. & Friend, D.G., "Thermophysical Properties of Fluid Systems",
  NIST Chemistry WebBook, NIST Standard Reference Database 69.
- ISO 2533:1975, Standard Atmosphere.
