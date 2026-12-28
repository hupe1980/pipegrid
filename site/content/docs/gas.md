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

Customers need energy, so give the sink its power. A blend carries less energy per cubic metre
and has to flow faster:

```python
import pipegrid


def pipeline(composition):
    net = pipegrid.Network(fluid={"composition": composition}, ambient_c=10)
    a, b = net.junctions(2)
    net.feed(a, pressure_bar=70)
    net.pipe(a, b, length_m=50_000, inner_diameter_mm=600)
    net.sink(b, power_kw=3_300_000)
    pipes = net.solve().pipes
    return round(float(pipes["dp_bar"][0]), 2), round(float(pipes["v_m_per_s"][0]), 2)


print(pipeline({"methane": 0.96, "ethane": 0.03, "nitrogen": 0.01}))  # (4.52, 3.79)
print(pipeline({"methane": 0.768, "ethane": 0.024, "nitrogen": 0.008, "hydrogen": 0.2}))  # (5.43, 4.76)
```

The pressure drop grows from 4.5 to 5.4 bar and the velocity by a quarter.

## Where does injected hydrogen go?

Give a feed or source a `fluid` of its own. Gases mix where they meet, and each pipe has the
density and viscosity of the gas in it:

```python
net = pipegrid.Network(fluid={"composition": {"methane": 0.96, "ethane": 0.03, "nitrogen": 0.01}})
station, plant, town = net.junctions(3)
net.feed(station, pressure_bar=0.8)
net.source(plant, mdot_kg_per_s=0.002, fluid="hydrogen")
net.pipe(station, plant, length_m=800, inner_diameter_mm=150)
net.pipe(plant, town, length_m=500, inner_diameter_mm=100)
net.sink(town, power_kw=2000)
solution = net.solve()
print(solution.junctions["hydrogen_fraction"].round(3))  # [0.    0.343 0.343]
print(solution.junctions["wobbe_index_kwh_per_m3"].round(2))  # [14.79 13.54 13.54]
print(solution.gas(town))  # mole fractions: {'methane': 0.631, …}
```

In Rust use `Source::new(plant, kg_per_s(0.002)).delivering(Fluid::hydrogen())`,
`Sink::with_power(town, kw(2000.0))` and `solution.gas(town)`, whose mixture is a `Fluid`.
Both gases need a composition, and up to 64 different ones may enter a network. Profiles vary a
source's `mdot_kg_per_s` and a sink's `power_kw` [over a year](@/docs/time-series.md).

This is a steady state: the mixture that settles when injection and demand stay as they are.
It does not follow a gas through the network hour by hour, so it is no basis for billing. A
network with gases of very different density on a hill can have more than one steady state, or
none the solver finds, which is an error.

The components are methane, nitrogen, carbon_dioxide, ethane, propane, butane, isobutane,
pentane, isopentane, hexane, heptane, octane, hydrogen, oxygen, carbon_monoxide, water,
helium and argon. Fractions add up to 1 within 0.001 and are then scaled to 1. In Rust use
`Fluid::mixture("name", &[(Component::Methane, 0.8), (Component::Hydrogen, 0.2)])`.

A gas without an analysis is an object with `normal_density_kg_per_m3` (at 0 °C and
1.01325 bar) and `viscosity_pa_s`: ideal, or with a K number linear in the absolute pressure,
`k_number_linear_bar: [k0, slope]`, as STANET uses it. Feeds and sources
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
| `Fluid::linear_gas(…)` | K = Z/Zₙ = k₀ + k·p with the normal density, STANET's model | K > 0 |

GERG-2008 is the reference equation for natural gas. Its authors state an uncertainty of
0.1 % in density up to 350 bar, including mixtures rich in hydrogen (Kunz et al. 2007,
§7.13). The viscosity combines the pure gases (Wilke 1950) with a density term (Jossi, Stiel &
Thodos 1962). [Verification](@/docs/verification.md#gas-properties) lists the deviations
from NIST data.

### Mixtures and calorific value

A junction holds the mass-weighted mixture of what flows into it, a linear system solved with
the flows. Where nothing flows, the gas is the mean of its neighbours'. The gases have settled when no
flow of any of them changes by more than 10⁻⁹ of the largest flow.

Calorific values are superior ones (water condensed) by ISO 6976:2016: combustion at 25 °C,
volume at 0 °C and 1.01325 bar, with the normal density of GERG-2008. The Wobbe index is the
calorific value over the root of the density relative to air.

### Results

| Table | Columns |
|---|---|
| junctions | `p_bar` (gauge), `t_c` (the ground temperature), `hydrogen_fraction` (mole), `calorific_value_kwh_per_m3`, `wobbe_index_kwh_per_m3`, `relative_density` |
| pipes | `mdot_kg_per_s`, `vdot_norm_m3_per_h` (0 °C, 1.01325 bar), `v_m_per_s` (at the mean density), `dp_bar`, `reynolds`, `friction_factor` |
| valves | `mdot_kg_per_s`, `dp_bar` |
| feeds, sinks, sources | `mdot_kg_per_s`, `vdot_norm_m3_per_h`, `power_kw` (superior) |

A gas without an analysis has `NaN` in the columns that need one.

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
[Import pandapipes networks](@/docs/pandapipes.md)). On pandapipes' ten gas examples without a
compressor and on the 2,559-junction Schutterwald gas network, pipegrid's pressures agree
with pandapipes within 0.12 mbar, and are no further from STANET's reference values than
pandapipes'. The two examples with a pump are refused: compressors are not modelled. See
[Verification](@/docs/verification.md).

## Not modelled

Compressors, pressure regulators and check valves; non-isothermal flow; the travel time of gases;
dew points. See [Scope](@/docs/scope.md).

## Sources

- Osiadacz, A.J. (1987), *Simulation and Analysis of Gas Networks*, Spon, ch. 2.
- Menon, E.S. (2005), *Gas Pipeline Hydraulics*, CRC Press, ch. 2.
- Kunz, O. & Wagner, W. (2012), "The GERG-2008 wide-range equation of state for natural gases
  and other mixtures", J. Chem. Eng. Data 57(11):3032–3091.
- Kunz, O., Klimeck, R., Wagner, W. & Jaeschke, M. (2007), *The GERG-2004 Wide-Range Equation
  of State for Natural Gases and Other Mixtures*, [GERG TM15](https://www.gerg.eu/wp-content/uploads/2019/10/TM15.pdf).
- Lemmon, E.W., McLinden, M.O. & Friend, D.G., "Thermophysical Properties of Fluid Systems",
  NIST Chemistry WebBook, NIST Standard Reference Database 69.
- ISO 6976:2016, Natural gas: Calculation of calorific values, density, relative density and
  Wobbe indices from composition.
- Kazi, S.R. et al. (2022), "Modeling and optimization of steady flow of natural gas and
  hydrogen mixtures in pipeline networks", [arXiv:2212.00961](https://arxiv.org/abs/2212.00961).
- ISO 2533:1975, Standard Atmosphere.
