+++
title = "Verification and benchmarks"
description = "How pipegrid compares with analytic solutions, EPANET, pandapipes, OpenModelica, STANET, DESTEST, NIST and GERG-2008, with timings."
weight = 40
+++

Run `just ci` for correctness, `just speed` for release timings and `just speed-pandapipes`
for external comparison. The stored oracle cases also check mass balance at each junction
and [heat balance](@/docs/methods.md#how-do-i-check-the-heat-balance) for liquid networks.
The residual allowance is 10⁻⁸ times the sum of absolute plant and net boundary
heat rates, with a floor of 1 µW for open networks and 0.01 µW for closed circuits.

## Analytic cases

Analytic tests cover Hagen–Poiseuille flow, the Colebrook equation,
a hydraulically smooth pipe, a minor loss, reverse flow, a laminar parallel split, the
exponential temperature decay along a pipe, hydrostatics, ideal valves with elevation and in
a loop, and the energy balance of a heat ring (plant heat equals consumer heat plus losses
to 10⁻⁹). For gas: the isothermal pipe law p₁² − p₂² for an ideal gas, methane and hydrogen
to 10⁻⁶, and the gas column at rest.

## Independent heat network comparison

After `just python`, run `just destest-offline` to check all 50 supply and return
junctions against a direct calculation. The check applies [exponential cooling](https://www.mdpi.com/1996-1073/12/7/1215)
along each branch and mixes returns by the number of homes served.
The 0.000001 K tolerance measures numerical agreement for identical inputs.

For an external comparison, `just destest` downloads and verifies the SHA-256 hashes of
six [pinned submissions](https://github.com/ibpsa/project1-destest/tree/ac1488189439b341df09dbfa13b47d1ef73e6650/Networks/CE_1/Results)
and prints pipegrid’s values followed by signed differences in CSV. Network_0 is
the [steady-state exercise](https://publications.ibpsa.org/conference/paper/?id=bs2023_1592).

The [case description](https://docs.google.com/document/d/1DJnhsGFzkdIKSy9IZ3BrnCXD3Ko-4JHfkC39-XdT9r8/edit)
specifies 16 loads of 19.3473 kW, a 30 K drop and constant water properties.
We use table 6 dimensions, concentric pipe and insulation conduction to 10 °C,
and 70 °C supply. Those inputs imply 555.425 kg/h per home. Submitted flows
differ. The script checks pressure symmetry, total flow and heat balance, then
compares the final sample in each file. Segment heat loss is excluded because
the headers disagree about endpoints.

| Quantity | pipegrid | Range across submissions |
|---|---:|---:|
| Supply flow at i (kg/h) | 8886.8 | 8847.9–8870.4 |
| Supply pressure drop i to e (Pa) | 23599.8 | 22385.4–25398.6 |
| Supply temperature at building 1 (°C) | 69.454 | 69.431–69.480 |
| Source heat (kW) | 314.923 | 308.203–314.334 |

The spread includes differences in model assumptions. Agreement between simulations
cannot establish accuracy against field measurements.

## EPANET

EPANET 2.3.5 calculates each file over 24 hours, and CI repeats its run. The suite fails when any node or link
at any report time is further away than the tolerance.

| Network | Covers | Largest deviation | Tolerance |
|---|---|---|---|
| Net1, Net2, Net3 (EPANET's examples) | Hazen-Williams, tanks, pumps, controls, patterns | 0.6 mm, 0.03 L/s | 2 mm, 0.05 L/s |
| Pumps and valves | check valves, pump curves, constant power, speeds | 2.7 mm, 0.003 L/s | 5 mm, 0.01 L/s |
| Pressure-reducing valves | throttling, open, closed, settings changed by controls | 0.3 mm, 0.002 L/s | 1 mm, 0.005 L/s |
| Pressure-reducing valves set in psi | throttling, open, closed | 20 mm, 0.03 L/s | 25 mm, 0.05 L/s |
| Control valves | FCV, PSV, PBV, GPV and PCV throttling, open and closed; settings changed by controls | 1.0 mm, 0.002 L/s | 2 mm, 0.01 L/s |
| Rules | time, clock, level, pressure and flow; ELSE, priorities | 0.05 mm, 0.0001 L/s | 2 mm, 0.01 L/s |
| Outlets | emitters, pressure-driven demand | 0.09 mm, 0.0001 L/s | 2 mm, 0.01 L/s |
| Leakage | fixed and growing leak areas, closed pipe, ground above the water level, reduced pressure at night | 6.1 mm, 0.012 L/s | 10 mm, 0.015 L/s |
| Pumping energy | efficiency curves, speeds, prices, tariffs, demand charge | 0.2 mm; hours, kWh, peak kW and cost 0.05 % | 2 mm, 0.01 L/s, 0.1 % |
| Tanks | full, empty, overflow, pressure control | 1.1 mm, 0.007 L/s | 2 mm, 0.02 L/s |
| Darcy-Weisbach | | 23 mm, 0.19 L/s | 30 mm, 0.25 L/s |
| Chezy-Manning | | 39 mm, 0.19 L/s | 50 mm, 0.25 L/s |

Valves and outlets are also checked without EPANET. On 2,600 random meshes with every kind of valve,
emitters and pressure-driven demand, each valve holds its pressure or flow, stands open or is closed
as the pressures beside it demand, and each outlet gives what its pressure calls for. Of 10,000 such
meshes, 4 ended in an error for lack of convergence.

Darcy-Weisbach and Chezy-Manning differ by choice: pipegrid solves the Colebrook-White equation, EPANET
approximates it by Swamee and Jain's formula, and EPANET rounds Manning's constant, which makes its
friction 0.6 % smaller.

Pressures in psi, kPa and bar differ by choice too: pipegrid converts them exactly, EPANET takes
1 psi as 1/0.4333 ft of water, 0.05 % too much. A valve set to 55 psi or 400 kPa holds 20 mm more
there. With the same conversion the network in psi agrees within 0.1 mm and 0.001 L/s. Settings in
metres are not affected.

The premises of a rule with `<`, `>` and `=` have a margin of 0.001 in the file's unit, as in EPANET;
`<=` and `>=` are exact, where EPANET misses an equal value
([pull request 979](https://github.com/OpenWaterAnalytics/EPANET/pull/979)). Where a level passes the value just at a rule step, a rule can act one step
earlier or later than in EPANET.

Leakage and energy differ by rounded constants: EPANET takes 32.2 ft/s² for gravity, which lets 0.04 % more
water out of a leak. With that value the heads agree within 0.1 mm. Its power is 0.044 % lower.

Four results of EPANET 2.3.5 are not reproduced. It applies the price of the demand charge twice,
which shows at any price but 1. In files with US units it takes the growth of a leak area per metre of
head, where its documentation says per foot. In a file with metric units, a pump of constant
power delivers 1.341 times its kW, the ratio of kW to horsepower; the comparison corrects for
it. A tank can go on emptying or filling for one step after it is empty or full
([issue 936](https://github.com/OpenWaterAnalytics/EPANET/issues/936)); the tank networks use
steps of 10 seconds, which bounds it.

## Transport delays

| Reference | Quantity | Largest deviation | Mean |
|---|---|---:|---:|
| Analytic: a front in a pipe with heat loss | arrival and temperature | rounding | |
| pandapipes' transient solver, branched network with a plant | junction temperatures, extrapolated to fine resolution | 0.17 K | 0.007 K |
| DESTEST Network_1, one week with 16 varying loads | supply, return and building temperatures | 0.59 K | 0.05 K |

pandapipes divides pipes into sections, so its fronts spread. The test refines its sections
and time step three times: the largest difference from pipegrid falls from 0.72 to 0.50 to
0.34 K and extrapolates to 0.17 K. The suite allows 0.23 K, twice the estimated error of the
reference. The DESTEST comparison (`just destest-dynamic`) uses the published plug-flow
submission.

## Calibration

A test hides three errors in an invented town (heat loss × 1.45, roughness × 3, one
demand × 0.8), adds noise to four sensors and fits the factors: 1.449 ± 0.004, 3.01 ± 0.03
and 0.800 ± 0.002. On a colder week kept back from the fit, the delayed model predicts the
plant's return within a mean of 0.19 K. A steady model calibrated on the same readings is off
by 4.7 K. This checks the method; it says nothing about a real network's sensors.

## Gas properties

| Quantity | Reference | States | Largest deviation |
|---|---|---:|---:|
| Z, 18 components, all 153 pairs, 6 distributed gases | aga8 0.6, an independent GERG-2008 | 279 | 10⁻¹⁰ |
| Density of methane | NIST, 1–251 bar, 0–30 °C | 84 | 0.03 % |
| Density of hydrogen | NIST, 1–251 bar, 0–30 °C | 84 | 0.02 % |
| Viscosity of methane | NIST to 101 / 251 bar | 84 | 2.0 / 5.8 % |
| Viscosity of hydrogen | NIST to 101 / 251 bar | 84 | 1.4 / 3.4 % |

NIST stands for the reference equations in the NIST Chemistry WebBook (Lemmon, McLinden &
Friend). The aga8 crate is first checked against the value NIST publishes with its own
program.

## pandapipes and reference values

pandapipes ships example networks with results from OpenModelica and STANET. The test
suite loads 55 networks from pandapipes' own files (the heat and water examples, the gas
examples without a compressor, the Schutterwald networks, three heat rings and insulated pipes), solves
each, and compares with pandapipes' solution of the same file and with the reference
values. The two gas examples with a compressor are refused, by name. pandapipes is run
outside the crate to produce the fixtures; it is a test reference only.

| Networks | Cases | Pressure | Mass flow (of the largest) | Temperature |
|---|---|---|---|---|
| Turbulent, level ground, constant properties | 27 | ≤ 4.3·10⁻⁵ bar | ≤ 3.0·10⁻⁴ | ≤ 3.6·10⁻⁸ K |
| With laminar pipes | 6 | ≤ 1.1·10⁻⁴ bar | ≤ 6.9 % | ≤ 3.1·10⁻⁷ K |
| With elevation | 5 | ≤ 0.017 bar | ≤ 3.4·10⁻⁴ | ≤ 10⁻¹² K |
| Water with temperature-dependent properties | 6 | ≤ 6.3·10⁻⁴ bar | ≤ 9.6·10⁻⁴ | ≤ 0.037 K |
| Gas (ten examples, Schutterwald) | 11 | ≤ 1.2·10⁻⁴ bar | ≤ 3·10⁻⁸; with laminar pipes ≤ 8.8 % | |

Each network is counted once, in the last row that applies.

The remaining differences have known causes, and each is a deliberate choice:

- **Laminar flow.** pipegrid uses f = 64/Re below Re 2000; pandapipes' Colebrook model
  applies the Colebrook equation at every Reynolds number. In a mesh with laminar pipes this
  changes how the flow splits.
- **Elevation.** pipegrid's hydrostatic term uses standard gravity 9.80665 m/s²; pandapipes
  uses 9.81 m/s², 0.034 % more. Over a hundred metres of height that is a few hundredths
  of a bar of water. Both take gauge pressures relative to the standard atmosphere at each
  junction's height.
- **Temperature-dependent water.** Both interpolate the property tables in the file. pipegrid
  balances enthalpy, the integral of the heat capacity; pandapipes multiplies temperature
  differences by the mean heat capacity of an element's two ends.

For gases the suite also compares densities, at normal conditions and in every pipe, within
0.01 %: a wrong density hides in the pressures of a low-pressure network.

pipegrid is no further from the OpenModelica and STANET reference values than pandapipes, up to
1 mbar plus the hydrostatic difference in pressure and 0.1 K in temperature.

Calorific value and normal density match the seven natural gases of DVGW G 3/02/12, each with
0, 2, 5 and 10 % hydrogen, within 0.1 %. Mixing is tested against hand-solved networks and by
the balance of every component on the Schutterwald gas network and on random meshes.

## Robustness

- A corpus of malformed files and 1000 random byte mutations of valid ones: every one is
  either read or refused with an error, never a panic.
- Validation reports out-of-range values by element and field. File loading checks
  byte limits before parsing.
- 750 random heating meshes on hills of 10, 30 and 100 m, at full and at a tenth of their load: each is
  solved or refused because water cools too far on its way. Mass and heat balance at every junction,
  the heat within 1 W, calculated from the results alone.
- Replay preserves the original starts, including on meshes with multiple flow patterns.

## Speed

Reference timings on an Apple M4 Pro with 14 cores, macOS and Rust 1.101 in release mode.
Run `just speed` and `just speed-pandapipes` to compare on your hardware.

| Schutterwald network | Junctions | pipegrid | pandapipes 0.19 |
|---|---:|---:|---:|
| Water | 2,559 | 3 ms | 23 ms |
| Heat | 488 | 0.8 ms | 20 ms |
| Gas | 2,559 | 3 ms | 19 ms |
| Gas, six-component GERG-2008 mixture | 2,559 | 5 ms | |
| Heat, a year of hours with transport delays | 488 | 7 s | |

A day of EPANET's largest example, Net3 with 97 nodes, takes 1.0 ms. EPANET 2.3.5
needs 0.9 ms for it, reading the file included. On larger public models EPANET took between a sixth of
pipegrid's time and 20 times as long. It stops at the file's accuracy, usually a change of the flows by
0.1 %; pipegrid solves every step to 1 mPa.

The Rust benchmark averages ten solves after warm-up. The Python comparison uses the median of
seven `pipeflow` calls; installing numba does not change it.

## Cross-platform reproducibility

The crate builds for `wasm32-unknown-unknown` in CI. Digests of whole heat, gas, transport
and supply-temperature solves are pinned in `tests/portable.rs`, and CI checks them on Linux
(x86-64 and ARM64), macOS, Windows and WebAssembly (`wasm32-wasip1` under Node): every
platform gives the same results, bit for bit.
