+++
title = "Verification and benchmarks"
description = "Compare pipegrid with analytic solutions, pandapipes, OpenModelica, STANET and DESTEST."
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

## Compressibility

The compressibility factor of methane and hydrogen against the NIST reference equations
(Lemmon, McLinden & Friend, NIST Chemistry WebBook) at 42 points, 1 to 31 bar at 0, 15 and
30 °C: methane within 0.094 %, hydrogen within 0.37 %.

## pandapipes and reference values

pandapipes ships example networks with results from OpenModelica and STANET. The test
suite loads 54 networks from pandapipes' own files (the heat and water examples, the gas
examples without a compressor, the Schutterwald networks and three heat rings), solves
each, and compares with pandapipes' solution of the same file and with the reference
values. The two gas examples with a compressor are refused, by name. pandapipes is run
outside the crate to produce the fixtures; it is a test reference only.

| Networks | Cases | Pressure | Mass flow (of the largest) | Temperature |
|---|---|---|---|---|
| Turbulent, level ground, constant properties | 27 | ≤ 4.3·10⁻⁵ bar | ≤ 3.0·10⁻⁴ | ≤ 3.6·10⁻⁸ K |
| With laminar pipes | 6 | ≤ 1.1·10⁻⁴ bar | ≤ 6.9 % | ≤ 3.1·10⁻⁷ K |
| With elevation | 5 | ≤ 0.017 bar | ≤ 3.4·10⁻⁴ | ≤ 10⁻¹² K |
| Water with temperature-dependent properties | 5 | ≤ 6.3·10⁻⁴ bar | ≤ 9.6·10⁻⁴ | ≤ 0.037 K |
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
- **Temperature-dependent water.** pipegrid uses the formulas of Popiel & Wojtkowiak (1998);
  pandapipes interpolates its own property tables.

Against the OpenModelica and STANET reference values, pipegrid stays within the test allowances relative to pandapipes (pressures within 1 mbar plus the hydrostatic allowance, velocities,
pipe outlet temperatures within 0.1 K).

## Robustness

- A corpus of malformed files and 1000 random byte mutations of valid ones: every one is
  either read or refused with an error, never a panic.
- Validation reports out-of-range values by element and field. File loading checks
  byte limits before parsing.
- Replay preserves the original starts, including on meshes with multiple flow patterns.

## Speed

Reference timings on an Apple M4 Pro with 14 cores, macOS and Rust 1.100 in release mode.
Run `just speed` and `just speed-pandapipes` to compare on your hardware.

| Schutterwald network | Junctions | pipegrid | pandapipes 0.18 |
|---|---:|---:|---:|
| Water | 2,559 | 3 ms | 19 ms |
| Heat | 488 | 0.8 ms | 19 ms |
| Gas | 2,559 | 4 ms | 16 ms |

The Rust benchmark averages ten solves after warm-up. The Python comparison uses
the median of seven `pipeflow` calls. The annual tests cover 35,040 heat scenarios
and 8,760 supply searches. Fixed-flow stations favour reuse of the previous
answer. A separate variable-demand case checks service margins against full tables.

## Cross-platform reproducibility

The crate builds for `wasm32-unknown-unknown` in CI. Digests of whole heat, gas and
supply-temperature solves are pinned in `tests/portable.rs`, and CI checks them on Linux
(x86-64 and ARM64), macOS, Windows and WebAssembly (`wasm32-wasip1` under Node): every
platform gives the same results, bit for bit.
