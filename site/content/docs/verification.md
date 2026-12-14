+++
title = "Verification"
description = "How close pipegrid's results are to pandapipes, to OpenModelica and STANET reference values, and to analytic solutions."
weight = 40
+++

Every claim on this page is a test in the repository; `just ci` runs them on every change.

## Analytic cases

Closed-form solutions, checked to round-off: Hagen–Poiseuille flow, the Colebrook equation,
a hydraulically smooth pipe, a minor loss, reverse flow, a laminar parallel split, the
exponential temperature decay along a pipe, hydrostatics, ideal valves with elevation and in
a loop, and the energy balance of a heat ring (plant heat equals consumer heat plus losses
to 10⁻⁹). For gas: the isothermal pipe law p₁² − p₂² for an ideal gas, methane and hydrogen
to 10⁻⁶, and the gas column at rest.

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

Against the OpenModelica and STANET reference values, pipegrid is in no case further off than
pandapipes itself (pressures within 1 mbar plus the hydrostatic allowance, velocities,
pipe outlet temperatures within 0.1 K).

## Robustness

- A corpus of malformed files and 1000 random byte mutations of valid ones: every one is
  either read or refused with an error, never a panic.
- Zero, negative, `NaN` and infinite values are reported as problems of the network, never
  passed to the solver.
- Size limits are checked before a file is parsed.
- The same network gives bit-identical results on every run.

## Speed

The largest example, the Schutterwald network, solves in 3 ms as a water network with
2559 junctions, in 0.8 ms as a heat network with 488 junctions and temperature-dependent
water, and in 4 ms as a gas network with 2559 junctions. Measured with `just speed`
(release build, Rust 1.100, Apple M4 Pro, macOS); the test fails above 100 ms. pandapipes
0.18.0 takes 19 ms, 19 ms and 16 ms on the same networks and machine
(`just speed-pandapipes`: `pipeflow`, median of seven runs).

A year of quarter-hours (35,040 scenarios) of the heat network with a seasonal and daily
demand profile and a supply temperature that follows the season solves as a
[batch](@/docs/time-series.md) in 2 s on 14 cores; the test fails above 10 s. On one
thread a batch is 1.5 times as fast as the same scenarios solved one by one; the test
fails below 1.3. The [lowest supply temperature](@/docs/supply-temperature.md) of every hour
of a year takes 1 s, about two solves per hour; the test fails above 10 s.

## Same bits on every platform

The crate builds for `wasm32-unknown-unknown` in CI. Digests of whole heat, gas and
supply-temperature solves are pinned in `tests/portable.rs`, and CI checks them on Linux
(x86-64 and ARM64), macOS, Windows and WebAssembly (`wasm32-wasip1` under Node): every
platform gives the same results, bit for bit.
