# Changelog

## 0.1.0 (2026-12-09)

Steady-state hydraulics and temperatures of district-heating networks.

- Networks of junctions, pipes, valves, pumps, plants, feeds, sinks, sources and consumers,
  built in Rust with unit-typed values, or read from pipegrid JSON (`Network::from_json`,
  `to_json`) and pandapipes JSON (`Network::from_pandapipes_json`).
- `Network::solve` and `solve_with(&Options)`: the Global Gradient Algorithm with an exact
  line search; ideal connections (open valves without loss, zero-length pipes) share one
  pressure.
- Friction: laminar to Re 2000, Colebrook–White from Re 2320, a smooth blend between.
- Temperatures: exponential decay along pipes, mixing at constant enthalpy; water
  properties depend on temperature.
- Results: typed per element, tables with CSV, a summary and a convergence report.
- Errors: every problem of a network at once; `Unsupplied`, `Infeasible` and
  `NotConverged` say where and why.
- Verified against analytic cases and 43 pandapipes example networks; builds for wasm32.

## 0.0.1 (2026-12-09)

Reserves the name on crates.io and PyPI. No API yet.
