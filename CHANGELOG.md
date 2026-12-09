# Changelog

## 0.2.0 (2026-12-09)

Gas networks, time series and the Python package.

- **Gas**: `Fluid::methane()`, `Fluid::hydrogen()`, `ideal_gas`, `real_gas` (critical
  constants) and `linear_gas` (pandapipes' model); `Feed::gas`. Isothermal flow at the
  ground temperature in the squared pressure, virial compressibility within 0.1 % (methane)
  and 0.4 % (hydrogen) of NIST to 31 bar, the weight of the gas column. Pipes and feeds
  report `normal_volume_flow` (`vdot_norm_m3_per_h`). pandapipes gas files load and agree
  within 0.12 mbar; Schutterwald gas solves in 4 ms (pandapipes 16 ms).
- **Time series**: `Batch` profiles per field and `Network::solve_batch` on every core,
  results as scenarios × rows, failures per scenario, independent of the thread count.
  A year of quarter-hours of the 488-junction Schutterwald heat network in 2 s.
- **Python**: `pip install pipegrid`, abi3 wheels for CPython 3.11+ on Linux, macOS and
  Windows. A typed `Network` builder, `load`/`loads`/`from_pandapipes`, results as NumPy
  arrays with `to_pandas()`/`to_polars()`, one exception class per failure, the crate's
  results bit for bit.
- `Network::add_json`, `Network::count`, `Limits::scenarios`; the example `solve` prints a
  network file's tables as CSV.
- Faster solves: Schutterwald water 2.9 ms (was 4.3), heat 0.7 ms (was 1.4).
- The temperature coupling stops at the estimated distance to the fixed point, not at a
  small step.

Breaking:

- Gauge pressures refer to the ISO 2533 atmosphere at each junction's height; elevations
  are heights above sea level (−1,000 to 10,000 m). Networks with height differences
  change by the air column (0.12 % of the hydrostatic difference for water).
- `Feed::temperature` is an `Option` (gas feeds have none); `Report::temperature_changes`
  is `coupling_changes`; `PipeResult` and `FeedResult` gain `normal_volume_flow`.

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
