# Changelog

## Unreleased

- Inspect individual inputs with Rust `Network::element_json` or Python
  `net.element` and `net.count`. The annual checker reads just the selected
  plant and supports `--list-plants` without a schedule.

- **Breaking** — Batch profiles reject duplicate field targets and simultaneous
  controls for the same element. Use `NaN` to alternate control modes by hour.
- The annual CSV example accepts `--plant`, checks that the plant is active
  and lift-controlled, and returns distinct exit codes for unmet targets,
  input errors, failed hours and missing targets.

- **Breaking** — A lower trial that cannot meet a fixed return setting now
  gives `SetBy::ReturnTemperature` in Rust and `"return"` in Python.
  `SupplyPoint` gains a `service` field. Python `curve.ok` is read-only.
- `curve.service()` reports temperature and pressure margins at the chosen
  settings without replay. Python `curve.failed` and `curve.ok` skip table export.

- **Breaking** — A plant with unequal supply and return rates or reverse
  circulation raises an infeasibility error. Use a feed for one-way supply.
- Liquid summaries expose net boundary heat and a signed heat residual in
  Rust and Python. Rust `Summary` literals need the new `boundary_heat` field.

- Python batch tables copy each requested column once. `scenario(k)` copies only
  that scenario, even when the table spans a full year.

- Compare alternatives with `Batch::independent()` in Rust or `independent=True`
  in Python. Batch solves, service checks and supply searches can start each case
  separately. Full replay of an independent case runs only that case.
- Cap worker requests at available parallelism. Short independent batches can run
  across several cores. Replay reuses the validated profile fields.

## 0.4.0 (2026-12-14)

### Breaking changes

- Rust `Profile` literals require `broadcast`. Use `Batch::set` for dense rows or
  `Batch::broadcast` for a shared series. Python plant and profile IDs must be a vector of
  non-negative integers.
- Full batch and supply replay preserves the original warm starts. Retrieving one
  solution can repeat up to 64 scenarios or searches.

### Added

- Check fixed plant settings with `check_service`. Find the consumers and hours
  with the smallest temperature and differential pressure margins.
  `python/examples/check_schedule.py` reads an hourly CSV for a calendar year.
- Select batch columns, forecast retained bytes with `batch_output_bytes` and
  enforce `max_output_bytes`. Shared Python profiles stay compact.
- Compare heat network results with six DESTEST submissions using `just destest`.

### Fixed

- Supply searches account for heat gain, zero demand, infeasible floors and
  contradictory trials.
- Apply pressure corrections before rounding to improve mass balance. Confirm
  temperature convergence when return control can redistribute flow.
- Check scenario limits before packing Python profiles.

## 0.3.0 (2026-12-14)

The lowest supply temperature, and the same bits on every platform.

- **Supply temperature**: `Network::lowest_supply` finds, for every scenario of a batch, the
  lowest plant supply temperature at which every consumer gets its `min_supply` and
  `min_dp`, within a tolerance (0.01 K), and what sets it (`SetBy`). `SupplySearch` holds
  floor, ceiling, tolerance and the plants that move; `SupplyCurve` the answers, errors per
  scenario and `solution(k)`. Bracketed Illinois regula falsi, warm-started from the hour
  before: about two solves per hour, a year of Schutterwald hours in 1 s. Python:
  `net.lowest_supply(...)` returning a `SupplyCurve` of NumPy arrays.
- **Same bits everywhere**: an own sparse LU (approximate minimum degree, left-looking LU
  with threshold pivoting) replaces faer, and exponentials, logarithms and powers come from
  `libm`; Clippy refuses the platform's functions. Digests of whole solves are equal on
  x86-64 and ARM, Linux, macOS, Windows and wasm32, checked in CI. 19 fewer dependencies,
  no advisory exceptions.
- Consumers returning at a fixed temperature converge at low load: their flow takes a
  Wegstein secant step on the logarithm of the flow instead of oscillating. A supply that
  cannot exceed the return is reported as infeasible, naming the consumer.
- `CITATION.cff`.

Breaking:

- `Consumer` gains `min_supply` and `min_dp` (JSON `min_supply_c`, `min_dp_bar`, profile
  fields of the same names); `Stage` gains `Search`.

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
