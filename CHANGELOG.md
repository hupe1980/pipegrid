# Changelog

## 0.13.0 (2027-01-02)

### Breaking changes

- EPANET files: a file with `[LEAKAGE]` is simulated, no longer refused, and `[ENERGY]` is no longer a
  remark. Wrong lines in either section are errors. Both count towards the element limit.
- EPANET files: `set` is an error where another line of the file replaces the value, such as the demand
  of a junction that has lines in `[DEMANDS]`.
- Rust: `epanet::Run` has new fields: `leaked_m3`, `pumps`, `peak_kw` and `demand_charge`.

### Added

- EPANET files: leakage from pipes, as `leakage_l_per_s` of nodes and links and `leaked_m3`.
- EPANET files: hours, water, kWh, efficiency, highest power and cost of every pump, `power_kw` over time,
  `energy_kwh`, `cost` and the demand charge.
- EPANET files: `get` and `set` also work on pumps, demands, emitters, leakage, options, times and energy
  values. A value the file does not say gets its own line.

### Changed

- Water networks with many pressure-reducing valves solve up to twice as fast, others up to a fifth
  faster. Results differ from 0.12.0 by less than the tolerance.

## 0.12.0 (2027-01-01)

### Breaking changes

- `Inp::simulate_with` takes `epanet::Options`: pressure tolerance, iteration limit and
  `allow_below_vacuum`. Python's `simulate` takes the same three keywords.
- Python: `Series.get(id, column)` of water networks is `Series.of(id, column)`. `Network` takes no
  unknown attributes. `update` with two controls that exclude each other is a `TypeError`.
- Service checks and supply searches count a consumer that draws heat at a negative differential
  pressure as not served, also without `min_dp`.
- Gas that would leave a pipe faster than its pressure wave (√(p/ρ), 383 m/s for methane at 10 °C)
  is an error.

### Added

- EPANET files: every control valve (PRV, PSV, FCV, PBV, GPV, PCV), rules, emitters and
  pressure-driven demand, with `missing_l_per_s` and `missing_m3` for what did not arrive. Of what
  pressures and flows depend on, only pipe leakage is refused.
- EPANET files: `allow_below_vacuum` continues below vacuum and names each junction in the events.
- EPANET files: reservoirs in `[TANKS]`, tanks in `[RESERVOIRS]`, time steps of 0, `Units SI` and
  `Specific Viscosity 1` are read as EPANET reads them.
- Python: `net.ambient_c` can be read and set; `element`, `update` and the new `index` take a name;
  every error has `time_s`.

### Changed

- Water networks solve up to three times as fast, gas networks a third faster, heat networks up to a
  quarter.
- A steady heat network that does not settle is solved for flows and temperatures at once. It may
  take 5 times `max_coupling_iterations`.

### Fixed

- Meshed heat networks on uneven ground often did not converge, nor did some at 1 % of their load.
- An hour without demand could fail in a mesh without heat loss, or give the plant's junction a wrong
  temperature.
- In a time series, networks cooler than the ground did not deliver what their heat pumps take.
- A pipe without flow could show the wrong end as warm.
- Gas near the largest flow of a pipe was reported as below vacuum, mainly hydrogen at high pressure.
- A custom liquid could get temperatures below absolute zero.
- Demand in a part without supply was not reported where a source at the same junction covered it.
- A very thin pipe could stop the solve from converging.
- Solve time grew with the square of the number of pipes at one junction.
- EPANET files: two check valves in a row that had both closed could stay closed, with no flow where
  water should run.
- EPANET files: a part without demand behind a closed link had no pressure, and a pump of constant
  power before a dead end lifted water by kilometres.
- EPANET files: a junction without demand above the water's reach ended the run in an error.
- EPANET files: a pipe too thin for its flow is named instead of an error about convergence.
- Python: `net.ambient_c = x` had no effect. Access to many values of an INP file copied the file each
  time. `epanet.loads` held the GIL. A negative `max_bytes` was an `OverflowError`.

## 0.11.0 (2026-12-29)

### Breaking changes

- A pump beyond the end of its curve has no lift; it had a negative one.
- pandapipes import uses the file's `ambient_temperature`. Text in place of a flag, fractional
  junction references and property tables of unequal length are refused.
- Supply searches, scores and calibrations refuse `keep`, `columns` and `max_output_bytes`.
- Python: numbers out of range raise `ValueError` and unknown junctions `IndexError`, not
  `OverflowError`. `BatchTable` has no public constructor.
- Rust: new variants `Kind::Reservoir`, `Kind::Tank` and `Error::At`, new field
  `Limits::result_bytes`; `Error::kind` is not `const`.

### Added

- Simulate, change and write water networks in EPANET's INP format: `pipegrid::epanet`, Python
  `pipegrid.epanet`. Tanks, pumps, check valves, demand patterns, controls and three friction
  formulas. `remarks` lists what a file holds that is not calculated.

### Fixed

- Networks with small consumers at a fixed return temperature could be reported as infeasible or not
  converged.
- Calibrations on good data could fail with `NotConverged`.
- A series with a time step could end at a step that needs more than 100 coupling iterations.
- A custom fluid with a steep peak of heat capacity could give a wrong heat balance.
- pipegrid JSON that contains the text `_class` could be taken for a pandapipes file.
- Python: `to_polars` gives name columns the type `String`.

## 0.10.0 (2026-12-28)

### Breaking changes

- `Sink.mass_flow` is `Sink.demand`, a mass flow or power; `Feed` and `Source` have a `fluid`.
  `Solution::feed` returns an `ExternalFlow` (was `FeedResult`).
- `Fluid::linear_gas` takes the normal density and the K number instead of the molar mass and
  the compressibility factor. In JSON and Python a gas of your own has
  `normal_density_kg_per_m3` and `k_number_linear_bar` instead of `molar_mass_g_per_mol` and
  `compressibility_linear_bar`.
- Water below its vapour pressure is an error, no longer a result. A supply search stays below
  the temperature at which it boils.
- Profiles: a `NaN` where no other control of the same choice is set is an error, not skipped,
  and so is a profile without elements.
- Supply search: a scenario that no supply temperature serves reports
  `SetBy::Infeasible` (Python `"infeasible"`) instead of `SetBy::ReturnTemperature`
  (`"return"`). A `supply_c` profile on a searched plant is refused.
- Validation refuses pressures below vacuum, a roughness above 5 % of the diameter, tolerances
  that are not positive and iteration limits of 0.
- pandapipes circulation pumps of type `t`, which fix no pressure, are refused.
- Python: unknown solver options and values that are not numbers raise an error.

### Added

- `Solution::route_to` and `route_from`: junctions, distance, pressure and temperature along the
  way of the water, for a pressure diagram. Python has them too.
- Python: `net.update("pipes", 4, inner_diameter_mm=100)` changes fields of an element. Rust:
  `Network::replace_json`.
- Python: printing a table shows its first rows, and an unknown column names the existing ones.
- Several gases in one network: `Feed::delivering`, `Source::delivering`, `Solution::gas`,
  Python `fluid=` and `solution.gas(junction)`. Every pipe has the properties of the gas in it.
  Junction tables of a gas have the hydrogen fraction, superior calorific value, Wobbe index
  and relative density.
- Gas customers in power: `Sink::with_power`, `power_kw` in JSON, Python and profiles.
  `Solution::sink` and `Solution::source`.
- `Fluid::calorific_value`, `wobbe_index`, `relative_density` and `fraction`.
- Stop a batch, search or calibration with `Cancel` and `Batch::cancel_on`; in Python with
  Ctrl-C.
- Python: profile data frames with element ids or names as columns, masked arrays, `copy()`
  and pickling of networks, a constant pump `lift_bar`, a single table name for `keep`.
- `Network::from_json` also reads pandapipes files. `Network::names` lists the names of a kind.

### Fixed

- pandapipes gases with a pressure-dependent compressibility (`hgas`, `lgas` and others) were
  0.2 % too dense, so normal volume flows and velocities were 0.2 % too low: the
  compressibility at normal conditions was left out. Results match pandapipes 0.19.
- pandapipes heat transfer coefficients refer to a pipe's outer surface. Insulated pipes from
  the standard types lost too little heat.
- Transport delays: a junction whose flow stops within a step has the mean temperature over the
  step.
- Calibration stops only when the next step is small against the standard errors, widens them
  when misfits persist over time, and says which factor the readings cannot tell.
- A feed out of service has no pressure or temperature in the results.

### Changed

- The reference results come from pandapipes 0.19.0, and gas densities are compared too.

## 0.9.0 (2026-12-24)

### Breaking changes

- `Fluid::real_gas` and the JSON fields `critical_temperature_k`, `critical_pressure_bar` and
  `acentric_factor` are gone. Give the gas analysis: `Fluid::mixture` or
  `{"composition": {"methane": 0.96, ...}}`.
- Methane and hydrogen follow GERG-2008 instead of the virial equation, and their viscosity
  rises with pressure. Results shift by up to 0.1 % (methane) and 0.4 % (hydrogen) in density.
- Rust struct literals need `Pipe.wall_capacity`, `Consumer.max_flow`, `Summary.stored_heat`
  and `Summary.unmet_heat`. `Error` has the variant `Interrupted`, `Stage` the variant
  `Calibration`.
- Batch summaries have two more columns, `stored_heat_kw` and `unmet_heat_kw`.

### Added

- Transport delays: `Batch::time_step`, Python `time_step_s` in `solve_batch` and
  `check_service`. Plug flow with heat loss, pipe wall capacity (`wall_capacity_j_per_mk`) and
  a consumer's valve limit (`max_mdot_kg_per_s`).
- Calibration: `Network::calibrate` fits heat loss, roughness and demand to sensors with
  standard errors. `Network::score` compares any schedule with readings.
- Gas mixtures of 18 components up to 350 bar absolute, hydrogen included. A gas that would
  condense is an error.
- `just destest-dynamic` compares a week of DESTEST Network_1, `just oracle-gerg` rewrites the
  gas reference data.

## 0.8.0 (2026-12-14)

### Added

- Include `worst_temperature` and `worst_pressure` in the annual checker’s
  `--summary` JSON with the limiting consumer and UTC hour.
- Scale consumer demand with `heat_factor` in Rust and Python batch profiles
  or the optional final column of the annual schedule CSV.

## 0.7.0 (2026-12-14)

### Breaking changes

- Python `year.solution(k)` and `curve.solution(k)` count negative indices from
  the end and raise `IndexError` for out-of-range indices.

### Added

- Read a single stored batch summary with `year.summary_at(k)`, a supply answer
  with `curve.point(k)` or its margins with `curve.service(k)`. Both result types
  expose `error(k)` for a single failure. These reads skip replay.

- Check a solved liquid network with Python `solution.service()`. Inspect one
  report row with `study.scenario(k)` without replay. Rust `ServiceReport::from_hours`
  summarizes existing service results in order.

### Performance and fixes

- Python counts batch failures without exporting the success mask.
- Python reads coverage and worst indices without exporting margin columns.
  The validity mask stays read-only even if a caller tries to enable writes.

## 0.6.0 (2026-12-14)

### Breaking changes

- Rust `ServiceReport` literals require `met` and `violated`. Each scenario counts
  once, even if both temperature and pressure fall short.

### Added

- Read `met` and `violated` on fixed and searched service reports in Rust and Python.
  The annual CSV checker accepts `--summary` for JSON counts with the same exit codes.
- Python loads each margin table and the error dictionary on first access.
  Reading counts or status skips these conversions.

- Check all 50 DESTEST Network_0 temperatures with `just destest-offline`.
  The online comparison verifies all six submissions before writing CSV.

## 0.5.0 (2026-12-14)

### Breaking changes

- Plants require equal supply and return rates and forward circulation. Use a feed for one-way supply.
- Batch profiles reject duplicate fields and simultaneous controls on one element. Use `NaN` to alternate control modes by hour.
- A lower supply trial blocked by a fixed return setting reports `SetBy::ReturnTemperature` in Rust and `"return"` in Python. Python `curve.ok` is read-only.
- Rust struct literals need `Summary.boundary_heat` and `SupplyPoint.service`.

### Added

- Compare design cases with Rust `Batch::independent()` or Python `independent=True` in solves, service checks and supply searches. Replay runs only the selected case.
- Read temperature and pressure margins at the chosen supply settings with `curve.service()` without solving again.
- Liquid summaries report net boundary heat and a signed heat residual.
- Inspect inputs with Rust `Network::element_json` or Python `net.element` and `net.count`.
- The annual CSV example supports `--list-plants` and `--plant`. Exit codes distinguish unmet targets (1), invalid input (2), failed hours (3) and missing targets (4).

### Performance

- Python batch tables copy columns on demand. `scenario(k)` copies only one scenario. Reading `curve.failed` or `curve.ok` skips table export.
- Short independent batches can run in parallel. Worker counts are capped at available parallelism.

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
