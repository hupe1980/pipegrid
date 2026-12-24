+++
title = "Python and NumPy"
description = "Simulate district heating or gas networks in Python. Inspect a single hour or export results to NumPy, pandas or Polars."
weight = 60
+++

```sh
pip install pipegrid  # Python 3.11+, wheels for Linux, macOS and Windows
```

The package is the Rust crate behind a typed Python layer: the same model, the same solver,
the same results bit for bit. NumPy is its only dependency; pandas and polars are optional.

## Build a network

```python
import pipegrid

net = pipegrid.Network()  # water, ambient 10 °C; Network(ambient_c=8, fluid={...})
s = net.junctions(3)  # supply line
r = net.junctions(3)  # return line
net.plant(r[0], s[0], supply_pressure_bar=6, supply_c=80, lift_bar=3)
for i in range(2):
    net.pipe(s[i], s[i + 1], length_m=250, inner_diameter_mm=100, heat_loss_w_per_mk=0.25)
    net.pipe(r[i + 1], r[i], length_m=250, inner_diameter_mm=100, heat_loss_w_per_mk=0.25)
    net.consumer(s[i + 1], r[i + 1], heat_kw=200, return_c=45)
solution = net.solve()
```

Junctions are passed by position; everything else is a keyword named as in
[pipegrid JSON](@/docs/model.md), with the unit in the name. An argument left out takes the
crate's default; a misspelt one is a `TypeError`, and an editor completes the names. Each
method returns the new element's id, its row in the result table.

| Method | Required | Optional |
|---|---|---|
| `junction()` | | `elevation_m`, `name` |
| `junctions(n)` | | `elevation_m` |
| `pipe(from_, to)` | `length_m`, `inner_diameter_mm` | `roughness_mm`, `heat_loss_w_per_mk`, `ambient_c`, `loss_coefficient`, `wall_capacity_j_per_mk` |
| `valve(from_, to)` | `diameter_mm` | `loss_coefficient`, `open` |
| `pump(from_, to)` | `lift_bar=(a0, a1, a2)`, `V` in m³/h | |
| `plant(inlet, outlet)` | `supply_pressure_bar`, `supply_c`, one of `lift_bar`, `mdot_kg_per_s` | |
| `feed(junction)` | `pressure_bar`, `temperature_c` | |
| `sink(junction)` | `mdot_kg_per_s` | |
| `source(junction)` | `mdot_kg_per_s` | `temperature_c` |
| `consumer(inlet, outlet)` | `heat_kw`, one of `dt_k`, `return_c`, `mdot_kg_per_s` | `min_supply_c`, `min_dp_bar`, `max_mdot_kg_per_s` |

All elements take `name`. All except junctions take `in_service`. `solve()` takes `pressure_tolerance_pa`,
`temperature_tolerance_k`, `max_iterations` and `max_coupling_iterations`.

## Load and save

```python
net = pipegrid.load("network.json")  # pipegrid JSON or pandapipes JSON, told by the content
net = pipegrid.loads(text)  # the same from a string
net = pipegrid.from_pandapipes(pp_net)  # a pandapipes network object
net.save("network.json")  # pipegrid JSON
```

`load` takes only a path and `loads` only text, so a string from elsewhere is never opened
as a file. Input above 256 MiB or 10 million elements raises `LimitError`; lower the limits
with `max_bytes` and `max_elements` when the input comes from others.

## How do I inspect an input before solving?

Use a plural table name and a zero-based ID. Counts include inactive elements.
Each call reads one base input, with defaults applied and units as in
[pipegrid JSON](@/docs/model.md). Editing the dictionary leaves the network unchanged.

```python
for i in range(net.count("plants")):
    plant = net.element("plants", i)
    print(i, plant.get("name"), plant["supply_c"], plant["in_service"])
```

## Results

```python
solution.junctions["p_bar"]  # read-only NumPy array, one row per junction
solution.pipes.to_pandas()  # or .to_polars()
solution.consumers["dp_bar"].min()  # the worst differential pressure
solution.summary["heat_loss_kw"]
solution.summary["heat_residual_kw"]  # heat surplus after demand and losses
solution.report["hydraulic_iterations"]
solution.service().status  # check targets on this liquid solution
```

A `Table` maps column names to arrays; the columns are those of the
[result tables](@/docs/model.md). `NaN` marks a value that does not exist, such as the
pressure of an unsupplied junction. `solution.tables()` gives all of them by name.

Use [`net.check_service()`](@/docs/service.md) to check a fixed schedule. Inspect
`status`, then `errors`, before interpreting the worst temperature or pressure margin.
Pass a one-dimensional array to share a profile across selected elements without
allocating repeated columns. For example, `{"consumers": {"heat_factor": [1, 0.5]}}`
runs at full then half demand. For individual inputs use a scenario-by-element
matrix. Supply `id` as a vector of unique non-negative integers. The scenario limit is
checked before packing the values for Rust.

For unordered cases, pass `independent=True` to `solve_batch`, `check_service`
or `lowest_supply`. The [batch guide](@/docs/time-series.md#should-i-use-independent-scenarios)
explains how starting points affect meshed networks.

Use `net.batch_output_bytes(profiles, columns={"junctions": ["p_bar"]})` to forecast
retained numeric bytes and pass the same selection to `solve_batch`.

`net.solve_batch` solves many scenarios at once ([time series](@/docs/time-series.md)) and
`net.lowest_supply` finds the lowest supply temperature of each
([supply temperature](@/docs/supply-temperature.md)). `time_step_s` adds
[transport delays](@/docs/transport-delays.md) and `net.calibrate` fits the network to
[sensors](@/docs/calibration.md).

For liquids, [check the heat balance](@/docs/methods.md#how-do-i-check-the-heat-balance)
with `boundary_heat_kw` and `heat_residual_kw`. Both are `None` for gas and
`NaN` in gas or failed batch rows.

## How do I read one hour?

Use `k = -1` for the last scenario. Each stored result below is available without replay.

| What you need | Python |
|---|---|
| Summary and iteration counts | `year.summary_at(k)` |
| Retained consumer results | `year.consumers.scenario(k)` |
| Minimum supply and limiting consumer | `curve.point(k)` |
| Service at the chosen supply | `curve.service(k)` |
| Stored failure or `None` | `year.error(k)` or `curve.error(k)` |

For all element tables, `year.solution(k)` or `curve.solution(k)` replays the solve.
An out-of-range index raises `IndexError`.

## Errors

```python
try:
    solution = net.solve()
except pipegrid.InvalidNetworkError as e:
    for p in e.problems:  # every problem at once
        print(p["element"], p["index"], p["field"], p["rule"], p["fix"])
except pipegrid.NotConvergedError as e:
    print(e.stage, e.iterations, e.residual, e.unit, e.worst)
```

Every failure is a subclass of `pipegrid.Error` (itself a `ValueError`): `ParseError`,
`LimitError`, `UnsupportedError`, `InvalidNetworkError`, `UnsuppliedError` (with
`junctions`), `InfeasibleError` (with `element` and `fix`), `NotConvergedError` and
`InterruptedSeriesError` (with `step`). The
message is the crate's, with control characters escaped.

Parsing and solving release the GIL, so other threads keep running.
