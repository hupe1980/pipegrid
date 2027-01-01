+++
title = "Python guide"
description = "Simulate district heating, gas and water networks in Python: build or load a network, solve it, try variants and read results in NumPy, pandas or Polars."
weight = 11
+++

```sh
pip install pipegrid  # Python 3.11+, wheels for Linux, macOS and Windows
```

The package is the Rust crate behind a typed Python layer: the same model, the same solver,
the same results bit for bit. NumPy is its only dependency; pandas and polars are optional.

```python
import pipegrid

net = pipegrid.Network()
a, b = net.junctions(2)
net.feed(a, pressure_bar=3, temperature_c=70)
net.pipe(a, b, length_m=200, inner_diameter_mm=80)
net.sink(b, mdot_kg_per_s=2)
print(net.solve().junctions["p_bar"][b].round(4))  # 2.9525
```

## Build a heat network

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
| `pump(from_, to)` | `lift_bar`: a constant or `(a0, a1, a2)`, `V` in m³/h | |
| `plant(inlet, outlet)` | `supply_pressure_bar`, `supply_c`, one of `lift_bar`, `mdot_kg_per_s` | |
| `feed(junction)` | `pressure_bar`, `temperature_c` (liquids) | `fluid` (gases) |
| `sink(junction)` | one of `mdot_kg_per_s`, `power_kw` (gases) | |
| `source(junction)` | `mdot_kg_per_s` | `temperature_c` (liquids), `fluid` (gases) |
| `consumer(inlet, outlet)` | `heat_kw`, one of `dt_k`, `return_c`, `mdot_kg_per_s` | `min_supply_c`, `min_dp_bar`, `max_mdot_kg_per_s` |

All elements take `name`. All except junctions take `in_service`. `solve()` takes `pressure_tolerance_pa`,
`temperature_tolerance_k`, `max_iterations` and `max_coupling_iterations`.

## How do I try a variant?

```python
variant = net.copy()
variant.update("pipes", 0, inner_diameter_mm=125)
variant.update("consumers", 0, dt_k=30)  # replaces return_c
```

`update` names fields as `element` does and leaves the others alone. `None` takes one back to
its default. A name that no other element of its table has stands for the id:
`variant.update("pipes", "station road", inner_diameter_mm=125)`. The temperature around the pipes
is `variant.ambient_c`.

## Load and save

```python
net = pipegrid.load("network.json")  # pipegrid JSON or pandapipes JSON, told by the content
net = pipegrid.loads(text)  # the same from a string
net = pipegrid.from_pandapipes(pp_net)  # a pandapipes network object
net.save("network.json")  # pipegrid JSON
variant = net.copy()  # independent of net; networks also pickle
```

`load` takes only a path and `loads` only text, so a string from elsewhere is never opened
as a file. Input above 256 MiB or 10 million elements raises `LimitError`; lower the limits
with `max_bytes` and `max_elements` when the input comes from others.

Water networks in EPANET's format load with [`pipegrid.epanet`](@/docs/water.md).

## How do I inspect an input before solving?

Use a plural table name and a zero-based ID or a name. Counts include inactive elements.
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
print(solution.consumers)  # the first ten rows
```

A `Table` maps column names to arrays; the columns are those of the
[result tables](@/docs/model.md). `NaN` marks a value that does not exist, such as the
pressure of an unsupplied junction. `solution.tables()` gives all of them by name.

`solution.route_to(junction)` and `route_from(junction)` list the way of the water for a
[pressure diagram](@/docs/pressure-diagram.md).

## Profiles

| Call | Purpose |
|---|---|
| `net.solve_batch(profiles)` | [Many scenarios at once](@/docs/time-series.md); with `time_step_s`, [transport delays](@/docs/transport-delays.md) |
| `net.check_service(profiles)` | [Temperature and pressure margins](@/docs/service.md) of a fixed schedule |
| `net.lowest_supply(profiles, …)` | [Lowest supply temperature](@/docs/supply-temperature.md) of each scenario |
| `net.calibrate(profiles, …)` | [Fit the network to sensors](@/docs/calibration.md) |

A profile maps a table and a field to values: `{"consumers": {"heat_factor": [1, 0.5]}}` runs at
full, then half demand. A vector is shared by the elements, a matrix has one column per element,
and a data frame names them in its columns, by id or name. `"id"` selects elements. A missing
value (`NaN`, `None`, a mask) is an error that names the scenario.

`independent=True` starts [every scenario on its own](@/docs/time-series.md#should-i-use-independent-scenarios).
`keep=["consumers"]` stores only the tables named, `columns={"junctions": ["p_bar"]}` only these
columns; `net.batch_output_bytes(profiles, …)` tells how much memory that takes.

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
`InterruptedSeriesError` (with `step`). A failed simulation of an EPANET file has `time_s`.
The message is the crate's, with control characters escaped.

Parsing and solving release the GIL, so other threads keep running. Ctrl-C stops a batch, a
search, a calibration or a simulation.
