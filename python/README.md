# pipegrid

[![PyPI](https://img.shields.io/pypi/v/pipegrid)](https://pypi.org/project/pipegrid/)
[![License: MIT OR Apache-2.0](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue)](https://github.com/hupe1980/pipegrid#license)

**Simulate district heating and gas networks in Python.** The
[Rust solver](https://crates.io/crates/pipegrid) computes steady-state pressures,
flows and temperatures and returns read-only NumPy arrays.

## Status

Pre-1.0. Each scenario is a steady state. The model omits heat storage and
transport delays. [Verification](https://hupe1980.github.io/pipegrid/docs/verification/)
covers all 50 junction temperatures in the steady DESTEST case.

## Install

```sh
pip install pipegrid  # Python 3.11+, wheels for Linux, macOS and Windows
```

```python
import pipegrid

net = pipegrid.Network()
a, b = net.junctions(2)
net.feed(a, pressure_bar=3, temperature_c=70)
net.pipe(a, b, length_m=200, inner_diameter_mm=80)
net.sink(b, mdot_kg_per_s=2)
print(net.solve().junctions["p_bar"][b])  # 2.9525 bar
```

### Check an existing heat schedule

The [annual CSV example](https://hupe1980.github.io/pipegrid/docs/service/#check-a-year-from-csv)
lists plants with `--list-plants`. Use `--plant 0` for hourly shortfalls and
limiting consumers. Add `--summary` for JSON counts.

```python
net = pipegrid.load("network.json")  # heat network with a plant and consumers
plant = net.element("plants", 0)  # input settings, before solving
solution = net.solve()
solution.service().status  # check the solved state without another solve
solution.pipes["dp_bar"]  # one pressure drop per pipe
solution.consumers["dp_bar"].min()  # NumPy arrays, units in the column names
solution.summary["heat_loss_kw"]
solution.summary["heat_residual_kw"]  # heat surplus after demand and losses
```

```python
import numpy as np

hours = np.arange(8760)
demand = 150 + 100 * np.cos(2 * np.pi * hours / 8760)  # kW at consumer 0
profiles = {"consumers": {"id": [0], "heat_kw": demand, "min_supply_c": np.full(8760, 60.0)}}
study = net.check_service(profiles)  # keep the plant settings fixed
print(study.status, study.failed)
print(study.violated)  # hours below either target, counted once
h = study.temperature.worst
if not study.failed and h is not None:
    t = study.scenario(h).temperature  # copy just this hour
    print(h, t["consumer"][0], t["margin_k"][0])

columns = {"consumers": ["dp_bar"]}
print(net.batch_output_bytes(profiles, columns=columns))
year = net.solve_batch(profiles, columns=columns, max_output_bytes=128 * 1024**2)
if not year.failed:
    print(year.consumers.scenario(-1)["dp_bar"])  # last hour only
    print(year.summary["heat_loss_kw"].sum() / 1e3)  # MWh lost in the year

# Search assumes increasing supply preserves service.
curve = net.lowest_supply(profiles, floor_c=55, ceiling_c=95)
if not curve.failed:
    print(curve.supply_c.max())  # peak required supply in °C
    margins = curve.service()  # at the chosen temperatures, without another solve
    print(margins.pressure.worst)  # hour with least pressure to spare, or None
```

Use a vector for shared demand or a matrix for individual consumers. Pass
`id` as a vector of unique non-negative integers. For design alternatives, use
`net.solve_batch(profiles, independent=True)`. Each case then starts and
replays on its own. Time series reuse previous results by default.

### Methane distribution

```python
gas = pipegrid.Network(fluid="methane")  # or "hydrogen", or your own gas
a, b = gas.junctions(2)
gas.feed(a, pressure_bar=0.05)
gas.pipe(a, b, length_m=300, inner_diameter_mm=100)
gas.sink(b, mdot_kg_per_s=0.01)
gas.solve().pipes["vdot_norm_m3_per_h"]  # normal volume flow
```

NumPy is required. Install `pipegrid[pandas]` or `pipegrid[polars]` for data frames.
Solver errors inherit from `pipegrid.Error`. For batches, inspect `year.errors` by scenario.

[Python guide](https://hupe1980.github.io/pipegrid/docs/python/) ·
[Service margins](https://hupe1980.github.io/pipegrid/docs/service/) ·
[Time series](https://hupe1980.github.io/pipegrid/docs/time-series/)

## License

Licensed under either of Apache License, Version 2.0 or MIT license at your option.
