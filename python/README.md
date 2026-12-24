# pipegrid

[![PyPI](https://img.shields.io/pypi/v/pipegrid)](https://pypi.org/project/pipegrid/)
[![License: MIT OR Apache-2.0](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue)](https://github.com/hupe1980/pipegrid#license)

**Simulate district heating and gas networks in Python.** The
[Rust solver](https://crates.io/crates/pipegrid) computes pressures, flows and
temperatures in radial or meshed networks, with transport delays, calibration from sensors, and
natural gas and hydrogen blends. Results are read-only NumPy arrays.

## Status

Pre-1.0: interfaces may change between minor versions. Results are
[verified](https://hupe1980.github.io/pipegrid/docs/verification/) against pandapipes, DESTEST,
NIST data and an independent GERG-2008.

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
lists plants with `--list-plants`. Choose a plant with `--plant 0` to see hourly
shortfalls. Add `--summary` for JSON counts and the limiting hour and consumer
for each metric.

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
factor = 0.65 + 0.35 * np.cos(2 * np.pi * hours / 8760)
profiles = {"consumers": {"heat_factor": factor, "min_supply_c": np.full(8760, 60.0)}}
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
    print(year.summary_at(-1)["heat_loss_kw"][0])  # final hour only
    print(year.summary["heat_loss_kw"].sum() / 1e3)  # MWh lost in the year

# Search assumes increasing supply preserves service.
curve = net.lowest_supply(profiles, floor_c=55, ceiling_c=95)
if not curve.failed:
    print(curve.point(-1)["supply_c"][0])  # final answer without replay
    print(curve.service().pressure.worst)  # hour with least pressure to spare, or None
```

`heat_factor` scales each consumer’s base demand. Use `heat_kw` for absolute loads. Pass
`id` as a vector of unique non-negative integers. For design alternatives, use
`net.solve_batch(profiles, independent=True)`. Each case then starts and
replays on its own. Time series reuse previous results by default.

### Transport delays and calibration

```python
net = pipegrid.Network()
plant, home = net.junctions(2)
net.feed(plant, pressure_bar=6, temperature_c=70)
old = net.pipe(plant, home, length_m=1000, inner_diameter_mm=100, heat_loss_w_per_mk=0.3)
net.sink(home, mdot_kg_per_s=2)

# 80 °C from the second five-minute step on; it arrives after about an hour.
schedule = {"feeds": {"temperature_c": [70] + 23 * [80]}}
run = net.solve_batch(schedule, time_step_s=300, keep=["junctions"])
readings = run.junctions["t_c"][:, home]  # or your sensor's

sensor = pipegrid.Sensor("junctions", "t_c", home, readings, sigma=0.1)
fit = net.calibrate(
    schedule, sensors=[sensor], groups={"old": ("heat_loss", [old])}, time_step_s=300
)
print(fit.factors["old"])  # the factor on the heat loss and its standard error
```

### Natural gas and hydrogen

```python
gas = pipegrid.Network(fluid={"composition": {"methane": 0.8, "hydrogen": 0.2}})
a, b = gas.junctions(2)
gas.feed(a, pressure_bar=70)
gas.pipe(a, b, length_m=20_000, inner_diameter_mm=500)
gas.sink(b, mdot_kg_per_s=50)
gas.solve().pipes["vdot_norm_m3_per_h"]  # normal volume flow
```

NumPy is required. Install `pipegrid[pandas]` or `pipegrid[polars]` for data frames.
Solver errors inherit from `pipegrid.Error`. For batches, inspect `year.errors` by scenario.

[Python guide](https://hupe1980.github.io/pipegrid/docs/python/) ·
[Service margins](https://hupe1980.github.io/pipegrid/docs/service/) ·
[Time series](https://hupe1980.github.io/pipegrid/docs/time-series/) ·
[Transport delays](https://hupe1980.github.io/pipegrid/docs/transport-delays/) ·
[Calibration](https://hupe1980.github.io/pipegrid/docs/calibration/) ·
[Gas networks](https://hupe1980.github.io/pipegrid/docs/gas/)

## License

Licensed under either of Apache License, Version 2.0 or MIT license at your option.
