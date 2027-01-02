# pipegrid

[![PyPI](https://img.shields.io/pypi/v/pipegrid)](https://pypi.org/project/pipegrid/)
[![License: MIT OR Apache-2.0](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue)](https://github.com/hupe1980/pipegrid#license)

**Simulate district heating, gas and water networks in Python.** The
[Rust solver](https://crates.io/crates/pipegrid) computes pressures, flows and
temperatures in radial or meshed networks, with transport delays, calibration from sensors, and
natural gas and hydrogen blends. It runs and edits EPANET files, with leakage and the cost of pumping. Results are read-only NumPy arrays.

## Status

Pre-1.0: interfaces may change between minor versions. Results are
[verified](https://hupe1980.github.io/pipegrid/docs/verification/) against EPANET, pandapipes, DESTEST,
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

### Heat networks, hour by hour

```python
net = pipegrid.load("network.json")  # pipegrid or pandapipes JSON
solution = net.solve()
solution.consumers["dp_bar"].min()  # NumPy arrays, units in the column names
worst = net.element("consumers", solution.summary["worst_consumer"])
solution.route_to(worst["inlet"])  # distance, pressure and temperature from the plant
net.update("pipes", 0, inner_diameter_mm=125)  # try another pipe
```

```python
import numpy as np

hours = np.arange(8760)
factor = 0.65 + 0.35 * np.cos(2 * np.pi * hours / 8760)
profiles = {"consumers": {"heat_factor": factor, "min_supply_c": np.full(8760, 60.0)}}

study = net.check_service(profiles)  # is every consumer served by the plant as it is set?
print(study.status, study.violated)  # and in how many hours not
year = net.solve_batch(profiles, columns={"consumers": ["dp_bar"]})
print(year.failed, year.summary["heat_loss_kw"].sum() / 1e3)  # MWh lost in the year
curve = net.lowest_supply(profiles, floor_c=55, ceiling_c=95)
print(curve.supply_c.max())  # °C in the most demanding hour
```

The [annual CSV checker](https://hupe1980.github.io/pipegrid/docs/service/#check-a-year-from-csv)
does this for a schedule in a file, without writing code.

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
gas = pipegrid.Network(fluid={"composition": {"methane": 0.96, "ethane": 0.04}})
station, plant, town = gas.junctions(3)
gas.feed(station, pressure_bar=0.8)
gas.source(plant, mdot_kg_per_s=0.002, fluid="hydrogen")  # gases mix where they meet
gas.pipe(station, plant, length_m=800, inner_diameter_mm=150)
gas.pipe(plant, town, length_m=500, inner_diameter_mm=100)
gas.sink(town, power_kw=2000)  # customers need energy
gas.solve().junctions["wobbe_index_kwh_per_m3"]  # and hydrogen_fraction, calorific value
```

### Water networks from EPANET

```python
from pipegrid import epanet

inp = epanet.loads("""
[JUNCTIONS]
 town   10   5
[RESERVOIRS]
 lake   60
[PIPES]
 main   lake  town  1000  150  120  ; laid 1978
[OPTIONS]
 Units LPS
""")  # or epanet.load("town.inp")
day = inp.simulate()  # over the file's duration, here one instant
day.nodes.of("town", "p_bar")
day.leaked_m3, day.energy_kwh, day.cost  # and day.pumps, one by one
inp.set("PIPES", "main", "diameter", 200)  # comments and all other sections stay
inp.save("wider.inp")
```

NumPy is required. Install `pipegrid[pandas]` or `pipegrid[polars]` for data frames.
Solver errors inherit from `pipegrid.Error`. For batches, inspect `year.errors` by scenario.

[Python guide](https://hupe1980.github.io/pipegrid/docs/python/) ·
[Pressure diagram](https://hupe1980.github.io/pipegrid/docs/pressure-diagram/) ·
[Service margins](https://hupe1980.github.io/pipegrid/docs/service/) ·
[Time series](https://hupe1980.github.io/pipegrid/docs/time-series/) ·
[Transport delays](https://hupe1980.github.io/pipegrid/docs/transport-delays/) ·
[Calibration](https://hupe1980.github.io/pipegrid/docs/calibration/) ·
[Gas networks](https://hupe1980.github.io/pipegrid/docs/gas/) ·
[Water networks](https://hupe1980.github.io/pipegrid/docs/water/)

## License

Licensed under either of Apache License, Version 2.0 or MIT license at your option.
