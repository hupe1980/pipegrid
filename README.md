# pipegrid

**Simulate district heating, gas and water networks in Rust and Python.** Pressures, flows and temperatures in radial or meshed networks, with transport delays, calibration from sensors, and natural gas and hydrogen blends up to 350 bar that mix where they meet. Runs and edits EPANET files, with leakage and the cost of pumping.

[![crates.io](https://img.shields.io/crates/v/pipegrid)](https://crates.io/crates/pipegrid)
[![PyPI](https://img.shields.io/pypi/v/pipegrid)](https://pypi.org/project/pipegrid/)
[![docs.rs](https://img.shields.io/docsrs/pipegrid)](https://docs.rs/pipegrid)
[![CI](https://github.com/hupe1980/pipegrid/actions/workflows/ci.yml/badge.svg)](https://github.com/hupe1980/pipegrid/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue)](#license)
[![unsafe](https://img.shields.io/badge/unsafe-forbidden-success)](https://github.com/hupe1980/pipegrid/blob/main/src/lib.rs)

**[Documentation](https://hupe1980.github.io/pipegrid/) · [API reference](https://docs.rs/pipegrid)**

## Status

Pre-1.0: interfaces may change between minor versions. Results are
[verified](https://hupe1980.github.io/pipegrid/docs/verification/) against EPANET, pandapipes, DESTEST,
NIST data and an independent GERG-2008.

## Rust

```sh
cargo add pipegrid
```

```rust
use pipegrid::prelude::*;

fn main() -> Result<(), Error> {
    let mut net = Network::new();
    let [a, b] = net.junctions();
    net.add(Feed::new(a, bar(3.0), celsius(70.0)));
    net.add(Pipe::new(a, b, m(200.0), mm(80.0)));
    net.add(Sink::new(b, kg_per_s(2.0)));
    println!("{:.4} bar", net.solve()?.pressure(b).unwrap().bar());
    Ok(())
}
```

### District heating

```rust
use pipegrid::prelude::*;

fn main() -> Result<(), Error> {
    let mut net = Network::new();
    let s: [_; 3] = net.junctions(); // supply line
    let r: [_; 3] = net.junctions(); // return line
    net.add(Plant::with_lift(r[0], s[0], bar(6.0), bar(3.0), celsius(80.0)));
    for i in 0..2 {
        let pipe = |a, b| Pipe::new(a, b, m(250.0), mm(100.0)).heat_loss(w_per_mk(0.25));
        net.add(pipe(s[i], s[i + 1]));
        net.add(pipe(r[i + 1], r[i]));
        net.add(Consumer::with_return_temperature(s[i + 1], r[i + 1], kw(200.0), celsius(45.0)));
    }
    let sol = net.solve()?;
    println!("plant {:.1} kW", sol.summary().plant_heat.kw());
    if let Some(residual) = sol.summary().heat_residual() {
        println!("heat balance residual {:.3} W", residual.0);
    }
    println!("{}", sol.table(pipegrid::Kind::Pipe).to_csv());
    Ok(())
}
```

### Hydrogen

```rust
use pipegrid::prelude::*;

fn main() -> Result<(), Error> {
    let mut net = Network::with_fluid(Fluid::hydrogen());
    let [a, b] = net.junctions();
    net.add(Feed::gas(a, bar(0.1)));
    let pipe = net.add(Pipe::new(a, b, m(500.0), mm(100.0)));
    net.add(Sink::new(b, kg_per_s(0.004)));
    let sol = net.solve()?;
    let flow = sol.pipe(pipe).unwrap().normal_volume_flow.unwrap();
    println!("{:.4} bar, {:.1} m³/h", sol.pressure(b).unwrap().bar(), flow.m3_per_h());
    Ok(())
}
```

Or load a network: `Network::from_json` (pipegrid JSON, units in the field names) or
`Network::from_pandapipes_json` (a file written by `pandapipes.to_json`, heat or gas).

### Hourly pressure over a year

```rust
use pipegrid::prelude::*;
use pipegrid::{Batch, Kind};

fn main() -> Result<(), Error> {
    let mut net = Network::new();
    let [a, b] = net.junctions();
    net.add(Feed::new(a, bar(3.0), celsius(70.0)));
    net.add(Pipe::new(a, b, m(200.0), mm(80.0)));
    net.add(Sink::new(b, kg_per_s(2.0)));
    let flow = (0..8760).map(|h| 1.0 + (h % 24) as f64 / 12.0).collect(); // kg/s, hour by hour
    let batch = Batch::new(8760)
        .broadcast(Kind::Sink, "mdot_kg_per_s", &[0], flow)
        .columns(&[(Kind::Junction, "p_bar")]);
    let year = net.solve_batch(&batch, &Options::default())?;
    assert_eq!(year.failed(), 0);
    let p = year.table(Kind::Junction).unwrap().column("p_bar").unwrap(); // hours × junctions
    println!("lowest {:.3} bar", p.iter().copied().fold(f64::INFINITY, f64::min));
    Ok(())
}
```

## Python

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

## Guides

| Task | Guide |
|---|---|
| Set units, limits and result columns | [Network model](https://hupe1980.github.io/pipegrid/docs/model/) |
| Import existing networks | [pandapipes](https://hupe1980.github.io/pipegrid/docs/pandapipes/) |
| Simulate when heat arrives | [Transport delays](https://hupe1980.github.io/pipegrid/docs/transport-delays/) |
| Fit losses and demand to sensors | [Calibration](https://hupe1980.github.io/pipegrid/docs/calibration/) |
| Simulate and edit EPANET files | [Water networks](https://hupe1980.github.io/pipegrid/docs/water/) |
| Follow hydrogen and calorific value through a gas network | [Gas networks](https://hupe1980.github.io/pipegrid/docs/gas/) |
| Estimate output memory and replay failures | [Time series](https://hupe1980.github.io/pipegrid/docs/time-series/) |
| Draw a pressure diagram and find the narrow pipe | [Pressure diagram](https://hupe1980.github.io/pipegrid/docs/pressure-diagram/) |
| Identify a consumer below its targets | [Service margins](https://hupe1980.github.io/pipegrid/docs/service/) |
| Find the lowest feasible plant setting | [Supply temperature](https://hupe1980.github.io/pipegrid/docs/supply-temperature/) |
| Review reference comparisons and benchmarks | [Verification](https://hupe1980.github.io/pipegrid/docs/verification/) |

The solver uses safe Rust 1.85+ and builds for WebAssembly. Python uses the same
solver and returns read-only NumPy arrays. See the [Python guide](https://hupe1980.github.io/pipegrid/docs/python/)
for pandas, Polars and error handling.

## License

Licensed under either of [Apache License, Version 2.0](LICENSE-APACHE) or
[MIT license](LICENSE-MIT) at your option.
