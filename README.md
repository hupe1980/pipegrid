# pipegrid

**Simulate district heating and gas networks in Rust and Python.** Pressures, flows and temperatures in radial or meshed networks, with transport delays, calibration from sensors, and natural gas and hydrogen blends up to 350 bar.

[![crates.io](https://img.shields.io/crates/v/pipegrid)](https://crates.io/crates/pipegrid)
[![PyPI](https://img.shields.io/pypi/v/pipegrid)](https://pypi.org/project/pipegrid/)
[![docs.rs](https://img.shields.io/docsrs/pipegrid)](https://docs.rs/pipegrid)
[![CI](https://github.com/hupe1980/pipegrid/actions/workflows/ci.yml/badge.svg)](https://github.com/hupe1980/pipegrid/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue)](#license)
[![unsafe](https://img.shields.io/badge/unsafe-forbidden-success)](https://github.com/hupe1980/pipegrid/blob/main/src/lib.rs)

**[Documentation](https://hupe1980.github.io/pipegrid/) · [API reference](https://docs.rs/pipegrid)**

## Status

Pre-1.0: interfaces may change between minor versions. Results are
[verified](https://hupe1980.github.io/pipegrid/docs/verification/) against pandapipes, DESTEST,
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
    let flow: Vec<f64> = (0..8760).map(|h| 1.0 + (h % 24) as f64 / 12.0).collect(); // kg/s, hour by hour
    let batch = Batch::new(8760).broadcast(Kind::Sink, "mdot_kg_per_s", &[0], flow).columns(&[(Kind::Junction, "p_bar")]);
    let year = net.solve_batch(&batch, &Options::default())?;
    if let Some(e) = (0..year.len()).find_map(|k| year.error(k)) { return Err(e.clone()); }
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
`net.solve_batch(profiles, independent=True)` or Rust `Batch::new(n).independent()`. Each case then starts and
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

## Guides

| Task | Guide |
|---|---|
| Set units, limits and result columns | [Network model](https://hupe1980.github.io/pipegrid/docs/model/) |
| Import existing networks | [pandapipes](https://hupe1980.github.io/pipegrid/docs/pandapipes/) |
| Simulate when heat arrives | [Transport delays](https://hupe1980.github.io/pipegrid/docs/transport-delays/) |
| Fit losses and demand to sensors | [Calibration](https://hupe1980.github.io/pipegrid/docs/calibration/) |
| Model natural gas and hydrogen blends | [Gas networks](https://hupe1980.github.io/pipegrid/docs/gas/) |
| Estimate output memory and replay failures | [Time series](https://hupe1980.github.io/pipegrid/docs/time-series/) |
| Identify a consumer below its targets | [Service margins](https://hupe1980.github.io/pipegrid/docs/service/) |
| Find the lowest feasible plant setting | [Supply temperature](https://hupe1980.github.io/pipegrid/docs/supply-temperature/) |
| Review reference comparisons and benchmarks | [Verification](https://hupe1980.github.io/pipegrid/docs/verification/) |

The solver uses safe Rust 1.85+ and builds for WebAssembly. Python uses the same
solver and returns read-only NumPy arrays. See the [Python guide](https://hupe1980.github.io/pipegrid/docs/python/)
for pandas, Polars and error handling.

## License

Licensed under either of [Apache License, Version 2.0](LICENSE-APACHE) or
[MIT license](LICENSE-MIT) at your option.
