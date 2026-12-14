# pipegrid

**Steady-state flow in district-heating and gas networks for Rust and Python: pressures, mass flows and temperatures, radial and meshed.**

[![crates.io](https://img.shields.io/crates/v/pipegrid)](https://crates.io/crates/pipegrid)
[![PyPI](https://img.shields.io/pypi/v/pipegrid)](https://pypi.org/project/pipegrid/)
[![docs.rs](https://img.shields.io/docsrs/pipegrid)](https://docs.rs/pipegrid)
[![CI](https://github.com/hupe1980/pipegrid/actions/workflows/ci.yml/badge.svg)](https://github.com/hupe1980/pipegrid/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue)](#license)
[![unsafe](https://img.shields.io/badge/unsafe-forbidden-success)](https://github.com/hupe1980/pipegrid/blob/main/src/lib.rs)

**[Documentation](https://hupe1980.github.io/pipegrid/) · [API reference](https://docs.rs/pipegrid)**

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

A heat network: a plant between return and supply line, consumers drawing heat.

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
    println!("{}", sol.table(pipegrid::Kind::Pipe).to_csv());
    Ok(())
}
```

A gas network: methane, hydrogen or a gas of your own, real-gas compressibility, flowing at
the ground temperature.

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

A year of hours in one call, on every core:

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
    let batch = Batch::new(8760).set(Kind::Sink, "mdot_kg_per_s", &[0], flow).keep(&[Kind::Junction]);
    let year = net.solve_batch(&batch, &Options::default())?;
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

```python
net = pipegrid.load("network.json")  # pipegrid JSON or a pandapipes file
solution = net.solve()
solution.pipes.to_pandas()  # one row per pipe: mdot_kg_per_s, v_m_per_s, dp_bar, t_out_c, ...
solution.consumers["dp_bar"].min()  # NumPy arrays, units in the column names
```

```python
import numpy as np

hours = np.arange(8760)
demand = 150 + 100 * np.cos(2 * np.pi * hours / 8760)  # kW, every consumer
year = net.solve_batch({"consumers": {"heat_kw": demand}})  # a year of hours, every core
year.consumers["dp_bar"].min(axis=0)  # the worst hour of every consumer
year.summary["heat_loss_kw"].sum() / 1e3  # MWh lost in the year

# The lowest plant supply temperature that serves every consumer's min_supply_c, hour by hour
curve = net.lowest_supply({"consumers": {"heat_kw": demand}}, floor_c=55, ceiling_c=95)
curve.supply_c, curve.consumer  # °C per hour, and the consumer that sets it
```

```python
gas = pipegrid.Network(fluid="methane")  # or "hydrogen", or your own gas
a, b = gas.junctions(2)
gas.feed(a, pressure_bar=0.05)
gas.pipe(a, b, length_m=300, inner_diameter_mm=100)
gas.sink(b, mdot_kg_per_s=0.01)
gas.solve().pipes["vdot_norm_m3_per_h"]  # normal volume flow
```

The same results as the crate, bit for bit; `pipegrid.from_pandapipes(net)` takes a
pandapipes network directly. Every failure is a `pipegrid.Error` subclass with the details
([Python guide](https://hupe1980.github.io/pipegrid/docs/python/)).

## What it does

| | |
|---|---|
| Hydraulics | pressures and mass flows in radial and meshed networks: Darcy–Weisbach friction with Colebrook–White solved exactly, minor losses, valves, pumps, plants, feeds, sinks, sources, elevation; flow direction is a result |
| Gas | methane, hydrogen and natural-gas distribution networks up to 30 bar: isothermal flow at the ground temperature, real-gas compressibility checked against NIST, the weight of the gas column, normal volume flows ([gas](https://hupe1980.github.io/pipegrid/docs/gas/)) |
| Heat | supply and return temperatures, heat losses along pipes, mixing at junctions; consumers by heat demand with a temperature drop, return temperature or mass flow; water properties depend on temperature |
| Results | typed results per element, tables with units in the column names, CSV, a summary (plant heat, losses, worst consumer) and a convergence report |
| Errors | every problem of a network at once, with the element and a fix; a solve that misses its tolerance is an error, never a best effort |
| Verified | analytic solutions, NIST compressibilities, and 54 pandapipes example networks (heat, water and gas) with their OpenModelica and STANET reference values ([verification](https://hupe1980.github.io/pipegrid/docs/verification/)) |
| Time series | a year of hours or quarter-hours in one call: demand, temperature and switching profiles in, scenario × element arrays out, on every core, failures per scenario ([time series](https://hupe1980.github.io/pipegrid/docs/time-series/)) |
| Supply temperature | the lowest plant supply temperature that gives every consumer its required supply temperature and differential pressure, hour by hour, and the consumer that sets it; a year of hours of the Schutterwald heat network in 1 s ([supply temperature](https://hupe1980.github.io/pipegrid/docs/supply-temperature/)) |
| Speed | 3 ms for the 2559-junction Schutterwald water network, 0.8 ms for its 488-junction heat network, 4 ms for its gas network, where pandapipes takes 19 ms, 19 ms and 16 ms; a year of quarter-hours of the heat network in 2 s (`just speed`, `just speed-pandapipes`, Apple M4 Pro, 14 cores) |

Pure Rust without `unsafe` and without a C toolchain; typed Python wheels for every
platform; builds for WebAssembly; the same results bit for bit on every platform; every
dependency MIT or Apache-2.0. Every method is cited in the
[documentation](https://hupe1980.github.io/pipegrid/docs/methods/).

## License

Licensed under either of [Apache License, Version 2.0](LICENSE-APACHE) or
[MIT license](LICENSE-MIT) at your option.
