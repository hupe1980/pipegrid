+++
title = "Time series"
description = "Solve a district-heating network for every hour or quarter-hour of a year in seconds: demand and temperature profiles in, scenario × element arrays out, in Rust and Python."
weight = 25
+++

A batch solves one network for many scenarios: the hours of a year, a set of design cases,
pipes taken out one at a time. It runs on every core, starts each scenario from the one
before, and returns the results as arrays of scenarios × elements. A year of quarter-hours
(35,040 scenarios) on the 488-junction Schutterwald heat network takes 2 s on 14 cores.

Each scenario is a steady state of its own (quasi-static): no travel time of water between
hours and no heat stored in the pipes. That dynamic model is outside the
[scope](@/docs/scope.md).

## Rust

```rust
use pipegrid::prelude::*;
use pipegrid::{Batch, Kind};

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

    // A year of hours: demand follows the season, the supply temperature the demand.
    let hours = 8760;
    let load = |h: usize| 0.55 + 0.45 * (2.0 * std::f64::consts::PI * h as f64 / 8760.0).cos();
    let demand: Vec<f64> = (0..hours).flat_map(|h| [200.0 * load(h), 150.0 * load(h)]).collect();
    let supply: Vec<f64> = (0..hours).map(|h| 70.0 + 15.0 * load(h)).collect();
    let batch = Batch::new(hours)
        .set(Kind::Consumer, "heat_kw", &[0, 1], demand) // hour by hour, consumer by consumer
        .set(Kind::Plant, "supply_c", &[0], supply);
    let year = net.solve_batch(&batch, &Options::default())?;

    let dp = year.table(Kind::Consumer).unwrap().column("dp_bar").unwrap(); // hours × consumers
    let worst = dp.iter().copied().fold(f64::INFINITY, f64::min);
    let loss_kwh: f64 = (0..hours).filter_map(|h| year.summary(h)).map(|s| s.heat_loss.kw()).sum();
    println!("{} failed; worst dp {worst:.3} bar; losses {:.1} MWh", year.failed(), loss_kwh / 1e3);
    Ok(())
}
```

A profile sets one field of pipegrid JSON for a list of elements, one value per scenario and
element, scenario by scenario. `NaN` keeps the network's value.

| Kind | Fields |
|---|---|
| `Network` | `ambient_c` |
| `Consumer` | `heat_kw`, `dt_k`, `return_c`, `mdot_kg_per_s`, `min_supply_c`, `min_dp_bar`, `in_service` |
| `Plant` | `supply_pressure_bar`, `supply_c`, `lift_bar`, `mdot_kg_per_s`, `in_service` |
| `Feed` | `pressure_bar`, `temperature_c`, `in_service` |
| `Sink` | `mdot_kg_per_s`, `in_service` |
| `Source` | `mdot_kg_per_s`, `temperature_c`, `in_service` |
| `Pipe` | `ambient_c`, `in_service` |
| `Valve` | `open`, `loss_coefficient`, `in_service` |
| `Pump` | `in_service` |

Setting `dt_k`, `return_c` or `mdot_kg_per_s` of a consumer selects that control, and
`lift_bar` or `mdot_kg_per_s` of a plant likewise. `in_service` and `open` take 0 or 1.
A wrong field, id, length or flag is reported before anything is solved, all of them at
once, like the problems of a network.

`keep` chooses the tables to return (default: every kind but junctions and pipes, which can
be large); memory grows as scenarios × kept rows; `summary(k)` is always there. `year.solution(k)` solves scenario `k` again with
every table, and `batch.network(&net, k)` gives its network. The same profiles drive
[the lowest supply temperature](@/docs/supply-temperature.md) of every scenario.

## Python

```python
import numpy as np

hours = np.arange(8760)
load = 0.55 + 0.45 * np.cos(2 * np.pi * hours / 8760)
year = net.solve_batch(
    {
        "consumers": {"heat_kw": np.outer(load, [200, 150])},  # (hours, consumers)
        "plants": {"supply_c": 70 + 15 * load},  # (hours,): the same for every plant
    },
    keep=("consumers", "plants"),
)
year.consumers["dp_bar"].min()  # (8760, 2) array
year.summary["heat_loss_kw"].sum() / 1e3  # MWh
year.plants.scenario(0).to_pandas()  # one hour as a table
```

The keys are the table names, plus `"network"` for `ambient_c`; `"id"` selects elements
(default: all, in order). The number of scenarios is the arrays' first dimension. Each
table is a `BatchTable` of read-only arrays of shape (scenarios, elements); `summary` is a
`Table` with one row per scenario, including the iteration counts. The solve releases the
GIL.

## Failures

A failed scenario does not stop the others. `year.error(k)` (Python: `year.errors[k]`) is
the error a single solve of that scenario raises; its rows are `NaN`, its summary ids -1.
`failed()` counts them. More than a million scenarios is a `LimitError`
(`Limits::scenarios`, Python `max_scenarios`).

## Speed and reproducibility

Scenarios run in blocks of 64 consecutive scenarios. Within a block each starts from the
flows and temperatures of the one before and reuses its matrix structure, which makes a
scenario about 1.5 times as fast as a solve on its own; blocks spread over the cores. Each
block starts cold, so the results do not depend on the number of threads, bit for bit, and
the first scenario of each block equals its single solve exactly. The others agree with
their single solves within the tolerances. [Methods](@/docs/methods.md#batches) has the
details.
