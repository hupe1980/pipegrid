+++
title = "Time series and batch solves"
description = "Scale heat demand with one hourly profile, compare independent design cases and estimate result memory for Rust and Python batch solves."
weight = 22
+++

Use `solve_batch` for hourly loads, design cases or outages. Each scenario is a
steady state unless you set a time step, which adds
[transport delays](@/docs/transport-delays.md). Select result columns to limit memory, or
[check service](@/docs/service.md) to find the worst margins without keeping tables.

## Rust

```rust
use pipegrid::prelude::*;
use pipegrid::{Batch, Kind};

fn main() -> Result<(), Error> {
    let mut net = Network::new();
    let s: [_; 3] = net.junctions(); // supply line
    let r: [_; 3] = net.junctions(); // return line
    net.add(Plant::with_lift(r[0], s[0], bar(6.0), bar(3.0), celsius(80.0)));
    for (i, base) in [200.0, 150.0].into_iter().enumerate() {
        let pipe = |a, b| Pipe::new(a, b, m(250.0), mm(100.0)).heat_loss(w_per_mk(0.25));
        net.add(pipe(s[i], s[i + 1]));
        net.add(pipe(r[i + 1], r[i]));
        net.add(Consumer::with_return_temperature(s[i + 1], r[i + 1], kw(base), celsius(45.0)));
    }

    // A year of hours: demand follows the season, the supply temperature the demand.
    let hours = 8760;
    let load = |h: usize| 0.55 + 0.45 * (2.0 * std::f64::consts::PI * h as f64 / 8760.0).cos();
    let factors: Vec<f64> = (0..hours).map(load).collect();
    let supply: Vec<f64> = (0..hours).map(|h| 70.0 + 15.0 * load(h)).collect();
    let batch = Batch::new(hours)
        .broadcast(Kind::Consumer, "heat_factor", &[0, 1], factors)
        .set(Kind::Plant, "supply_c", &[0], supply);
    let batch = batch.columns(&[(Kind::Consumer, "dp_bar")]);
    let bytes = net.batch_output_bytes(&batch)?;
    assert_eq!(bytes, 8760 * 2 * 8);
    let year = net.solve_batch(&batch.max_output_bytes(150_000), &Options::default())?;
    if let Some(e) = (0..hours).find_map(|h| year.error(h)) {
        return Err(e.clone());
    }

    let dp = year.table(Kind::Consumer).unwrap().column("dp_bar").unwrap(); // hours × consumers
    let worst = dp.iter().copied().fold(f64::INFINITY, f64::min);
    let loss_kwh: f64 = (0..hours).filter_map(|h| year.summary(h)).map(|s| s.heat_loss.kw()).sum();
    println!("{} failed; worst dp {worst:.3} bar; losses {:.1} MWh", year.failed(), loss_kwh / 1e3);
    Ok(())
}
```

## How do I vary demand without a matrix?

Use `heat_factor` with `Batch::broadcast` in Rust or a vector in Python.
One value per hour scales each selected consumer’s original demand. A factor
of 0.5 turns 200 and 150 kW into 100 and 75 kW. Zero removes heat demand
and leaves any prescribed mass flow unchanged.

Factors must be finite and nonnegative. Use `heat_kw` for absolute loads.
Set only one of the two per consumer per hour.
For individual values, `Batch::set` takes one row per scenario in element order.
`heat_factor` is a profile field only.

| Kind | Fields |
|---|---|
| `Network` | `ambient_c` |
| `Consumer` | `heat_kw`, `heat_factor`, `dt_k`, `return_c`, `mdot_kg_per_s`, `min_supply_c`, `min_dp_bar`, `in_service` |
| `Plant` | `supply_pressure_bar`, `supply_c`, `lift_bar`, `mdot_kg_per_s`, `in_service` |
| `Feed` | `pressure_bar`, `temperature_c`, `in_service` |
| `Sink` | `mdot_kg_per_s`, `power_kw`, `in_service` |
| `Source` | `mdot_kg_per_s`, `temperature_c`, `in_service` |
| `Pipe` | `ambient_c`, `in_service` |
| `Valve` | `open`, `loss_coefficient`, `in_service` |
| `Pump` | `in_service` |

## Can I change control modes between hours?

Yes. Set one of `dt_k`, `return_c` or `mdot_kg_per_s` per consumer and hour.
For plants, choose `lift_bar` or `mdot_kg_per_s`, for gas customers `mdot_kg_per_s` or
`power_kw`. Use `NaN` for the controls that are inactive in an hour.

For example, `dt_k=[20, NaN]` and `return_c=[NaN, 45]` select a 20 K drop
in hour 0 and a 45 °C return in hour 1. Two settings in the same hour fail
validation, and so does an hour without any: `NaN` anywhere else is a gap in the data, never
skipped. Each element ID may appear only once per field across profiles.
Flags (`in_service`, `open`) take 0 or 1. Profile errors are reported before solving.

## Select columns and budget memory

For 8,760 hours and 488 junctions, pressure alone takes 34,199,040 bytes.
Forecast the payload before deciding which results to retain.

```python
columns = {"junctions": ["p_bar"]}
size = net.batch_output_bytes(scenarios=8760, columns=columns)
year = net.solve_batch(scenarios=8760, columns=columns, max_output_bytes=64 * 1024**2)
assert year.junctions["p_bar"].nbytes == size
```

Each selected floating-point column uses eight bytes per scenario per row, including
failed scenarios. Use `columns={}` in Python or `.columns(&[])` in Rust to retain only
outcomes and summaries. Choose either `keep` or `columns`. Unknown, duplicate and
nonnumeric fields fail validation. An over-budget request fails before the first solve.
The limit includes only retained numeric columns. Reserve additional space for the network,
profiles, summaries, errors, worker scratch space and Python copies.

In Python, listing column names copies no values. Reading `year.junctions["p_bar"]`
copies and caches the full pressure array. For one hour, `year.junctions.scenario(k)`
copies just that hour across the selected columns. Keeping a `BatchTable` alive
retains the native batch. An extracted array or single hour can outlive it.

For fixed schedules, [check service](@/docs/service.md) computes the worst margins without
keeping every station's readings.

`keep` chooses the tables to return (default: every kind but junctions and pipes, which can
be large); memory grows as scenarios × kept rows; `summary(k)` is available for successful scenarios. `year.solution(k)` replays through scenario `k` with
every table, and `batch.network(&net, k)` gives its network. The same profiles drive
[the lowest supply temperature](@/docs/supply-temperature.md) of every scenario.

## Python

```python
import numpy as np

hours = np.arange(8760)
load = 0.55 + 0.45 * np.cos(2 * np.pi * hours / 8760)
year = net.solve_batch(
    {
        "consumers": {"heat_factor": load},  # one factor per hour
        "plants": {"supply_c": 70 + 15 * load},  # (hours,): the same for every plant
    },
    keep=("consumers", "plants"),
)
year.consumers["dp_bar"].min()  # (8760, 2) array
year.summary_at(-1)["heat_loss_kw"][0]  # final hour only
year.summary["heat_loss_kw"].sum() / 1e3  # MWh
year.plants.scenario(0).to_pandas()  # one hour as a table
```

The keys are the table names, plus `"network"` for `ambient_c`; `"id"` selects elements
with a vector of non-negative integers (default: all, in order).
A vector of shape `(hours,)` shares one value per hour. A matrix of shape
`(hours, 1)` requires exactly one selected element. The number of scenarios is the arrays' first dimension. Each
table is a `BatchTable` of read-only arrays of shape (scenarios, elements); `summary` is a
`Table` with one row per scenario, including the iteration counts. The solve releases the
GIL.

## Failures

A failed scenario leaves the other results available. In Rust and Python,
`year.error(k)` returns the failure or `None`. Failed rows have NaN measurements,
−1 for IDs and zero iterations. Count failures with Rust `year.failed()` or
Python `year.failed`. The default limit is one million scenarios
(`Limits::scenarios` in Rust, `max_scenarios` in Python).

## Should I use independent scenarios?

Use the default for a time series. Use `Batch::new(n).independent()` in Rust or
`independent=True` in Python to compare unordered alternatives. The choice applies
to `solve_batch`, `check_service` and `lowest_supply`.

| Behaviour | Time series | Independent cases |
|---|---|---|
| Initial state | Previous successful row within a 64-row block when compatible | Same as a standalone calculation |
| Full replay with `solution(k)` | Up to 64 rows | One row |
| Supply search | May try the previous answer first | Starts a new search for every row |

On a mesh, equal loads can sustain different flow patterns depending on the
starting point. Independent starts make each result reproducible after reordering.
They do not prove the solution is unique. Ties in a study still select the first
matching row.

```python
variants = {"consumers": {"id": [0], "heat_kw": [100, 150, 200]}}
cases = net.solve_batch(variants, independent=True, columns={"junctions": ["p_bar"]})
if not cases.failed:
    print(cases.junctions["p_bar"].min(axis=1))
```

Thread count does not affect the results. `threads` caps the number of workers,
including the caller, at the available parallelism. For repeated lookups, keep
the relevant columns. See [solver methods](@/docs/methods.md#batches).
