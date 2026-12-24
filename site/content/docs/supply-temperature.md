+++
title = "Minimum supply temperature"
description = "Find the lowest plant temperature that meets consumer targets and identify the limiting station each hour."
weight = 25
+++

Use `lowest_supply` to find the lowest common plant temperature that meets
consumer targets in each scenario. This assumes every higher setting through the
ceiling also works. The search reports contradictory trials but cannot exclude
disconnected feasible intervals. To test a specific setting, [check consumer service](@/docs/service.md).

## Rust

```rust
use pipegrid::prelude::*;
use pipegrid::{Batch, Kind, SetBy, SupplySearch};

fn main() -> Result<(), Error> {
    let mut net = Network::new();
    let s: [_; 3] = net.junctions(); // supply line
    let r: [_; 3] = net.junctions(); // return line
    net.add(Plant::with_lift(r[0], s[0], bar(6.0), bar(3.0), celsius(80.0)));
    for i in 0..2 {
        let pipe = |a, b| Pipe::new(a, b, m(800.0), mm(100.0)).heat_loss(w_per_mk(0.4));
        net.add(pipe(s[i], s[i + 1]));
        net.add(pipe(r[i + 1], r[i]));
        net.add(
            Consumer::with_return_temperature(s[i + 1], r[i + 1], kw(200.0), celsius(40.0))
                .min_supply(celsius(60.0 + 5.0 * i as f64)) // °C it needs at its inlet
                .min_dp(bar(0.3)), // and the differential pressure
        );
    }

    // A day of hours: the demand follows the clock.
    let demand: Vec<f64> = (0..24)
        .flat_map(|h| [1.0, 0.8].map(|f| f * (120.0 + 80.0 * (h as f64 / 24.0 * 6.28).cos())))
        .collect();
    let day = Batch::new(24).set(Kind::Consumer, "heat_kw", &[0, 1], demand);
    let search = SupplySearch::new(celsius(55.0), celsius(95.0));
    let curve = net.lowest_supply(&day, &search, &Options::default())?;

    for (h, point) in curve.points().iter().enumerate() {
        let point = point.as_ref().map_err(Clone::clone)?;
        let by = match point.set_by {
            SetBy::Supply(c) => format!("supply of consumer {}", c.index()),
            SetBy::ReturnTemperature(c) => format!("return control of consumer {}", c.index()),
            SetBy::DifferentialPressure(c) => format!("dp of consumer {}", c.index()),
            SetBy::Floor => "the floor".into(),
        };
        println!("{h:2}: {:.2} °C, set by {by}", point.supply.celsius());
    }
    Ok(())
}
```

## Python

```python
curve = net.lowest_supply(
    {"consumers": {"heat_kw": demand}},  # (hours, consumers), as in solve_batch
    floor_c=55,
    ceiling_c=95,
)
curve.supply_c  # °C per hour
curve.set_by  # "supply", "dp", "return" or "floor"
curve.consumer  # the consumer that sets it, -1 at the floor
report = curve.service()
h = report.temperature.worst
if not report.failed and h is not None:
    t = report.scenario(h).temperature
    print(h, t["consumer"][0], t["margin_k"][0])
```

Requirements are consumer fields: `min_supply_c` and `min_dp_bar` in pipegrid JSON and the
Python builder, `.min_supply()` and `.min_dp()` in Rust. Profiles can set them per hour.

## Which consumer limits the temperature?

`set_by` describes the trial one tolerance **below** the answer, clamped to
the floor. The consumer index identifies the station responsible.

| Python | Rust | Meaning |
|---|---|---|
| `supply` | `Supply` | The inlet was colder than its minimum. |
| `dp` | `DifferentialPressure` | Differential pressure fell below the target. |
| `return` | `ReturnTemperature` | A station could not draw its heat at the fixed return temperature. |
| `floor` | `Floor` | The floor itself worked. |

For the margins **at** the answer, use `curve.service()` in either language.
It builds a [service report](@/docs/service.md) from the accepted trials
without solving again. For one hour in Python, `curve.point(k)` returns a
one-row table and `curve.service(k)` returns its service report.
Read `curve.error(k)` for a failed search. Rust exposes `point.service` on success.
The smallest margin at the chosen setting can belong to a different station.
A failed search keeps its error and has no margins.

## What the answer means

- **Served.** Every consumer that draws heat gets at least `min_supply_c` at its inlet and
  `min_dp_bar` across it. Consumers without requirements, without demand or out of service
  impose nothing, even with fixed circulation.
  Without any requirement the floor must still solve. Surroundings warmer than the water
  can deliver a station temperature above the plant setting.
- **Within the tolerance.** The answer serves every consumer and the answer minus the
  tolerance (0.01 K by default) does not, unless it is the floor. The lower
  trial is clamped to the floor. Every answer comes from a converged solve.
  `curve.solution(k)` replays up to 64 time steps or one
  independent search to return all tables from the served trial.
- **Plants.** The searched plants (default: all in service) supply the same temperature;
  `SupplySearch::plants` (Python `plants=`) names them, the others keep their own.
- **Failures.** A scenario that the ceiling does not serve is an error naming the consumer
  and its shortfall; it does not stop the others. Bad settings (floor above ceiling, a
  tolerance below 10⁻⁶ K, unknown plants) are reported at once, before any solve.
- **Steady state.** Each hour is a steady state: the curve is a lower bound for planning,
  not a setpoint schedule. To see what a schedule does with
  travel times, run it with a [time step](@/docs/transport-delays.md).

## Comparing alternatives

By default, neighbouring hours can share a starting point and the previous
temperature estimate. For unrelated cases, pass `independent=True` in Python
or call `Batch::independent()` in Rust. Each search starts fresh and can still
reuse intermediate solutions within that search. See [batch modes](@/docs/time-series.md#should-i-use-independent-scenarios).
