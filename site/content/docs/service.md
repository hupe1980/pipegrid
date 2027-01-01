+++
title = "Check a district heating schedule"
description = "Find the hours and consumers below supply temperature or differential pressure targets. Check an annual CSV and export the lowest margins as JSON."
weight = 24
+++

A converged network can still leave a building short of heat or differential pressure.
Use `check_service` to test fixed plant settings against consumer targets. To search
for a common plant temperature, use [lowest supply](@/docs/supply-temperature.md).
The resulting `curve.service()` reports the same measurements at the chosen settings.

## Python

Here one station needs 65 °C at its inlet and 0.3 bar across it. The plant supplies
70 °C in the first hour and 62 °C in the second.

```python
import pipegrid

net = pipegrid.Network()
s, a, b, r = net.junctions(4)
net.plant(r, s, supply_pressure_bar=6, lift_bar=2, supply_c=70)
net.pipe(s, a, length_m=200, inner_diameter_mm=80)
net.pipe(b, r, length_m=200, inner_diameter_mm=80)
net.consumer(a, b, heat_kw=100, dt_k=20, min_supply_c=65, min_dp_bar=0.3)

study = net.check_service({"plants": {"supply_c": [70, 62]}})
print(study.status, study.violated)  # violated 1
if study.failed:
    print(study.errors)  # scenario index to exception
h = study.temperature.worst
if h is not None:
    t = study.scenario(h).temperature
    print(h, t["consumer"][0], round(t["margin_k"][0], 2))  # 1 0 -3.0
```

With no arguments, `net.check_service()` checks the current settings once.
When comparing unordered alternatives, use `net.check_service(profiles, independent=True)`
or Rust `Batch::independent()` to start each scenario separately.
Pass `time_step_s` to check temperatures with [transport delays](@/docs/transport-delays.md).
Use `solution.service()` on an existing liquid solution to check its targets without solving again.

## How do I inspect one hour?

Python reads `study.temperature.worst` and `study.pressure.worst` without
copying any columns. Pass the index to `study.scenario(h)` for a one-row
report, or use `-1` for the last scenario. The row or its error is at index
zero. Consumer IDs stay unchanged. This works on `curve.service()` too.

## How many hours fell short?

For hourly schedules, `study.violated` counts each hour once, even if several
consumers miss both targets. The four counts `met`, `violated`, `failed` and
`unconstrained` sum to the number of scenarios. A failed solve leaves service unknown.

## Read the margins

| Field | Temperature | Differential pressure |
|---|---|---|
| Group | `study.temperature` | `study.pressure` |
| Actual and target | `actual_c`, `required_c` | `actual_bar`, `required_bar` |
| Actual minus target | `margin_k` | `margin_bar` |
| Limiting station | `consumer` | `consumer` |

A group’s `.checked` and `.violated` count **hours**. The columns `["checked"]`
and `["violated"]` count **consumers per hour**, with −1 on failure. The
`.valid` mask identifies hours with a measured minimum. Missing minima have consumer
−1 and NaN readings. The worst hour is `None` if no readings exist.

## Check a year from CSV

Download [check_schedule.py](https://raw.githubusercontent.com/hupe1980/pipegrid/v0.12.0/python/examples/check_schedule.py)
and install the matching Python package.

```sh
python -m pip install pipegrid==0.12.0
python check_schedule.py network.json --list-plants
python check_schedule.py network.json schedule.csv --plant 0
python check_schedule.py network.json schedule.csv --plant 0 --summary
```

The `--list-plants` command prints one JSON object per plant without running a study.
Choose an ID with `in_service` set to true and a `lift_bar` setting. `--plant` selects which
plant receives the supply temperature and lift (default 0).

The optional final column `heat_factor` scales base demand for **all** consumers,
including those served by other plants. Supply a finite nonnegative value every
hour or omit the column to keep base loads. Consumer targets come from the network.

Start on January 1 at midnight UTC. Provide one row per hour through December 31
at 23:00 UTC, including February 29 in leap years. The first rows look like this.

```csv
hour_utc,supply_c,lift_bar,heat_factor
2025-01-01T00:00Z,62,2,1
2025-01-01T01:00Z,70,2,0.5
```

With a 65 °C target at a consumer directly connected to the plant, the first
hour prints `2025-01-01T00:00Z temperature consumer 0 -3 K`. Each negative
pressure margin gets a separate line in bar. Failed hours show the error kind.
A gap, duplicate or nonfinite setting stops the check before solving.

| Schedule exit code | Meaning |
|---|---|
| 0 | All hours solved and all applicable targets passed. |
| 1 | At least one target was missed. All hours solved. |
| 2 | Invalid input, file error or incompatible plant. |
| 3 | At least one hour failed. Known shortfalls are still listed. |
| 4 | All hours solved but no target applied. |

## Which hours set the lowest margins?

Add `--summary` to print one JSON object with the same exit code.
Each metric reports the first hour with the smallest measured margin,
even when it passes. A metric with no readings is `null`.
Failed solves count toward `failed` and cannot set a minimum.

With one temperature shortfall and no pressure targets, the summary looks like this (values rounded).

```json
{
  "status": "violated",
  "met": 8759, "violated": 1, "failed": 0, "unconstrained": 0,
  "worst_temperature": {
    "hour_utc": "2025-01-01T00:00Z", "consumer": 0,
    "actual_c": 62, "required_c": 65, "margin_k": -3
  },
  "worst_pressure": null
}
```

Pressure readings use `actual_bar`, `required_bar` and `margin_bar`.

## Rust

```rust
use pipegrid::prelude::*;
use pipegrid::{Batch, Kind, ServiceStatus};

fn main() -> Result<(), Error> {
    let mut net = Network::new();
    let [s, a, b, r] = net.junctions();
    net.add(Plant::with_lift(r, s, bar(6.0), bar(2.0), celsius(70.0)));
    net.add(Pipe::new(s, a, m(200.0), mm(80.0)));
    net.add(Pipe::new(b, r, m(200.0), mm(80.0)));
    net.add(Consumer::with_temperature_drop(a, b, kw(100.0), k(20.0))
        .min_supply(celsius(65.0)).min_dp(bar(0.3)));
    let plan = Batch::new(2).set(Kind::Plant, "supply_c", &[0], vec![70.0, 62.0]);
    let study = net.check_service(&plan, &Options::default())?;
    assert_eq!(study.status(), ServiceStatus::Violated);
    assert_eq!((study.met, study.violated), (1, 1));
    if let Some(h) = study.temperature.worst {
        let hour = study.hours[h].as_ref().map_err(Clone::clone)?;
        if let Some(w) = hour.temperature.worst {
            println!("hour {h}, consumer {}: {}", w.consumer.index(), w.margin);
        }
    }
    Ok(())
}
```

Use `solution.service()?` for a single Rust solution. To combine existing
results in order, pass them to `ServiceReport::from_hours`.
Batch assessment keeps only the two checks and counts per scenario or the original error.
Use a [batch](@/docs/time-series.md) without a table selection.

## Interpret the result

- **Incomplete** means at least one solve failed. Known violations remain visible.
- **Violated** means all solves succeeded and at least one margin was negative.
- **Met** means all solves succeeded and every applicable target passed, including equality.
- **Unconstrained** means no target applied anywhere and all solves succeeded.

Only consumers in service drawing positive heat participate. Circulation alone imposes
no target. A negative differential pressure is always a violation: without `min_dp_bar` it counts
against 0 bar, if the consumer has a supply target.
Counts use each hour's profiled requirements. A missing target contributes
no measurement. For ties, the first hour and then the first consumer win, both zero-based.
The two minima can belong to different stations. To see which pipe causes a shortfall, draw the
[pressure diagram](@/docs/pressure-diagram.md).
