+++
title = "Calibrate a heat network from sensors"
description = "Fit pipe heat loss, roughness and consumer demand to a few temperature, flow and pressure sensors, with standard errors and a check on withheld data."
weight = 27
+++

Insulation ages and meters are few. `calibrate` finds the factors on heat loss, roughness and
demand that best explain your readings and says how certain each one is.

## Python

```python
import numpy as np
import pipegrid
from pipegrid import Sensor


def town(loss):
    net = pipegrid.Network()
    s, a, b, r = net.junctions(4)
    net.plant(r, s, supply_pressure_bar=6, supply_c=80, lift_bar=3)
    for x, y in ((s, a), (b, r)):
        net.pipe(x, y, length_m=1200, inner_diameter_mm=80, heat_loss_w_per_mk=loss)
    net.consumer(a, b, heat_kw=150, dt_k=30)
    return net


hours = np.arange(48) / 2
schedule = {"plants": {"supply_c": 78 + 6 * np.sin(hours * np.pi / 12)}}

# Stand-in for a data logger: the same town with pipes that lose 1.6 times the heat.
real = town(loss=0.4)
readings = real.solve_batch(schedule, time_step_s=1800).plants["t_in_c"][:, 0]

fit = town(loss=0.25).calibrate(
    schedule,
    sensors=[Sensor("plants", "t_in_c", 0, readings, sigma=0.2)],
    groups={"street": ("heat_loss", [0, 1])},
    time_step_s=1800,
)
print(fit.factors["street"])  # value about 1.6 and its standard error
fit.network.save("calibrated.json")
```

A sensor is one numeric column of one element, with a reading per scenario (`NaN` where there
is none) and `sigma`, the standard deviation of its error. A group shares one factor, applied
to `heat_loss` or `roughness` of pipes or to `demand` of consumers.

Set `time_step_s` whenever temperatures change. A steady model blames
[travel times](@/docs/transport-delays.md) on the parameters.

## Can I trust the result?

| Check | What it tells you |
|---|---|
| `std_error` of a factor | How far the readings pin it down, allowing for misses that last over several readings. A constant offset of a sensor or a wrong length shows only in the check below |
| `misfit` | About 1: the model explains the readings to within the sensors' noise. Well above 1: something else is wrong |
| `scores` | Bias, mean absolute, root mean square and largest error per sensor |
| `InfeasibleError` | The readings hardly depend on a group or cannot tell it from the others, or its factor leaves 1/100 to 100 |

Then test it on readings you kept back, from other weather if you can:

```python
later = {"plants": {"supply_c": 88 - 10 * (hours % 24 < 6)}}
kept_back = real.solve_batch(later, time_step_s=1800).plants["t_in_c"][:, 0]
score = fit.network.score(
    fit.correct(later),  # carries demand factors over to heat_kw profiles
    sensors=[Sensor("plants", "t_in_c", 0, kept_back, sigma=0.2)],
    time_step_s=1800,
)[0]
print(score.mae, score.worst_error)
```

## Rust

```rust
use pipegrid::prelude::*;
use pipegrid::{Batch, Group, Kind, Sensor};

fn main() -> Result<(), Error> {
    let mut net = Network::new();
    let [plant, home] = net.junctions();
    net.add(Feed::new(plant, bar(6.0), celsius(80.0)));
    let old = net.add(Pipe::new(plant, home, m(1000.0), mm(80.0)).heat_loss(w_per_mk(0.2)));
    net.add(Sink::new(home, kg_per_s(1.0)));

    let thermometer = Sensor::new(Kind::Junction, "t_c", home.index(), vec![75.17, 75.25, 75.21], 0.1);
    let groups = [Group::heat_loss("old", &[old])];
    let fit = net.calibrate(&Batch::new(3), &[thermometer], &groups, &Options::default())?;
    let loss = &fit.factors[0];
    println!("{:.2} ± {:.2}, misfit {:.2}", loss.value, loss.std_error, fit.misfit);
    assert!((loss.value - 1.5).abs() < 0.1);
    Ok(())
}
```

## Which sensors help?

- **Heat loss**: supply temperature at the far end, or the plant's return.
- **Demand**: the plant's flow, or the flow into a street.
- **Roughness**: a pressure far from the plant, at high flow.

Start with one group per street or year of construction. Add groups while the standard
errors stay small. The [method](@/docs/methods.md#calibration) is weighted least squares.
