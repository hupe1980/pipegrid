+++
title = "Transport delays in district heating"
description = "Simulate when a change of supply temperature reaches each building: plug flow with heat loss, pipe walls and stored heat, in Rust and Python."
weight = 26
+++

Water takes minutes to hours from the plant to a building. Give a batch a time step and its
scenarios become consecutive steps of one simulation: temperature fronts travel with the
water and cool on the way.

## Rust

```rust
use pipegrid::prelude::*;
use pipegrid::{Batch, Kind};
use std::time::Duration;

fn main() -> Result<(), Error> {
    let mut net = Network::new();
    let [s, a, b, r] = net.junctions();
    net.add(Plant::with_lift(r, s, bar(6.0), bar(3.0), celsius(70.0)));
    let pipe = |x, y| Pipe::new(x, y, m(1500.0), mm(100.0)).heat_loss(w_per_mk(0.3));
    net.add(pipe(s, a));
    net.add(pipe(b, r));
    net.add(Consumer::with_temperature_drop(a, b, kw(250.0), k(30.0)));

    // Ten-minute steps; the plant goes from 70 to 80 °C after 40 minutes.
    let supply = (0..48).map(|i| if i < 4 { 70.0 } else { 80.0 }).collect();
    let day = Batch::new(48)
        .set(Kind::Plant, "supply_c", &[0], supply)
        .time_step(Duration::from_secs(600));
    let run = net.solve_batch(&day, &Options::default())?;
    let inlet = |i| run.table(Kind::Consumer).unwrap().get("t_in_c", i, 0).unwrap();
    assert!(inlet(10) < 70.0 && inlet(20) > 75.0); // the front arrives in between
    Ok(())
}
```

## Python

```python
import numpy as np
import pipegrid

net = pipegrid.Network()
s, a, b, r = net.junctions(4)
net.plant(r, s, supply_pressure_bar=6, supply_c=70, lift_bar=3)
net.pipe(s, a, length_m=1500, inner_diameter_mm=100, heat_loss_w_per_mk=0.3)
net.pipe(b, r, length_m=1500, inner_diameter_mm=100, heat_loss_w_per_mk=0.3)
net.consumer(a, b, heat_kw=250, dt_k=30)

supply = np.where(np.arange(48) < 4, 70, 80)
run = net.solve_batch({"plants": {"supply_c": supply}}, time_step_s=600)
print(run.consumers["t_in_c"][:, 0].round(1))  # the front arrives about 1.6 hours later
print(run.summary["stored_heat_kw"][10])  # heat going into the water in the pipes
```

`check_service` takes the same time step and tests targets against delayed temperatures.

## What does a step mean?

- The series starts from the steady state of scenario 0. Begin before the period you need.
- Settings and flows hold during a step. Temperatures and heat rates are means over it.
- Pressures settle within a step.
- The heat balance includes `stored_heat_kw`, the rate at which the pipes gain heat.
- A failed step ends the series. Later steps report `Error::Interrupted`
  (`InterruptedSeriesError`) with the step that failed.

## Which time step should I use?

Take the interval of your schedule, usually 5 to 60 minutes. Along a pipe the method has no
discretisation error. Water passes a junction as its mean over the step, which blurs a front
by up to one step per junction, also between the segments of a pipe drawn in several pieces:
draw a long pipe as one. Halve the step to see the effect on your result.

## What happens when cold water arrives?

A consumer with `dt_k` or `return_c` draws more water when its supply is colder. Set
`max_mdot_kg_per_s` (`Consumer::max_flow`) to the limit of its valve. With a time step it then
takes what the limit allows and the shortfall appears in `unmet_heat_kw`. In a steady solve
exceeding the limit is an error.

Set `wall_capacity_j_per_mk` (`Pipe::wall_capacity`) to include the heat stored in a pipe's
wall, which slows a front. For steel take 3.9 MJ/(m³·K) times the wall's cross-section.

## Limits

Transport delays apply to liquids. The lowest supply temperature search and independent
scenarios are steady. The surroundings have a given temperature: heat stored in the ground
is not modelled. A pipe that takes more than 512 steps to flush keeps its heat but joins
neighbouring steps of similar temperature. See [how it is computed](@/docs/methods.md#transport-delays) and
[how it compares](@/docs/verification.md#transport-delays).
