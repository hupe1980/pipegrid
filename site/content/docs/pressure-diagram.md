+++
title = "Pressure diagram of a heat network"
description = "Plot supply and return pressure from the plant to any consumer, and find the pipe that uses up the pump lift. In Python and Rust."
weight = 23
+++

A pressure diagram shows supply and return pressure over the distance from the plant. The gap
between the lines is what a building there has across its station. Where they close in
steeply, a pipe is too narrow.

{{ <pressure_diagram /> }}

## Why does the last house fall short?

`route_to` gives the way the water took to a junction and `route_from` the way it takes back.
Both tables start at the plant, so they share one axis:

```python
import pipegrid

net = pipegrid.Network()
supply, back = net.junctions(6), net.junctions(6)
net.plant(back[0], supply[0], supply_pressure_bar=6, lift_bar=2, supply_c=80)
for i, d in enumerate([125, 125, 65, 80, 65]):
    net.pipe(supply[i], supply[i + 1], length_m=200, inner_diameter_mm=d, heat_loss_w_per_mk=0.2)
    net.pipe(back[i + 1], back[i], length_m=200, inner_diameter_mm=d, heat_loss_w_per_mk=0.2)
    net.consumer(supply[i + 1], back[i + 1], heat_kw=200, return_c=45, min_dp_bar=0.5)
solution = net.solve()

house = net.element("consumers", solution.summary["worst_consumer"])
there = solution.route_to(house["inlet"])
home = solution.route_from(house["outlet"])
print((there["p_bar"] - home["p_bar"]).round(2))  # [2.   1.89 1.82 0.68 0.49 0.35]
```

Between 400 and 600 m the difference drops from 1.82 to 0.68 bar. `via_id` names the pipe that
leads to each row, so try wider ones:

```python
variant = net.copy()
for pipe in (there["via_id"][3], home["via_id"][3]):
    variant.update("pipes", pipe, inner_diameter_mm=100)
print(round(variant.solve().summary["worst_consumer_dp_bar"], 2))  # 1.37
```

The house now has more than it needs, so the pump lift can come down.

## Plot it

```python
import matplotlib.pyplot as plt

plt.plot(there["distance_m"], there["p_bar"], label="supply")
plt.plot(home["distance_m"], home["p_bar"], label="return")
plt.legend()
```

`there.to_pandas()` and `to_csv()` in Rust take the same table to a spreadsheet.

## Rust

```rust
use pipegrid::prelude::*;

fn main() -> Result<(), Error> {
    let mut net = Network::new();
    let [s0, s1, r1, r0] = net.junctions();
    net.add(Plant::with_lift(r0, s0, bar(6.0), bar(2.0), celsius(80.0)));
    net.add(Pipe::new(s0, s1, m(300.0), mm(80.0)));
    net.add(Pipe::new(r1, r0, m(300.0), mm(80.0)));
    let house = net.add(Consumer::with_return_temperature(s1, r1, kw(200.0), celsius(45.0)));

    let solution = net.solve()?;
    let house = &net[house];
    let there = solution.route_to(house.inlet).unwrap();
    let home = solution.route_from(house.outlet).unwrap();
    println!("{}{}", there.to_csv(), home.to_csv());
    Ok(())
}
```

## What is in a route?

| Column | Meaning |
|---|---|
| `junction`, `name` | The junction |
| `distance_m` | Length of the pipes from the first row |
| `elevation_m`, `p_bar`, `t_c` | Its height, gauge pressure and temperature |
| `via`, `via_id` | The `pipe`, `valve` or `pump` that leads here from the row before; empty and −1 in the first row |

In a mesh the route follows the largest flow at each junction, which need not be the shortest
way. It starts at the plant, feed, source or consumer that most of the water comes from. In a
gas network it leads from the station to a customer. A junction nothing flows through has a
route of one row, and an unsupplied one has none (`None`).

To read an hour of a batch, use `year.solution(k).route_to(j)`.
