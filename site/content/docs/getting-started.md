+++
title = "Getting started in Rust"
description = "Install pipegrid, build a district-heating network in Rust or load one from JSON, solve it and read pressures, flows and temperatures."
weight = 10
+++

## Install

```sh
cargo add pipegrid
```

pipegrid needs Rust 1.85 or later and has no system dependencies. In Python,
`pip install pipegrid` gives the same solver ([Python guide](@/docs/python.md)).

## A pressure in five lines

Junctions come first; elements connect them. Every value carries its unit (`bar(3.0)`,
`celsius(70.0)`, `mm(80.0)`), so a diameter cannot be passed where a length belongs.

```rust
use pipegrid::prelude::*;

fn main() -> Result<(), Error> {
    let mut net = Network::new();
    let [a, b] = net.junctions();
    net.add(Feed::new(a, bar(3.0), celsius(70.0)));
    net.add(Pipe::new(a, b, m(200.0), mm(80.0)));
    net.add(Sink::new(b, kg_per_s(2.0)));
    let sol = net.solve()?;
    println!("{:.4} bar", sol.pressure(b).unwrap().bar());
    Ok(())
}
```

## A heat network

A plant sits between the return and the supply line. It holds the supply pressure and
either a pressure lift or a mass flow, at a supply temperature. Consumers draw their heat
demand between the two lines.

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
    let sum = sol.summary();
    println!("plant {:.1} kW, losses {:.1} kW", sum.plant_heat.kw(), sum.heat_loss.kw());
    if let Some((consumer, dp)) = sum.worst_consumer {
        println!("worst point: consumer {} with {:.2} bar", consumer.index(), dp.bar());
    }
    Ok(())
}
```

`cargo run --example heat_ring` runs a larger network and prints its tables.

## A network from a file

```rust,no_run
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let text = std::fs::read_to_string("net.json")?;
    let net = pipegrid::Network::from_json(&text)?; // or Network::from_pandapipes_json
    let sol = net.solve()?;
    for table in sol.tables() {
        std::fs::write(format!("{}.csv", table.name), table.to_csv())?;
    }
    Ok(())
}
```

[The model](@/docs/model.md) describes the JSON format; [Import pandapipes networks](@/docs/pandapipes.md)
what is read from a pandapipes file. [EPANET files](@/docs/water.md) have a reader of their own.

## Results

| Ask for | You get |
|---|---|
| `sol.junction(id)`, `sol.pipe(id)`, `sol.consumer(id)`, … | a typed result, or `None` for an element out of service or without supply |
| `sol.table(Kind::Pipe)`, `sol.tables()` | one row per element, units in the column names, `NaN` where a value does not exist; `to_csv()` |
| `sol.summary()` | plant and boundary heat, demand, losses, heat residual, pump power, the worst consumer, the fastest pipe, the lowest pressure |
| `sol.report()` | method, tolerances, iteration counts, the residual of every iteration |

## Errors

A solve returns a converged solution or one error that says why. Every problem of an
invalid network comes at once, each with its element, field, rule and fix:

```rust
use pipegrid::prelude::*;

let mut net = Network::new();
let [a, b] = net.junctions();
net.add(Feed::new(a, bar(3.0), celsius(70.0)));
net.add(Pipe::new(a, b, m(-5.0), mm(0.0)).named("P1"));
let err = net.solve().unwrap_err();
for problem in err.problems() {
    println!("{problem}"); // pipe 0 "P1": `length_m` …; …
}
assert_eq!(err.problems().len(), 2);
```

| Error | Meaning |
|---|---|
| `Invalid` | the network has problems; each names element, field, rule and fix |
| `Unsupplied` | a part of the network with demand has no pressure reference |
| `Infeasible` | the network cannot work as specified: a return temperature above the supply, a pressure below vacuum or at which the water would boil, two fixed pressures joined without loss |
| `NotConverged` | a stage missed its tolerance; names the stage, iteration, residual and worst element |
| `Interrupted` | an earlier step of a series with a time step failed, so this one has no start |
| `At` | the simulation of an [EPANET file](@/docs/water.md) failed at the time it names |
| `Cancelled` | a batch, search, calibration or simulation was stopped from outside |
| `Parse`, `Limit`, `Unsupported` | a file cannot be read, is too large, or uses a component pipegrid does not model |

A part of the network without demand and without a pressure reference is not an error:
its junctions are reported as unsupplied.
