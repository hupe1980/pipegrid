# pipegrid

**Steady-state flow in district-heating networks in pure Rust: pressures, mass flows and temperatures, radial and meshed.**

[![crates.io](https://img.shields.io/crates/v/pipegrid)](https://crates.io/crates/pipegrid)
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

Or load a network: `Network::from_json` (pipegrid JSON, units in the field names) or
`Network::from_pandapipes_json` (a file written by `pandapipes.to_json`).

## What it does

| | |
|---|---|
| Hydraulics | pressures and mass flows in radial and meshed networks: Darcy–Weisbach friction with Colebrook–White solved exactly, minor losses, valves, pumps, plants, feeds, sinks, sources, elevation; flow direction is a result |
| Heat | supply and return temperatures, heat losses along pipes, mixing at junctions; consumers by heat demand with a temperature drop, return temperature or mass flow; water properties depend on temperature |
| Results | typed results per element, tables with units in the column names, CSV, a summary (plant heat, losses, worst consumer) and a convergence report |
| Errors | every problem of a network at once, with the element and a fix; a solve that misses its tolerance is an error, never a best effort |
| Verified | analytic solutions, and 43 pandapipes example networks with their OpenModelica and STANET reference values ([verification](https://hupe1980.github.io/pipegrid/docs/verification/)) |
| Speed | 4.3 ms for the 2559-junction Schutterwald water network, 1.4 ms for its 488-junction heat network; pandapipes takes 21 ms and 18 ms (`just speed`, `just speed-pandapipes`, Apple M4 Pro) |

Pure Rust without `unsafe` and without a C toolchain; builds for WebAssembly; every
dependency MIT or Apache-2.0. Every method is cited in the
[documentation](https://hupe1980.github.io/pipegrid/docs/methods/).

## License

Licensed under either of [Apache License, Version 2.0](LICENSE-APACHE) or
[MIT license](LICENSE-MIT) at your option.
