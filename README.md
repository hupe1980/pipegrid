# pipegrid

**Steady-state flow in district-heating and gas networks in pure Rust: pressures, mass flows and temperatures, radial and meshed.**

[![CI](https://github.com/hupe1980/pipegrid/actions/workflows/ci.yml/badge.svg)](https://github.com/hupe1980/pipegrid/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue)](#license)
[![unsafe](https://img.shields.io/badge/unsafe-forbidden-success)](https://github.com/hupe1980/pipegrid/blob/main/src/lib.rs)

**[Documentation](https://hupe1980.github.io/pipegrid/) · [API reference](https://docs.rs/pipegrid)**

> 🚧 **Reserved.** Version 0.0.1 holds the name and the project setup; it has no API yet.

## What it will do

| | In the first release |
|---|---|
| Hydraulics | pressures and mass flows in radial and meshed networks: pipes with Darcy–Weisbach friction, valves, pumps, sources and sinks |
| Heat | supply and return temperatures with heat losses along pipes; consumers as heat exchangers |
| Gas | low- and medium-pressure gas networks, with the gas's properties as input |
| Results | pressures, flows, velocities, temperatures and losses per element, with a convergence report |
| Checked against | pandapipes on the same networks, in a harness outside the crate |

Pure Rust, no C or C++ toolchain, MIT OR Apache-2.0 throughout.

## License

Licensed under either of [Apache License, Version 2.0](LICENSE-APACHE) or
[MIT license](LICENSE-MIT) at your option.
