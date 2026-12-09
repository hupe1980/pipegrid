+++
title = "Scope"
description = "What pipegrid computes, where it runs, and what it leaves to other tools."
weight = 60
+++

## What it computes

| Part | Scope |
|---|---|
| Hydraulics | pressures and mass flows in radial and meshed networks: pipes with Darcy–Weisbach friction and minor losses, valves, fixed-speed pumps, plants, feeds, sinks and sources, with elevation |
| Heat | supply and return temperatures, heat losses along pipes, mixing at junctions; consumers by heat demand with a temperature drop, return temperature or mass flow |
| Fluid | liquid water from 0 °C to 150 °C with temperature-dependent properties, or a liquid with constant, linear or tabulated properties |
| Input | Rust, pipegrid JSON, pandapipes JSON |
| Output | typed results per element, tables with units in the column names, CSV, a summary and a convergence report |

## Where it runs

Everywhere Rust compiles, WebAssembly (`wasm32-unknown-unknown`) included. Pure Rust, no
`unsafe` code, no C or C++ toolchain; every dependency is MIT or Apache-2.0. Minimum Rust
version 1.85.

## What it leaves to other tools

- Gas networks, steam and multiphase flow.
- Transients and dynamic thermal models (water hammer, plug flow, storage).
- Pressure and flow controllers, check valves, heat exchangers between networks.
- Network design and optimisation, GIS and geometry: tools such as DHNx and uesgraphs
  build networks; pipegrid solves them.
