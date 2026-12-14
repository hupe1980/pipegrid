+++
title = "Model limits"
description = "Check supported fluids, network components, operating ranges and platforms."
weight = 70
+++

## What it computes

| Part | Scope |
|---|---|
| Hydraulics | pressures and mass flows in radial and meshed networks: pipes with Darcy–Weisbach friction and minor losses, valves, fixed-speed pumps, plants, feeds, sinks and sources, with elevation |
| Heat | supply and return temperatures, heat losses along pipes, mixing at junctions; consumers by heat demand with a temperature drop, return temperature or mass flow |
| Gas | natural-gas, methane and hydrogen distribution networks up to 30 bar: isothermal flow at the ground temperature, real-gas compressibility checked against NIST, the weight of the gas column; pipes, valves, feeds, sinks and sources |
| Time series | many scenarios at once (the hours or quarter-hours of a year, design cases, elements switched off), each its own steady state |
| Service | check fixed plant settings and identify the worst temperature and pressure margins per scenario and across the study |
| Supply temperature | the lowest plant supply temperature that gives every consumer its required supply temperature and differential pressure, per scenario, and the consumer that sets it |
| Fluid | liquid water from 0 °C to 150 °C with temperature-dependent properties, or a liquid with constant, linear or tabulated properties; methane, hydrogen, or a gas of your own (ideal, from critical constants, or pandapipes' linear compressibility) |
| Input | Rust, Python, pipegrid JSON, pandapipes JSON (also a pandapipes object in Python) |
| Output | typed results per element, tables with units in the column names, CSV, NumPy, pandas and polars, a summary and a convergence report |

## Where it runs

The core uses safe Rust 1.85+ and builds for WebAssembly. CI checks selected
[results across platforms](@/docs/verification.md). The Python package provides
CPython 3.11+ wheels for Linux, macOS and Windows on x86-64 and ARM64.

## What it leaves to other tools

- Gas transmission: compressors, pressure regulators, non-isothermal flow, the natural-gas
  standards GERG-2008 and SGERG-88; steam and multiphase flow.
- Transients and dynamic thermal models (water hammer, plug flow, storage).
- Pressure and flow controllers, check valves, heat exchangers between networks.
- Network design and optimisation, GIS and geometry: tools such as DHNx and uesgraphs
  build networks; pipegrid solves them.
