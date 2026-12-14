+++
title = "Model limits"
description = "Check supported fluids, network components, operating ranges and platforms."
weight = 70
+++

## What it computes

| Part | Scope |
|---|---|
| Hydraulics | Pressure and mass flow in radial and meshed networks with elevation, friction and minor losses |
| Heat | Supply and return temperatures, pipe losses, junction mixing and heat balance |
| Consumers | Heat demand with a temperature drop, return temperature or mass flow |
| Gas | Isothermal flow at ground temperature. The virial model allows up to 30 bar absolute. |
| Fluids | Water at 0–150 °C, custom liquids, methane, hydrogen and custom gases |
| Scenarios | Hourly or subhourly profiles and independent design cases |
| Service | Temperature and differential pressure margins for fixed schedules or minimum supply settings |
| Input | Rust, Python, pipegrid JSON, pandapipes JSON or Python objects |
| Output | Typed results, convergence reports, CSV, NumPy, pandas and Polars |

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
