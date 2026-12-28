+++
title = "Scope and model limits"
description = "What pipegrid simulates in district heating and gas networks, and what it leaves out: fluids, components, operating ranges and platforms."
weight = 70
+++

## What it computes

| Part | Scope |
|---|---|
| Hydraulics | Pressure and mass flow in radial and meshed networks with elevation, friction and minor losses |
| Heat | Supply and return temperatures, pipe losses, junction mixing and heat balance |
| Transport delays | Plug flow with heat loss, pipe wall capacity and stored heat |
| Calibration | Heat loss, roughness and demand from temperature, flow and pressure sensors |
| Consumers | Heat demand with a temperature drop, return temperature or mass flow |
| Gas | Isothermal flow at ground temperature. Natural gas, hydrogen and blends of 18 components up to 350 bar absolute |
| Gas quality | Mixture, calorific value and Wobbe index at every junction with several gases; customers in kW |
| Fluids | Water at 0–150 °C, custom liquids, gas mixtures and custom gases |
| Scenarios | Hourly or subhourly profiles and independent design cases |
| Service | Temperature and differential pressure margins for fixed schedules or minimum supply settings |
| Input | Rust, Python, pipegrid JSON, pandapipes JSON or Python objects |
| Output | Typed results, pressure diagrams, convergence reports, CSV, NumPy, pandas and Polars |

## Where it runs

The core uses safe Rust 1.85+ and builds for WebAssembly. CI checks selected
[results across platforms](@/docs/verification.md). The Python package provides
CPython 3.11+ wheels for Linux, macOS and Windows on x86-64 and ARM64.

## What it leaves to other tools

- Gas transmission equipment: compressors, pressure regulators; non-isothermal gas flow, line
  pack, the travel time of gases; steam and multiphase flow.
- Pressure waves (water hammer), storage tanks and heat stored in the ground.
- Pressure and flow controllers, check valves, heat exchangers between networks.
- Network design and optimisation, GIS and geometry: tools such as DHNx and uesgraphs
  build networks; pipegrid solves them.
