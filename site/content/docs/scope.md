+++
title = "Scope and model limits"
description = "What pipegrid simulates in district heating, gas and water networks, and what it leaves out: fluids, components, operating ranges and platforms."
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
| Water networks | [EPANET INP files](@/docs/water.md): tanks, pumps, check valves, demand patterns and simple controls over a day or longer |
| Scenarios | Hourly or subhourly profiles and independent design cases |
| Service | Temperature and differential pressure margins for fixed schedules or minimum supply settings |
| Input | Rust, Python, pipegrid JSON, pandapipes JSON or Python objects, EPANET INP |
| Output | Typed results, pressure diagrams, convergence reports, CSV, NumPy, pandas and Polars; INP files with changes |

## Where it runs

The core uses safe Rust 1.85+ and builds for WebAssembly. CI checks selected
[results across platforms](@/docs/verification.md). The Python package provides
CPython 3.11+ wheels for Linux, macOS and Windows on x86-64 and ARM64.

## What it leaves to other tools

- Gas transmission equipment: compressors, pressure regulators; non-isothermal gas flow, line
  pack, the travel time of gases; steam and multiphase flow.
- Pressure waves (water hammer) and heat stored in the ground.
- In heat and gas networks: storage tanks, check valves, pressure and flow controllers, heat
  exchangers between networks.
- In water networks: valves that control pressure or flow, rule-based controls, emitters,
  leakage, pressure-driven demand, water quality and energy cost. Files that need the first five are
  refused, not approximated.
- Consumers with a fixed return temperature at about a thousandth of their design load, at the
  end of a long pipe: the solve can end in an error although a steady state exists.
- Network design and optimisation, GIS and geometry: tools such as DHNx and uesgraphs
  build networks; pipegrid solves them.
