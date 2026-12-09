+++
title = "Status"
description = "What pipegrid implements today, and what the first release brings."
weight = 120
+++

pipegrid is **reserved**: version 0.0.1 holds the name on crates.io and PyPI and the project
setup, and has no API yet.

## Planned for the first release

| Part | Scope |
|---|---|
| Hydraulics | pressures and mass flows in radial and meshed networks: pipes with Darcy–Weisbach friction, valves, pumps, sources and sinks |
| Heat | supply and return temperatures with heat losses along pipes; consumers as heat exchangers |
| Gas | low- and medium-pressure gas networks, with the gas's properties as input |
| Results | pressures, flows, velocities, temperatures and losses per element, with a convergence report |
| Checked against | pandapipes on the same networks, in a harness outside the crate |

## Not in scope

Transients (water hammer), multiphase flow, network optimisation and design, and GIS: those stay with other tools.
