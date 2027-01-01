+++
title = "Network model and units"
description = "Elements, units, JSON format and result columns of a district heating or gas network: pipes, valves, pumps, plants, consumers, feeds and sinks."
weight = 20
+++

## Elements

A network is a set of junctions and the elements that connect them or attach to them.
Every element can be named and taken out of service.

| Element | Connects | Given | Defaults |
|---|---|---|---|
| Junction | | elevation above sea level | 0 m |
| Pipe | from → to | length (≥ 0), inner diameter | roughness 0.1 mm, heat loss 0 W/(m·K), ambient of the network (10 °C), loss coefficient ζ 0 |
| Valve | from → to | diameter | ζ 0, open |
| Pump | suction → discharge | lift as a quadratic in volume flow | |
| Plant | inlet (return) → outlet (supply) | supply pressure, supply temperature, and a pressure lift or a mass flow | |
| Feed | junction | pressure, and for a liquid the temperature | |
| Sink | junction | mass flow drawn, or for a gas the power | |
| Source | junction | mass flow fed in; optionally its temperature | enters at its junction's temperature |
| Consumer | inlet (supply) → outlet (return) | heat demand, and a temperature drop, a return temperature or a mass flow | no required supply temperature or differential pressure ([supply temperature](@/docs/supply-temperature.md)) |

A plant circulates water. Its supply and return rates must agree within
10⁻⁹ times the larger magnitude, with a floor of 10⁻⁹ kg/s. Reverse circulation
or a mismatch raises an infeasibility error. For a one-way supply, use a feed.

An elevated junction is `net.add(Junction::at(m(112.0)))`; `net.ambient = celsius(8.0)` sets
the temperature of the surroundings for pipes without their own, and the temperature a gas
flows at.

A gas network has junctions, pipes (without heat loss), valves, feeds (`Feed::gas`), sinks
and sources; plants, consumers and pumps belong to heat networks. See
[Gas networks](@/docs/gas.md).

A pipe of length 0 without loss coefficient and an open valve with ζ = 0 are ideal
connections: their two junctions share one pressure, apart from the difference in elevation.

Flow direction is a result. A pipe's mass flow is positive from `from` to `to`; a negative
value means the water flows the other way, and its inlet and outlet temperatures follow the
water.

## The fluid

`Fluid::water()` is liquid water from 0 °C to 150 °C with density, viscosity and heat
capacity depending on temperature. `Fluid::constant(ρ, μ, c_p)` and `Fluid::custom` take
other liquids; each property is constant, linear in temperature or a table.

`Fluid::mixture` takes a gas analysis in mole fractions; `Fluid::methane()` and
`Fluid::hydrogen()` are the pure gases. `Fluid::ideal_gas` and `Fluid::linear_gas` (normal
density and a K number linear in the pressure) take other gases. See [Gas networks](@/docs/gas.md).

## Units

In Rust, every quantity is a type: `Pascals`, `Kelvin`, `KelvinDelta`, `Metres`,
`KilogramsPerSecond`, `Watts` and so on, made with `bar(…)`, `celsius(…)`, `k(…)`, `m(…)`,
`mm(…)`, `kg_per_s(…)`, `kw(…)`, `w_per_mk(…)`. Pressures are gauge pressures, relative to
the standard atmosphere at the junction's height (`units::atmosphere`).

In JSON and in the result tables the unit is part of the field name: `pressure_bar`,
`supply_c`, `inner_diameter_mm`, `heat_kw`, `mdot_kg_per_s`.

## pipegrid JSON

```json
{
  "format": "pipegrid",
  "version": 1,
  "fluid": "water",
  "ambient_c": 10,
  "junctions": [{ "name": "plant out" }, {}, {}, { "elevation_m": 4 }],
  "plants": [{ "inlet": 3, "outlet": 0, "supply_pressure_bar": 6, "lift_bar": 3, "supply_c": 80 }],
  "pipes": [
    { "from": 0, "to": 1, "length_m": 300, "inner_diameter_mm": 100, "heat_loss_w_per_mk": 0.25 },
    { "from": 2, "to": 3, "length_m": 300, "inner_diameter_mm": 100, "heat_loss_w_per_mk": 0.25 }
  ],
  "consumers": [{ "inlet": 1, "outlet": 2, "heat_kw": 250, "return_c": 45, "min_supply_c": 65 }]
}
```

- Junctions are referred to by their position in `junctions`.
- Unknown fields are refused, so a misspelt field is an error, not a silent default.
- `fluid` is `"water"`, `"methane"`, `"hydrogen"`, a liquid object with
  `density_kg_per_m3`, `viscosity_pa_s` and `heat_capacity_j_per_kgk`, each a number,
  `{"linear_k": [value at 0 K, change per K]}` or `{"table_c": [[°C, value], …]}`, a gas
  analysis such as `{"composition": {"methane": 0.8, "hydrogen": 0.2}}`, or a gas object with
  `normal_density_kg_per_m3` and `viscosity_pa_s` and optionally
  `k_number_linear_bar: [k0, slope]`.
- A feed's `temperature_c` is required for a liquid and left out for a gas.
- A feed or source of a gas network may have a `fluid` of its own, a gas analysis. A sink has
  exactly one of `mdot_kg_per_s` and `power_kw`; `power_kw` needs a gas analysis.
- A pump's `lift_bar` is `[a0, a1, a2]`: lift in bar for a volume flow `V` in m³/h,
  `a0 + a1·V + a2·V²`.
- A plant has exactly one of `lift_bar` and `mdot_kg_per_s`; a consumer exactly one of
  `dt_k`, `return_c` and `mdot_kg_per_s`. A source's `temperature_c` is optional.
- A pipe's `wall_capacity_j_per_mk` and a consumer's `max_mdot_kg_per_s` are optional and
  explained with [transport delays](@/docs/transport-delays.md).
- A consumer's `min_supply_c` and `min_dp_bar` are optional. Both the
  [supply temperature search](@/docs/supply-temperature.md) and the
  [fixed schedule check](@/docs/service.md) use them.
- `Network::to_json` writes the whole network. Use
  `net.element_json(Kind::Plant, 0)?` for one input object in Rust or
  `net.element("plants", 0)` for a dictionary in Python.
- Loading checks size limits first (`Limits`: 256 MiB and 10 million elements by default) and
  reports every problem of the network at once.

## Result tables

Each table has one row per element in id order and `NaN` where a value does not exist (an
element out of service, a junction without supply).

| Table | Columns |
|---|---|
| junctions | id, name, elevation_m, supplied, p_bar, t_c |
| pipes | id, name, from, to, mdot_kg_per_s, v_m_per_s, dp_bar, t_in_c, t_out_c, heat_loss_kw, reynolds, friction_factor |
| valves | id, name, from, to, open, mdot_kg_per_s, dp_bar |
| pumps | id, name, from, to, mdot_kg_per_s, lift_bar, power_kw |
| plants | id, name, inlet, outlet, control, mdot_kg_per_s, p_in_bar, p_out_bar, t_in_c, t_out_c, heat_kw, pump_power_kw |
| feeds | id, name, junction, mdot_kg_per_s, p_bar, t_c |
| sinks | id, name, junction, mdot_kg_per_s, p_bar, t_c |
| sources | id, name, junction, mdot_kg_per_s, p_bar, t_c |
| consumers | id, name, inlet, outlet, mdot_kg_per_s, t_in_c, t_out_c, dp_bar, heat_kw |

`t_in_c` and `t_out_c` are where the water enters and leaves; `dp_bar` is `p_from − p_to`
for pipes and valves and the differential pressure available across a consumer.

A gas network's tables leave out the heat columns (`t_in_c`, `t_out_c`, `heat_loss_kw`, and
`t_c` of feeds, sinks and sources) and add `vdot_norm_m3_per_h`, the flow as volume at 0 °C
and 1.01325 bar, after `mdot_kg_per_s` in pipes, feeds, sinks and sources. Feeds, sinks and
sources also have `power_kw`, junctions the [quality of their gas](@/docs/gas.md#results).

## Options

`net.solve_with(&Options { .. })` changes the tolerances and iteration limits. The defaults
need no tuning: 1 mPa for pressures and mass balance, 0.1 mK for temperatures, 100 hydraulic
and 100 coupling iterations (500 for a steady state of a liquid, 2,000 in a step of a
[time series with delays](@/docs/transport-delays.md)). A gas network's coupling converges on the pressure tolerance.
