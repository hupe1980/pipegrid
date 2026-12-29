+++
title = "Import pandapipes networks"
description = "Load a pandapipes network from JSON or Python and solve it with pipegrid: supported components, units and where the results differ."
weight = 50
+++

pipegrid reads the JSON files `pandapipes.to_json` writes (pandapipes 0.8 and later):

```rust,no_run
fn main() -> Result<(), Box<dyn std::error::Error>> {
    // In Python: pandapipes.to_json(net, "net.json")
    let net = pipegrid::Network::from_pandapipes_json(&std::fs::read_to_string("net.json")?)?;
    let sol = net.solve()?;
    print!("{}", sol.table(pipegrid::Kind::Junction).to_csv());
    Ok(())
}
```

pipegrid is an independent implementation, not a port, and it is not affiliated with the
pandapipes project. The reader follows the documented file layout.

## What is read

| pandapipes table | pipegrid element |
|---|---|
| `junction` | junction (`height_m` as elevation), in table order: row `i` becomes id `i`, whatever its pandapipes index |
| `pipe` | pipe (`u_w_per_m2k` refers to the outer surface: heat loss per metre is `u·π·d_o`, with the inner diameter where `outer_diameter_mm` is missing) |
| `valve` | valve |
| `pump` | pump, with the standard type's regression polynomial in bar over m³/h |
| `ext_grid` of type `p` or `pt` | feed (without `t_k`, at its junction's `tfluid_k`) |
| `sink`, `source` | sink, source (a source enters at its junction's temperature) |
| `heat_consumer` | consumer |
| `circ_pump_pressure`, `circ_pump_mass` | plant with a pressure lift or a mass flow (type `auto` or `pt`; `t` alone fixes no pressure and is refused) |

The fluid's properties are read as constants, linear functions or tables. Pipes without `text_k`
take the `ambient_temperature` of the file's options, 293.15 K by default. Elements at a
junction that is out of service are out of service.

## What is refused

A file that would give a different result if parts of it were ignored is refused, naming
what is unsupported: another non-empty table that attaches to junctions (a compressor, a
heat exchanger, a flow control), a non-empty `controller` table, a pump in a gas network (a
compressor), a pipe with external heat. Tables that attach to nothing, such as substations,
geodata and results, are ignored.

A gas keeps pandapipes' own model: its density property, the normal density, and its
compressibility property, a constant or linear function of the absolute pressure. As in
pandapipes 0.19, that function is divided by its value at normal conditions, unless the file
marks it as a K number, as files converted from STANET do. The junctions' temperature must be
the same everywhere; it becomes the network's ground temperature. See [Gas networks](@/docs/gas.md).

## Where results differ

| | pipegrid | pandapipes |
|---|---|---|
| Laminar flow | f = 64/Re below Re 2000, Colebrook from 2320, smooth blend between | the `colebrook` model applies Colebrook at every Reynolds number |
| Hydrostatics | ρ·gₙ·Δz with standard gravity 9.80665 m/s² | g = 9.81 m/s², 0.034 % higher |
| Friction | always Colebrook | Nikuradse unless `friction_model="colebrook"`: 11 % less pressure drop in a DN 100 pipe at 2 kg/s |
| Pumps in reverse | the curve goes on with its slope at zero flow | the lift is zero |
| Heat balance | enthalpy: the heat capacity integrated over temperature | the mean heat capacity of an element's two ends |
| Coupling | hydraulics and temperatures always iterate until they agree | depends on the mode; use `bidirectional` to compare |

[Verification](@/docs/verification.md) gives the size of each difference on pandapipes'
example networks.

## In practice

| pandapipes | pipegrid |
|---|---|
| `pp.pipeflow(net, mode="bidirectional", friction_model="colebrook")` | `net.solve()?` |
| `net.res_junction.p_bar` | `sol.table(Kind::Junction).column("p_bar")` |
| `net.res_pipe.mdot_from_kg_per_s` | column `mdot_kg_per_s` of the pipes table |
| a warning or a result after `max_iter` | `Error::NotConverged` naming stage, iteration and residual |
| islands without supply get `NaN` | the same for parts without demand; with demand it is `Error::Unsupplied` |
