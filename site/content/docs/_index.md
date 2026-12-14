+++
title = "Documentation"
description = "Guides for pipegrid: steady-state flow in district-heating and gas networks, in Rust and Python."
sort_by = "weight"
template = "section.html"
page_template = "page.html"
+++

- [Getting started](@/docs/getting-started.md): build a network, solve it, read the results.
- [The model](@/docs/model.md): elements, units, pipegrid JSON and the result tables.
- [Time series](@/docs/time-series.md): a year of hours or quarter-hours in one call.
- [Supply temperature](@/docs/supply-temperature.md): the lowest plant temperature that serves every consumer, hour by hour.
- [Gas networks](@/docs/gas.md): methane, hydrogen and natural gas, real-gas compressibility checked against NIST.
- [Methods](@/docs/methods.md): how pressures, flows and temperatures are computed, with sources.
- [Verification](@/docs/verification.md): how close the results are to pandapipes and to reference values.
- [From pandapipes](@/docs/pandapipes.md): loading pandapipes files and where results differ.
- [Python](@/docs/python.md): the package on PyPI, results as NumPy arrays, pandas or polars.
- [Scope](@/docs/scope.md): what it computes, where it runs, what it leaves to other tools.
