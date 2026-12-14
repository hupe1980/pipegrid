"""Steady liquid mass and enthalpy checks across Python entry points."""

import numpy as np
import pytest

import pipegrid


def test_indexed_plant_failure() -> None:
    net = pipegrid.Network()
    s, r = net.junctions(2)
    net.plant(r, s, supply_pressure_bar=6, supply_c=80, lift_bar=3, name="west")
    net.sink(s, mdot_kg_per_s=1)
    with pytest.raises(pipegrid.InfeasibleError, match="west"):
        net.solve()
    net.source(r, mdot_kg_per_s=1, temperature_c=40)
    profiles = {"sources": {"mdot_kg_per_s": [1, 0, 1]}}
    batch = net.solve_batch(profiles, columns={}, max_output_bytes=0)
    assert batch.tables() == {}
    assert list(batch.errors) == [1]
    assert isinstance(batch.errors[1], pipegrid.InfeasibleError)
    assert isinstance(net.check_service(profiles).errors[1], pipegrid.InfeasibleError)
    with pytest.raises(pipegrid.InfeasibleError):
        batch.solution(1)
    summary = net.solve().summary
    assert summary["boundary_heat_kw"] == pytest.approx(-summary["plant_heat_kw"])
    assert summary["heat_residual_kw"] == pytest.approx(0, abs=1e-8)
    for field in ("boundary_heat_kw", "heat_residual_kw"):
        assert np.isnan(batch.summary[field][1])
        np.testing.assert_array_equal(batch.summary[field][[0, 2]], summary[field])


def test_gas_has_no_balance() -> None:
    net = pipegrid.Network(fluid="methane")
    j = net.junction()
    net.feed(j, pressure_bar=2)
    summary = net.solve().summary
    batch = net.solve_batch(scenarios=2, columns={})
    assert summary["boundary_heat_kw"] is None and summary["heat_residual_kw"] is None
    for field in ("boundary_heat_kw", "heat_residual_kw"):
        assert np.isnan(batch.summary[field]).all()
