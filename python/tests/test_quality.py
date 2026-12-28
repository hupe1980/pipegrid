"""Gas quality: gases of their own at feeds and sources, mixtures, customers in kW."""

from __future__ import annotations

import numpy as np
import pytest

import pipegrid

NATURAL_GAS = {"composition": {"methane": 0.93, "ethane": 0.05, "nitrogen": 0.02}}


def _town(h2: float = 0.002) -> pipegrid.Network:
    net = pipegrid.Network(fluid=NATURAL_GAS)
    station, plant, town = net.junctions(3)
    net.feed(station, pressure_bar=0.8)
    net.source(plant, mdot_kg_per_s=h2, fluid="hydrogen")
    net.pipe(station, plant, length_m=800, inner_diameter_mm=150)
    net.pipe(plant, town, length_m=500, inner_diameter_mm=100)
    net.sink(town, power_kw=2000)
    return net


def test_customers_get_their_power_from_the_blend() -> None:
    sol = _town().solve()
    j = sol.junctions
    assert j["hydrogen_fraction"][0] == pytest.approx(0, abs=1e-9)
    assert (j["hydrogen_fraction"][1:] > 0.1).all()
    assert (np.diff(j["calorific_value_kwh_per_m3"][:2]) < 0).all()
    assert (j["wobbe_index_kwh_per_m3"][1:] < j["wobbe_index_kwh_per_m3"][0]).all()
    assert (j["relative_density"][1:] < j["relative_density"][0]).all()
    assert sol.sinks["power_kw"][0] == pytest.approx(2000)
    flow = sol.sinks["vdot_norm_m3_per_h"][0]
    assert flow * j["calorific_value_kwh_per_m3"][2] == pytest.approx(2000)
    assert sol.feeds["power_kw"][0] + sol.sources["power_kw"][0] == pytest.approx(2000)


def test_a_junctions_gas_is_a_fluid() -> None:
    sol = _town().solve()
    gas = sol.gas(2)
    assert gas is not None
    assert sum(gas.values()) == pytest.approx(1)
    assert gas["hydrogen"] == pytest.approx(sol.junctions["hydrogen_fraction"][2])
    pipegrid.Network(fluid={"composition": gas})
    with pytest.raises(IndexError):
        sol.gas(3)
    water = pipegrid.Network()
    water.feed(water.junction(), pressure_bar=3, temperature_c=80)
    assert water.solve().gas(0) is None


def test_json_keeps_gases_and_power() -> None:
    net = _town()
    again = pipegrid.loads(net.to_json())
    assert again.to_json() == net.to_json()
    assert again.solve().junctions["p_bar"].tolist() == net.solve().junctions["p_bar"].tolist()


def test_a_day_of_injection() -> None:
    mdot = np.linspace(0, 0.004, 24)
    run = _town().solve_batch(
        {"sources": {"mdot_kg_per_s": mdot}, "sinks": {"power_kw": np.linspace(2000, 1500, 24)}},
        keep="junctions",
    )
    h2 = run.junctions["hydrogen_fraction"][:, 2]
    assert h2[0] == 0 and (np.diff(h2) > 0).all()


def test_errors_name_the_element() -> None:
    net = _town()
    net.source(
        0, mdot_kg_per_s=0.1, fluid={"normal_density_kg_per_m3": 0.8, "viscosity_pa_s": 1e-5}
    )
    with pytest.raises(pipegrid.Error, match=r"source 1.*no composition to mix"):
        net.solve()
    with pytest.raises(pipegrid.InvalidNetworkError, match="mdot_kg_per_s, power_kw"):
        net.sink(0, power_kw=1, mdot_kg_per_s=1)
