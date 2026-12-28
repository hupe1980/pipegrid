"""Gas networks: the same API as heat networks, gas columns, errors, batches."""

from __future__ import annotations

import numpy as np
import pytest

import pipegrid


def _street(fluid: object = "methane") -> pipegrid.Network:
    net = pipegrid.Network(fluid=fluid)  # type: ignore[arg-type]
    a, b, c = net.junctions(3)
    net.feed(a, pressure_bar=0.05)
    net.pipe(a, b, length_m=300, inner_diameter_mm=100)
    net.pipe(b, c, length_m=200, inner_diameter_mm=80)
    net.sink(b, mdot_kg_per_s=0.01)
    net.sink(c, mdot_kg_per_s=0.005)
    return net


def test_a_gas_network_solves_in_a_few_lines() -> None:
    sol = _street().solve()
    pipes = sol.pipes
    assert "vdot_norm_m3_per_h" in pipes and "heat_loss_kw" not in pipes
    # 0.015 kg/s of methane at 0.7175 kg/m³ (normal conditions) is about 75 m³/h.
    assert pipes["vdot_norm_m3_per_h"][0] == pytest.approx(0.015 / 0.7175 * 3600, rel=2e-3)
    assert sol.feeds["mdot_kg_per_s"][0] == pytest.approx(0.015)
    assert (np.diff(sol.junctions["p_bar"]) < 0).all()
    assert sol.report["coupling_changes"]


def test_hydrogen_flows_faster_for_the_same_energy() -> None:
    methane = _street().solve()
    # The same energy as hydrogen: lower heating values 50.0 and 120.0 MJ/kg.
    hydrogen = pipegrid.Network(fluid="hydrogen")
    a, b, c = hydrogen.junctions(3)
    hydrogen.feed(a, pressure_bar=0.05)
    hydrogen.pipe(a, b, length_m=300, inner_diameter_mm=100)
    hydrogen.pipe(b, c, length_m=200, inner_diameter_mm=80)
    hydrogen.sink(b, mdot_kg_per_s=0.01 * 50 / 120)
    hydrogen.sink(c, mdot_kg_per_s=0.005 * 50 / 120)
    h2 = hydrogen.solve()
    assert (h2.pipes["v_m_per_s"] > 2 * methane.pipes["v_m_per_s"]).all()


def test_custom_gases() -> None:
    ideal = {"normal_density_kg_per_m3": 0.7745, "viscosity_pa_s": 1.08e-5}
    analysis = {"composition": {"methane": 0.9, "ethane": 0.06, "nitrogen": 0.04}}
    p_ideal = _street(ideal).solve().junctions["p_bar"]
    p_real = _street(analysis).solve().junctions["p_bar"]
    assert p_real == pytest.approx(p_ideal, abs=1e-4)


def test_hydrogen_in_natural_gas_at_transmission_pressure() -> None:
    def pipe(composition: dict[str, float]) -> pipegrid.Solution:
        net = pipegrid.Network(fluid={"composition": composition})
        a, b = net.junctions(2)
        net.feed(a, pressure_bar=70)
        net.pipe(a, b, length_m=20_000, inner_diameter_mm=500)
        net.sink(b, mdot_kg_per_s=60)
        return net.solve()

    natural = pipe({"methane": 0.96, "ethane": 0.03, "nitrogen": 0.01})
    blend = pipe({"methane": 0.768, "ethane": 0.024, "nitrogen": 0.008, "hydrogen": 0.2})
    assert blend.pipes["v_m_per_s"][0] > natural.pipes["v_m_per_s"][0]


def test_a_bad_analysis_is_refused() -> None:
    with pytest.raises(pipegrid.InvalidNetworkError, match="adds up to 100"):
        _street({"composition": {"methane": 80, "hydrogen": 20}}).solve()
    with pytest.raises(pipegrid.Error, match="xenon"):
        _street({"composition": {"xenon": 1}})


def test_heat_elements_are_refused() -> None:
    net = _street()
    net.feed(2, pressure_bar=0.04, temperature_c=10)
    with pytest.raises(pipegrid.InvalidNetworkError, match="temperature_c"):
        net.solve()


def test_below_vacuum_names_the_junction() -> None:
    net = _street()
    net.sink(2, mdot_kg_per_s=2)
    with pytest.raises(pipegrid.InfeasibleError, match="below vacuum") as e:
        net.solve()
    assert e.value.element["element"] == "junction"


def test_a_day_of_offtakes() -> None:
    net = _street()
    hours = np.arange(24)
    offtakes = 0.005 * (1.5 + np.sin(hours[:, None] / 4 + np.arange(2)[None, :]))
    day = net.solve_batch({"sinks": {"mdot_kg_per_s": offtakes}}, keep=("junctions", "pipes"))
    assert day.failed == 0
    assert day.pipes["vdot_norm_m3_per_h"].shape == (24, 2)
    assert day.junctions["p_bar"].shape == (24, 3)
