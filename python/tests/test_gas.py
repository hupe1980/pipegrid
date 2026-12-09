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
    ideal = {"molar_mass_g_per_mol": 18.1, "viscosity_pa_s": 1.08e-5}
    real = {
        **ideal,
        "critical_temperature_k": 198,
        "critical_pressure_bar": 46.3,
        "acentric_factor": 0.02,
    }
    p_ideal = _street(ideal).solve().junctions["p_bar"]
    p_real = _street(real).solve().junctions["p_bar"]
    # A real gas at these pressures is denser than an ideal one: it loses less pressure.
    assert np.all(p_real >= p_ideal - 1e-12)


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
