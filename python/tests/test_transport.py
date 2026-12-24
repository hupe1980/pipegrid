"""Transport delays: a time step in batches and service checks."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest

import pipegrid

WATER = {"density_kg_per_m3": 1000, "viscosity_pa_s": 4e-4, "heat_capacity_j_per_kgk": 4180}


def _loop(**consumer: Any) -> pipegrid.Network:
    net = pipegrid.Network(fluid=WATER)
    s, a, b, r = net.junctions(4)
    net.plant(r, s, supply_pressure_bar=6, lift_bar=3, supply_c=70)
    for u, v in ((s, a), (b, r)):
        net.pipe(u, v, length_m=1500, inner_diameter_mm=100, heat_loss_w_per_mk=0.3)
    net.consumer(a, b, heat_kw=250, dt_k=30, **consumer)
    return net


def test_a_change_arrives_after_its_travel_time() -> None:
    net = _loop()
    supply = np.where(np.arange(48) < 4, 70.0, 80.0)
    run = net.solve_batch({"plants": {"supply_c": supply}}, time_step_s=600)
    assert run.failed == 0
    inlet = run.consumers["t_in_c"][:, 0]
    mass = 1000 * math.pi * 0.1**2 / 4 * 1500
    arrival = 4 + mass / run.plants["mdot_kg_per_s"][0, 0] / 600
    assert np.ptp(inlet[: math.floor(arrival)]) < 1e-3
    assert inlet[math.ceil(arrival)] - inlet[0] > 9
    np.testing.assert_allclose(run.summary["heat_residual_kw"], 0, atol=1e-3)
    assert run.summary["stored_heat_kw"][10] > 10
    np.testing.assert_array_equal(run.solution(30).consumers["t_in_c"], inlet[30:31])


def test_a_wall_slows_the_change() -> None:
    fronts = []
    for wall in (None, 5000.0):
        net = pipegrid.Network(fluid=WATER)
        a, b = net.junctions(2)
        net.feed(a, pressure_bar=6, temperature_c=70)
        net.pipe(a, b, length_m=1000, inner_diameter_mm=100, wall_capacity_j_per_mk=wall)
        net.sink(b, mdot_kg_per_s=2)
        supply = np.where(np.arange(200) < 1, 70.0, 80.0)
        run = net.solve_batch(
            {"feeds": {"temperature_c": supply}}, time_step_s=60, keep=("junctions",)
        )
        fronts.append(int(np.argmax(run.junctions["t_c"][:, b] > 75)))
    assert fronts[1] - fronts[0] == pytest.approx(5000 * 1000 / 4180 / 2 / 60, abs=1.5)


def test_service_uses_delayed_temperatures() -> None:
    net = _loop(min_supply_c=65)
    supply = np.where(np.arange(12) < 3, 75.0, 60.0)
    profiles = {"plants": {"supply_c": supply}}
    steady = net.check_service(profiles).temperature["margin_k"] >= 0
    delayed = net.check_service(profiles, time_step_s=600).temperature["margin_k"] >= 0
    assert steady.tolist() == [True] * 3 + [False] * 9
    assert delayed.sum() > steady.sum()


def test_a_limited_consumer_goes_short() -> None:
    net = _loop(max_mdot_kg_per_s=1.0)
    with pytest.raises(pipegrid.InfeasibleError, match="maximum flow"):
        net.solve()
    run = net.solve_batch(
        {"consumers": {"heat_kw": np.where(np.arange(6) < 3, 100.0, 250.0)}}, time_step_s=600
    )
    assert run.summary["unmet_heat_kw"][0] == 0
    assert run.summary["unmet_heat_kw"][5] == pytest.approx(250 - 1.0 * 4.18 * 30, rel=1e-6)


def test_a_failed_step_interrupts_the_series() -> None:
    net = _loop()
    flows = np.array([250.0, 250.0, 1e9, 250.0])
    run = net.solve_batch({"consumers": {"heat_kw": flows}}, time_step_s=600)
    assert run.ok.tolist() == [True, True, False, False]
    last = run.error(3)
    assert isinstance(last, pipegrid.InterruptedSeriesError)
    assert (last.step, last.kind) == (2, "interrupted")


@pytest.mark.parametrize("step", [0.0, -1.0, math.nan, math.inf])
def test_a_time_step_is_positive(step: float) -> None:
    with pytest.raises(ValueError, match="time"):
        _loop().solve_batch(scenarios=2, time_step_s=step)


def test_a_series_is_not_independent() -> None:
    with pytest.raises(pipegrid.UnsupportedError):
        _loop().solve_batch(scenarios=2, time_step_s=60, independent=True)
