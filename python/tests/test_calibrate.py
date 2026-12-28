"""Calibration against readings of an invented network with hidden errors."""

from __future__ import annotations

import numpy as np
import pytest

import pipegrid
from pipegrid import Sensor


def _town(loss: float = 1.0, demand: float = 1.0) -> tuple[pipegrid.Network, list[int], int]:
    net = pipegrid.Network()
    s, a, b, r = net.junctions(4)
    net.plant(r, s, supply_pressure_bar=6, lift_bar=3, supply_c=80)
    pipes = [
        net.pipe(u, v, length_m=1200, inner_diameter_mm=80, heat_loss_w_per_mk=0.25 * loss)
        for u, v in ((s, a), (b, r))
    ]
    home = net.consumer(a, b, heat_kw=150 * demand, dt_k=30)
    return net, pipes, home


def _day(n: int = 48, demand: float = 1.0) -> dict[str, dict[str, object]]:
    hours = np.arange(n) / 2
    return {
        "plants": {"supply_c": 78 + 6 * np.sin(hours / 24 * 2 * np.pi)},
        "consumers": {"heat_kw": demand * (150 + 50 * np.cos(hours / 12 * 2 * np.pi))},
    }


def _readings(profiles: dict[str, dict[str, object]], seed: int) -> list[Sensor]:
    twin = _town(loss=1.6)[0].solve_batch(profiles, time_step_s=1800)
    rng = np.random.default_rng(seed)
    out = []
    for column, sigma in (("t_in_c", 0.2), ("mdot_kg_per_s", 0.02)):
        values = twin.plants[column][:, 0]
        out.append(Sensor("plants", column, 0, values + rng.normal(0, sigma, len(values)), sigma))
    return out


def test_hidden_factors_are_found() -> None:
    net, pipes, home = _town()
    groups: dict[str, tuple[pipegrid.Quantity, list[int]]] = {
        "pipes": ("heat_loss", pipes),
        "home": ("demand", [home]),
    }
    sensors = _readings(_day(demand=0.85), 1)
    fit = net.calibrate(_day(), sensors=sensors, groups=groups, time_step_s=1800)
    for name, hidden in (("pipes", 1.6), ("home", 0.85)):
        value, error = fit.factors[name]
        assert value == pytest.approx(hidden, abs=4 * error)
        assert value == pytest.approx(hidden, rel=0.05)
    assert 0.6 < fit.misfit < 1.4
    assert fit.network.element("pipes", 0)["heat_loss_w_per_mk"] == pytest.approx(0.4, rel=0.05)
    assert net.element("pipes", 0)["heat_loss_w_per_mk"] == 0.25
    assert "pipes=" in repr(fit)

    # Other days, kept back from the fit; `correct` carries the demand factor to them.
    later = _day(96)
    kept_back = _readings(_day(96, demand=0.85), 2)
    delayed = fit.network.score(fit.correct(later), sensors=kept_back, time_step_s=1800)
    raw = net.score(later, sensors=kept_back, time_step_s=1800)
    assert delayed[0].readings == 96
    assert delayed[0].rmse < 0.3 < raw[0].rmse


def test_correct_scales_only_its_consumers() -> None:
    net, _pipes, home = _town()
    s, a = net.junctions(2)
    net.pipe(0, s, length_m=10, inner_diameter_mm=80)
    net.pipe(a, 3, length_m=10, inner_diameter_mm=80)
    other = net.consumer(s, a, heat_kw=50, dt_k=30)
    flow = Sensor("consumers", "mdot_kg_per_s", home, [1.0, 1.0, 1.0], 0.01)
    fit = net.calibrate(scenarios=3, sensors=[flow], groups={"home": ("demand", [home])})
    factor = fit.factors["home"].value
    shared = fit.correct({"consumers": {"heat_kw": np.array([10.0, 20.0])}})["consumers"]
    np.testing.assert_allclose(shared["heat_kw"], [[10 * factor, 10], [20 * factor, 20]])
    chosen = {"consumers": {"id": [other], "heat_kw": np.array([[10.0]])}}
    np.testing.assert_allclose(fit.correct(chosen)["consumers"]["heat_kw"], [[10.0]])
    assert fit.correct({"plants": {"supply_c": [1.0]}}) == {"plants": {"supply_c": [1.0]}}


def test_problems_are_named() -> None:
    net, pipes, _ = _town()
    good = Sensor("plants", "t_in_c", 0, [50.0, 50.0, 50.0], 0.1)
    with pytest.raises(pipegrid.InvalidNetworkError, match="not a numeric column"):
        net.score(scenarios=3, sensors=[Sensor("plants", "colour", 0, [1.0, 1.0, 1.0], 0.1)])
    with pytest.raises(ValueError, match="heat_loss, roughness or demand"):
        net.calibrate(scenarios=3, sensors=[good], groups={"x": ("color", pipes)})  # type: ignore[dict-item]
    with pytest.raises(ValueError, match="shape"):
        net.score(scenarios=1, sensors=[Sensor("plants", "t_in_c", 0, 50.0, 0.1)])
    with pytest.raises(pipegrid.InfeasibleError, match="hardly depend on the factor of"):
        net.calibrate(
            scenarios=3,
            sensors=[good],
            groups={"supply": ("roughness", pipes[:1]), "return": ("roughness", pipes[1:])},
        )


def test_correct_keeps_the_columns_of_a_frame() -> None:
    net, _pipes, home = _town()
    s, a = net.junctions(2)
    net.pipe(0, s, length_m=10, inner_diameter_mm=80)
    net.pipe(a, 3, length_m=10, inner_diameter_mm=80)
    other = net.consumer(s, a, heat_kw=50, dt_k=30)
    flow = Sensor("consumers", "mdot_kg_per_s", home, [1.0, 1.0, 1.0], 0.01)
    fit = net.calibrate(scenarios=3, sensors=[flow], groups={"home": ("demand", [home])})
    factor = fit.factors["home"].value
    pandas = pytest.importorskip("pandas")
    frame = pandas.DataFrame({other: [10.0], home: [20.0]})
    heat = fit.correct({"consumers": {"heat_kw": frame}})["consumers"]["heat_kw"]
    assert list(heat.columns) == [other, home]
    np.testing.assert_allclose(heat.to_numpy(), [[10.0, 20 * factor]])
