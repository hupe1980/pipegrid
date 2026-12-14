"""The lowest supply temperature: the answer, what sets it, and failures per scenario."""

from __future__ import annotations

import math

import numpy as np
import pytest

import pipegrid


def _line(needs: tuple[float, ...] = (55, 69, 65)) -> pipegrid.Network:
    """A plant feeding a line of consumers, each with its own required supply temperature."""
    net = pipegrid.Network(ambient_c=10)
    s = net.junctions(len(needs) + 1)
    r = net.junctions(len(needs) + 1)
    net.plant(r[0], s[0], supply_pressure_bar=6, lift_bar=2, supply_c=90)
    for i, need in enumerate(needs):
        net.pipe(s[i], s[i + 1], length_m=800, inner_diameter_mm=100, heat_loss_w_per_mk=0.4)
        net.pipe(r[i + 1], r[i], length_m=800, inner_diameter_mm=100, heat_loss_w_per_mk=0.4)
        net.consumer(s[i + 1], r[i + 1], heat_kw=150, return_c=40, min_supply_c=need)
    return net


def _demand(hours: int, consumers: int) -> dict[str, dict[str, object]]:
    h = np.arange(hours)[:, None]
    c = np.arange(consumers)[None, :]
    return {"consumers": {"heat_kw": 100 + 50 * np.sin(h / 5 + c)}}


def test_every_hour_is_served_and_set_by_a_consumer() -> None:
    net = _line()
    curve = net.lowest_supply(_demand(24, 3), floor_c=40, ceiling_c=110)
    assert len(curve) == 24 and curve.failed == 0 and curve.ok.all()
    assert curve.errors == {}
    assert (curve.supply_c >= 69).all() and (curve.supply_c <= 110).all()
    assert set(curve.set_by) == {"supply"}
    assert (curve.consumer >= 0).all()
    assert (curve.table["solves"] >= 1).all()
    assert curve.table["heat_loss_kw"].shape == (24,)
    # At the answer the consumer that sets it gets what it needs.
    at = curve.solution(5)
    k = int(curve.consumer[5])
    need = (55, 69, 65)[k]
    assert at.consumers["t_in_c"][k] >= need - 1e-3
    assert "24 scenarios, 0 without an answer" in repr(curve)


def test_the_floor_sets_it_without_needs() -> None:
    net = pipegrid.Network(ambient_c=10)
    s, r, a, b = net.junctions(4)
    net.plant(r, s, supply_pressure_bar=6, lift_bar=2, supply_c=90)
    net.pipe(s, a, length_m=200, inner_diameter_mm=80)
    net.pipe(b, r, length_m=200, inner_diameter_mm=80)
    net.consumer(a, b, heat_kw=50, return_c=40)
    curve = net.lowest_supply(floor_c=50, ceiling_c=110, scenarios=3)
    np.testing.assert_array_equal(curve.supply_c, [50, 50, 50])
    assert list(curve.set_by) == ["floor"] * 3
    np.testing.assert_array_equal(curve.consumer, [-1, -1, -1])


def test_an_unservable_hour_is_an_error_naming_the_consumer() -> None:
    net = _line((55, 69, 65))
    curve = net.lowest_supply(floor_c=40, ceiling_c=68, scenarios=2)
    assert curve.failed == 2 and not curve.ok.any()
    assert set(curve.errors) == {0, 1}
    assert all(isinstance(e, pipegrid.Error) for e in curve.errors.values())
    assert math.isnan(curve.supply_c[0]) and curve.set_by[0] is None
    assert curve.consumer[0] == -1 and curve.table["solves"][0] == -1


def test_bad_settings_list_every_problem() -> None:
    net = _line()
    with pytest.raises(pipegrid.InvalidNetworkError) as e:
        net.lowest_supply(floor_c=90, ceiling_c=60, tolerance_k=0, plants=[0, 0, 5], scenarios=1)
    fields = [p["field"] for p in e.value.problems]
    assert fields == ["ceiling_c", "tolerance_k", "plants", "plants"]


def test_threads_do_not_change_a_bit() -> None:
    net = _line()
    one = net.lowest_supply(_demand(30, 3), floor_c=40, ceiling_c=110, threads=1)
    every = net.lowest_supply(_demand(30, 3), floor_c=40, ceiling_c=110)
    for column, values in one.table.items():
        np.testing.assert_array_equal(values, every.table[column])


def test_requirements_round_trip_through_json() -> None:
    net = _line()
    again = pipegrid.loads(net.to_json())
    a = net.lowest_supply(floor_c=40, ceiling_c=110, scenarios=1)
    b = again.lowest_supply(floor_c=40, ceiling_c=110, scenarios=1)
    np.testing.assert_array_equal(a.supply_c, b.supply_c)
    assert '"min_supply_c"' in net.to_json()
