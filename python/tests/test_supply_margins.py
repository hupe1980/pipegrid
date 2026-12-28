"""Supply search limits and measurements at the accepted temperature."""

import numpy as np
import pytest

import pipegrid


def test_return_limit() -> None:
    net = pipegrid.Network()
    s, r = net.junctions(2)
    net.plant(r, s, supply_pressure_bar=6, supply_c=80, lift_bar=3)
    net.consumer(s, r, heat_kw=1, return_c=55, min_dp_bar=1)
    curve = net.lowest_supply(scenarios=1, floor_c=50, ceiling_c=80)
    assert curve.set_by[0] == "infeasible" and curve.consumer[0] == 0
    assert 55 < curve.supply_c[0] <= 55.01
    report = curve.service()
    assert report.status == "met" and report.temperature.checked == 0
    assert report.pressure["margin_bar"][0] == pytest.approx(2)


def test_service_without_table() -> None:
    net = pipegrid.Network()
    s, r = net.junctions(2)
    net.plant(r, s, supply_pressure_bar=6, supply_c=80, lift_bar=3)
    net.consumer(s, r, heat_kw=20, dt_k=20, min_supply_c=60)
    net.consumer(s, r, heat_kw=20, dt_k=20, min_dp_bar=2)
    profiles = {"consumers": {"heat_kw": [20, 0, 20, 20], "id": [0, 1]}}
    curve = net.lowest_supply(profiles, floor_c=50, ceiling_c=80)
    report = curve.service()
    assert report.status == "met" and report.unconstrained == 1
    assert (report.met, report.violated) == (3, 0)
    assert report.temperature.worst == 0 and report.pressure.worst == 0
    assert list(report.temperature["consumer"]) == [0, -1, 0, 0]
    assert list(report.pressure["consumer"]) == [1, -1, 1, 1]
    assert curve.failed == 0 and curve.ok.all() and not curve.ok.flags.writeable
    assert curve._table is None
    assert report.temperature["actual_c"][0] == curve.supply_c[0]


def test_plant_failure() -> None:
    net = pipegrid.Network()
    s, r = net.junctions(2)
    net.plant(r, s, supply_pressure_bar=6, supply_c=80, lift_bar=3)
    net.consumer(s, r, heat_kw=20, dt_k=20, min_supply_c=60)
    net.sink(s, mdot_kg_per_s=0)
    curve = net.lowest_supply({"sinks": {"mdot_kg_per_s": [0, 1, 0]}}, floor_c=50, ceiling_c=80)
    report = curve.service()
    assert report.status == "incomplete" and report.failed == curve.failed == 1
    assert isinstance(report.errors[1], pipegrid.InfeasibleError)
    assert str(report.errors[1]) == str(curve.errors[1])
    assert np.isnan(report.temperature["margin_k"][1])
    assert list(curve.ok) == [True, False, True]
    assert curve.set_by[1] is None and curve.consumer[1] == -1
