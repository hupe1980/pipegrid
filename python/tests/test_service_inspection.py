"""Inspect a solved state or one reported scenario without replay."""

from typing import Any
from unittest.mock import Mock

import numpy as np
import pytest

import pipegrid


@pytest.fixture
def network() -> pipegrid.Network:
    net = pipegrid.Network()
    s, r = net.junctions(2)
    net.plant(r, s, supply_pressure_bar=6, lift_bar=2, supply_c=70)
    net.consumer(s, r, heat_kw=30, dt_k=20, min_dp_bar=1)
    net.consumer(s, r, heat_kw=20, dt_k=20, min_supply_c=65)
    return net


def test_solved_snapshot(network: pipegrid.Network) -> None:
    solved = network.solve()
    network.consumer(0, 1, heat_kw=20, dt_k=20, min_supply_c=75)
    assert network.check_service().status == "violated"
    report = solved.service()
    assert len(report) == report.met == 1
    assert report.temperature["margin_k"][0] == pytest.approx(5)
    assert report.pressure["margin_bar"][0] == pytest.approx(1)
    assert report.temperature["consumer"][0] == 1


def test_gas() -> None:
    net = pipegrid.Network(fluid="methane")
    a, b = net.junctions(2)
    net.feed(a, pressure_bar=0.05)
    net.pipe(a, b, length_m=300, inner_diameter_mm=100)
    net.sink(b, mdot_kg_per_s=0.01)
    with pytest.raises(pipegrid.UnsupportedError):
        net.solve().service()


def test_single_scenario(network: pipegrid.Network) -> None:
    profiles = {"plants": {"supply_c": [70, 999, 62]}}
    report = network.check_service(profiles)
    last = report.scenario(-1)
    assert last.violated == 1 and last.temperature.worst == 0
    assert last.temperature["consumer"][0] == 1
    replayed = network.solve_batch(profiles).solution(2).service()
    for name in last.temperature:
        np.testing.assert_array_equal(last.temperature[name], replayed.temperature[name])
    failed = report.scenario(1)
    assert failed.status == "incomplete" and failed.failed == 1
    assert list(failed.errors) == [0] and failed.errors[0].kind == report.errors[1].kind
    assert not failed.pressure.valid[0]
    del report
    assert last.pressure["margin_bar"][0] == pytest.approx(1)


def test_searched_idle(network: pipegrid.Network) -> None:
    curve = network.lowest_supply({"consumers": {"heat_kw": [10, 0]}}, floor_c=50, ceiling_c=80)
    idle = curve.service().scenario(-1)
    assert idle.unconstrained == 1 and idle.temperature.worst is None
    assert not idle.temperature.valid[0]


def test_selectors(network: pipegrid.Network) -> None:
    report = network.check_service()
    with pytest.raises(IndexError):
        network.check_service(scenarios=0).scenario(-1)
    with pytest.raises(IndexError):
        report._native.scenario(1)
    for k in (-2, 1, 2**100):
        with pytest.raises(IndexError):
            report.scenario(k)
    bad: Any = 1.5
    with pytest.raises(TypeError):
        report.scenario(bad)
    assert report.scenario(-1).met == 1


def test_bounded_export(network: pipegrid.Network) -> None:
    native = Mock(wraps=network.check_service(scenarios=8760)._native)
    report = pipegrid.ServiceReport(native)
    assert report.temperature.rows == report.temperature.checked == 8760
    assert report.temperature.worst == 0 and report.pressure.violated == 0
    assert "worst=0" in repr(report.temperature)
    row = report.scenario(0)
    assert sum(c.nbytes for c in row.temperature.values()) == 48
    native.table.assert_not_called()
    native.errors.assert_not_called()
    assert report.temperature["margin_k"] is report.temperature["margin_k"]
    native.table.assert_called_once_with(False)


def test_immutable_mask(network: pipegrid.Network) -> None:
    valid = network.check_service().temperature.valid
    with pytest.raises(ValueError):
        valid.flags.writeable = True


def test_detached_tables(network: pipegrid.Network) -> None:
    report = network.check_service({"plants": {"supply_c": [70, 62]}})
    temperature = report.temperature
    pressure = report.pressure
    del report
    assert temperature.to_pandas()["margin_k"].tolist() == pytest.approx([5, -3])
    assert pressure.to_polars()["margin_bar"].to_list() == pytest.approx([1, 1])
