"""Numbers no element or setting can have give the usual exceptions, and tables convert."""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np
import pytest

import pipegrid


@pytest.fixture
def net() -> pipegrid.Network:
    n = pipegrid.Network()
    a, b, c, d = n.junctions(4)
    n.plant(d, a, supply_pressure_bar=6, supply_c=80, lift_bar=3)
    n.pipe(a, b, length_m=100, inner_diameter_mm=80, name="supply")
    n.pipe(c, d, length_m=100, inner_diameter_mm=80)
    n.consumer(b, c, heat_kw=100, dt_k=30)
    return n


@pytest.mark.parametrize("bad", [-1, 2**70])
def test_junctions_that_do_not_exist(net: pipegrid.Network, bad: int) -> None:
    solution = net.solve()
    asks: list[Callable[[int], Any]] = [solution.gas, solution.route_to, solution.route_from]
    for ask in asks:
        with pytest.raises(IndexError):
            ask(bad)


@pytest.mark.parametrize("bad", [-1, 2**70])
def test_counts_out_of_range(net: pipegrid.Network, bad: int) -> None:
    calls: dict[str, Callable[[], Any]] = {
        "scenarios": lambda: net.solve_batch(scenarios=bad),
        "threads": lambda: net.solve_batch(scenarios=1, threads=bad),
        "max_scenarios": lambda: net.solve_batch(scenarios=1, max_scenarios=bad),
        "max_output_bytes": lambda: net.solve_batch(scenarios=1, max_output_bytes=bad),
        "max_iterations": lambda: net.solve(max_iterations=bad),
        "max_coupling_iterations": lambda: net.solve(max_coupling_iterations=bad),
    }
    for name, call in calls.items():
        with pytest.raises(ValueError, match=name):
            call()
    sensor = pipegrid.Sensor("plants", "t_in_c", bad, np.zeros(1), 0.1)
    with pytest.raises(ValueError, match=r"Sensor\.id"):
        net.score(scenarios=1, sensors=[sensor])


def test_polars_names_are_text(net: pipegrid.Network) -> None:
    polars = pytest.importorskip("polars")
    solution = net.solve()
    assert solution.pipes.to_polars()["name"].to_list() == ["supply", None]
    assert solution.pipes.to_polars().schema["name"] == polars.String
    assert solution.junctions.to_polars().schema["name"] == polars.String
