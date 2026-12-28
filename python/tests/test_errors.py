"""Every failure is a pipegrid.Error subclass with its details."""

from __future__ import annotations

import itertools
import subprocess
import sys
import threading
import time

import pytest

import pipegrid


def test_every_problem_in_one_exception() -> None:
    net = pipegrid.Network()
    a, b = net.junctions(2)
    net.feed(a, pressure_bar=3, temperature_c=70)
    net.pipe(a, b, length_m=-1, inner_diameter_mm=0)
    net.pipe(a, 7, length_m=10, inner_diameter_mm=50)
    net.sink(b, mdot_kg_per_s=2)
    net.sink(9, mdot_kg_per_s=1)
    with pytest.raises(pipegrid.InvalidNetworkError) as caught:
        net.solve()
    error = caught.value
    assert error.kind == "invalid"
    assert len(error.problems) >= 4
    for problem in error.problems:
        assert set(problem) == {"element", "index", "name", "field", "rule", "fix"}
    fields = {(p["element"], p["index"], p["field"]) for p in error.problems}
    assert ("pipe", 0, "length_m") in fields
    assert ("pipe", 1, "to") in fields
    assert ("sink", 1, "junction") in fields


def test_not_converged_carries_stage_and_residual() -> None:
    net = pipegrid.Network()
    s = net.junctions(4)
    net.feed(s[0], pressure_bar=5, temperature_c=70)
    net.pipe(s[0], s[1], length_m=100, inner_diameter_mm=50)
    net.pipe(s[1], s[2], length_m=100, inner_diameter_mm=50)
    net.pipe(s[0], s[2], length_m=300, inner_diameter_mm=40)
    net.pipe(s[2], s[3], length_m=50, inner_diameter_mm=50)
    net.sink(s[3], mdot_kg_per_s=3)
    with pytest.raises(pipegrid.NotConvergedError) as caught:
        net.solve(max_iterations=1)
    error = caught.value
    assert error.stage == "hydraulic"
    assert error.iterations == 1
    assert error.residual > error.tolerance
    assert error.unit == "Pa"
    assert isinstance(error, pipegrid.Error)


def test_unsupplied_names_the_junctions() -> None:
    net = pipegrid.Network()
    a, b = net.junctions(2)
    net.pipe(a, b, length_m=10, inner_diameter_mm=50)
    net.sink(b, mdot_kg_per_s=1)
    with pytest.raises(pipegrid.UnsuppliedError) as caught:
        net.solve()
    assert caught.value.junctions == [0, 1]
    assert caught.value.demand_kg_per_s == pytest.approx(1)


@pytest.mark.parametrize(
    ("text", "kind"),
    [
        ("{", pipegrid.ParseError),
        ('{"format": "pipegrid", "version": 1, "pipes": [{"from": 0}]}', pipegrid.ParseError),
        ('{"format": "other", "version": 1}', pipegrid.ParseError),
        (
            '{"format":"pipegrid","version":1,"junctions":[{}],'
            '"sinks":[{"junction":4,"mdot_kg_per_s":1}]}',
            pipegrid.InvalidNetworkError,
        ),
        ('{"_class": "pandapipesNet", "_object": "{}"}', pipegrid.Error),
    ],
)
def test_bad_input_raises_only_pipegrid_errors(text: str, kind: type[pipegrid.Error]) -> None:
    with pytest.raises(kind) as caught:
        pipegrid.loads(text)
    assert isinstance(caught.value, Exception)
    assert caught.value.kind


def test_bad_values_raise_errors_not_panics() -> None:
    net = pipegrid.Network()
    a, b = net.junctions(2)
    with pytest.raises(pipegrid.InvalidNetworkError, match="length_m"):
        net.pipe(a, b, length_m=float("nan"), inner_diameter_mm=80)
    with pytest.raises(pipegrid.InvalidNetworkError, match="lift_bar"):
        net.pump(a, b, lift_bar=(float("inf"), 0, 0))
    with pytest.raises(pipegrid.InvalidNetworkError, match="`to` must be a junction id, is -1"):
        net.pipe(a, -1, length_m=1, inner_diameter_mm=80)
    with pytest.raises(pipegrid.InvalidNetworkError, match="must be a number, is 'long'"):
        net.pipe(a, b, length_m="long", inner_diameter_mm=80)  # type: ignore[arg-type]
    with pytest.raises(pipegrid.InvalidNetworkError, match="exactly one"):
        net.consumer(a, b, heat_kw=10, dt_k=30, return_c=40)
    with pytest.raises(pipegrid.InvalidNetworkError, match="exactly one"):
        net.plant(a, b, supply_pressure_bar=5, supply_c=80)
    with pytest.raises(TypeError):
        pipegrid.loads(b"{}")  # type: ignore[arg-type]
    assert len(net) == 2


def test_the_solve_releases_the_gil() -> None:
    net = pipegrid.Network()
    n = 300
    grid = [net.junctions(n) for _ in range(n // 10)]
    net.feed(grid[0][0], pressure_bar=5, temperature_c=70)
    for row in grid:
        for a, b in itertools.pairwise(row):
            net.pipe(a, b, length_m=10, inner_diameter_mm=100)
    for upper, lower in itertools.pairwise(grid):
        for a, b in zip(upper, lower, strict=True):
            net.pipe(a, b, length_m=10, inner_diameter_mm=100)
    for row in grid:
        net.sink(row[-1], mdot_kg_per_s=0.01)
    ticks = 0
    done = threading.Event()

    def count() -> None:
        nonlocal ticks
        while not done.is_set():
            ticks += 1
            time.sleep(0)

    thread = threading.Thread(target=count)
    thread.start()
    start = time.perf_counter()
    try:
        net.solve()
    finally:
        done.set()
        thread.join()
    assert time.perf_counter() - start > 0.005, "the network solves too fast to tell"
    assert ticks > 10


def test_a_refused_element_leaves_other_threads_running() -> None:
    """In a process of its own: a deadlock would stop this one as well."""
    code = """
import threading, time, pipegrid
net = pipegrid.Network(); j = net.junction(); stop = time.monotonic() + 1
def refused():
    while time.monotonic() < stop:
        try: net.sink(j, mdot_kg_per_s=1, power_kw=1)
        except pipegrid.Error: pass
def reads():
    while time.monotonic() < stop: net.count("junctions")
threads = [threading.Thread(target=f) for f in (refused, reads)]
for t in threads: t.start()
for t in threads: t.join()
"""
    subprocess.run([sys.executable, "-c", code], check=True, timeout=30)
