"""Building networks in Python (US1)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from test_oracle import assert_equals_rust

import pipegrid


def test_five_lines_to_a_pressure() -> None:
    net = pipegrid.Network()
    a, b = net.junctions(2)
    net.feed(a, pressure_bar=3, temperature_c=70)
    net.pipe(a, b, length_m=200, inner_diameter_mm=80)
    net.sink(b, mdot_kg_per_s=2)
    assert net.solve().junctions["p_bar"][b] == pytest.approx(2.9525, abs=1e-4)


def test_every_element_kind_builds_and_solves(ring: pipegrid.Network) -> None:
    solution = ring.solve()
    rows = {name: table.rows for name, table in solution.tables().items()}
    assert rows == {
        "junctions": 12,
        "pipes": 8,
        "valves": 1,
        "pumps": 1,
        "plants": 1,
        "feeds": 0,
        "sinks": 1,
        "sources": 1,
        "consumers": 5,
    }
    assert len(ring) == 30
    assert solution.summary["consumer_heat_kw"] == pytest.approx(920, rel=1e-6)
    assert solution.consumers["name"][0] == "house 0"


def test_ids_are_positions_per_kind() -> None:
    net = pipegrid.Network()
    assert net.junctions(3) == [0, 1, 2]
    assert net.pipe(0, 1, length_m=1, inner_diameter_mm=10) == 0
    assert net.pipe(1, 2, length_m=1, inner_diameter_mm=10) == 1
    assert net.sink(2, mdot_kg_per_s=np.float64(0.1)) == 0


def test_a_misspelt_argument_names_itself() -> None:
    net = pipegrid.Network()
    a, b = net.junctions(2)
    with pytest.raises(TypeError, match="lenght_m"):
        net.pipe(a, b, lenght_m=200, inner_diameter_mm=80)  # type: ignore[call-arg]
    with pytest.raises(TypeError, match="length_m"):
        net.pipe(a, b, inner_diameter_mm=80)  # type: ignore[call-arg]


def test_python_equals_rust_bit_for_bit(ring: pipegrid.Network, tmp_path: Path) -> None:
    path = tmp_path / "ring.json"
    ring.save(path)
    assert_equals_rust(ring.solve(), path)


def test_save_and_load_round_trip(ring: pipegrid.Network, tmp_path: Path) -> None:
    path = tmp_path / "ring.json"
    ring.save(path)
    again = pipegrid.load(path)
    assert again.to_json() == ring.to_json()
    a, b = ring.solve(), again.solve()
    for name in a.tables():
        for column in a.table(name):
            x, y = a.table(name)[column], b.table(name)[column]
            assert np.array_equal(x, y, equal_nan=x.dtype.kind == "f"), (name, column)


def test_solve_options_pass_through(ring: pipegrid.Network) -> None:
    report = ring.solve(pressure_tolerance_pa=1.0, temperature_tolerance_k=0.01).report
    assert report["pressure_tolerance_pa"] == 1.0
    assert report["temperature_tolerance_k"] == 0.01
    assert report["version"] == pipegrid.__version__


def test_custom_fluid() -> None:
    fluid = {"density_kg_per_m3": 1000, "viscosity_pa_s": 1e-3, "heat_capacity_j_per_kgk": 4186}
    net = pipegrid.Network(fluid=fluid)
    a, b = net.junctions(2)
    net.feed(a, pressure_bar=2, temperature_c=20)
    net.pipe(a, b, length_m=10, inner_diameter_mm=50)
    net.sink(b, mdot_kg_per_s=1)
    assert net.solve().junctions["p_bar"][b] < 2
