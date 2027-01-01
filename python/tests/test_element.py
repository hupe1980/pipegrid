"""Inspect a single normalized element before solving."""

import json

import numpy as np
import pytest

import pipegrid


def test_matches_export(ring: pipegrid.Network) -> None:
    j = ring.junction(name="Nord \n🌡")
    ring.feed(j, pressure_bar=2, temperature_c=55, in_service=False)
    data = json.loads(ring.to_json())
    for table in (
        "junctions",
        "pipes",
        "valves",
        "pumps",
        "plants",
        "consumers",
        "feeds",
        "sinks",
        "sources",
    ):
        assert ring.count(table) == len(data[table]) > 0
        for index, row in enumerate(data[table]):
            assert ring.element(table, index) == row
    pump = ring.element("pumps", np.int64(0))
    pump["lift_bar"][0] = 999
    assert ring.element("pumps", 0) == data["pumps"][0]
    assert ring.element("junctions", j)["name"] == "Nord \n🌡"


def test_invalid_selector(ring: pipegrid.Network) -> None:
    for index in (-1, 1, 2**100):
        with pytest.raises(IndexError, match="plants"):
            ring.element("plants", index)
    for invalid in (False, np.bool_(True), 0.1):
        with pytest.raises(TypeError):
            ring.element("plants", invalid)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="no table"):
        ring.element("plant", 0)
    with pytest.raises(ValueError, match="no table"):
        ring.count("unknown")


def test_no_export_or_solve(monkeypatch: pytest.MonkeyPatch) -> None:
    net = pipegrid.Network()
    assert net.count("plants") == 0
    with pytest.raises(IndexError):
        net.element("plants", 0)
    a, b = net.junctions(2)
    net.plant(a, b, supply_pressure_bar=6, mdot_kg_per_s=1, supply_c=80)
    monkeypatch.delattr(pipegrid.Network, "to_json")
    monkeypatch.delattr(pipegrid.Network, "solve")
    plant = net.element("plants", 0)
    assert plant["mdot_kg_per_s"] == 1 and "lift_bar" not in plant
    net.plant(a, b, supply_pressure_bar=6, lift_bar=3, supply_c=80, in_service=False)
    assert net.count("plants") == 2
    assert not net.element("plants", 1)["in_service"]


def test_update_changes_only_what_is_given(ring: pipegrid.Network) -> None:
    before = ring.element("pipes", 1)
    variant = ring.copy()
    variant.update("pipes", 1, inner_diameter_mm=np.float64(200), name="new", from_=0)
    assert variant.element("pipes", 1) == {
        **before,
        "inner_diameter_mm": 200,
        "name": "new",
        "from": 0,
    }
    assert ring.element("pipes", 1) == before
    variant.update("pipes", 1, name=None, roughness_mm=None)
    assert "name" not in variant.element("pipes", 1)
    assert variant.element("pipes", 1)["roughness_mm"] == 0.1
    ring.update("junctions", 0, elevation_m=12)
    assert ring.element("junctions", 0)["elevation_m"] == 12


def test_update_replaces_a_control() -> None:
    net = pipegrid.Network()
    a, b = net.junctions(2)
    net.plant(a, b, supply_pressure_bar=6, lift_bar=2, supply_c=80)
    net.consumer(b, a, heat_kw=100, return_c=45)
    net.pump(a, b, lift_bar=(1, 0, -0.1))
    net.update("consumers", 0, dt_k=30)
    net.update("plants", 0, mdot_kg_per_s=2)
    net.update("pumps", 0, lift_bar=2)
    assert "return_c" not in net.element("consumers", 0)
    assert "lift_bar" not in net.element("plants", 0)
    assert net.element("pumps", 0)["lift_bar"] == [2, 0, 0]
    with pytest.raises(pipegrid.InvalidNetworkError, match=r"consumer 0.*exactly one"):
        net.update("consumers", 0, dt_k=None)


def test_a_refused_update_changes_nothing(ring: pipegrid.Network) -> None:
    before = ring.to_json()
    with pytest.raises(pipegrid.ParseError, match=r"unknown field `diameter`.*inner_diameter_mm"):
        ring.update("pipes", 0, diameter=3)
    with pytest.raises(pipegrid.InvalidNetworkError, match="must be a number"):
        ring.update("pipes", 0, inner_diameter_mm="wide")
    with pytest.raises(IndexError):
        ring.update("pipes", 10_000, inner_diameter_mm=3)
    with pytest.raises(pipegrid.ParseError, match="length_m"):
        ring.update("pipes", 0, length_m=None)
    assert ring.to_json() == before


def test_every_kind_of_element_updates(ring: pipegrid.Network) -> None:
    j = ring.junction()
    ring.feed(j, pressure_bar=2, temperature_c=55, in_service=False)
    before = json.loads(ring.to_json())
    tables = [t for t, rows in before.items() if isinstance(rows, list)]
    assert len(tables) == 9
    for table in tables:
        ring.update(table, 0, name="renamed")
        before[table][0]["name"] = "renamed"
        assert json.loads(ring.to_json()) == before


def test_a_unique_name_stands_for_an_id(ring: pipegrid.Network) -> None:
    school = ring.junction(name="school")
    assert ring.index("junctions", "school") == school == ring.index("junctions", school)
    ring.update("junctions", "school", elevation_m=7)
    assert ring.element("junctions", "school")["elevation_m"] == 7
    with pytest.raises(KeyError, match="no elements of junctions are named 'pool'"):
        ring.update("junctions", "pool", elevation_m=7)
    ring.junction(name="school")
    with pytest.raises(KeyError, match="2 elements of junctions"):
        ring.element("junctions", "school")


def test_controls_exclude_each_other(ring: pipegrid.Network) -> None:
    before = ring.to_json()
    with pytest.raises(TypeError, match="dt_k and return_c exclude"):
        ring.update("consumers", 0, dt_k=20, return_c=40)
    assert ring.to_json() == before


def test_the_ambient_temperature_can_change(ring: pipegrid.Network) -> None:
    cold = ring.copy()
    cold.ambient_c = -5
    assert (cold.ambient_c, ring.ambient_c) == (-5, 8)
    assert cold.solve().summary["heat_loss_kw"] > ring.solve().summary["heat_loss_kw"]
    with pytest.raises(AttributeError):
        ring.ambient = 5  # type: ignore[attr-defined]
