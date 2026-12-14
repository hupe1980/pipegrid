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
    for invalid in (False, np.bool_(True), 0.1, "0"):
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
