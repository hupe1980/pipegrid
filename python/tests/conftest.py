"""Shared networks for the tests."""

from __future__ import annotations

import pytest

import pipegrid


def heat_ring() -> pipegrid.Network:
    """A plant, a supply and a return line, four consumers, a valve, a pump and a source."""
    net = pipegrid.Network(ambient_c=8)
    s = net.junctions(5)
    r = net.junctions(5, elevation_m=1.5)
    net.plant(r[0], s[0], supply_pressure_bar=6, supply_c=80, lift_bar=3, name="plant")
    for i in range(4):
        net.pipe(s[i], s[i + 1], length_m=250, inner_diameter_mm=100, heat_loss_w_per_mk=0.25)
        net.pipe(r[i + 1], r[i], length_m=250, inner_diameter_mm=100, heat_loss_w_per_mk=0.25)
        net.consumer(s[i + 1], r[i + 1], heat_kw=150 + 50 * i, return_c=45, name=f"house {i}")
    extra = net.junction(name="branch")
    net.valve(s[4], extra, diameter_mm=50, loss_coefficient=2)
    end = net.junction()
    net.pump(extra, end, lift_bar=(0.2, 0.0, -0.001))
    net.consumer(end, r[4], heat_kw=20, mdot_kg_per_s=0.2)
    net.source(r[2], mdot_kg_per_s=0.1, temperature_c=50)
    net.sink(r[3], mdot_kg_per_s=0.1)
    return net


@pytest.fixture
def ring() -> pipegrid.Network:
    return heat_ring()
