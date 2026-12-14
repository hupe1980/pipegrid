"""Reordering alternatives must preserve the evidence for each decision."""

import numpy as np
import pytest

import pipegrid


def test_reorder() -> None:
    net = pipegrid.Network()
    s, r = net.junctions(5), net.junctions(5)
    net.plant(r[0], s[0], supply_pressure_bar=6, lift_bar=3, supply_c=80)
    for i in range(5):
        j = (i + 1) % 5
        for a, b in [(s[i], s[j]), (r[j], r[i])]:
            net.pipe(a, b, length_m=250, inner_diameter_mm=100, heat_loss_w_per_mk=0.25)
        if i < 4:
            net.consumer(s[j], r[j], heat_kw=150, return_c=45, min_supply_c=78.4)
    for values in ([100.0, np.nan, -1.0], [-1.0, np.nan, 100.0]):
        profiles = {"consumers": {"id": [2, 0], "heat_kw": values}}
        results = net.solve_batch(profiles, independent=True, keep=["junctions"], threads=1)
        report = net.check_service(profiles, independent=True, threads=2)
        assert results.errors.keys() == report.errors.keys() == {values.index(-1.0)}
        expected = net.solve().junctions["t_c"].tobytes()
        assert results.junctions["t_c"][1].tobytes() == expected
        assert results.solution(1).junctions["t_c"].tobytes() == expected
        assert report.temperature["margin_k"][1] > 0
        with pytest.raises(pipegrid.InvalidNetworkError):
            results.solution(values.index(-1.0))


def test_search() -> None:
    net = pipegrid.Network()
    s, a, b, r = net.junctions(4)
    net.plant(r, s, supply_pressure_bar=6, lift_bar=3, supply_c=80)
    net.pipe(s, a, length_m=200, inner_diameter_mm=80, heat_loss_w_per_mk=0.2)
    net.pipe(b, r, length_m=200, inner_diameter_mm=80)
    net.consumer(a, b, heat_kw=100, dt_k=20, min_supply_c=60)
    profile = {"consumers": {"heat_kw": [150.0, 100.0, -1.0, 100.0]}}
    curve = net.lowest_supply(profile, floor_c=50, ceiling_c=95, independent=True, threads=1)
    single = net.lowest_supply(scenarios=1, floor_c=50, ceiling_c=95)
    assert curve.errors.keys() == {2}
    with pytest.raises(pipegrid.InvalidNetworkError):
        curve.solution(2)
    for k in (1, 3):
        assert curve.supply_c[k] == single.supply_c[0]
        assert curve.table["solves"][k] == single.table["solves"][0]
        assert (
            curve.solution(k).junctions["t_c"].tobytes()
            == single.solution(0).junctions["t_c"].tobytes()
        )
