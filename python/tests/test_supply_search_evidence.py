"""Physical ceiling, heat gain, circulation and empty-target failure."""

import pytest

import pipegrid


@pytest.mark.parametrize(
    ("ambient", "idle", "served"), [(80, False, True), (20, False, False), (10, True, True)]
)
def test_endpoints(ambient: float, idle: bool, served: bool) -> None:
    net = pipegrid.Network()
    s, a, b, r = net.junctions(4)
    net.plant(r, s, supply_pressure_bar=6, lift_bar=3, supply_c=50)
    net.pipe(s, a, length_m=1000, inner_diameter_mm=80, heat_loss_w_per_mk=1, ambient_c=ambient)
    net.pipe(b, r, length_m=1000, inner_diameter_mm=80)
    if idle:
        net.consumer(a, b, heat_kw=0, mdot_kg_per_s=0.25, min_supply_c=60)
    else:
        net.consumer(a, b, heat_kw=25, dt_k=25, min_supply_c=60)
    curve = net.lowest_supply(scenarios=1, floor_c=50, ceiling_c=55)
    if served:
        assert curve.supply_c[0] == 50
    else:
        assert "32.87" in str(curve.errors[0])


def test_no_targets_finds_where_the_network_works() -> None:
    net = pipegrid.Network()
    s, r = net.junctions(2)
    net.plant(r, s, supply_pressure_bar=6, lift_bar=3, supply_c=80)
    net.consumer(s, r, heat_kw=100, return_c=55)
    curve = net.lowest_supply(scenarios=1, floor_c=50, ceiling_c=80)
    assert curve.set_by[0] == "infeasible"
    assert 55 < curve.supply_c[0] < 56


def test_plant_selection_rejects_fractional_ids(ring: pipegrid.Network) -> None:
    with pytest.raises(ValueError, match="plants"):
        ring.lowest_supply(scenarios=1, floor_c=65, ceiling_c=95, plants=[0.5])  # type: ignore[list-item]
