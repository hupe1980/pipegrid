"""pandapipes' solve time on the Schutterwald networks, for comparison with `just speed`.

The same networks and modes as the fixtures (generate.py): median of seven `pipeflow` calls
on a freshly built network each.
"""

import statistics
import time
import warnings

import pandapipes as pp
from pandapipes.networks import schutterwald, schutterwald_gas, schutterwald_heat

warnings.filterwarnings("ignore")


def water():
    net = schutterwald()
    pp.create_fluid_from_lib(net, "water", overwrite=True)
    net.ext_grid["p_bar"] = 4.0
    net.ext_grid["t_k"] = 293.15
    net.junction["tfluid_k"] = 293.15
    net.sink["mdot_kg_per_s"] = 0.01
    return net


def median_ms(make, mode: str) -> float:
    times = []
    for _ in range(7):
        net = make()
        start = time.perf_counter()
        pp.pipeflow(net, friction_model="colebrook", mode=mode)
        times.append(time.perf_counter() - start)
    return statistics.median(times) * 1e3


if __name__ == "__main__":
    print(f"pandapipes {pp.__version__}")
    print(f"schutterwald_water: {median_ms(water, 'hydraulics'):.1f} ms")
    print(f"schutterwald_heat_stanet: {median_ms(schutterwald_heat, 'bidirectional'):.1f} ms")
    print(f"schutterwald_gas: {median_ms(schutterwald_gas, 'hydraulics'):.1f} ms")
