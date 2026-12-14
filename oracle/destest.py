"""Reproduce DESTEST Network_0. Data stay outside both packages.

IBPSA Project 1 (2022), DESTEST, network exercise 0, §§4–8, tables 4–7.
https://docs.google.com/document/d/1DJnhsGFzkdIKSy9IZ3BrnCXD3Ko-4JHfkC39-XdT9r8/edit
"""

import csv
import math
import sys
import urllib.request

import pipegrid

REV = "ac1488189439b341df09dbfa13b47d1ef73e6650"
BASE = f"https://raw.githubusercontent.com/ibpsa/project1-destest/{REV}/Networks/CE_1/Results"
MODELS = (
    "Modelica_Buildings_AAU_Alessandro",
    "Modelica_Buildings_AAU_JL",
    "Modelica_Buildings_AAU_Martin",
    "SIM_VICUS",
    "TRNSYS_TUD_2021",
    "TRNSYS_TUD_2022",
)
NODES = ("i", "h", "g", "f", "e", "1")


def conductance(bore, outer, insulation):
    """Series cylindrical conduction per metre, Bergman et al. (2011),
    Fundamentals of Heat and Mass Transfer, 7th ed., §3.3.1, The Cylinder.
    Diameters and radial insulation thickness in mm. Ignore inner film.
    """
    wall = math.log(outer / bore) / 0.35
    jacket = math.log((outer + 2 * insulation) / outer) / 0.026
    return 2 * math.pi / (wall + jacket)


def solve():
    """Use the CE0 table 6 geometry and §5 fixed load and temperature drop."""
    net = pipegrid.Network(
        ambient_c=10,
        fluid={
            "density_kg_per_m3": 988,
            "viscosity_pa_s": 988 * 5.5e-7,
            "heat_capacity_j_per_kgk": 4180,
        },
    )
    names = [*"abcdefghi", *map(str, range(1, 17))]
    s, r = ({key: net.junction() for key in names} for _ in range(2))
    net.plant(r["i"], s["i"], supply_pressure_bar=6, lift_bar=2, supply_c=70)

    def pair(a, b, length, bore, outer, insulation):
        for u, v in ((s[a], s[b]), (r[b], r[a])):
            net.pipe(
                u,
                v,
                length_m=length,
                inner_diameter_mm=bore,
                roughness_mm=0.007,
                heat_loss_w_per_mk=conductance(bore, outer, insulation),
            )

    for a, b, c, d in ("abcd", "efgh"):
        pair("i", d, 26.83, 40.8, 50, 31)
        pair(d, c, 24, 32.6, 40, 26)
        pair(c, b, 24, 32.6, 40, 26)
        pair(b, a, 24, 26.2, 32, 30)
    for i, branch in enumerate("eaaebbffggcchhdd", 1):
        key = str(i)
        pair(branch, key, 12, 20.4, 25, 34)
        net.consumer(s[key], r[key], heat_kw=19.3473, dt_k=30)

    out = net.solve()
    p = out.junctions["p_bar"] * 1e5
    t = out.junctions["t_c"]
    mass = out.plants["mdot_kg_per_s"][0] * 3600
    heat = out.plants["heat_kw"][0] * 1000
    dp = [p[s["i"]] - p[s["e"]], p[r["a"]] - p[r["i"]], p[r["h"]] - p[r["i"]]]
    # First law at steady state, Bergman et al. (2011), §1.3, conservation of energy.
    checks = [
        (dp[0], dp[1], 0.001),
        (mass, 16 * 19347.3 * 3600 / (4180 * 30), 0.001),
        (heat, 16 * 19347.3 + 1000 * sum(out.pipes["heat_loss_kw"]), 0.01),
    ]
    for actual, expected, tolerance in checks:
        if not abs(actual - expected) <= tolerance:
            raise ValueError(
                f"{actual} differs from {expected} by more than {tolerance}"
            )
    return [mass, *dp, *(t[line[n]] for line in (s, r) for n in NODES), heat]


def reference(name):
    """Network_0 result schema from parameters_DESTEST_Network_0.txt, final sample."""
    with urllib.request.urlopen(f"{BASE}/{name}_Network_0.csv", timeout=30) as f:
        rows = list(csv.reader(f.read(65536).decode("utf-8-sig").splitlines()))
    values = list(map(float, rows[-1]))
    if (
        len(rows) != 11
        or len(values) != 19
        or values[0] != 9
        or not all(map(math.isfinite, values))
    ):
        raise ValueError(f"Unexpected result layout for {name}")
    return values[1:17] + values[18:]


if __name__ == "__main__":
    result = solve()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "case",
            "kg/h",
            "s_i_e_Pa",
            "r_a_i_Pa",
            "r_h_i_Pa",
            *(f"{line}_{node}_C" for line in ("s", "r") for node in NODES),
            "plant_W",
        ]
    )
    writer.writerow(["pipegrid", *result])
    for name in MODELS:
        writer.writerow(
            [
                f"pipegrid minus {name}",
                *(a - b for a, b in zip(result, reference(name), strict=True)),
            ]
        )
