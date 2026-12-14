"""Reproduce DESTEST Network_0. Data stay outside both packages.

IBPSA Project 1 (2022), DESTEST, network exercise 0, §§4–8, tables 4–7.
https://docs.google.com/document/d/1DJnhsGFzkdIKSy9IZ3BrnCXD3Ko-4JHfkC39-XdT9r8/edit
"""

import argparse
import csv
import hashlib
import math
import sys
import urllib.request

import pipegrid

REV = "ac1488189439b341df09dbfa13b47d1ef73e6650"
BASE = f"https://raw.githubusercontent.com/ibpsa/project1-destest/{REV}/Networks/CE_1/Results"
# SHA-256 of each complete Network_0 submission at REV.
MODELS = {
    "Modelica_Buildings_AAU_Alessandro": "b8479dcbe4b31822320f87c37a4446e05fea6bb4ac7339d6a4154120fb75c960",
    "Modelica_Buildings_AAU_JL": "70520466afac583c70311e1123ce8ee5e5f008f87bc8e09a829c6baa57021c23",
    "Modelica_Buildings_AAU_Martin": "84e457bea32db3d33c387ba65cf6c20c2c0b139a3716a1cb1db79c0f89e92412",
    "SIM_VICUS": "8a801a0f0beee18ddc4feb5188d4c14ca16d251607ba4eb397bb7691487a177e",
    "TRNSYS_TUD_2021": "d3cf2482ed9a0dc8bca8067f79ff2a94e8573cbae522be9423756f47f3db3448",
    "TRNSYS_TUD_2022": "06407c795cb28b4900a977f3ac127ba8d0773ae1a61e814e39575146d07cc754",
}
NODES = ("i", "h", "g", "f", "e", "1")


def conductance(bore, outer, insulation):
    """Series cylindrical conduction per metre, Bergman et al. (2011),
    Fundamentals of Heat and Mass Transfer, 7th ed., §3.3.1, The Cylinder.
    Diameters and radial insulation thickness in mm. Ignore inner film.
    """
    wall = math.log(outer / bore) / 0.35
    jacket = math.log((outer + 2 * insulation) / outer) / 0.026
    return 2 * math.pi / (wall + jacket)


def temperatures():
    """Direct CE0 temperatures for the two symmetric arms, independent of solver output.

    IBPSA (2022), CE0 tables 6–7. Conductances in W/(m K) evaluated separately
    from concentric resistances (Bergman et al. 2011, §3.3.1). Sun et al.
    (2019), Energies 12, 1215, Eq. A1 for attenuation. Equal-load returns mix
    by home count from the steady energy balance (Bergman et al. 2011, §1.3).
    """
    # Each home transports 19347.3 W over a 30 K drop.
    capacity = 19347.3 / 30
    service = math.exp(-12 * 0.1229374274009524 / capacity)
    # From the plant towards the farthest pair of homes.
    trunk = [
        (26.83, 0.19883952997798836, 8),
        (24, 0.19262085919335615, 6),
        (24, 0.19262085919335615, 4),
        (24, 0.15254607042468615, 2),
    ]
    expected = {("supply", "i"): 70.0}
    for arm, pairs in (
        ("dcba", ((15, 16), (11, 12), (5, 6), (2, 3))),
        ("hgfe", ((13, 14), (9, 10), (7, 8), (1, 4))),
    ):
        # Propagate excess temperature above the 10 °C surroundings.
        supply = 60.0
        taps = []
        for node, homes, (length, u, count) in zip(arm, pairs, trunk, strict=True):
            factor = math.exp(-length * u / (count * capacity))
            supply *= factor
            expected["supply", node] = 10 + supply
            for home in homes:
                expected["supply", str(home)] = 10 + supply * service
                expected["return", str(home)] = 10 + supply * service - 30
            taps.append((node, factor, count, (supply * service - 30) * service))
        returning = 0.0
        for node, factor, count, local in reversed(taps):
            returning = ((count - 2) * returning + 2 * local) / count
            expected["return", node] = 10 + returning
            returning *= factor
        # Both arms have identical loads and dimensions.
        expected["return", "i"] = 10 + returning
    return expected


def check_temperatures(actual):
    worst = 0.0
    for (line, node), expected in temperatures().items():
        error = abs(actual[line, node] - expected)
        if not error <= 1e-6:
            raise ValueError(
                f"{line} {node}: temperature error {error:g} K exceeds 1e-6 K"
            )
        worst = max(worst, error)
    return worst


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
    actual = {
        (line, key): t[index]
        for line, nodes in (("supply", s), ("return", r))
        for key, index in nodes.items()
    }
    worst = check_temperatures(actual)
    return worst, [mass, *dp, *(t[line[n]] for line in (s, r) for n in NODES), heat]


def reference(name):
    """Network_0 result schema from parameters_DESTEST_Network_0.txt, final sample."""
    with urllib.request.urlopen(f"{BASE}/{name}_Network_0.csv", timeout=30) as f:
        data = f.read(65537)
    if len(data) > 65536:
        raise ValueError(f"{name} exceeds 65536 bytes")
    if hashlib.sha256(data).hexdigest() != MODELS[name]:
        raise ValueError(f"SHA-256 mismatch for {name} at {REV}")
    rows = list(csv.reader(data.decode("utf-8-sig").splitlines()))
    values = list(map(float, rows[-1]))
    if (
        len(rows) != 11
        or len(values) != 19
        or values[0] != 9
        or not all(map(math.isfinite, values))
    ):
        raise ValueError(f"Unexpected result layout for {name}")
    return values[1:17] + values[18:]


def report(*, offline):
    worst, result = solve()
    if offline:
        print(f"50 junctions, maximum absolute temperature error {worst:.3g} K")
        return
    submissions = {name: reference(name) for name in MODELS}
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
    for name, values in submissions.items():
        writer.writerow(
            [
                f"pipegrid minus {name}",
                *(a - b for a, b in zip(result, values, strict=True)),
            ]
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--offline", action="store_true", help="check the analytic case only"
    )
    report(offline=parser.parse_args().offline)
