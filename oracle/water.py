"""EPANET's answers for the networks in tests/data/epanet, by its toolkit (MIT, `owa-epanet`).

Writes one JSON per network: at every report time the head of each node in m, and the flow of
each link and the demand of each node in L/s. `--check` compares with the stored files instead.

Two defects of EPANET 2.3.5 are kept out of the answers:
- A pump of constant power in a file with metric units delivers 1.341 times its kW, horsepower
  per kW. The toolkit sets the power the file states.
- A tank can go on draining for one hydraulic step after it is empty, or filling after it is
  full (issue 936). The networks written for these tests take steps of 10 seconds.
"""

import json
import sys
import tempfile
from pathlib import Path

import epanet.toolkit as en

DATA = Path(__file__).parent.parent / "tests/data/epanet"
FOOT = 0.3048
GPM = 3.785411784 / 60  # L/s
TO_LPS = {en.GPM: GPM, en.LPS: 1.0}


def answers(path: Path) -> dict:
    ph = en.createproject()
    with tempfile.TemporaryDirectory() as tmp:
        en.open(ph, str(path), f"{tmp}/r.rpt", f"{tmp}/o.bin")
        unit = en.getflowunits(ph)
        flow, metre = TO_LPS[unit], FOOT if unit == en.GPM else 1.0
        nodes = range(1, en.getcount(ph, en.NODECOUNT) + 1)
        links = range(1, en.getcount(ph, en.LINKCOUNT) + 1)
        report = en.gettimeparam(ph, en.REPORTSTEP)
        out = {
            "epanet": en.getversion(),
            "nodes": [en.getnodeid(ph, i) for i in nodes],
            "links": [en.getlinkid(ph, i) for i in links],
            "times_s": [],
            "head_m": [],
            "demand_l_per_s": [],
            "flow_l_per_s": [],
        }
        for i in links if unit != en.GPM else ():
            if en.getlinktype(ph, i) == en.PUMP and en.getpumptype(ph, i) == en.CONST_HP:
                stated = en.getlinkvalue(ph, i, en.PUMP_POWER) * 0.7456998715822702
                en.setlinkvalue(ph, i, en.PUMP_POWER, stated)
        en.openH(ph)
        en.initH(ph, en.NOSAVE)
        steps = 0
        while True:
            t = en.runH(ph)
            steps += 1
            if t % report == 0:
                out["times_s"].append(t)
                rows = (
                    ("head_m", en.getnodevalue, nodes, en.HEAD, metre),
                    ("demand_l_per_s", en.getnodevalue, nodes, en.DEMAND, flow),
                    ("flow_l_per_s", en.getlinkvalue, links, en.FLOW, flow),
                )
                for key, get, items, what, unit_ in rows:
                    out[key].append([float(f"{get(ph, i, what) * unit_:.9g}") for i in items])
            if en.nextH(ph) <= 0:
                break
        en.closeH(ph)
        en.close(ph)
    en.deleteproject(ph)
    return out | {"steps": steps}


def difference(a, b, at="") -> str | None:
    """Where two answers differ, beyond the last digits EPANET's builds disagree in: up to
    0.0002 L/s and 0.02 mm between Linux and macOS, at control valves."""
    if isinstance(a, dict) and a.keys() == b.keys():
        pairs = ((a[k], b[k], f"{at}/{k}") for k in a if k != "epanet")
    elif isinstance(a, list) and len(a) == len(b):
        pairs = ((x, y, f"{at}[{i}]") for i, (x, y) in enumerate(zip(a, b)))
    elif isinstance(a, float):
        least = 1e-4 if at.startswith("/head_m") else 5e-4
        return f"{at}: {a}, stored {b}" if abs(a - b) > max(least, 1e-5 * abs(a)) else None
    else:
        return f"{at}: {a}, stored {b}" if a != b else None
    return next(filter(None, (difference(*p) for p in pairs)), None)


def main() -> None:
    check = "--check" in sys.argv
    for path in sorted(DATA.glob("*.inp")):
        fresh, stored = answers(path), path.with_suffix(".json")
        if not check:
            stored.write_text(json.dumps(fresh, separators=(",", ":")) + "\n")
        elif where := difference(fresh, json.loads(stored.read_text())):
            sys.exit(f"{stored.name} is not what EPANET {fresh['epanet']} answers at {where}")
        print(path.name, len(fresh["times_s"]), "report times,", fresh["steps"], "steps")


main()
