"""Python results equal the Rust crate's bit for bit, for every network of the
crate's comparison suite."""

from __future__ import annotations

import csv
import io
import json
import os
import shutil
import subprocess
from functools import cache
from pathlib import Path

import pytest

import pipegrid

ROOT = Path(__file__).resolve().parents[2]
# Gas examples with a pump (a compressor), which pipegrid refuses.
COMPRESSORS = {"gas_strand_pump_stanet", "gas_versatility_stanet"}
FIXTURES = sorted(
    p for p in (ROOT / "tests" / "data" / "oracle").glob("*.json") if p.stem not in COMPRESSORS
)


@cache
def _example() -> Path:
    """Build the crate's `solve` example once (needs cargo and the repository)."""
    if shutil.which("cargo") is None or not FIXTURES:
        pytest.skip("needs cargo and the repository's fixtures")
    subprocess.run(
        ["cargo", "build", "-q", "--release", "--example", "solve"], cwd=ROOT, check=True
    )
    target = ROOT / os.environ.get("CARGO_TARGET_DIR", "target")
    return target / "release" / "examples" / ("solve.exe" if os.name == "nt" else "solve")


def _value(text: str) -> object:
    if text == "":
        return float("nan")
    if text in ("true", "false"):
        return text == "true"
    if text == "-0":
        return -0.0
    try:
        return int(text)
    except ValueError:
        pass
    try:
        return float(text)
    except ValueError:
        return text


def rust_tables(path: Path) -> dict[str, dict[str, list[object]]]:
    """Every table the Rust crate computes for the network file at ``path``, parsed from CSV
    (Rust writes each float with the shortest text that reads back to the same value)."""
    out = subprocess.run([_example(), path], check=True, capture_output=True, text=True).stdout
    tables: dict[str, dict[str, list[object]]] = {}
    for block in out.split("# ")[1:]:
        name, _, body = block.partition("\n")
        rows = list(csv.reader(io.StringIO(body.strip())))
        header, data = rows[0], rows[1:]
        tables[name] = {c: [_value(r[i]) for r in data] for i, c in enumerate(header)}
    return tables


def assert_equals_rust(solution: pipegrid.Solution, path: Path) -> None:
    """Every value of every table equals the Rust crate's for the network at ``path``."""
    for name, columns in rust_tables(path).items():
        table = solution.table(name)
        for column, expected in columns.items():
            ours = table[column].tolist()
            assert len(ours) == len(expected), (name, column)
            for x, y in zip(ours, expected, strict=True):
                if isinstance(y, float) and y != y:  # an empty CSV field
                    assert x is None or x != x, (path.name, name, column, x)
                elif isinstance(x, float) and isinstance(y, int | float):
                    # An f64 printed in decimal can look like an integer above 2**53.
                    # Parse it back to the column type and compare even the sign of zero.
                    assert x.hex() == float(y).hex(), (path.name, name, column, x, y)
                else:
                    assert x == y, (path.name, name, column, x, y)


@pytest.mark.parametrize("fixture", FIXTURES, ids=lambda p: p.stem)
def test_equals_rust(fixture: Path, tmp_path: Path) -> None:
    case = json.loads(fixture.read_text(encoding="utf-8"))
    path = tmp_path / "network.json"
    path.write_text(case["network"], encoding="utf-8")
    assert_equals_rust(pipegrid.load(path).solve(), path)
