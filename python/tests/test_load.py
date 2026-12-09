"""Loading networks (US4, SR-001, SR-002)."""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pytest

import pipegrid

ROOT = Path(__file__).resolve().parents[2]
PANDAPIPES = json.loads(
    (ROOT / "tests/data/oracle/schutterwald_water.json").read_text(encoding="utf-8")
)["network"]


def test_load_reads_both_formats(ring: pipegrid.Network, tmp_path: Path) -> None:
    ours = tmp_path / "ring.json"
    ring.save(ours)
    theirs = tmp_path / "schutterwald.json"
    theirs.write_text(PANDAPIPES, encoding="utf-8")
    assert pipegrid.load(ours).to_json() == ring.to_json()
    assert pipegrid.load(str(theirs)).solve().junctions.rows > 2000
    assert len(pipegrid.loads(PANDAPIPES)) == len(pipegrid.load(theirs))


def test_loads_never_opens_a_path(tmp_path: Path) -> None:
    path = tmp_path / "secret.json"
    path.write_text('{"format": "pipegrid", "version": 1}', encoding="utf-8")
    with pytest.raises(pipegrid.ParseError):
        pipegrid.loads(str(path))


def test_load_never_parses_text() -> None:
    with pytest.raises(OSError):
        pipegrid.load('{"format": "pipegrid", "version": 1}')


def test_limits_apply_at_every_entry(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    path = tmp_path / "big.json"
    path.write_text(PANDAPIPES, encoding="utf-8")
    with pytest.raises(pipegrid.LimitError, match="100 bytes") as caught:
        pipegrid.load(path, max_bytes=100)
    assert (caught.value.what, caught.value.limit) == ("bytes", 100)
    with pytest.raises(pipegrid.LimitError, match="100 bytes"):
        pipegrid.loads(PANDAPIPES, max_bytes=100)
    with pytest.raises(pipegrid.LimitError, match="3 elements"):
        pipegrid.loads(PANDAPIPES, max_elements=3)

    fake: Any = SimpleNamespace(to_json=lambda net: PANDAPIPES)
    monkeypatch.setitem(__import__("sys").modules, "pandapipes", fake)
    with pytest.raises(pipegrid.LimitError, match="3 elements"):
        pipegrid.from_pandapipes(object(), max_elements=3)
    assert pipegrid.from_pandapipes(object()).solve().junctions.rows > 2000


def test_a_file_that_is_not_utf8(tmp_path: Path) -> None:
    path = tmp_path / "latin1.json"
    path.write_bytes(b'{"format": "pipegrid", "version": 1, "junctions": [{"name": "\xe9"}]}')
    with pytest.raises(pipegrid.ParseError, match="UTF-8"):
        pipegrid.load(path)
