#!/usr/bin/env bash
# The Python package: build it in place, lint, type-check, test. Needs uv.
set -euo pipefail
cd "$(dirname "$0")/.."
for f in LICENSE-MIT LICENSE-APACHE; do
    cmp -s "$f" "python/licenses/$f" || { echo "python/licenses/$f differs from $f: copy it"; exit 1; }
done
cargo clippy --locked -p pipegrid-python --all-targets -- -D warnings
# PIPEGRID_VENV: CI keeps it out of target/, which the Rust cache restores in part.
venv="${PIPEGRID_VENV:-$PWD/target/python}"
# uv may pick an Intel Python on an ARM Mac, for which Polars has no build that runs.
python=3.11
[ "$(uname -sm)" = "Darwin arm64" ] && python=cpython-3.11-macos-aarch64
uv venv -q --allow-existing --python "$python" "$venv"
cd python
VIRTUAL_ENV="$venv" uv pip install -q -r requirements-dev.txt
VIRTUAL_ENV="$venv" "$venv/bin/maturin" develop -q --uv --locked
"$venv/bin/ruff" format --check .
"$venv/bin/ruff" check .
"$venv/bin/mypy" pipegrid tests
"$venv/bin/python" -m mypy.stubtest pipegrid._native
"$venv/bin/pytest" -q --doctest-modules pipegrid tests
cd ..
"$venv/bin/python" -m unittest oracle.test_destest
