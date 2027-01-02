# CI sets this for every job. A local gate that does not deny warnings cannot
# reproduce a CI failure.
export RUSTFLAGS := "-D warnings"

# uv may pick an Intel Python on an ARM Mac, for which there is no EPANET wheel.
python311 := if os() + arch() == "macosaarch64" { "cpython-3.11-macos-aarch64" } else { "3.11" }

default: ci

# Everything CI gates on, runnable locally (site aside).
ci: test lint wasm deny python

# Check the tools the recipes need.
doctor:
    #!/usr/bin/env bash
    set -uo pipefail
    for tool in cargo rustup just zola cargo-deny uv; do
        if command -v "$tool" >/dev/null; then echo "ok       $tool"; else echo "missing  $tool"; fi
    done
    rustup toolchain list | grep -q '^1.85.0' && echo "ok       rust 1.85.0 (MSRV)" || echo "missing  rustup toolchain install 1.85.0"
    rustup toolchain list | grep -q '^nightly' && echo "ok       nightly (docs)" || echo "missing  rustup toolchain install nightly"
    rustup target list --installed | grep -q '^wasm32-unknown-unknown' && echo "ok       wasm32 target" || echo "missing  rustup target add wasm32-unknown-unknown"
    rustup target list --installed | grep -q '^wasm32-wasip1' && echo "ok       wasm32-wasip1 target" || echo "missing  rustup target add wasm32-wasip1"
    command -v node >/dev/null && echo "ok       node (runs the WASI tests)" || echo "missing  node"

test:
    cargo test --locked
    cargo +1.85.0 test --locked

lint:
    cargo fmt --all -- --check
    cargo clippy --locked --all-targets --all-features -- -D warnings
    # As docs.rs builds it: nightly, every feature, `--cfg docsrs`.
    RUSTDOCFLAGS="-D warnings --cfg docsrs" cargo +nightly doc --locked --all-features --no-deps
    # The crate as published builds on its own (dirty: a local tree has uncommitted work).
    cargo package --locked --allow-dirty

fmt:
    cargo fmt --all

# The crate builds for WebAssembly and computes there the pinned digests of tests/portable.rs.
wasm:
    cargo build --locked --lib --target wasm32-unknown-unknown
    CARGO_TARGET_WASM32_WASIP1_RUNNER="node --no-warnings tools/wasi.mjs" cargo test --locked --target wasm32-wasip1 --test portable

# The solve of the 2,559-junction Schutterwald network, timed (release build).
speed:
    cargo test --locked --release --test oracle variable_service_year -- --nocapture
    cargo test --locked --release --test oracle schutterwald_ -- --nocapture --test-threads=1

# Rewrite the pandapipes fixtures in tests/data/oracle (needs uv; runs outside the crate).
oracle:
    uv run --project oracle python oracle/generate.py
    uv run --project oracle python oracle/transient.py

# Rewrite tests/data/gerg.csv with the aga8 crate, an independent GERG-2008.
oracle-gerg:
    CARGO_TARGET_DIR=target/gerg cargo run -q --locked --manifest-path oracle/gerg/Cargo.toml > target/gerg.csv
    mv target/gerg.csv tests/data/gerg.csv

# Rewrite the EPANET answers in tests/data/epanet; `--check` compares EPANET with them (needs uv).
oracle-water *args:
    uv run --no-project --python {{python311}} --with owa-epanet==2.3.5 python oracle/water.py {{args}}

# pandapipes on the networks `just speed` times (needs uv).
speed-pandapipes:
    uv run --project oracle python oracle/speed.py

# The Python package: build in place, ruff, mypy --strict, stubtest, pytest (needs uv).
python:
    tools/python-check.sh

# Take the latest versions of the tools `just python` uses (needs uv).
python-lock:
    cd python && uv pip compile -q --upgrade --universal --python-version 3.11 --group pyproject.toml:dev -o requirements-dev.txt

# Licences, advisories, sources (deny.toml).
deny:
    cargo deny --all-features check

# Check Network_0 against direct heat transport and mixing (run just python first).
destest-offline:
    "${PIPEGRID_VENV:-target/python}/bin/python" oracle/destest.py --offline

# Compare Network_0 with the published submissions (run just python first).
destest:
    "${PIPEGRID_VENV:-target/python}/bin/python" oracle/destest.py

# Compare a week of Network_1 with the published plug-flow submission (run just python first).
destest-dynamic:
    "${PIPEGRID_VENV:-target/python}/bin/python" oracle/destest.py --dynamic

# The documentation site (site/).
site:
    zola --root site build
