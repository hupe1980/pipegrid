# AGENTS.md — pipegrid

District-heating, gas and water networks in pure Rust: pressures, mass flows and temperatures, radial and meshed, steady or with transport delays; `python/` is the Python package over the crate (PyO3, maturin), which adds no model code of its own. `README.md` describes the product and `site/content/docs/` the guides; this file
holds the standing rules for an agent.

## Ground rules

- **Breaking changes are fine** until 1.0: hard cuts, a note in `CHANGELOG.md`.
- **Some working directories are gitignored** (design notes, specifications, feedback
  files). Nothing published may point into them.
- **Docs and comments state current truth only.** History goes in `CHANGELOG.md`.
- **Clean room.** Methods come from textbooks and papers, cited. pandapipes (BSD-3-Clause), EPANET (MIT) and other tools are test references only, run outside the published crate; no code is copied or translated.
- **Cite the source** of every method and equation in doc comments (author, year, section).

## Invariants

- `unsafe_code` forbidden, MSRV 1.85, MIT OR Apache-2.0 for every dependency.
- A result is either converged within the stated tolerance or an error that says why; never a silent best effort.

## Build and test

```bash
just ci       # test, lint, wasm, deny, python: the gate (README and site guides run as doctests)
just site     # the documentation site
just speed    # the timed Schutterwald solves; `just speed-pandapipes` for the comparison
just oracle   # regenerate the pandapipes fixtures (needs uv); `just oracle-gerg` for gas mixtures, `just oracle-water` for EPANET
```
