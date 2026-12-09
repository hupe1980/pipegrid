# Security policy

pipegrid will read network models from files and other parties. On any input, each of these
is a bug; please report it privately:

- a panic, a hang, or unbounded memory;
- a result reported as converged that does not satisfy the network equations within the stated tolerance;
- a network accepted that is physically or topologically inconsistent without a warning.

## Reporting

Please report vulnerabilities privately through
[GitHub security advisories](https://github.com/hupe1980/pipegrid/security/advisories/new)
rather than a public issue.

## Supported versions

Until 1.0, only the latest release receives fixes.
