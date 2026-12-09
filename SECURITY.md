# Security policy

pipegrid reads network models from files that may come from other parties. On any input
within the configured `Limits`, each of these is a bug; please report it privately:

- a panic, a hang, or memory beyond what the input size explains;
- a result reported as converged that does not satisfy the network equations within the stated tolerance;
- a physically or topologically inconsistent network accepted without an error.

Solve time grows with how densely a network is meshed. A service that solves networks from
untrusted users should set `Limits` well below the defaults and bound the time it allows.

## Reporting

Please report vulnerabilities privately through
[GitHub security advisories](https://github.com/hupe1980/pipegrid/security/advisories/new)
rather than a public issue.

## Supported versions

Until 1.0, only the latest release receives fixes.
