# Exact symbolic verification of the six-factor repair

This separate mathematical check supports
[the six-factor theorem](../MIXED_SIX_FACTOR_ISOLATED_LINE_REPAIR.md).
It imports no lattice solver or previous experiment and does not rerun or
modify a frozen panel. The inputs are the symbolic H_M family and the
six displayed Gaussian linear factors, with M kept symbolic.

[check.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/six-factor-math-verification/check.py) verifies the factorization after the metric change,
the original-variable rational SOS identity, the scalar maximum identity,
the exact Fock norm by two different contractions, all six zero lines,
their symbolic energies, and their unit-coordinate integrality controls.
The rational SOS identity is expanded directly in x,y,conjugate(x),
conjugate(y); no floating-point comparisons are used.

[results.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/six-factor-math-verification/results.json) records the run, SymPy version and source hash.
The parent and independent proof auditor also checked the mathematical
identities and the conductor-uniform integrality/readout argument.

Run with `python check.py`. This is a symbolic verification artifact,
not a performance benchmark or a claim of unrestricted SVP coverage.
