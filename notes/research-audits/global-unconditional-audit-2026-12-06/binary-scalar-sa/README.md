# Explicit low-degree positional-integrality certificates

[certificate.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/binary-scalar-sa/certificate.py) constructs a flat rational identity

`-1 = sum(nonnegative weight * literal cylinder) + equation * multiplier`

for an impossible scalar equality in positional Boolean digits. An unsigned
binary magnitude requires degree two. Signed magnitude requires degree at
most four when the original quadratic equation is charged. The constructor
uses exact arithmetic, without LP optimization or assignment enumeration.
Feasible targets instead return an attaining assignment.

The proof forces the highest remaining digit using its weight versus the sum
of all smaller weights. A forced literal has zero mass; its extensions vanish
by two-bit positivity. Eliminating the digit therefore does not increase the
degree at each step. The implementation substitutes these derived identities
back into the original equation, giving a flat, directly checkable artifact.
For signed magnitude it sums the two sign-branch certificates.
See the [general numerical-energy theorem](../SPARSE_ENERGY_SA_BOUND.md).

The [frozen protocol](PROTOCOL.md) contains 98 controls: seven widths through
64, seven targets and both sign conventions. All 70 refutations and 28 feasible
assignments passed. Widths through four also match exhaustive truth tables.
The largest certificate had 2,209 nonzero rows; the largest coefficient
numerator or denominator had 1,149 bits. Total observed construction and
verification time was 36.25 seconds on this panel.
[Ledger](../../../../code/research-audits/global-unconditional-audit-2026-12-06/binary-scalar-sa/results.json) · [Replay](../../../../code/research-audits/global-unconditional-audit-2026-12-06/binary-scalar-sa/check.py).

The ledger stores full sparse artifacts through width eight. Larger artifacts
are exactly checked and identified by hashes and sizes; the deterministic
constructor regenerates them. Replaying the checker prints new output without
overwriting the ledger.

The proof auditor independently expanded all 40 stored certificates without
importing the constructor, verified signs, variables, degree and identity,
and enumerated 42 small truth controls. All checks passed.
[Independent checker](../../../../code/research-audits/global-unconditional-audit-2026-12-06/binary-scalar-sa/independent_check.py) · [Results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/binary-scalar-sa/independent_results.json).
The recursive dependencies also give a polynomial coefficient-bit bound:
each path uses at most one forcing denominator per digit, and there are only
quadratically many distinct cylinder and equality rows.

This implements one lemma, not the full graph proof search. It does not
establish polylogarithmic certificate depth for unrestricted lattice inputs.
The full theorem still depends on numerical energy B.
