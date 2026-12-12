# Exact finite-field norm-value span control

The single frozen run passed all eight cases and all 187 independent domain
points. It acquires the complete value span and annihilator for these written
norm banks. This is an executable algebra control for
[sparse local norm-value spans](../SPARSE_LOCAL_NORM_VALUE_SPANS.md), not a
shortest-vector algorithm, higher prime-power saturation, or a large-field
performance claim. The unresolved coupled lattice retains its separate
33..45 interval.

The [frozen proposal](PROPOSAL.md) and [literal panel](../../../../code/research-audits/global-unconditional-audit-2026-12-06/finite-field-norm-span-control/panel.json) were reviewed
before any arithmetic. Root reviewed the producer, checker and wrappers; the
proof auditor wrote the independent checker; the practical agent also read
that checker. All nine frozen source/input hashes remain bound by
[freeze.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/finite-field-norm-span-control/freeze.json). There was one execution, no retry and no earlier
optimizer or checker rerun. The subsequent
[independent review](INDEPENDENT_REVIEW.md) checked saved artifacts only.

| Q | f | R | k | Columns | Value rank | Largest carry width | Tuple offers | Producer case seconds |
|---|---|---|---|---|---|---|---|---|
| 2 | 1 | 1 | 3 | 9 | 2 | 4 | 2 | 0.001079 |
| 2 | 2 | 1 | 2 | 7 | 3 | 3 | 6 | 0.000717 |
| 2 | 3 | 1 | 2 | 7 | 3 | 3 | 14 | 0.001321 |
| 3 | 1 | 1 | 3 | 9 | 3 | 2 | 3 | 0.000470 |
| 3 | 2 | 1 | 3 | 9 | 6 | 2 | 12 | 0.000958 |
| 2 | 2 | 2 | 2 | 14 | 8 | 9 | 32 | 0.010670 |
| 2 | 3 | 2 | 2 | 14 | 8 | 9 | 112 | 0.026909 |
| 3 | 2 | 2 | 2 | 14 | 13 | 4 | 114 | 0.008565 |

The producer contracts coefficient-Frobenius transfer matrices with cyclic
carry closure. It compresses matrix-tuple spans separately for each mask of
coordinates that has seen a nonmaximal output digit. It processes all 22
coordinate-zero strata, then descends the acquired extension-field rows to
the base field. It neither evaluates the whole physical domain nor expands
the full physical norm polynomials. The required origin stratum is evaluated
directly. For the sole Q>k case, the distinct digit-injective tensor-row
construction acquires the same complete span and annihilator.

There were 30 transfer layers, 74 reached layer/mask spaces, 295 tuple offers
and 3,905 individual matrix blocks offered. The sum of retained dimensions
over these spaces was 239; the largest individual retained space had dimension
43 in an ambient tuple space of dimension 1,134. The extension-field arithmetic
recorded 17,586 multiplications and 14,246 additions; base-field arithmetic
recorded 2,203 multiplications and 854 additions. The complete records also
include inversion, power, negation and table-construction counters.

For this tiny control only, fields have q<=9 and use enumerated multiplication
tables: 335 extension-field table entries and 47 base-field table entries.
This is explicitly not an implementation or timing guarantee for arbitrary
field sizes. Field-operation counts are producer instrumentation. The checker
independently verifies table counts and mask-offer recurrence identities; it
does not replay every arithmetic instruction or independently reconstruct
each intermediate tuple-space dimension.

The [independent checker output](../../../../code/research-audits/global-unconditional-audit-2026-12-06/finite-field-norm-span-control/run/independent_results.json) uses separate
tuple-polynomial arithmetic. It evaluates all 187 physical points, computes
each norm by a multiplication-matrix determinant, and compares whole row
spaces and annihilators both per stratum and globally. Thus equality is
checked beyond matching dimensions. The positive exponent q-1 wrapping to
canonical exponent zero is explicitly checked through a carry-one path.
The identity Norm(X)^2=Norm(X) is verified in the Q=2 cases, while
1-Norm(X^(Q-1)) vanishes on the torus and equals one at X=0. Omitting zero
strata therefore loses a genuine function. Duplicate columns remain in the
bank and their identities remain in the kernel.

All three corruptions were rejected: modifying a true annihilator at the
constant column, omitting the origin from the first control, and changing
the product 1*1 in the field table. All cases completed; no timeout, partial
record, failed arithmetic branch or retry occurred. The timeout/partial
publication paths were reviewed but were not exercised.

The [completion record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/finite-field-norm-span-control/run/completion.json) gives 0.395463 seconds for the
enclosing run, including integrity checks, producer/checker startup and
execution, and corruption checks. Producer process time was 0.199321 seconds
(internal producer main 0.062538 seconds); checker process time was 0.193605
seconds (internal checker 0.076625 seconds). These are nested measurements,
not additive costs. The wrapper's own interpreter startup is not separately
measured. Separate sealing work took 0.013764 seconds through AST parsing and
hash acquisition, before publication of the seal itself. The declared shared
execution cap was 30 seconds.

Saved bindings:

| Artifact | SHA256 |
|---|---|
| freeze.json | d51264cc7dc5731fe61b61ab7ce1b775c0d407eef9fee2ccb1b4c9be45722515 |
| run/results.json | c3207e878717094f99face5ad53e7871c8b8cde666802b560e74010aefcddde8 |
| run/independent_results.json | c2adf4554ea6f86ee66881492249cb38ba2980acda0bd7a2f17ea92c7b79c8a1 |

The useful operation is complete first-residue-layer relation acquisition for
the declared norm representation, including small residue fields and functions
supported on zero strata. Acquiring higher prime-power digits, full
integer-valued saturation and a useful global shortest-vector certificate
remain separate tasks.
