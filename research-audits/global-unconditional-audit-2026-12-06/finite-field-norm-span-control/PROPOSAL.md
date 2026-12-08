# Proposed exact residue-span control; not executed

This is a small algebra control for
[SPARSE_LOCAL_NORM_VALUE_SPANS](../SPARSE_LOCAL_NORM_VALUE_SPANS.md)
and its [independent audit](../FINITE_FIELD_NORM_VALUE_RANK_AUDIT.md).
It is not a p-adic saturation experiment, shortest-vector search, or
timing claim for arbitrary extension degree. No source or fixture
arithmetic has been run for this proposal.

Freeze eight cases (Q,f,R,k), with q=Q^f:

| Q | f | R | k | Independent evaluation points |
|---|---|---|---|---|
| 2 | 1 | 1 | 3 | 2 |
| 2 | 2 | 1 | 2 | 4 |
| 2 | 3 | 1 | 2 | 8 |
| 3 | 1 | 1 | 3 | 3 |
| 3 | 2 | 1 | 3 | 9 |
| 2 | 2 | 2 | 2 | 16 |
| 2 | 3 | 2 | 2 | 64 |
| 3 | 2 | 2 | 2 | 81 |

The total independent domain contains 187 points. Use the displayed
polynomial bases for F_4, F_8, F_9: respectively T^2+T+1 over F_2,
T^3+T+1 over F_2, and T^2+1 over F_3. The checker independently verifies
irreducibility in these tiny degrees. Let alpha be the basis generator,
or 1 when f=1.

For R=1, include the zero polynomial, all monomials 1,X,...,X^k,
(X+alpha)^j for 1<=j<=k, and X(X+alpha). For R=2 (always k=2), include
zero, all monomials of total degree at most 2, X+Y, X+alpha Y,
(X+Y)^2, (X+alpha Y)^2, (X+Y)(X+alpha Y), X+1, and Y+1. Duplicate
columns are retained deliberately and must be represented in the
identity kernel. Every column is the relative norm of the indicated
local polynomial.

The producer uses coefficient-Frobenius transfer matrices, exact
per-mask matrix-tuple span compression and all coordinate-zero strata.
It records every stratum's rank and final F_Q annihilator. For Q>k it
also computes the digit-injective tensor-row method and compares the
result. No full evaluation table is available to this producer path.

An independent checker imports no producer arithmetic. It exhausts all
187 domain points, computes each norm as a multiplication-matrix
determinant over F_Q, and compares exact row spaces/annihilators. This
independently checks both dimension and every claimed relation, rather
than comparing only rank. The Q=2 cases must explicitly verify that
Norm(X)^2-Norm(X) is a value identity. A delta-at-zero column combination
1-Norm(X) shows why the zero strata cannot be omitted. Positive exponent
wraps into canonical exponent zero must also be present in the saved
carry accounting.

Record transfer state widths, masks reached, matrices offered, retained
span dimensions, final ranks, field-operation counts, field/result
hashes, and producer/checker/startup times. Fixed corruption controls
alter one annihilator entry, omit the origin stratum in a zero-supported
control, and alter one field multiplication coefficient. These must be
rejected by independent evaluation.

Suggested cap: one aggregate 30-second process group including startup,
producer, checker and corruption checks, with atomic per-case records.
All source, input descriptions and bounds must be reviewed and frozen
before the single run. An incomplete or failed case remains explicit;
no tuning or rerun is included in this proposal.

## Concrete record and execution contract

The literal input descriptors are in `panel.json`; local columns are built
by the producer during the charged run. Field elements use base-Q integers
with the constant polynomial coefficient first. The producer constructs
q-by-q multiplication tables only because every declared q is at most nine.
This tiny-control arithmetic is not the field-operation implementation or
complexity claim of the general theorem. It does not enumerate the domain
F_q^R, except for the required zero-dimensional stratum's single origin.

Each atomic `case_i.json` binds the panel hash and saves local polynomials,
the field-table hash, every stratum's exact row basis and annihilator,
per-layer masks/offers/retained dimensions, trace rows, final span, and the
large-Q tensor comparison when applicable. The wrap control records the
carry-one path for X^(Q-1), including actual diagonal transfer entries.
The explicit zero-supported function is 1-Norm(X^(Q-1)); its restriction
to the full torus vanishes while its origin value is one. For Q=2 the
separate Norm(X^2)-Norm(X) identity is also checked.

Field-operation counters count actual calls in this implementation,
including elimination, local-column construction and checks. Table
construction records its tiny coefficient products separately. They are
arithmetic instrumentation, not CPU-instruction counts or bit complexity.

`freeze.py` seals the reviewed source and literal descriptions without
importing arithmetic. Its small sealing cost is recorded separately.
`run_once.py` uses one shared 30-second deadline for integrity checking,
producer/checker process startup, all arithmetic and corruption controls.
The producer receives a one-second-earlier soft deadline so it can publish
an explicit partial record; external termination still preserves completed
atomic case records and any incomplete temporary files. The runner records
both child process times and its enclosing elapsed time; nested times must
not be added twice. No case is retried. A required checker failure makes
the overall outcome non-PASS, even if the producer completed.

Before sealing, root reviews the producer and wrappers; the proof auditor
owns and reviews an independent checker importing no producer arithmetic.
The practical agent also reads that checker. Only source/AST inspection is
permitted before both reviews complete.
