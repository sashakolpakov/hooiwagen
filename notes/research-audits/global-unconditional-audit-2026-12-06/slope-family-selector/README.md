# Exact selection inside a complete slope family

This finite control tests acquisition of an algebraic slope from a rational
relation space, followed by exact field-line readout. The relation spaces
are supplied fixtures; they were not acquired by solving a lattice profile
problem. It does not certify a global SVP algorithm.

The [protocol](PROTOCOL.md) fixes 25 rational interpolation columns over
Q(zeta_8), a mixed two-row relation space, the zero relation space and an
infinity control. The solver receives only rational columns, relation rows
and the marked physical coordinates. The expected slope is absent from
its input. Selection uses exact column quotients and bivariate polynomial
equations, with polynomial-combination certificates in both directions.

For the main control, the relation basis mixes the rational components
f_even,f_odd of P_(sqrt(2),0). In the two-dimensional coefficient tensor
span, u*f_even+v*f_odd has determinant 2u^2-v^2. Hence no nonzero rational
combination is pure. Real algebraic sampling can nevertheless find a pure
member, test its parameter in E, and obtain genuine E-linear children.
This is stronger than simply choosing a different rational relation basis.

The implementation expands degree-four polynomials in eight physical
variables for this fixed control. Its Groebner readout supports the stated
triangular, zero-dimensional cases of degree at most four; other outputs
are incomplete. It is not a general implementation of the singly
exponential real-algebraic algorithm in the
[slope theorem](../GLOBAL_SLOPE_RELATION_SEARCH.md).
The [product-family integration design](../ADAPTIVE_NORM_BANK_ACQUISITION.md)
separately prices higher-rank selection, exact child readout and height
refresh, and states the missing uniform relation-capture condition.

The single frozen run **passed in 2.935153 seconds**, including process
startup and the independent checker, under its 30-second cap. Fixture
construction and hashing took a separate 1.984596 seconds. All nine
[frozen hashes](../../../../code/research-audits/global-unconditional-audit-2026-12-06/slope-family-selector/freeze.json) still match. There was no rerun.

| Fixed case | Acquired finite equations | Family result | Decoded E-lines | Case seconds |
| --- | --- | --- | ---: | ---: |
| Mixed rational relations | b=0, a^2=2 | Two real algebraic samples | 2 | 0.367597 |
| Zero relation space | 1=0 | No family member | 0 | 0.100242 |
| Infinity relation | 1=0 in finite chart | Infinity accepted separately | 1 | 0.007860 |

The 25 interpolation columns have rank nine. Shared quotient preparation
took 0.194933 seconds; worker imports/binding took 0.393710 seconds. Across
the cases there were 24 membership equations and four polynomial-
combination degree attempts, constructing 379 certificate-matrix entries.
Four conjugate finite-line candidates deduplicated to two; the infinity
test is separate. The independently recomputed maximum rational bit sizes
were 13 for the written input and 11 for the saved output. These are not
measurements of the library's internal temporary arithmetic. All library
work is included in the wall cap.

The independent checker process took 1.646321 seconds. It imports neither
the solver nor Sympy and verifies the 25 norm polynomials, complete column
quotient, relation annihilators, both directions of every polynomial-ideal
certificate, all real roots and their isolating intervals, field coordinates,
and saturated original-coordinate line bases with their Gram/action data.
It also confirms the two mixed tensor ranks and the rational-purity
determinant 2u^2-v^2. Three corruptions of an equation, line and sample
were rejected.

The complete independent ball through energy three has 577 words,
including zero. Exactly 17 satisfy the mixed relations and are covered by
the two returned lines; 65 satisfy the infinity relation and are covered
by its line. The zero relation space has all 577 words eligible despite
having no family member. That declined family search is preserved and
does not certify an empty group. The ambient I_8 lattice itself has
minimum one: this control tests relation-guided acquisition and readout,
with the relation spaces supplied as declared fixtures.

[Results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/slope-family-selector/results.json), [independent checks](../../../../code/research-audits/global-unconditional-audit-2026-12-06/slope-family-selector/independent_results.json),
[process record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/slope-family-selector/process.json), and [summary](../../../../code/research-audits/global-unconditional-audit-2026-12-06/slope-family-selector/summary.json) retain the
exact outputs and timing scope. The result SHA-256 is
`3a70b15b2b27fe16f424677e366f7bf1820257d93a5e7f58862fd87e084697e5`.
The subsequent [independent review](INDEPENDENT_REVIEW.md) checked all
nine frozen hashes and saved-record bindings without rerunning any source.
