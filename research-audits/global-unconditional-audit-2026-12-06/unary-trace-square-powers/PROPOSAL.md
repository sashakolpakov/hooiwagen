# Same-variable powers of the acquired unary trace-square rows

Proposal only. No power, score, norm, root, child, constructor, producer
or checker computation has run. The preceding
[forty-row acquisition](../unary-trace-square-acquisition/README.md)
remains frozen with both UNKNOWN outcomes. Its 35.21082174987532-second
outer cost and separately recorded construction/inherited costs remain
part of the composed pipeline; none is repeated or omitted.

## Fixed new operation

Use ALL forty coefficient rows from the two immutable completed case
records. They were acquired from original G,J and caps alone. No new
LLL, chart selection, coefficient search, hidden word, supplied slope,
or historical main/checker invocation is permitted.

For `f=a*(x²+w*y²)+b*x*y`, use the saved recovered Hermitian metric H
and full image ideal J. Put

    kappa = ||f||²_(local degree-two Fock metric),
    delta = |a²*w-b²/4|² / det(H)²,
    T0=1, T1=kappa,
    T_(s+1)=kappa*T_s-[4s²/((2s-1)(2s+1))]*delta*T_(s-1).

Root derived this recurrence for the exact local Fock norm of `f^s`;
peer independently verified it by generating functions, and the proof
auditor completed a full-text mathematical review. The exact theorem
is [EXACT_BINARY_QUADRATIC_POWER_KERNELS.md](../EXACT_BINARY_QUADRATIC_POWER_KERNELS.md).
No saved candidate was evaluated in these reviews. The finite protocol
and executable sources still require their own reviews before a run.

Fix powers `s=2,4,8` for every row before arithmetic: 24 tests on the
degree-eight case and 96 on the degree-32 case. Compute the shared
recurrence through 8 once per row. Record all intermediates, tests,
failures and costs. Do not stop at the first success or add powers.

With `m=[F:Q(i)]`, test

    Norm_(F+/Q)(T_s)*B^(2*m*s)/Norm_(F/Q)(J)^s < 1.

The full value ideal of `f^s` is `J^s`: minimum valuations scale by s,
and source-module CRT attains the local minima simultaneously. This
is same-word tensoring after full local coefficient acquisition, not
a product of independently minimized rows. Record the naive `kappa^s`
score too, without substituting it for the exact powered norm.

## Acceptance and original-word readout

A passing score forces `f^s=0`, equivalently `f=0`, on every original
through-cap word. Read out the quadratic f itself, not a degree-2s
factorization. Complete all 120 score tests first. Within each case,
collect accepted original rows in source order. Two F-independent
accepted rows exclude the cap; otherwise select the first accepted
row and its least passing power.

The wrapper therefore has two global phases: both case power stages
finish before either main root/child stage starts. If the prescribed
120 tests do not all finish, retain their partial records and do not
start main readout. Four controls remain a separately priced stage.

Use complete field-square decisions and saturated original integer
intersections. Keep both paired lines and verify their integral
J-isometry. A nonsquare discriminant excludes all nonzero candidates.
Only one rank-four child may receive bounded search on the degree-eight
case; the partner gets the transported result. The degree-32 case
stops at rank-16 children, determinant/grid bounds and basis words.

Every new word is checked against original G. A cover alone is not an
exact minimum. Source-bound intervals 6–7 and 3–9 are inherited facts,
not new solver answers. If powers or child bounds fail, retain UNKNOWN.

## Independent verification and fixed controls

Bind both prior case files, their input panel/seal, prior PASS record,
and original-coordinate provenance. Do not repeat prior LLL, value
acquisition, producer or checker. The new checker diagonalizes the
local metric independently, expands each ordinary binary power and
contracts its coefficients directly. At power 8 there are only 17
monomials over F; no tensor over all original coordinates is expanded.
Checking powers 0 through 8 uses 81 monomial slots per row, or 3240 for
forty rows, before field-operation and coefficient-height costs.

Fix four exact local controls over Q(i), all through power 8:

1. H=I, f=2x² on Z[i]² (zero determinant, value ideal `(2)`, norm 4).
2. H=I, f=xy (closed norm `(s!)²/(2s)!`).
3. H=I, f=x²+y² (nonzero determinant).
4. H=`[[2,1+i],[1-i,3]]`, f=`x²+i*xy+2y²` (coupled complex metric).

These do not add rows to either main input. Negative controls corrupt
the power-two recurrence coefficient on control 2, the ideal exponent
on control 1 at power 2, and one of the two roots of control 3.
The latter's exact roots are `+i,-i`, so no successful main readout is
presumed. Control 3 uses its actual constant coefficient 1, not the
main pencil's coefficient `w=i`. Control 1 at cap 1 has score exactly 1:
`T_s=4^s` and its divisor norm is `4^s`. Independently check roots, original
child saturation/J-isometries, words and any new child tree.

## Proposed resources and scope

Propose 30 seconds per main case, 5 seconds for controls, 90 seconds for
independent checking, 155 seconds outer including startup and cleanup.
Each power stage has a fixed 25-second cap. Its elapsed process time
is subtracted from that case's 30-second allowance before launching
the later readout stage; the second startup is charged too.
Copy/seal cost is separate. A rank-four child search gets 5 seconds and
100,000 nodes inside its case allowance. The outer cap may truncate
the sum of stage caps plus overhead; partial results remain explicit.

Write each completed row once with T0..T8 and its three scores; compact
atomic manifests reference those records. Do not serialize all old LLL
transcripts into each checkpoint. Charge recurrence operations, exact
norms, direct checker terms, heights, failed rows, root branches and
child work. Measure native-library costs rather than inventing counts.

This is a different same-variable tensor operation on input-acquired
rows that previously failed. It does not prove that powers 2,4,8 suffice,
that these coefficient rows are optimal, or that this family captures
all unary short words. A finite passing certificate could shrink the
recorded gap; a decline remains a scoped outcome. Neither establishes
unrestricted QP SVP. Root approved source/protocol preparation after
the theorem reviews and symbolic control correction above. No
arithmetic execution is authorized before full source review.
