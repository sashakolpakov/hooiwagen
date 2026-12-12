# One theorem-selected quadratic power

Protocol proposal only. No implementation, arithmetic probe, fixture,
seal or execution is authorized. Root must approve this scope before
source preparation; independent source/checker review precedes any run.

Use exactly canonical row 2 of the original degree-eight input from
[the prior acquisition](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/case_0.json).
Bind its coefficients, image ideal, original G/J/cap, chart, Hermitian
metric, independent PASS and bounds. Also bind the
[saved power record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-powers/run/power_row_0_002.json)
and its independent PASS. No historical executable, LLL or checker is
rerun, and no degree-32 input is included.

The [sharp-margin proof](../QUADRATIC_POWER_DIRECTION_AUDIT.md) selects
the single power S=256, proving score₂₅₆ < 85/99 < 1 from saved κ and δ.
Its exact inequalities must be source-reviewed and sealed. No candidate
powers are probed and no coefficient search is introduced.

Verify the original polynomial f=bxy has a=0 and b≠0. Recompute δ from
the metric/coefficients as a charged check, then compute T₀ through
T₂₅₆ sequentially by the reviewed recurrence. Retain only the two
predecessors. Save one final T₂₅₆, κ, δ, exact ideal power, scalar norm,
strict score and deterministic transcript digest, not 257 expanding
polynomials. Count every recurrence/field/rational operation, norm and
inversion; observe intermediate rational operand/result bit lengths
in that core, separately from recorded-output heights. Counters cover
explicit arithmetic calls, not Python/Fraction internals, gcd operations
inside a rational primitive, or uninstrumented HNF/library work. Those
readout/library stages retain their own timing and output-size records.

The only main test is

    Norm_(F⁺/Q)(T₂₅₆) · 6¹⁰²⁴ / Norm_(F/Q)(J_f)²⁵⁶ < 1,

with F=Q(ζ₈). A stopped or failed computation retains the inherited
interval 6–7; expected positivity cannot replace the computed test.

## Independent contraction and original-word readout

The checker does not use the recurrence. Put α=H₀₀, t=H₁₀/α,
β=det(H)/α. In diagonal coordinates f^S=b^S v^S(u−t v)^S has S+1
coefficients b^S binom(S,j)(−t)^j. Contract their squared moduli with
denominators binom(2S,S+j) α^(S−j) β^(S+j). Generate powers/binomials
in O(S) steps without an ordered tensor, compare the final field element,
and independently compute its norm and strict score. Counts and height
observations are separate from producer instrumentation.

After a passing score, read out the original f, not f^S. For the verified
bxy row its complete locus is the axis pair. Acquire both saturated
original integer intersections using ALL rational parameters. Verify
marking, Grams and the integral unimodular J-isometry between children.
Use both basis words and unary determinant/energy-grid bounds. Also
compute the uniform integer-word Gershgorin bound: for a child Gram B,
let g=min_i(B_ii−Σ_{j≠i}|B_ij|). When g>0, every nonzero integer word
has energy at least min(min_i B_ii,2g): Euclidean unit words use the
diagonal, while every other word has squared Euclidean norm at least 2.
Acquire this bound from each actual child Gram and verify it independently;
do not supply an archived child or its minimum. Combine valid bounds.
If still needed, search only the first rank-four child with exact rational square
completion, then transport its result. No rank-eight enumeration is
included. A word of energy 6 proves exact 6; both child lower bounds
at least 7 prove exact 7 using the inherited original energy-7 word.
Incomplete children preserve UNKNOWN, and all bounds are rechecked
against the final incumbent.

## Fixed controls and limits

Three separate symbolic controls:

1. Gaussian H=I, f=2x², ideal (2) of norm 4, S=256, cap 1:
   T_S=4^S and strict score 1, hence rejection.
2. Gaussian H=I, f=2xy with the same ideal/power/cap:
   T_S=4^S/binom(2S,S), score 1/binom(2S,S). This checks the
   duplicated-xy contraction and nonunit ideal exponent.
3. M=[2I₄;0] must yield parameter lattice (1/2)Z⁴ and its saturated
   ordinary integer child.

Negative controls alter final T_S, corrupt the nonunit ideal exponent
on control 1, and omit an axis. If no main readout completed, the last
test uses a separate symbolic xy locus, not an assumed main success.

Proposed caps: producer 30 seconds including startup/controls, checker
60 seconds, outer 95 seconds. A main child tree has 5 soft seconds and
100,000 nodes inside the producer allowance. Constructor/copy/seal costs
are separate. Preserve atomic checkpoints, orphan inventories and every
failure/partial; no retry, larger power or post-seal source change.

The preceding 35.210821750-second acquisition and 13.054707291-second
fixed-power continuation remain separately charged, with their source
and construction envelopes. This is a theorem-selected continuation
of one saved row, not a cold generic solver. Its positive margin is
input-specific and supplies no uniform power bound or QP unary theorem.
