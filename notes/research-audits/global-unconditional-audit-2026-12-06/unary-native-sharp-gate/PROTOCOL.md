# Native coefficient reduction and exact intrinsic sharp signs

WITHDRAWN BEFORE EXECUTION. The proved
[whole-bank determinant preflight](../INTRINSIC_TRACE_BANK_DETERMINANT_PREFLIGHT.md)
rules out every intrinsic quadratic direction for this saved cap-8
input: its verified determinant/grid lower 3 implies detroot≤3 and
ρ≥(8/(2·3))¹⁶=(4/3)¹⁶>1. No native reduction can make this bank pass.
The source-only bundle is preserved; no import, fixture, native call,
candidate arithmetic, panel, seal or run was performed. This document
retains the unexecuted fixed design below. It is not run authorization.

## Fixed source and one native call

Use the saved degree-32 case from
[the complete acquisition](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/case_1.json):
original G,J, cap 8, full value-module basis V, bilinear coefficient-dual
basis Λ, COMPLETE original rational trace Gram T, local kernel and H.
Bind its independent PASS and the later fixed-power PASS. The inherited
interval is 3–9 with its verified original energy-9 word. There is no
degree-eight continuation or S256 data dependency.

No old executable, coefficient acquisition or LLL is rerun. In particular
the old incomplete reduction is not substituted for the complete source
lattice. The [native interface audit](../NATIVE_COEFFICIENT_GRAM_REDUCTION_PROPOSAL.md)
supplies the pinned backend semantics. Existing direct-Gram antecedents
include [invariant_gram_recovery.py](../../../../code/experiments/invariant_gram_recovery.py)
and [real_affine_source_selector.py](../../../../code/experiments/real_affine_source_selector.py).
The new work is their integration with the complete saved value module
and the exact intrinsic sharp gate, not a new native LLL primitive.

Clear all denominators of T by D and divide D·T by the gcd c of ALL its
entries: G_int=(D/c)T. Save D,c and exact equality. Make one prescribed
native Gram-input attempt, using `rep="gram"`, `gram="exact"`,
`transform=True`, δ=127/128 and η=33/64. Both parameters are exactly
binary-representable. Bind python-flint 0.9.0 and its bundled FLINT
3.6.0 identity. There is no second call, altered parameter, precision
retry or identity-basis fallback.

Run native work in a separate capped process. A timeout supplies no
partial basis. On return publish raw buffer and U, then independently
form G_red=U G_int Uᵀ. Require integral U with determinant ±1, positive
definite G_red and every exact rational size/Lovász inequality for the
fixed δ,η. Use only G_red for mathematics. Record full equality of the
native buffer to G_red as a separate API diagnostic; any discrepancy
must remain visible, never silently repaired or described as clean
native completion. Do not invent native internal iteration counts.

Transport Λ_new=ΛUᵀ and test all 32 columns in returned order. For each
(a,b), f=aS+bP with S=x²+w y², P=xy, w=ζ₃₂. Acquire the COMPLETE image
ideal J_f from the images of all 32 ordinary basis generators of V.
Verify image HNF/index, denominator accounting and absolute ideal norm.
The full dual implies integral source values, but all rational matrix
scalings remain explicit. No original-source value scan, ideal oracle,
new polynomial bank or candidate power is used. Ordinary Fock scores
may be recorded diagnostically but are not an alternate acceptance path.

## Exact original-field gate

Use the reviewed
[intrinsic theorem](../EXACT_INTRINSIC_UNARY_QUADRATIC_SHARP_PRODUCT.md),
not a capped interval approximation. Put E=Q(ζ₆₄), F=Q(w), w=ζ₆₄²,
and τ(ζ₆₄)=−ζ₆₄. First verify Hermitian symmetry and the exact identities

    H00=H11, H10=w H01, T₀ᵀ H conjugate(T₀)=H,
    T₀=[[0,w],[1,0]].

Bind positivity to the full verified original Gram. An incompatible
metric is an explicit unsupported gate, not an approximate replacement.
For each row form, in E,

    c=H00+ζ₆₄ H01,
    beta=a/2+b/(4ζ₆₄),
    u=4 beta conjugate(beta)/c².

Verify c and u are conjugation-fixed and nonzero. Recompute κ and δ
from the inherited local kernel/metric and the actual coefficients,
then check u+τ(u)=κ and u·τ(u)=δ exactly, embedding F into E. This
checks the orientation and all whitening factors independently of the
sign procedure.

For each odd a in {1,3,5,7,9,11,13,15}, acquire the exact sign of
σ_a(u−τ(u)). Select σ_a(u) for a nonnegative
sign and σ_a(τ(u)) otherwise. Verify the real-field partner identity
with exponent 32−a. Multiply the eight selected elements in E⁺ to
obtain C. The final exact sign is that of

    A=8¹⁶ C/Norm_(F/Q)(J_f)−1.

Negative means `PASS`: f vanishes on every original word through 8.
Zero or positive means `REFUSED_FIXED_DIRECTION`: every same-variable
power of this particular direction also fails the strict test. There
is no unresolved mathematical margin or precision ceiling. A wall-time
stop is `INCOMPLETE`, never equality or refusal. Preserve all completed
rows and explicitly list unstarted indices. Complete all 32 prescribed
row decisions and controls before dependent main readout.

## Sturm–Tarski decisions and certificates

Let θ=ζ₆₄+ζ₆₄⁻¹ be the largest real root of

    p16(X)=p8(X²−2),
    p8(X)=X⁸−8X⁶+20X⁴−16X²+2.

Acquire shared rational isolating intervals for ALL 16 roots, using
exact Sturm counts and dyadic bisection from (−2,2), then sort them in
decreasing order. Endpoints must not be roots. Save all counts and full
coverage. The interval indexed by odd a=1,3,…,31 contains
θ_a=2cos(aπ/32), in that decreasing order; a↔32−a pairs opposite roots.
The first interval is the reference embedding. This field-only isolation
does not depend on any candidate margin. No numerical cosine is used.
A resource interruption remains incomplete.

Convert each real E-element to a degree-below-16 polynomial g(θ),
checking exact conversion back to E. Test the reduced coefficient
vector for zero first. Otherwise clear its denominators by a POSITIVE
integer and use the resulting polynomial for signs. Form the signed
remainder chain starting

    s0=p16, s1=remainder(p16'·g,p16),
    s_(i+1)=−remainder(s_(i−1),s_i).

It is p16'·g, NOT p16·g'. Clear contents/denominators only by positive
scalars; never make a negative-leading polynomial monic by changing
its sign. Save those positive factors, quotients, complete chain and
the final zero-remainder identity. At each endpoint delete zero signs.
The variation difference V(l)−V(r) is the Sturm–Tarski sum over the
single enclosed root, hence exactly its sign of g. Assert it is ±1 for
nonzero g; the separate zero branch returns 0. This is a fixed-degree
rational sign calculation, not per-row interval refinement.

For the eight branch decisions, construct ONE chain for g=u−τ(u)
and evaluate it at the first eight positive-root intervals. Its values
are exactly sign σ_a(g), so no eight separate chain constructions are
needed. Construct a second chain only for the final normalized score,
using the reference interval. Zero queries need no chain. This retains
every branch decision while limiting each row to two signed chains.

The independent checker verifies every polynomial identity, remainder
degree, positive normalization, endpoint sign and variation difference
using its own rational polynomial arithmetic. It need not replay the
producer's division implementation. It also independently verifies all
field conversions, eight comparisons, selected product and normalized
final sign. All chain sizes, arithmetic counts, timings and written
heights are charged. No decimal eigenvalue or floating product enters
acceptance.

## Complete original-quadratic readout

If no row passes, retain UNKNOWN and the inherited bounds. Two
F-independent passing coefficient pairs force S=P=0 and exclude all
nonzero through-cap words. Otherwise use the first passing row, in
native returned order. For a=0 retain both axes. For a≠0 solve
z²+(b/a)z+w=0 completely over F using the reviewed dyadic-tower square
routine, retaining both roots or proving nonsquareness. There is no
factorization of a high power and no choice based on an archived word.

Acquire both original integer line intersections with unrestricted
rational parameters. Verify saturation, the rank-16 child Grams/actions
and the original-J integral unimodular isometry between them. Fixed
cheap child work is limited to basis words, energy grid, unary orbit
determinant bound, and the integer-support Gershgorin bound
min(min diagonal,2g) when g=min_i(Gii−Σ_{j≠i}|Gij|)>0. There is no
rank-16 LLL, enumeration, theta routine or canonical-ideal recognizer.
Recheck all retained bounds against the final original incumbent.
An unresolved child returns UNKNOWN with its valid cover and bounds.

## Four fixed symbolic controls

All controls use the same E/F, canonical H=I₂ and free source O_E,
cap 1; they are separate algebraic gate tests, not input directions.

1. f=S has κ=2, δ=1, u=τ(u)=1, J=O_F and sharp score 1: exact
   equality/refusal, including all eight tie branches.
2. f=P has u=τ(u)=1/4, J=O_F and score 4^-8: strict pass.
3. f=S+2w²P has u=2+C₃(θ), τ(u)=2−C₃(θ), J=O_F. Each selected
   value is 2+|σC₃(θ)|≥2, so the score is at least 2⁸>1. Branches
   a=1,3,5 are positive and a=7,9,11,13,15 negative, exercising both
   selectors while giving strict refusal.
4. f=(2+θ_F)P, θ_F=w+w⁻¹, has J=(2+θ_F) and the SAME score 4^-8
   as control 2. The norm normalization is verified symbolically:
   Norm_(F⁺/Q)(2+θ_F)=p8(−2)=2 and thus Norm_(F/Q)(J)=4.
   All values are divisible by the displayed generator and f(1,1)
   attains it; independently verify its multiplication-determinant norm.

The first three ideals are witnessed by unit values on source words.
No control supplies a relation to the main case. Exactly four negative
controls: multiply the first row of a valid transform by 2; negate a
nonzero term of control 3's signed chain while retaining its recorded
positive normalization; replace control 4's ideal norm 4 by 2; and
replace the reference-root interval by (3,4). If native output is
unavailable, a fixed 2×2 identity-transform certificate exercises the
first corruption without another native call. Missing prerequisites
are recorded as skipped on a partial run, not fabricated. Every
corruption attempt and early failure is charged.

## Fixed resource proposal and audit scope

Proposed separate wall limits, all including process startup:

| Stage | Seconds |
|---|---:|
| Original-input/Gram preparation and shared root isolation | 5 |
| One native Gram-LLL attempt | 15 |
| Exact native validation, four controls and all 32 row gates | 60 |
| Original-quadratic readout and cheap child work | 15 |
| Independent checker | 90 |
| Whole outer wrapper | 195 |

The outer cap includes staging/hash/serialization overhead and may
truncate the sum of allowed work. Native failure or invalid U/reducedness
suppresses new rows; it cannot trigger another reduction. Main readout
requires all 32 completed exact decisions and passing controls. Preserve
every completed row, partial checkpoint, raw native return and error.
No failed output is overwritten or rerun. Freeze source/backend identity,
input hashes, caps and control order before the one authorized run.

Charge preparation, denominator/content arithmetic, the native process,
exact reducedness checks, every ideal and field/sign operation, every
failed row, readout and original-word check. Record native peak-memory
measurements only if actually available; output bit lengths are not a
memory bound. The checker performs no native LLL. It verifies U and all
rational inequalities, full ideal images/index, exact intrinsic gate
identities, chain certificates and original children independently.

The prior acquisition's 35.210821750 s and fixed-power continuation's
13.054707291 s, plus their construction/source envelopes, remain
separately charged provenance. This is not a cold full algorithm. No
candidate has been evaluated for this design, and there is no predicted
runtime or success. Exact direction-level decisions remove a numerical
margin obstruction; they do not guarantee native completion, a passing
coefficient direction, or sufficient child bounds on arbitrary inputs.
The unrestricted QP quantum SVP target remains unproved.
