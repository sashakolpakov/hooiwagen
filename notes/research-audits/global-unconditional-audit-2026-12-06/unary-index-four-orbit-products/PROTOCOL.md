# Fixed index-four orbit-product protocol — preparation only

Source preparation is authorized after parent and independent mathematical
review. Imports, fixture construction, candidate arithmetic, sealing and execution
remain unauthorized until complete source/checker review and separate parent
authorization. This fixes the finite schedule for source review. It does not change any frozen result or claim a successful
direction. The [proposal](PROPOSAL.md) and
[independent design review](PROPOSAL_INDEPENDENT_REVIEW.md) give the scope.

## Main input and eligibility

Copy only the original G,J and cap 8 from
[saved degree 32 case 1](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/case_1.json),
id `perturbed_nonprincipal_degree32`. Bind its saved independent PASS,
full source hashes, determinant 23725150497409, energy grid 1 and lower 3.
The saved ceiling is ceil(Δ)=3, Δ=det(G)^(1/32), hence 2<Δ≤3 and
8<4Δ. Thus the index-four family is not rejected by that determinant
preflight. This is eligibility only, not a passing-direction guarantee.

Revalidate G positive integral, J integral, J³²=−I and JᵀGJ=G. Recompute
the energy grid and an original basis incumbent, retaining the first
least-energy basis column. Verify the saved determinant and ceiling by
exact integer comparisons. The inherited interval is 3–9; a saved word,
coefficient row, metric flag or hidden direction is not a supplier for
the new dictionary. No old main, LLL, checker or verifier is rerun.

Take v=e₀ and form the original integer cyclic chart C with columns
J^(4k+r)v, grouped by r=0,1,2,3. Invert C rationally. With E=Qζ₆₄,
F=Qw=Qζ₁₆, w=ζ⁴, the original source is C⁻¹Z³², not O_F⁴.
The marked action is T(X₀,X₁,X₂,X₃)=(wX₃,X₀,X₁,X₂). Recover and
verify the unary metric coefficient c∈E⁺ and all sixteen entries
H_rs=(1/4)Tr_(E/F)(cζ^(r−s)). Retain exact denominators and metric
identities. No free-module recognition or native LLL is needed.

## Exactly 36 offers and complete individual normalization

Offer, in order, the four coordinate covectors, then ℓ_i(X)=
XᵀH conjugate(C⁻¹e_i) for i=0,…,31. For each offer, normalize by
its first nonzero F coefficient. Its canonical orbit KEY is the least
lexicographic tuple among the four similarly normalized ℓTʲ. The first
retained offer with a key remains the representative: do not silently
replace it by the key's rotated covector. Save the raw offer, normalization,
all four key candidates and, for every duplicate, an exact rotation/scale
identity against the retained representative. All 36 offers are charged.

For every retained ℓ, acquire A=ℓ(C⁻¹Z³²) from all 32 original images,
using the complete fractional image lattice, HNF and index/inclusion
checks. The [exact orbit-product theorem](../EXACT_FOUR_BLOCK_ORBIT_PRODUCT_GATE.md)
gives J_f=A⁴ for f=∏j=0³ℓ(TʲX). Record this factored ideal and Norm(A).
Do not expand an ideal power or run a q-ordering grid. No general claim
about four unrelated factors is used. Scale/rotation deduplication is
sound because ℓ'=aℓTʲ implies f'=a⁴wʲf and the normalized score agrees.

Every retained direction receives its exact image ideal and geometric
decision before main readout. Retain every refusal and unfinished index;
there is no stopping the direction schedule at the first pass.

## Exact sharp gate and shared sign map

For ℓ(X)=Σr a_rX_r set β=(1/4)Σr a_rζ^(−r), checking all four
trace-dual identities. Form u=4β conjugate(β)/c∈E⁺; c is positive
at every real embedding by the original Gram certificate. Let
τ=σ₁₇ and take F⁺ representatives a=1,3,5,7. In each representative
choose the largest of the four positive values σ_(a17ʲ)(u), j=0,…,3.
Their product is U∈E⁺. Test the exact sign of

    A_gate=B^m U−Norm_(F/Q)(A),       m=4 and B=8 for the main input.

This is the positive fourth-root comparison of the full squared-norm
score. A negative sign certifies f=0 on all original through8 words.
Zero or positive is `REFUSED_FIXED_DIRECTION`, including all powers of
that ray. An external interruption is `INCOMPLETE`, never an approximate
sign or mathematical refusal. No candidate powers are evaluated.

Isolate ALL 16 real roots of the degree16 real minimal polynomial once,
in decreasing order. The interval indexed by odd r=1,3,…,31 represents
2cos(rπ/32). Three base queries suffice:

    g_d=u−τᵈu,       d=1,2,3.

For each a start incumbent j=0 and compare challengers k=1,2,3.
Put d=(k−j) mod4 and

    b=a·17ʲ mod64,       r=min(b,64−b).

Evaluate the signed chain for g_d at interval (r−1)/2. Its sign is
incumbent minus challenger. Replace j by k exactly when this sign is
negative; retain the earlier j on a tie. Save all 12 comparisons,
their index maps, endpoints/signs and final four winners. Negative-root
intervals are essential; the old eight-positive-root shortcut is invalid.

Use the reviewed [Sturm–Tarski certificates](../STURM_TARSKI_SHARED_FIELD_SIGN_CERTIFICATES.md):
exact reduced-zero tests; chains starting p,remainder(p' g,p); negative
remainders with POSITIVE content normalization; full quotient/scale
identities and endpoint variations. The final A_gate needs one further
chain at the largest root. No precision ceiling or numerical eigenvalue
appears. For degree-8 controls m=1 and the same construction uses four real roots,
τ=σ₅ and the single F⁺ representative a=1.

For each retained direction also record the FIRST local Fock diagnostic:
C_jk=ℓTʲ H^(−T) conjugate(ℓTᵏ)ᵀ and κ=permanent(C)/24. Charge the
24 permutation terms, the exact real-field norm, and the diagnostic
global score Norm_(F⁺/Q)(κ) B^(4m)/Norm(A)⁴ for every retained direction.
This is not an alternate acceptance rule or power search.

## Four positive controls, fixed symbolically

Controls are algebraic checks, separate from main direction acquisition.
They are completed before main rows. No control direction is supplied
to the main input.

1. **Canonical boundary:** n=8, original G=I₈, J the negacyclic marking,
   ℓ=X₀ and B=4. Then F=Q(i), A=O_F, u=1/4, all four branches tie,
   and the reduced gate is exactly 0. The original word
   1+ζ+ζ²+ζ³ has energy 4 and a nonzero unit product value.
2. **Canonical pass:** the same input/covector at B=2. The reduced score
   is 1/2, so the gate is negative. Independently check κ=1/24 and
   its first Fock score 16/24=2/3. Acquire the full hyperplane child and
   its J-transports as a separate rank-three readout control.
3. **Fractional chart:** n=8 and U₀=I+2e₁e₀ᵀ, with G=U₀ᵀU₀ and
   J=U₀⁻¹J₀U₀. The first cyclic word represents 1+2ζ, so the cyclic
   chart has index 257. Acquire the covector recovering physical old X₀
   by exact coordinate transport; do not use the new chart's X₀ in its
   place. In the cyclic coordinates ℓ=X₀+2wX₃. At B=2 its A is the unit
   ideal and the reduced score remains1/2. Its rational kernel parameters
   require saturation. The raw integral kernel image has index 257 in the
   true child. This checks presentation transport, not invariance of the
   entire coordinate/metric dictionary under arbitrary basis changes.
4. **Mixed branches:** n=32, c=1, G=I₃₂ and the standard marking;
   β=(1+ζ³)/4, ℓ=X₀+wX₁, B=2 and A=O_F. Here
   u=(2+C₃(θ))/4. For representatives a=1,3,5,7 the unique winners are
   j=[0,3,1,3], with real exponents [1,19,21,23]. Their cosine angles
   are [3,−7,−1,5]π/32, each strictly inside(−π/4,π/4), proving they
   are the four-way maxima. Every selected u>1/2, so 2⁴U>1 and the
   gate strictly refuses. This verifies both selector outcomes and use
   of negative-root intervals without evaluating a main candidate.

The checker independently derives the physical covectors/metrics,
unit-image witnesses, branch winners and first Fock normalization.
For the small controls it may expand the quartic in four variables;
no large tensor space or historical experiment is replayed.

## First passing readout, only after the full schedule

If all retained directions refuse, preserve UNKNOWN 3–9. Otherwise use
the first retained passing offer. Compute an F-basis of kerℓ and convert
it to an original rational matrix M of size 32×24. Clear its denominator
D. Store W as the COLUMNS of a basis of the integer ROW lattice of D M.
The unrestricted rational parameter basis is D W^(−T), so

    B₀=M D W^(−T).

Verify B₀ integral and primitive by Smith invariants. Do not impose
integral field parameters. All four children are J^(−j)B₀; verify the
integer inverse of J, kernel identities, complete metric isometries and
the J⁴ action. Save B₀ and exact transports sufficient to reconstruct
every original-coordinate child. Only one child representative receives
costly arithmetic because all four are isometric.

The representative has F-rank 3, ordinary rank 24. Allowed work is:
basis-column witnesses; energy grid; positive integer-support Gershgorin
bound; and the d-th determinantal-divisor floor, d=8, using the first 8
Smith invariants of its Gram and its validated J⁴ marking. The FULL
24-dimensional determinant is not a unary lower bound. No child LLL,
enumeration, theta or principal-ideal recognition is scheduled.

Map every improved witness to the original G and verify its energy.
Combine the cover bound as lower≥max(inherited 3,min(9,child lower)),
then compare to the final original incumbent. An unresolved child
preserves UNKNOWN with its valid cover and bounds. Partial children
cannot raise a global lower bound before the full transported cover is
certified. Retain all earlier completed direction records.

## Four negative controls and independent validation

After the corresponding positive control has passed, reject these fixed
corruptions without changing or rerunning producer output:

1. Change canonical A's recorded norm from 1 to 2, retaining its image basis.
2. Change the mixed control's winner for a=3 from j=3 to j=0 while
   retaining its signed-chain and selected-field-element evidence.
3. In the fractional control replace the parameter basis by I₆ and the
   child by raw M; its false saturation is rejected by primitivity/index.
4. Supply the false lower bound 2 for the separate rank-three Gaussian
   Gram diag(I₂,100I₂,100I₂), whose first basis word has energy 1. This
   guards against transporting the invalid unary determinant shortcut.

Every attempted corruption, early rejection or skipped prerequisite is
recorded. The independent checker uses separate exact field arithmetic,
image inclusion/Smith-index checks, diagonal or direct quartic kernel
contraction, and signed-chain IDENTITY verification rather than producer
polynomial division. It validates all dictionary offers/deduplication,
all four-way maps and signs, complete original child intersections and
every reported bound/word. It performs no candidate selection or LLL.

## Fixed proposed budgets and failure semantics

| Stage, including startup | Wall cap |
|---|---:|
| Main validation/chart and shared field-root preparation | 5 s |
| Four controls and control readouts | 15 s |
| All 36 offers, deduplication and every retained ideal/gate | 60 s |
| Main first-passing readout and cheap child bounds | 15 s |
| Independent checker, including corruptions | 120 s |
| Entire run after sealing | 225 s |

Input-copy/constructor and sealing times are separately measured;
all process imports, hashing, serialization and startup within a stage
count toward its cap. The outer cap includes overhead and can truncate
the sum. Inherited 35.210821750 s acquisition and 13.054707291 s power costs
remain separate provenance, not a cold-run claim. These are allocation
limits, not runtime predictions; source preparation has parent approval; execution requires separate approval.

Every improvement, completed direction and stage boundary is published
exclusively and atomically. No per-row timeout may be relabeled refusal.
No incomplete direction schedule authorizes main readout. Retain all
partial files, logs, orphan temporaries and skipped stages; no retries,
larger budget, alternate dictionary or threshold follows an outcome.
Freeze all sources, theorem/input bindings, control order and caps before
one authorized run. No such sources or fixture are being executed now.

Report actual field/normal-form/sign counts, offered and retained rows,
all outcomes, maximum RECORDED numeric bits, measured timings and any
native instrumentation limits. Do not infer library-internal operations
or memory from output bits. The completed operation would test a finite
input-derived mixed family; it would not prove a universal selector,
solve an unresolved rank-three child by assumption, or establish global
QP quantum SVP.
