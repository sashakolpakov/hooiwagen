# Index-four mixed orbit products: unexecuted design

Design only. No implementation, module import, fixture construction,
candidate arithmetic, seal or run is authorized. The current degree-32
input remains UNKNOWN with interval **3–9**. No prior frozen artifact is
changed. This family is distinct from the index-two pure trace banks
withdrawn by the [determinant preflight](../INTRINSIC_TRACE_BANK_DETERMINANT_PREFLIGHT.md).

## Input-derived family and geometry

Let E=Q(ζ), [E:Q]=n≥8 dyadic, F=Q(w), w=ζ⁴, d=[F:Q]=n/4 and
m=[F:Q(i)]=n/8. Validate integral positive G and integral J with
Jⁿ=−I and JᵀGJ=G. From the fixed original word e₀ acquire the rational
cyclic chart with columns J^(4k+r)e₀, grouped by r=0,1,2,3. It is
invertible by irreducibility, but need not be unimodular. Retain the
complete fractional image of the original lattice; do not replace it
by O_F⁴ or require an F-free source.

In coordinates z=Σr X_r ζʳ, the action is
T(X₀,X₁,X₂,X₃)=(wX₃,X₀,X₁,X₂). For a nonzero F-linear covector ℓ set

    f_ℓ(X)=∏_(j=0)^3 ℓ(TʲX),       f_ℓ(TX)=w f_ℓ(X).

This is a product of four coupled factors, with a directly known
hyperplane zero set. A possible bounded input-only dictionary is the
four coordinate covectors followed by the metric covectors
ℓ_v(X)=XᵀH conjugate(v) for all n original basis words in the chart.
Normalize by the first nonzero F coefficient and deduplicate proportional
T-orbits exactly, charging all offers. There are at most n+4 offers
(36 here), without a supplied short word, hidden direction or new LLL.
This dictionary has no successful-selection guarantee.

Recover the unary metric element c from the full original cyclic Gram,
and verify H_rs=(1/4)Tr_(E/F)(c ζ^(r−s)), so
h(X)=XᵀH conjugate(X)=(1/4)Tr_(E/F)(c z conjugate(z)).
For ℓ(X)=Σr a_r X_r acquire

    β=(1/4)Σr a_r ζ^(−r),       ℓ(z)=Tr_(E/F)(βz),
    u=4β conjugate(β)/c ∈ E⁺.

Check all four trace-dual identities; the denominator is c, not c².
The [exact four-block orbit-product oracle](../EXACT_FOUR_BLOCK_ORBIT_PRODUCT_GATE.md),
derived by the parent and independently checked by the proof auditor,
gives at each F embedding

    sup |f_ℓ(X)|²/h(X)⁴ = (max_(τ∈Gal(E/F)) τ(u))⁴.

Orthogonality of the four Fourier rows proves the upper bound; one
nonzero E-eigencoordinate attains it. The selected maxima and their
Galois product remain in E⁺. The exact value identity below gives
J_f=A_ℓ⁴, so the simplest acceptance test is the exact sign of

    B^m ∏σ maxτ στ(u) / Norm_(F/Q)(A_ℓ) − 1.

This is the positive fourth-root comparison for the full squared-norm
score ρ=B^(4m)∏σ(maxτ στ(u))⁴/Norm(J_f). Positivity makes the two
strict comparisons equivalent while reducing written coefficient growth.

A negative sign gives f_ℓ=0 on every original through-B word. A nonnegative
sign refuses this particular ray and every power of it. The existing
[signed-chain design](../STURM_TARSKI_SHARED_FIELD_SIGN_CERTIFICATES.md)
supplies exact equality/sign decisions without a numerical margin limit.
For n=32 all comparisons still occur in real degree 16. At most 3m
pairwise comparisons select the four-way maxima, followed by one final
sign. Relative differences u−τʲu can share three signed chains across
embeddings; that reuse needs a new independently checked index map.
The sharp-oracle note/full-source review must be bound before any run.

For canonical free H=I₄ and ℓ=X₀, f_ℓ is a unit times X₀X₁X₂X₃,
J_f=O_F, and the sharp score is **(B/4)^(4m)**. This escapes the old
cutoff 2. It is an algebraic distinction, not a prediction for the saved
nonprincipal metric or a universal coverage theorem.

## Complete individual value ideals, before the norm

Acquire A_ℓ=ℓ(L) from the n original images. All four factors ℓTʲ
have the SAME image ideal, because J(L)=L. Gauss's content lemma gives
coefficient ideal A_ℓ⁴. A stronger identity specific to this complete
rotation orbit, derived by the parent and independently checked, is

    J_f=span_(O_F) f_ℓ(L)=A_ℓ⁴.

This is not an assertion about four unrelated linear factors. Write
βL at the dyadic prime as P_E^(4q+r), 0≤r<4. The element

    g₀=1+w^(-1)(ζ+ζ²+ζ³)
      =(ζ/w)(w−1)/(ζ−1)

has E-valuation 3 and Tr_(E/F)(g₀ζʲ)=4 for every j=0,…,3.
Thus π_F^q g₀ belongs to βL locally and simultaneously attains every
trace-image minimum. At odd primes the residue size exceeds 4, so four
proper residue hyperplanes cannot cover the local source. Hence value
and coefficient content agree everywhere. Local/global approximation
proves the ideal identity for fractional and nonfree sources as well.
The regime is h=4≤conductor(F)=n/2; no claim beyond that regime is
being used without the corresponding small-prime corrections.

Only A_ℓ needs an explicit HNF. Record J_f as the exact factored ideal
A_ℓ⁴, with Norm(J_f)=Norm(A_ℓ)⁴. Two ideal squarings could supply an
expanded J_f basis, but are unnecessary for the gate. Check full image
inclusion/index and every denominator. No principal generator, local
basis, q-ordering grid, Γ compressor, residue scan or factorization is
needed for this individual ray. Ordinary polynomial source CRT gives
its exact Gaussian norm-ray divisor Norm_(F/Q(i))(J_f). Nonzero
f(v)∈J_f has Norm_(F/Q)(f(v))/Norm_(F/Q)(J_f)≥1.

For n=32, each A-image HNF has 32 generators in ordinary dimension 8;
there are at most 36 offers before deduplication. Optional ideal
squaring has at most 64 input products. Charge every image, norm,
exact sign, rejected direction and denominator/output height. These
are size bounds, not measured runtime or performance promises.

The complete JOINT quartic bank remains available as a distinct
extension using the [Γ supplier](../DIVIDED_POWER_Q_ORDERING_VALUE_ACQUISITION.md)
and [q-ordering theorem](../Q_ORDERING_JOINT_E_VALUE_MODULES.md): its layers
have F dimensions 1,4,10,20,35 (ordinary ranks up to 280 here),
128 nonconstant original-generator updates, and up to 560 input rows in
a degree-four update. A four-word dyadic local basis supplies 70
lower-simplex actual evaluations. Its identity is V=S+π³C: sandwich
exponent 3, or precision 4 for a modular inverse image. That extension acquires
arbitrary coefficient mixtures; the cheaper scalar supplier above only
acquires each offered factored ray's complete value ideal. It must not
be described as the full joint coefficient module.

## First Fock diagnostic and optional compact powers

Write ℓ_j=ℓTʲ and C_jk=ℓ_j H^(−T) conjugate(ℓ_k)ᵀ. The first local
Fock norm is permanent(C)/24: only 24 permutation products. This is
an independent diagnostic of the sharp oracle, not the acceptance path.
The [repeated-factor kernel](../COMPACT_TENSOR_GRAM_AND_COMPOSITION.md)
also gives

    κ_s=(s!)⁴/(4s)! · [Z₀ˢZ₁ˢZ₂ˢZ₃ˢ]
                     ∏j (Σk C_jk Z_k)ˢ.

Truncation has at most (s+1)⁴ states and O(s(s+1)⁴) field transitions
up to a fixed factor; numerator/denominator bits and all cancellations
are charged. J_(f^s)=J_f^s, so its norm score would be
Norm_(F⁺/Q)(κ_s) B^(4ms)/Norm_(F/Q)(J_f)^s. The canonical diagnostic
is κ_s=(s!)⁴/(4s)!. No powers are needed for the now-available sharp
oracle, and no power schedule or candidate evaluation is proposed here.

## Saturated rank-three readout and its limit

This uses the existing [conductor-subspace readout](../../../EXPANDED_CONDUCTOR_SUBLINES.md)
with the actual higher-rank child and original lattice retained.
A passing product covers the source by the four F-hyperplanes
ker(ℓTʲ). Acquire a rational F-kernel basis for ℓ, convert it to an
original-coordinate rational matrix M of size n×3d, and take the full
integer intersection. If W stores a basis of the integer ROW lattice of
D M as its COLUMNS, the
parameter basis is D W^(−T); do not add integral-parameter constraints.
Verify the resulting B₀ is integral and primitive by Smith invariants.
The other children are J^(−j)B₀, with exact integer inverse and metric
isometry checks. J⁴ supplies their F-action. Only one representative
needs further work, although every child belongs in the cover record.

This representative has F-rank THREE (ordinary rank 24 here). The
existing unary child wrappers cannot be used unchanged: in particular,
their full-determinant floor is invalid for this child. Valid inexpensive
bounds include the energy grid, integer-support Gershgorin bound, and
the [all-rank d-th determinantal-divisor floor](../INCREMENTAL_ENERGY_AND_ORBIT_CERTIFICATES.md).
A passing parent relation alone does not solve the rank-three child.
Further cuts or a separately priced exact fallback may return UNKNOWN;
no unary theta/PIP oracle, shortest basis or QP child solver is assumed.

## Existing code, missing work and future controls

Reusable reviewed interfaces are the rational chart/saturation arithmetic
in [exact.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-native-sharp-gate/exact.py), field arithmetic,
the [compact kernel DP](../../../../code/research-audits/global-unconditional-audit-2026-12-06/compact-tensor-certificates/verifier.py), and
the source-only exact-sign certificates in the withdrawn native design.
The existing two-coordinate metric/child wrappers require generalization;
copying their unary bound would be unsound. The scalar supplier needs
the reviewed rotation-orbit ideal identity and full linear-image HNF/index
certificates. No executable general Γ/q-ordering supplier was found
in the inspected practical sources. The optional joint Γ extension also
needs a new rank-deficient image compressor: the existing `lattice`
helper asserts full rank. The compact kernel verifier currently takes
rational real pairings; its DP must be adapted to F-valued Hermitian
pairings, not called unchanged.

Before implementation, fix the dictionary and operation/bit/wall caps,
complete the sharp-oracle/value-ideal proof bindings, and independently review
the scalar image supplier, four-way signs and rank-three
readout. Appropriate separate controls are: canonical G=I₈ with the
displayed exact score; an integral unimodular presentation whose first
cyclic word is 1+2ζ (a fractional chart of index 257); and a rank-three
ordinary Gram diag(I₂,100I₂,100I₂), whose energy-1 basis word rejects an
incorrect full-determinant lower bound. On the two degree-eight source
controls, an independent original-Z Newton simplex has 494 nonzero
nodes and can verify each offered ray's complete value ideal directly. None of
these controls or the degree-32 dictionary has been constructed or run.

Any future finite test must retain all offered/deduplicated covectors,
refused or incomplete signs, complete module/ideal certificates, child
outcomes, startup cost and inherited provenance. The present operation
offers a new coupled geometric family with complete arithmetic
normalization; it supplies neither a uniform successful selector nor
the unresolved global QP quantum SVP theorem.
