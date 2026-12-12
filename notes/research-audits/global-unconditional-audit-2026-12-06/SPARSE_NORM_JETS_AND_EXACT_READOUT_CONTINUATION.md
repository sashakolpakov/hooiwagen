# Sparse norm coefficients, coefficient acquisition, and minimum 44

The remaining finite benchmark now has certified minimum squared length
44, completing the eight-case composed portfolio. New mathematical
results give uniform sparse residue acquisition after specified trace
divisions and randomized acquisition of the full physical coefficient
module. The unrestricted quasipolynomial exact-SVP goal remains open.
Neither the finite enumeration nor these bank operations count as the
requested global theorem.

The [second-layer successor](SPARSE_NORM_JET_SECOND_LAYER_CONTINUATION.md)
now handles polynomial tensor parameters and one additional NEW joint
division for this declared bank. Its degree bound is
2R+v(log_2(e)+1) on the enlarged 2eR-bit cube. The original first-layer
claims and chronology below remain intact; arbitrary iteration stays open.

## Sparse supports after trace division and tensor multiplicity

The [norm-coefficient theorem](TRACE_NORMALIZED_NORM_JET_RESIDUES.md)
strengthens the user's sparse-subset proposal. Put A=Z_2[i], rho=1-i,
B=Z_2[zeta_(4e)], and tau=Tr/e. For integral affine B-linear forms
x_i,y_i on one rank-R input, define

    product_i Norm(x_i+T y_i)^(s_i) = sum_h B_h T^h,
    g=gcd_i(s_i),  d_h=eg/gcd(eg,h),  Phi_h=B_h/d_h.

The trace derivative proves each Phi_h coefficient-integral. These are
specified trace divisions, not assumed full primitive-value normalization.
Their residues are explicit functions of ordinary input residue bits
multiplied by terms tau(x_i^(e-r)y_i^r), for 0<r<e. In
B/rho B=F_2[pi]/(pi^e), Frobenius powers are linear, so each trace term
has Boolean degree at most log_2(e)+1. All coefficient functions share
the SAME R ordinary residue bits. Products of at most v such coefficients
therefore have Boolean degree at most

    d = R + v(log_2(e)+1).

The combined residue-map rank may replace R. Distinct-factor counts and
binary multiplicities affect evaluation work, not this support exponent.
Lucas parity and Kummer valuations evaluate the formulas without printing
huge binomial coefficients.

For P columns, evaluate only eR-bit inputs of support at most d. Boolean
differences prove that their row span is the ENTIRE first value module,
with cost P(1+eR)^O(d) times polynomial factor-evaluation and bit work.
This is QP for polylogarithmic R,v and quasipolynomial explicit bank/factor
sizes. The first-layer operation itself permits arbitrary binary weights.
Full rational coefficients, geometric kernels and other downstream outputs
retain their numerical-degree and written-bit costs.

There is also a proved sampling guarantee. Every nonzero residue
combination has mass at least 2^(-d) under uniform physical input bits.
Thus O(2^d(P+log(1/epsilon))) samples span the full first value module
with failure probability at most epsilon. Exact low-support evaluation
can certify the congruences. This supplies a uniform sampling-mass proof
for the declared family, without assuming favorable RANSAC indices.
For one powered binary norm the degree bound is log_2(e)+3, independent
of multiplicity, giving mass at least 1/(8e).

Root and auditor checked the mixed derivative, endpoint division,
nonunit cases and shared-input bound. The
[independent audit](TRACE_NORM_JET_INDEPENDENT_AUDIT.md) records them.
Further arbitrary divisions are outside this theorem: an acquired
first-layer identity may require another division whose compact
representation has not yet been proved.

## Full physical coefficient acquisition without tensor expansion

The [extension-evaluation construction](RANDOMIZED_PHYSICAL_COEFFICIENT_MODULES.md)
acquires the actual coefficient module, including its dyadic discrepancy.
After ideal-weighted normalization, h independent columns have a known
bound rho^b A^h subset C subset A^h and physical degree at most D.
Use an auxiliary unramified extension of residue size 2D<=Q<4D and

    m=h+ceil(log_2(1/delta))

independent extension-valued samples of every formal physical variable.
Evaluate the circuits at precision b+1, extract base-ring component rows,
and adjoin rho^(b+1)A^h. The returned module S ALWAYS satisfies S subset C.
In a proof-only basis of C, every nonzero residue dual test is a nonzero
degree-D polynomial. The fixed-annihilator union bound gives

    Pr[S != C] <= (2^h-1)(D/Q)^m <= delta.

Nakayama converts residue spanning to equality of modules. A deterministic
search constructs the small auxiliary extension in polynomial numerical D
time. All sampling, circuit evaluation, precision, normal forms and heights
are charged. Gaussian component extraction and the full odd localizations
give the complete GLOBAL coefficient module on the same success event.
No expanded monomial tensor or large determinant factorization is used.

For conjugate features, conjugate the written coefficients while FIXING
the formal integer variables. Conjugating auxiliary sample values instead
would evaluate a different polynomial.

This is Monte Carlo normalization. On failure S can be too small and its
dual too large, permitting invalid divisions. Delta must be charged in
downstream bounded-error claims; an exact artifact needs a separate
upper-inclusion proof. The samples recover coefficients, not divisibility
on actual lattice words, which can remain after coefficient saturation.

## Affine unit observables: a scalar repair and a joint boundary

The [affine-unit note](AFFINE_UNIT_NORM_ACTION_SCOPE.md) shows why the
unit-order algorithm cannot simply close an ordinary small linear space
of affine observables. The multiplicative translates of N(1+u) already
span 2^e independent embedding characters. This limits that EXPLICIT
linear representation, not implicit tensors or compact projected methods.

A single affine observable is completely handled. Since Lambda*=1+J_1,
its value a+ell(u) ranges exactly over c+I, with I=ell(J_1) acquired as
an ideal. Its norm image is a scaled H or a scaled principal-unit norm
group, according to the valuation of c. The earlier scalar coset/Newton
method supplies all corrections. Several affine observables still need
their joint image. Indeed x=(u-1)/pi reduces general linear norm banks
to joint affine observables on (B*)^R, with known scaling. This is a
substantive remaining problem, not a missing scalar-image formula.

## The finite benchmark is exact

The [original-Gram fallback](coupled-exact-gram-fallback/README.md) was
sealed once and run once after root, practical and auditor source reviews.
It reused the verified basis, with no LLL rerun or historical solver call.
Fresh rational square completion supplied complete integer search intervals.

At node 17,659 it found an original-coordinate word of energy 44, then
exhausted the strict ball through 43. Independent reconstruction checked
every node, chronological incumbent change, original word and unimodular
transport. Therefore

    minimum squared length = 44.

The counts are 790,092 nodes, 790,091 offers, 178,524 empty intervals,
three used-cost rejections and two leaves: the origin and one strict
improvement. There were 2,370,276 digest events. The digest checks order;
independent exhaustive replay supplies coverage. Three corruptions were
rejected. Full exhaustion proved the lower bound; the inherited lower-34
shortcut was not used. No complete shortest shell was enumerated after
the incumbent dropped.

The outer wrapper took 35.231071833 seconds, including preparation,
search and checking; the separate seal took 0.046478333 seconds.
Producer and checker process times were 19.251349333 and 15.493976250
seconds. These are nested measurements. All seven readout stages and
seals total 85.998320873 seconds, or 86.061267457 with precise original
metric preparation. The alternative containing-worker envelope is
89.855263748 seconds; these envelopes must not be added together.

The [postreview](coupled-exact-gram-fallback/INDEPENDENT_REVIEW.md)
checked 34 sealed hashes, 12 initial and 17 final inventory entries,
and the original energy-44 witness without another search or checker.
The final inventory is 91,312 bytes, with no pending/orphan files.
No cap, timeout, failure or retry occurred. Partial/failure branches
were reviewed but not exercised. Earlier UNKNOWN records remain frozen.

This completes the finite eight-case portfolio by composition of its
separately measured runs. It is not a cold portfolio replay, a universal
performance bound or a quantum execution. The fallback has exponential
worst-case complexity.

The separate [eight-case binding audit](EIGHT_CASE_PORTFOLIO.md) now
identifies each original input and its exact certificate. Its
[saved report](../../../code/research-audits/global-unconditional-audit-2026-12-06/eight_case_portfolio_bindings.json) verifies the minima
6, 2, 6, 44, 2, 3, 3, 3, exact original G/J/ID equality, independent
result bindings, 141 frozen hash entries, and ten original-Gram witnesses.
It reads recorded results without executing any historical solver or
checker. The root read the complete new binding source and scope report.

The root's [read-only artifact verification](../../../code/research-audits/global-unconditional-audit-2026-12-06/norm_jet_exact_verification.json)
also passed: 34 frozen hashes, eight Python syntax trees, both inventories,
the saved complete-search counts, direct energy and basis transport, and
202 local links. Its contextual eight-case field was not itself an
eight-case proof; the separate binding report above supplies that check.
An [initial verifier failure](../../../code/research-audits/global-unconditional-audit-2026-12-06/norm_jet_exact_verification_initial_failure.json)
is preserved: the new audit script initially treated written Gram strings
as integers. After correcting that conversion, only this new read-only
audit was rerun. No frozen producer or independent checker was rerun.
Document hashes are snapshots taken before these final report links.

## Socratic result and the next precise obligation

**Root:** Can auxiliary evaluation acquire coefficients without tensor
expansion, and can trace normalization retain small supports after powers?

**Auditor:** The first operation is valid with an explicit Monte Carlo
budget. It does not replace physical value tests.

**Peer:** Normalized coefficients reduce to traces of powers; mixed
weights retain one trace term times ordinary residue functions. Shared
input bits are charged once across a product.

**Root and auditor:** The identities and exact support test check.
The specified trace divisions are covered; arbitrary new joint divisions
cannot silently reuse the same theorem.

Within this route, the next acquisition lemma must process a relation
sum_i a_i Phi_i that vanishes modulo rho, then represent or acquire
(sum_i a_i Phi_i)/rho at its next layer within the same QP budget.
The general Boolean algorithm charges growing precision in its support
exponent. The new formulas remove multiplicity for their known divisions
but do not prove closure under every new kernel combination and division.

Even complete value saturation of a supplied bank leaves the GLOBAL
coverage requirement: for every input and relevant cap, an input-acquired
bank of affordable degree/support must force exclusion or a fully priced
locus containing the required surviving minimum. Isolation and rigidity
do not themselves bound this certificate strength. Neither the new bank
operations nor the complete finite portfolio prove the global algorithm.
