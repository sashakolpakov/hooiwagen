# Exact acquisition in a sparse tensor dictionary

Small subsets and tensor products give a completely priced search model.
This note separates its unconditional acquisition algorithm from the
unproved assertion that every lattice input has a successful certificate
in that model. No tensor monomial array or frozen experiment is used.

## Dictionary and exact contraction

Let E contain Q(i), [E:Q(i)]=m, and let the input have E-rank R and positive
invariant metric q. Supply p input-derived E-linear forms and verified
Gaussian-integer-valued normalized relative norms

    P_i(x)=Norm_(E/Q(i))(ell_i(x))/g_i.

All chart denominators and nonzero Gaussian-rational g_i are written.
The [projective value-ideal normalization](PROJECTIVE_NORM_RANSAC_AUDIT.md)
can acquire a fully primitive g_i for each individual norm ray.

For each k=1,...,s SEPARATELY, enumerate k-fold products P_alpha of these
columns. There are at most P_k=p^k, or fewer after identifying repeated
multisets. All have degree km. Unequal degrees are not mixed under one
homogeneous reference; that requires a separately priced shared-t lift.

The [holomorphic mixed-product contraction](HOLOMORPHIC_MIXED_PRODUCT_CAPTURE.md)
acquires an exact Hermitian Gram Gamma_k satisfying

    |sum_alpha c_alpha P_alpha(x)|^2
       <= (c^T Gamma_k conjugate(c)) q(x)^(km).       (1)

Its local degree-k contraction costs (k+1)^O(R) arithmetic per pair, with
field operations and coefficient heights charged. Explicit factor lists
also allow a 2^k permanent algorithm. This Gram is the exact inner product
for the declared product reference; its nullspace is precisely the space
of physical polynomial identities. An arbitrary upper-bound matrix does
not automatically have this identity-kernel property.

## Complete support search without coefficient guessing

Fix a support I of at most t stage-k columns. Use their WRITTEN
Gaussian-integer span, not an assumed full integer-valued saturation.
Realify its Gram. Exact rational nullspace and integer kernel/HNF operations
quotient the primitive identity lattice, giving a positive rational Gram
in dimension d<=2t and integer lifts back to the supplied columns. No
physical monomial expansion is needed for this quotient.

Apply exact rational LLL and enumerate through the first reduced basis
vector. For delta=3/4 the squared Gram--Schmidt lengths satisfy

    ||b_i^*||^2 >= 2^(-(i-1)) ||b_1||^2.

Each coordinate interval through ||b_1||^2 has length at most
2*2^((i-1)/2), so enumeration takes 2^O(d^2) nodes. All LLL, interval,
lift and comparison arithmetic is polynomial in the written bit size.
This yields exact SVP in the coefficient lattice with no numerical-height
exponent. It finds one passing coefficient vector if one exists; it need
not enumerate every passing vector.

This support search can be closed under already proved zero equations.
Keep the original image lattice fixed, quotient its acquired primitive
zero sublattice by the exact Schur metric, and repeat exact coefficient
SVP. Every strict success adds a new independent zero direction. Gaussian
relations are added with their i-multiples, using the paired primitive
real rounds of the relative-norm note. At most 2t real rank increases are
possible. The [zero-lock height argument](ZERO_LOCK_POLYNOMIAL_LATTICE_ACQUISITION.md#repeated-quotient-lll-with-a-uniform-height-bound)
keeps all lifts polynomial in the original support Gram height and the
threshold bit length: primitive lifts are size-reduced against the fixed
original zero basis, so their original squared norms are bounded by
(1+j/4) times the threshold after j real rounds. Recompute quotients from
these bounded rows. Replacing quotient LLL by the exact small-dimensional
SVP above preserves this bound and adds only a 2t round factor.

When this closure stops without a strict quotient vector, it contains
the span of EVERY original support vector that passed the strict test:
projection can only decrease its norm, so a still-independent such vector
would have prevented termination. Closure can also find additional zeros
that failed the original unconditioned test. This is a theorem about the
fixed support model, not a guarantee of useful global readout.

If the minimum nonzero squared polynomial norm kappa satisfies

    kappa B^(km)<1,                                  (2)

Gaussian integrality and (1) prove that the lifted nonidentity polynomial
vanishes on EVERY through-B word. Conversely, if any written combination
on this support passes, exact SVP finds one. Thus unknown Gaussian-integer
coefficients are acquired rather than sampled from a box.

Enumerating all supports of size at most t at every degree stage costs

    (p+1)^O(st) * 2^O(t^2) * (s+1)^O(R),              (3)

times a fixed polynomial in conductor degree, written heights and output
sizes. Full Gram acquisition costs at most (p+1)^(2s) kernel calls and fits
the same adjusted bound. For quasipolynomial p and polylogarithmic s,t,R
in n this is quasipolynomial in n, polynomial in written height. Numerical
k and written factors are charged. Failure of all supports means UNKNOWN
for the lattice threshold, not that the lattice ball is empty.

Full Int(V) saturation may be added only when separately priced. For
quadratic physical polynomials, [complete evaluation saturation](INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md)
uses O(d_input^2) evaluations. In degree km a general complete Newton set
has binomial(d_input+km,km) points, which need not be quasipolynomial.
The Gram quotient does not perform that saturation. Proved trace, content
and value-ideal divisions can instead supply extra integral columns.

One particularly strong optional normalization IS now fully priced for
every supplied product: [mixed-product value-ideal normalization](MIXED_PRODUCT_VALUE_IDEAL_NORMALIZATION.md)
computes its exact Gaussian gcd of lattice values in
exp(O(kR))*poly(n,k,written height), even on nonfree modules. Normalize
each product by this acquired generator before forming its support lattice.
The resulting stronger processor adds at most an exp(O(sR)) factor to
the coarse bound (3), still quasipolynomial in the stated regime. This
fully saturates each product RAY, not arbitrary linear combinations of
different product columns.

Polylogarithmic total factor count is sufficient, not necessary. The
[distinct-factor weighted catalog](WEIGHTED_DISTINCT_FACTOR_VALUE_NORMALIZATION.md)
allows polynomial or quasipolynomial total multiplicity on a polylogarithmic
number of distinct factors. Its value-normalization search depends on the
distinct count, with explicit output degree still charged. The
[holomorphic power theorem](HOLOMORPHIC_TENSOR_POWER_AMPLIFICATION.md)
then gives a quantitative acquisition guarantee whenever a written sparse
mixture has a proved pointwise margin: same-variable powers approach that
sharp bound with a controlled product-sphere dimension loss.

## Sparse RANSAC and norm-preserving screening

At stage k, a uniform t-element subset of the P_k-column bank contains any
fixed successful support of size a<=t with probability

    binomial(P_k-a,t-a)/binomial(P_k,t)
       >= 1/binomial(P_k,t).

Conditionally on existence of a successful support, the inverse success
mass is quasipolynomial under (3); every rejected support has bounded
exact-search cost. Deterministic enumeration removes random failure.
The existence premise remains explicit.

The union of all t-column feature spans admits a simultaneous
Johnson--Lindenstrauss screen of dimension

    O(epsilon^-2 [t log(e P_k/t)+log(1/delta)]).       (4)

For the elementary proof, factor the realified Gram as F^T F, sketch
with independent Gaussian rows, and apply chi-square concentration to a
constant-radius net of each support's unit sphere. There are at most
binomial(P_k,t) supports and 9^(2t) net points per complex t-dimensional
span. The union bound and net extension preserve ALL sparse coefficient
combinations, rather than only finitely many proposed columns.

For a fully acquired rational Gram, exact nullspace/LDL and certified
approximations to square-root factors suffice. Nonzero eigenvalue bounds
require polynomially many precision bits in Gram size and height; reserve
epsilon/2 for rounding. Random-map generation and its confidence must also
be charged: Gaussian sketches need finite-precision sampling, or rational
Rademacher sketches may use the corresponding quadratic-form concentration
bound. Exact rational kernels always validate (2). Sketch coordinates are
never promoted to integer-valued polynomial columns.

In the declared quasipolynomial-bank regime, the dense Gram is already
affordable. Thus screening is not the reason for the acquisition bound
(3). A larger implicit family needs a separately proved tensor-sketch cost.

There is a useful exact tensor interface for that extension. The stage-k
relative product Gram is a tensor product across m relative complex
embeddings. Each leaf is ALREADY in Sym^k(C^R), of dimension
binomial(R+k-1,k), at most (k+1)^O(R). Local contraction or monomial expansion
acquires these features. A recursive sketch should act on these m leaves;
unsymmetrized scalar factors instead preserve an inherited norm which can
be weaker than (1). This retains beneficial same-variable contraction
without expanding the full tensor. Shared-t physical-identity quotient
corrections require a separate operation.

The [recursive tensor-JL construction](SPARSE_RECURSIVE_TENSOR_JL.md)
prices that tree using rational independent sign maps and all-support
nets. Its exact-norm validation and local-feature precision requirements
remain in force when used as a screen here.

## Products, tensor entries, and sparse polynomial rigidity

A product polynomial vanishes when ANY factor vanishes. Its zero set is
a union, as used by norm-product kernel-bank readout. A tensor feature
array with one zero entry generally does not vanish. Even a correct factor
on the unknown minimum line need not make (2) pass after multiplication:
the other factors' norms and arithmetic normalizations remain relevant.

After deterministic isolation to one E-line there is genuine sparsity in
the TRUE relative-norm relation space. For its coefficient columns A_j,

    A_j(u v)=Norm_(E/Q(i))(u) A_j(v).

Choose a nonzero A_a(v). The true relation hyperplane has a generating set
of at most m two-sparse relations

    A_a(v) A_j - A_j(v) A_a,

with Gaussian-integer coefficients after clearing denominators. Zero
evaluation coordinates give one-sparse relations. Sparse TRUE equations
therefore exist independently of unknown line height. Their coefficient
ratios and their certificate norms are still acquisition issues: they need
not satisfy (2). Exact support SVP removes coefficient guessing only when
a strict certificate exists in the declared integer lattice.

Finite polynomial rigidity does not force sparse POSITIVE aggregation in
an arbitrary original dictionary: the [PSD conditioning example](RANSAC_PSD_FACE_CONDITIONING.md)
has one projective zero but requires every original matrix for a positive
combination. An input-derived dense aggregate compresses it to one column.
This is a scoped caution, not an obstruction to adaptive dictionary closure.

The remaining global implication is that a uniformly priced input
dictionary and closure acquire a validated cover or exclusion at
quasipolynomial degree and support size on every input and threshold.
Sparse true relations and this exact processor do not prove that
implication, particularly below the actual minimum.

The proof auditor independently checked the integer-image quotient,
LLL enumeration bound, degree separation and sparse-net screening scope.
No frozen experiment was changed or rerun.
