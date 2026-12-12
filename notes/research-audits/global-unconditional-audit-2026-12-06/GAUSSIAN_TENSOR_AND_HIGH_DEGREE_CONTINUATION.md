# Exact tensor composition and compact high-degree profile acquisition

This follows the [all-rank norm continuation](ALL_RANK_TENSOR_ARITHMETIC_CONTINUATION.md).
The previous turn made concrete progress: new proofs, implementations and
independent checks changed the authoritative repository state. The global,
unconditional quasipolynomial exact-SVP objective remains active and incomplete.

## A successful tensor composition rule

The root proposed, and both mathematical agents independently verified,

    mu(A tensor_Z[i] L)=mu(A)*mu(L)

for every positive binary Gaussian Hermitian lattice A and every positive
Gaussian Hermitian lattice L. A shortest simple tensor always exists. The
inequality allows other shortest tensors of rank two, so the stronger claim
that every minimum is decomposable is deliberately absent.

The [proof and search readout](GAUSSIAN_BINARY_MINIMUM_MULTIPLICATIVITY.md)
use the exact binary Hermite bound and trace/determinant AM–GM. The binary
bound itself has an elementary reduction proof: extend a shortest primitive
Gaussian vector to a basis and reduce the second vector; its two real cross
coordinates lie in the nearest Gaussian square. This gives mu(A)^2<=2det(A).
Applying that bound to the tensor's rank-two covariance proves the result.

Consequently, every graph y=(aI+bJ)x+Qz over an integral G-isometry J²=-I
has minimum equal to a binary Gaussian factor minimum times the original
base minimum. The factor is acquired in polynomial written bits. This is an
exact reduction for arbitrary base rank and metric, with forward and reverse
witness recovery. It does not supply the arbitrary base minimum.

The [independent audit](GAUSSIAN_TENSOR_AND_CORRELATION_AUDIT.md) checks the
factor algorithm: nearest-Gaussian size reduction, delta=3/4 swaps, and a
terminal Schur bound leave at most 52 exact candidates. Each swap reduces
the first norm by a factor below 3/4; rational denominator and coefficient
bounds make both iteration count and bit growth polynomial. Input-only
Gaussian basis recovery removes the need to supply a marked four-dimensional
input's provenance chart.

The [frozen binary implementation](gaussian-binary-reduction/README.md)
completed all 12 valid full cases, rejected two invalid inputs, and retained
a valid incumbent without an optimum claim in the zero-work control. The
15-case run took 1.185 seconds including independent verification. The
unscreened 1024-bit graph used 321 swaps and 16 final candidates. Independent
checks cover reduction/recovery transcripts, exact Schur and candidate
certificates, 1,341 small reference points, and four rejected corruptions.

A [source-checked extension](GAUSSIAN_HIGHER_RANK_MULTIPLICATIVITY.md)
establishes the same value identity for every Gaussian factor of complex rank
at most four. It uses the established tensor-rank determinant estimate and
classical Hermite bounds, and prices exact fixed-dimensional factor solving.
Only the binary optimizer has the specialized implementation and measured
panel above. Repeated small factors compose when an integral metric/module
isometry is actually acquired and checked; writing the final vector and
applying that map remain charged. An explicit binary shortest tensor that
does not split and a rank-12 failure bound the interpretation of this rule.

## Composition on the nonprincipal-source degree-32 base

The [new composition panel](gaussian-tensor-composition/README.md) reuses two
previously checked minima: three for the archived degree-32 canonical ideal,
and eighteen for the Gaussian graph h=1+4i,Q16. It constructs and certifies
minimum 54 in dimension 64, both in its natural basis and after a dense
GL64(Z) change. Direct physical embedding, marking, graph membership and
original-basis witness checks pass. The exact Smith/orbit floor is only two.

An initial run failed before geometry because the archive's source-hash map
was compared to a string. The original source and failure remain frozen.
A separately frozen schema correction passed in 0.291 seconds; both attempts
cost 0.634 seconds, and a separate Smith/hash check took 0.099 seconds. Neither
attempt reran a base or factor minimum search. The archived certifications
and their discovery costs remain explicit dependencies of the composition.

## Extending integer-profile acquisition to high degree

The existing [integral-profile method](../../INTEGRAL_PROFILE_FACES.md)
already prices convex integer feasibility in a small number of quadratic
observables. The peer's [compact high-degree extension](COMPACT_HIGH_DEGREE_PROFILE_ACQUISITION.md)
uses the same established integer-optimization theorem after an explicit
tensor-Gram compression. Its polynomials have Grams

    A_i=a_i H_K+C R_i C^T,

where H_K represents a positive quadratic form to power K and the dual
column Gram C^T H_K^-1 C is acquired by the norm/product kernel algorithms.
The full symmetric space is never constructed. Rank factorization of that
small Gram gives an exact small PSD test for every dual pencil, including
rank deficiency and the orthogonal complement.

The positive reference makes the image cone closed. Add the original energy
and constant through t^K and x_j*t^(K-1) columns; exact evaluation and
differentiation price their mixed kernels. A safe affine lattice of integral
profiles follows from proved divisors and congruences. For shifts Qv_j, the
inter-observable norm congruences hold globally, without enumerating the
unknown vector modulo Q. Polynomially many columns are allowed while only
polylogarithmically many integer observables are jointly optimized.

This supplies quasipolynomial acquisition of profiles, exclusions and compact
polynomial boundary relations in the declared family. It keeps separate the
exact cone of relaxed PSD lifts and the polynomial values of actual lattice
vectors. The exact high-degree value lattice is not presumed cheaply known.
Successful shift/observable selection and decoding a general polynomial
boundary remain separate obligations. No numerical implementation of the
convex integer-profile procedure is claimed.

There is now a structured case with exact linear readout. Over a lower CM
subfield E, choose a written bank of nonzero integral E-linear maps D_i and
form the product W of the real-field norms of h_E(D_i x,D_i x). On rational
words W vanishes exactly on the **union** of the known proper kernels. Its
tensor kernel is acquired by a local contraction in twice the E-module rank,
followed by a field norm. The numerical degree and all written factors are
charged; no full symmetric-power matrix is constructed.

If K is the degree of W and kappa its acquired squared dual norm, the exact
test kappa*B^K<1 certifies coverage of every integral word with energy at most
B. The richer integer-profile test may also exclude W>=1. Exact integer
kernel and HNF operations then acquire the actual lattice children. This
prices both verification and readout for a written bank, including
conductor-halving children when its kernels are lines over the half field.
Uniform selection of a small successful bank is still unproved. A zero map
is disallowed because it would give a vacuous whole-space child.

## Tensoring a low-degree correction strengthens the acquired test

The next [boundary and Gram-correction exchange](POSITIVE_REFERENCE_BOUNDARY_READOUT.md)
gives two additional operations. For the original tensor reference, a
supporting pencil with positive reference coefficient cannot vanish at a
nonzero real word when all column top parts are invariant under a quarter
turn. The proof uses the pure-power Riesz kernel and invariance. A priced
query can prefer this support and discard its entire profile group, even
when that group contains spurious integer profiles. Zero reference
coefficient is still a separate readout problem.

For Hermitian norm columns the continuous circle gives a compact correction.
For an isometric complex structure T and even degree K, the kernel

    ((x^T G y)^2+(x^T G T y)^2)^(K/2)

is a tensor power of a positive degree-two kernel, and its diagonal is
q(x)^K. Its dual Gram on invariant columns is c_K times the canonical one,
where c_K=binomial(K,K/2)/2^K. This explicitly retains the gain from tensoring
and identifying the variables; the factor is not 2^(-K/2).

For shifted columns, replacing the top homogeneous block updates the acquired
column Gram by subtracting (1-c_K) times its top-part Gram. The active
reference dimension is known in binary, so the compressed PSD and integer
profile procedures remain priced. This enlarges the available certificates
without allocating the symmetric-power matrix. It improves the homogeneous
bank test to c_K*kappa*B^K<1. The positive-reference emptiness argument uses
the original Gram and is not silently transferred to the corrected one.

The audit also checks a stronger update for shifted norm products. At total
degree K=2m, their holomorphic and antiholomorphic degrees are each at most
m. In each x-degree sector, retain just those permitted charges and
renormalize its positive projector. Existing t-degree kernel coefficients
give the corrected small Gram exactly. The active dimension is
binomial(d/2+m,m)^2, again represented only in binary. This sector-weighted
augmented correction is distinct from simply powering the augmented
degree-two kernel; their charge weights need not agree.

For common norm top parts P0^s, a separate proof recovers rational boundary
exclusion after either correction when d>=4: the corrected top Riesz kernel
vanishes on a rational complex hyperplane, whereas P0 is positive on every
nonzero rational word. This does not cover varying-map banks or dimension
two. The general corrected-boundary readout and successful bank selection
therefore remain explicit research obligations.

There is now an [exact norm-factor recognition branch](NORM_FACTOR_BOUNDARY_RECOGNITION.md)
for some zero-reference equations. It descends acquired algebraic
coefficients into rational equations, charging the field degree and height.
A small reduced coefficient-density matrix detects when a designated
norm-product relation is itself one field norm; an exact residual norm
verifies the recovered identity. Semidefinite Hermitian coefficients then
give a linear kernel, or in lower-field rank two a binary polynomial gcd
acquires finitely many field lines. No full embedding tensor is expanded.
This tests an acquired basis of relations; it does not search every linear
combination for a favorable factor or guarantee recognition succeeds.

The [frozen circle-Gram algebra control](circle-invariant-gram-control/README.md)
checks a concrete tensoring gain in two written bases. With
G=diag(1,1,4,4), normalized map norm P=x3^2+x4^2 and energy cap three,
the inherited degree-two test is 9/8 and fails. Recomputing the degree-four
kernel for P^2 gives 27/32 and passes; simply squaring the old dual norm
would give 81/64 and still fail. The circle-corrected tests are 9/16 and
81/256. Independent real-tensor and complex-feature constructions verify
the exact Grams, singular solves, divisor, transport and all 1,038 reference
box points, with three corruptions rejected. The single frozen algebra run
took 1.962 seconds; it is not a solver timing comparison. The elementary
inequality q>=4P already proves this particular cover. The control validates
the tensor and Gram operations, not hard-instance coverage or a general
separation between degree-two and degree-four SOS.

## What the Socratic challenges ruled in and out

The root asked whether preserving four Gaussian energy/correlation variables
could remove the numerical-energy loop. The agents found that the existing
convex integer theorem already prices this relaxation, but also exhibited a
concrete loss of lattice information: metrics diag(aI2,(a+1)I2) have the same
generated four-coordinate profile lattice while their minima grow with a.
The exact tensor composition rule retains the base minimum instead of losing it.

The root then asked whether the input-tensor identity survives the next
cyclotomic field. The peer gave an exact counterexample: the two quartic
metrics 3+sqrt2 and 3-sqrt2 each have minimum three, while their balanced
tensor has constant metric seven and minimum seven. This limits that input
identity. It places no limitation on tensoring SOS certificates or using
shared-variable high-degree arithmetic on the original lattice.

The constructive response is the compact profile operation above. Its
unresolved question is whether a uniformly affordable observable bank can
exclude every false minimum threshold or yield a useful decodable boundary.
Neither a low-degree obstruction nor the dimension of the expanded tensor
space answers that question. No conditional coverage premise is counted as
completion of the unrestricted objective.
