# Acquiring relations from the lattice input

The [preceding selector](SLOPE_FAMILY_SELECTION_CONTINUATION.md) searches a
whole algebraic family inside a supplied rational relation space. This
continuation addresses acquisition of that space. It combines a stronger
product reference with integer-polynomial lattice reduction and exact
conditioning. These are unconditional operations; no uniform success
theorem for unrestricted exact SVP follows.

## What an aggregate does and does not acquire

The root and peer first challenged whether a single squared-distance
aggregate could recover all the invariant features hidden by positional
isolation. For acquired centers c_i, the equality

    sum_i (W_i-c_i)^2=0

does retain every equation W_i=c_i at once. It does not acquire the
centers. An integer mean also does not force zero variance: the genuine
integer-valued distribution W=c-1,c+1 with equal weights has mean c and
variance one. It satisfies every nonnegative scalar integer polynomial,
including their products. Additional joint arithmetic or a variance upper
bound is needed. This is a failure of that scalar inference, not a
lattice-specific pseudoexpectation or a prohibition on tensor certificates.

The [zero-lock and polynomial-lattice note](ZERO_LOCK_POLYNOMIAL_LATTICE_ACQUISITION.md)
instead gives a constructive way to acquire equations. Take the actual
integer span of integer-valued polynomial columns and quotient exact
identities by integer normal forms. Its exact compact dual Gram supplies
ordinary Gram-LLL. A returned polynomial P satisfying

    ||P||_*^2 B^K<1

must vanish on every lattice word through squared energy B. For augmented
degree-K columns replace B by B+lambda. Integrality and the strict bound
give the conclusion directly, without first finding a profile boundary.

## Retain and refine acquired equations

Known-zero columns D can be projected out by the small Schur update

    Gamma_cond=Gamma-Gamma_D Gamma_DD^+ Gamma_D^T.

Their candidate values are zero, so every remaining projected polynomial
has the same candidate values as its original integer-valued representative.
Reduce the quotient lattice and try another strict bound. The procedure
can acquire more equations than the span of the originally short vectors.

The root and auditor checked the height accounting. Make each successful
quotient vector primitive, lift it in fixed original polynomial-lattice
coordinates, and size-reduce it against the previous zero basis. Its
original squared norm is bounded by (1+j/4)B^(-K) after j earlier rows.
This bounds all original coefficient bit lengths. Recompute normal forms
from those bounded rows; at most the original polynomial rank can be lost.
Thus the closure has polynomial bit cost in its written rank, Gram and
degree/cap heights. A declined LLL test is not an exclusion.

## Use tensoring before the global energy comparison

The [homogeneous product reference](HOMOGENEOUS_PRODUCT_REFERENCE_ACQUISITION.md)
improves the acquired Gram for all real combinations in a norm-product
portfolio. If the field degree is f, each local factor has bidegree (s,s),
and K=sf, the new Gram is

    Gamma_bal = K!/[f^K (s!)^f] * Gamma_canonical.

The proof applies the circle correction separately in each embedding,
tensors those local spaces, then bounds the product reference by q^K
using AM--GM. Both the exact contractions and the rational proof operations
are priced. This dominates the earlier global-circle and embeddingwise
circle bounds on this homogeneous portfolio. It applies to arbitrary real
linear combinations, including the algebraic combinations needed by the
slope-family selector.

For a single unary metric norm it recovers exactly the determinant floor;
powering that ray does not improve the floor. Its additional use is a
stronger metric for mixed polynomial acquisition. A successful short
polynomial still needs a useful zero-set readout.

The [shared-variable extension](SHARED_T_PRODUCT_REFERENCE_ACQUISITION.md)
also handles translated norm products. It temporarily separates the local
homogenizing variables, contracts the local balanced references, and then
projects out every physical polynomial identity created by identifying the
variables again. The exact identity kernel comes from the original shared-t
Gram. This preserves shared-variable cancellations and gives a positive
metric on the actual polynomial image lattice. It does not assume that
independent tensor copies were the original problem, or apply the homogeneous
scaling factor to translated columns.

## Exploit the rigidity of the norm polynomial

The user challenged the overly general description of the remaining gap
and emphasized the rigidity of polynomial equations. The root and peer
derived a stronger [norm-matrix readout](NORM_MATRIX_RIGIDITY_AND_LINE_READOUT.md).
For a rational E-word v=(v1,v2), put

    p_v(Z)=Norm_(E/Q(i))(v1-Z*v2)=sum_j b_j(v) Z^j.

Then P_ab(v)=|p_v(a+i*b)|^2. Its coefficient matrix M(v)=b(v)b(v)^*
is Hermitian, rational over Q(i), PSD and rank one. Its trace-normalized
matrix is rational. On a single E-line all norm-bank evaluations are
proportional, so the TRUE relation space has codimension exactly one.
This precisely states the algebraic target after deterministic isolation.

The relations actually acquired give linear equations on M. Write their
Hermitian solution space as M(y)=sum_(j=1)^h y_j H_j. Impose trace(M)=1
and all 2-by-2 minors equal to zero. These linear/quadratic equations
already imply PSD; their real zero set contains every normalized physical
profile. When h is polylogarithmic and this REAL set is finite, exact
real algebraic algorithms decide that condition and acquire all points at
quasipolynomial cost. Nonrational rays are excluded. A matrix column gives
a polynomial over Q(i) without a square root; its E-roots give the possible
field lines. All lattice intersections and wrong children remain charged.

This is strictly stronger than requiring one common slope polynomial in
the relation space. If the surviving matrix space is spanned by two
independent physical rank-one rays from disjoint slope orbits, its rank-one
locus consists of those two rays. Both are recoverable, although no single
slope polynomial vanishes on both. Thus polynomial rigidity is used to
recover a finite cover at the same degree.

The concrete remaining sufficient target is now to acquire enough safe
equations that h is polylogarithmic and the normalized real rank-one locus
is finite, or to resolve a surviving positive-dimensional locus by more
arithmetic. For thresholds below the true minimum, isolation supplies no
nonempty line: the algorithm must still acquire an exclusion or a bounded
cover whose children are all rejected. True-minimum rigidity alone does
not establish that uniform threshold procedure.

## Acquire the relative norm before squaring it

The same rigidity suggests a smaller acquisition bank. The
[relative-norm construction](RELATIVE_NORM_POLYNOMIAL_LATTICE_ACQUISITION.md)
uses the m+1 coefficients of

    A_v(Z)=Norm_(E/Q(i))(D*v1-Z*D*v2),

where an acquired integer D clears the rational chart. These coefficients
are Gaussian-integer-valued, by the relative multiplication determinant.
Their physical degree is m rather than 2m. Their exact Hermitian Gram is
acquired from relative norms of local covector pairings, and AM--GM gives

    |P(v)|^2 <= kappa(P)*q(v)^m.

Realifying the Gaussian coefficient lattice gives ordinary exact Gram-LLL
in dimension 2(m+1), with the same strict bound and conditioned refinement.
At a true isolated line, its complex relation space has codimension one.
If that rank is acquired, a single remaining coefficient vector gives the
norm polynomial and its possible E-line roots directly. The proof also
prices the coefficients of A_v(Z)^s and reacquires their same-variable
tensor metric; it does not reuse a weaker inherited bound without checking.

This smaller bank and the quadratic norm-matrix bank can be used together.
Neither is asserted to dominate all relations in the other. In particular,
two remaining complex coefficient directions can already contain infinitely
many physical line orbits: span{1,Z^m} contains Z^m-i*t^m for t in Q(i).
The energy cap and further arithmetic must resolve that family efficiently;
its positive dimension is not an impossibility theorem for tensor methods.

## Common-divisor rigidity avoids full relation capture

There is a less demanding readout than a one-dimensional annihilator.
Let W be the acquired Gaussian-rational space of possible coefficient
polynomials. Compute the gcd of a basis of W. A nonzero candidate with
finite slope alpha has

    A_v(Z)=c*h_alpha(Z)^(m/d),  d=deg(h_alpha),

where h_alpha is its irreducible minimal polynomial over Q(i). Thus a
nonconstant gcd forces all candidates into one Galois orbit of field
lines. Two distinct irreducible gcd factors, a factor without an E-root,
or failure of the exact membership h_alpha^(m/d) in W proves exclusion.
A constant gcd is a decline. The zero space and lower-degree spaces have
separate direct exclusion/infinity rules. These tests use polynomial-time
linear algebra, gcd and number-field factorization, even if W is large.

The [full gcd proof](RELATIVE_NORM_POLYNOMIAL_LATTICE_ACQUISITION.md) also
applies to A_v(Z)^s. A common irreducible factor of degree d imposes d
linear coefficient conditions, rather than requiring all sm independent
relations of the true coefficient ray. The target is the common factor,
not an arbitrary rank-d row space. This is a useful way to retain tensoring
without demanding complete reconstruction of its larger coefficient bank.

## The fixed input-only acquisition test

The [frozen four-case test](dual-gram-relation-acquisition/README.md) constructs
the norm grid, full integer polynomial image lattice, Gram-LLL relations
and algebraic slope selection from just G, J and the energy cap. The solver
receives no relation space, hidden slope or witness. All four optimizer
workers completed once. Their subprocesses took 33.800 seconds in total.

The original aggregate execution took 43.847 seconds and remains marked
FAIL: its independent checker passed integer columns to a Fraction-only
elimination utility, introducing floating-point division. A separately
frozen verifier corrects that type boundary and writes a different result.
It validated the saved artifacts, all four cases and three deliberate
corruptions in 20.878 seconds of additional process time. No optimizer or
old benchmark was rerun.

| Input | Certified relations in the rank-nine image | Result |
| --- | ---: | --- |
| Native algebraic anisotropy, cap 1 | 8 | Two E-lines cover all eight nonzero candidates |
| The same lattice after dense unimodular transport, cap 1 | 0 | Decline |
| Dense graph, cap 5 below verified minimum 6 | 0 | Decline, despite the empty nonzero candidate set |
| Isotropic metric, cap 4 | 0 | Decline |

Canonical, circle and balanced references returned the same relation counts
on this panel. It does not demonstrate a practical advantage of the balanced
reference. Exact original-lattice line intersection, complete small candidate
balls, full image-lattice integrality and the polynomial identities were
independently verified. No child SVP or quantum routine was executed.

Review already identified an essential distinction from the earlier
supplied-space control. The anisotropic algebraic-slope family can produce
the single membership equation

    r(a,b)=(a^2+b^2+2)^2-8a^2=0.

Its complex zero set is a curve. Its real zero set consists of only two
points, as the exact identity

    r(a,b)=(a^2+b^2-2)^2+8b^2

forces b=0 and a^2=2. The finite selector therefore needs a verified real
SOS reduction before its triangular algebraic sampling. Equality of
real zero sets here is not equality of polynomial ideals over C. This
also illustrates why the earlier cardinality exclusion uses positive
REAL dimension, not complex dimension.

The [read-only verification](../../../code/research-audits/global-unconditional-audit-2026-12-06/polynomial_relation_acquisition_verification.json)
adds a stronger diagnosis of the declines. In a verified integral basis
with Gram--Schmidt squared lengths d_i, the last nonzero integer coordinate
of any polynomial gives

    kappa(P) >= min_i d_i.

For the transported, graph and isotropic cases, respectively, the exact
values min_i d_i*B^4 are 1, 30625/4096 and 256. Consequently NO nonzero
integer combination in those fixed full image lattices passes the strict
balanced norm test. The weaker reference tests cannot pass either. This
also prevents that strict test alone from starting zero-lock conditioning.
The conclusion concerns these degree-four banks and references; it does
not extend to another chart, relative-norm coefficients, enlarged banks,
tensor powers or new Gram corrections.

## The exact remaining implication

At a rank-two descent stage, let R_(B,s) be sound acquired relations among
the coefficients of A_v(Z)^s, and W_(B,s) their annihilator. An explicit
sufficient target is an input-only schedule, of total cost
exp(polylog(n))*poly(written bits), which yields one of:

* a verified word of energy at most B;
* exclusion by the full-coefficient, degree or norm-pattern tests;
* a nonconstant gcd of W_(B,s), with the above exact field-line readout;
* the separately priced finite real rank-one locus of the norm-matrix bank.

All returned lattice children, including wrong ones, still need the existing
rank/field descent and height bounds. Below-minimum thresholds must terminate
with exclusion or complete rejection of the cover. Isolation guarantees the
true minimum space has a common norm factor; the missing theorem transfers
that structure to relations actually acquired by a bounded schedule of
charts, banks, arithmetic constraints and tensor references. A claim of
universal success for the frozen bank is already refuted by the exact floors
above. A broader uniform theorem remains unproved.

Polynomial closure by itself cannot supply new information: multiplying the
existing equations still leaves every point of their common zero set. In
particular it preserves the infinite physical family in span{1,Z^m}.
Tensoring that acquires new norm bounds, arithmetic constraints or Gram
corrections remains available and is not covered by this observation.
