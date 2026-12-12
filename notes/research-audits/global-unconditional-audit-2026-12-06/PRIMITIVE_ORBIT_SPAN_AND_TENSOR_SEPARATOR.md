# Primitive-coset orbit geometry and exact supplied-span readout

A supplied quadratic root-orbit span gives polynomial-time primitive-coset
readout at an arbitrary numerical energy bound, including nonfree original
modules. Rational simultaneous diagonalization recovers the original orbit
lines without an integral feature metric or orbit-saturation hypothesis.
The primitive promise also gives a logarithmic-degree ordinary tensor
separator. Neither result acquires the required span or moment bank.

**Review status:** author, root, Socratic peer and results auditor completed
full saved final-copy reviews through (7), all PASS. The mathematical
source is frozen; only this factual record followed the completed reviews.
No mathematical program, experiment, verifier, build or replay was run.

## 1. Original input and the positive primitive promise

Use the exact interface in
[PRIMITIVE_COSET](../../PRIMITIVE_COSET.md).
Let L be the written integral lattice Z^D, D=rn, with positive Gram G and
integral scalar action J satisfying J^n=-I and J^T GJ=G. Here n>=2 is
dyadic and R=Z[zeta_(2n)]. The module need not be free over R. Put
Pi=I-J, and fix a nonzero class a in L/Pi L. The supplied integer bound
B>=1 is written in binary. On a promised positive input,

    Q(y)>B for every nonzero y in Pi L,
    some x in delta_a+Pi L has Q(x)<=B.                 (1)

No restriction on the numerical size of B is imposed. Write b for the
ordinary bilinear form associated with Q.

Every target x in (1) is primitive as an INTEGER lattice vector. Indeed,
if x=kz with z in L and integer k>=2, an even k would put x in Pi L.
An odd k>=3 instead gives nonzero 2z in Pi L with
Q(2z)<=4B/9<B. Both alternatives contradict (1). Thus

    L intersect Qx = Zx.                               (2)

This is ordinary integer primitivity, not generation of a principal
R-summand. Here i acts as J^(n/2). Also (1-i)x belongs to Pi L, with
energy 2Q(x), so every target has B/2<Q(x)<=B, as in the existing
primitive-coset argument.

## 2. Uniform ordinary coherence, independent of the profile house

Let x,y be two target words in the same nonzero class, with x!=+/-y.
Both x-y and x+y are nonzero elements of Pi L. Therefore

    |b(x,y)| < (Q(x)+Q(y)-B)/2
             <= min(Q(x),Q(y))/2
             <= sqrt(Q(x)Q(y))/2.                     (3)

The middle inequality uses max(Q(x),Q(y))<=B. This is an ordinary
pairing estimate; it does not replace av(H(x,y)^d) by av(H(x,y))^d in
balanced R-tensors.

In particular x_j=J^j x, 0<=j<n, are target words with equal energy,
and no two are equal up to sign. They are Q-linearly independent:
a rational polynomial of degree<n annihilating x would contradict
irreducibility of X^n+1 on the K-line Kx.

Let d=ceil(log_2(4n)), and use ORDINARY real symmetric tensor powers
with their inherited metric. Normalize u_j=x_j^d/Q(x)^(d/2). Equation
(3) bounds each off-diagonal Gram entry in absolute value by 2^(-d),
so its spectrum lies in [3/4,5/4]. Let W_(x,d) be their real span.
For any other target y outside the signed root orbit, normalized
u_y=y^d/Q(y)^(d/2) satisfies

    ||proj_(W_(x,d))(u_y)||^2 <= (4/3)n*4^(-d),
    ||proj_(W_(x,d))(u_j)||^2 = 1.                      (4)

Indeed the squared correlation-vector norm is at most n*4^(-d), and
the inverse Gram has operator norm at most 4/3. Thus an orbit has a
bounded-degree separator with constants independent of B and of the
pointwise profile. The ambient dimension binom(D+d-1,d) is QP in n
for fixed r. Its rational subspace and projector have controlled written
heights; their ACQUISITION is not inferred from the separation estimate.
Homogeneous scaling by the known B^d is also bit-cheap and is not itself
an acquisition obstruction.

## 3. A quadratic orbit span has an exact polynomial decoder

The stronger readout fact needs only degree two. Supply the rational
subspace

    W_x=span_Q{ x_j x_j^T : 0<=j<n }
          subset Sym_D(Q).                             (5)

These are ordinary square matrices in the ORIGINAL integer coordinates.
Their interpretation in Gamma_Z^2 L uses invariant orbit sums; no
balanced R-power or quotient-lattice replacement is made.

Let U=span_Q{x_j}=Kx, viewed as an n-dimensional Q-space. The sum of
the contraction images of any rational basis of W_x is U. Acquire a
rational basis of U and a rational left inverse to its inclusion in
Q^D. This transports the matrices in (5) to Sym_n(Q). If X is the
unknown invertible matrix whose columns are the x_j in these coordinates,
then the transported space is exactly

    W_x={ X diag(c_0,...,c_(n-1)) X^T : c in Q^n }.      (6)

Consequently its nonzero rational pure-square tensors come only from the
n coordinate lines Qx_j. There is no assumption that the integer span
of the squared orbit is saturated in Gamma_Z^2 L.

Here is a deterministic exact acquisition of those lines from W_x.
Choose a rational basis F_0,...,F_(n-1) of the transported space and put
F(t)=sum_i t^i F_i. In the hidden coordinates (6), det F(t) is a nonzero
constant times the product of n NONZERO scalar polynomials of degree
at most n-1. Thus some integer t in [0,n(n-1)] makes F(t) invertible.
Call that matrix F_star. The matrices

    A_i=F_i F_star^(-1)

form a basis of an algebra conjugate by X to all diagonal matrices.
For A(t)=sum_i t^i A_i, each pair of distinct diagonal coordinates has
a NONZERO difference polynomial of degree at most n-1. Therefore at
most binom(n,2)(n-1) integers have a repeated eigenvalue. A grid with
one more integer contains a matrix with n distinct RATIONAL eigenvalues.
Factor its characteristic polynomial over Q and find the n rational
one-dimensional eigenspaces. Transport them back to original coordinates.

The polynomial-curve guarantees use (6); they are not claims about an
arbitrary matrix space. For arbitrary proposed W, impose the required
dimension/rank checks, bound both grid searches as above, require a split
simple spectrum and common eigenlines for all A_i, and verify the resulting
square directions against W. Failure merely rejects this candidate.

Intersect each recovered Q-line with ORIGINAL L. In the written integer
basis this means clearing denominators and dividing by the coordinate gcd.
Test both primitive signs for the specified Pi-coset and Q<=B. In the valid
promised case (2) makes these vectors exactly +/-J^j x. Even without the
promise, a primitive line generator divides x_j by an integer; if x_j has
nonzero Pi-residue that divisor is odd, so it preserves the class and
does not increase energy. Every output is checked on the original input.

Thus (5) is a sufficient input for polynomial-time original promised
search, uniformly in binary B, without profile knowledge, metric
whitening, an integral feature repair, an ideal-class assumption, or an
orbit-saturation theorem. It does not construct (5).

## 4. Fourth moments, cost, and the remaining acquisition implication

An unnormalized unsigned fourth moment of one orbit supplies (5): in
ordinary square-feature coordinates its flattening is

    M_4=sum_(j=0)^(n-1) feature_2(x_j)feature_2(x_j)^T,
    range_Q(M_4)=W_x.                                   (7)

The signed orbit gives 2M_4 and has the same range. There are O(D^4)
entries. Exact moment acquisition is not assumed; (7) is an alternative
sufficient supplied object. The decoder is a standard simultaneous-
diagonalization/moment-decomposition construction specialized to the
marked orbit and exact original-line recovery.

All linear algebra, two finite grids, rational polynomial factorization,
line intersections and checks above have polynomial cost in D, the
original written bits, log B and the supplied span/moment bits. There is
no dependence polynomial in the NUMERICAL value B. For valid targets,
|x_i|^2<=B(G^(-1))_ii bounds their written height polynomially in the
input lengths; J^j x, quadratic features, moments and a canonical rational
basis of their span retain polynomial written height. The ordinary
degree-d separator has QP ambient size and polynomial height per entry
in the expanded input, d and log B. Invalid candidates use the same
bounded loops and cannot create a false positive.

A QP-cost bounded-height bank containing one correct W_x on every positive
primitive input would therefore implement the exact promised decoder.
All candidates and failed calls must be charged. Through
[the half-layer reduction](PRIMITIVE_HALF_LAYER_MINIMUM_REDUCTION.md)
and its existing height compression, the usual fixed polynomial exponent
in original written bits is retained. Neither (3)--(4) nor simultaneous
diagonalization proves that such a bank can be acquired by a representation
decomposition, SDP, sampling rule, or tensor approximation routine.

The closest local antecedent is the
[selected unary quadratic-orbit readout](PRIMITIVE_UNARY_QUADRATIC_ORBIT_READOUT.md).
It acquires an integral orthonormal orbit lattice from its supplied span
using a special Gram and a primitivity theorem. The direct diagonal-algebra
readout above does not need those hypotheses and applies at arbitrary
numerical cap and to nonfree original modules. This is no novelty claim
for simultaneous diagonalization itself, nor a replacement of the missing
span/moment supplier by an uncharged oracle.

Full final-copy reviews through (7): author, root, Socratic peer and results
auditor all PASS. The mathematical text is frozen.
