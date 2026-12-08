# Limits of rotational positive kernels for an integral shell

This note checks a specific proposed norm-one reduction. It does not
rule out input-dependent, nonradial, or merely cyclotomic-equivariant
tensor constructions. In particular it gives no lower bound for a
compact implicit contraction or for exact SVP itself.

The starting polynomial, for an integer k>=2, is

    P_k(t) = t product_(j=1)^(k-1) (t^2-j^2)/(2k-1)! .       (1)

Its denominator equals k product_(j=1)^(k-1)(k^2-j^2), so P_k(k)=1.
On representatives modulo sign of the norm-k shell of an integral
lattice, P_k(<x,y>) is the identity matrix. This finite-shell assertion
does not imply positivity on other lattice words or on the real sphere.

The parent and proof auditor independently derived the results below.
The parent, proof auditor, Socratic peer, and as-of results auditor have
completed full saved-text reviews, with no remaining correction. The
work uses only mathematical reasoning and source reading; no mathematical
program, experiment, or historical verifier was run.

## An actual unary two-point failure for every k

Let R=Z[zeta_(2n)], n dyadic, with its coefficient metric q_0, and give
the free unary module R the integral metric k q_0. Its minimum is k.
Take the two actual words x=1 and y=2. Their kernel Gram matrix is

    [[1, P_k(2k)], [P_k(2k), P_k(4k)]].

All displayed factors below are positive, and

    P_k(2k)^2/P_k(4k)
      = product_(j=1)^(k-1)
          (4k^2-j^2)^2/((k^2-j^2)(16k^2-j^2)) > 1.         (2)

For each j the numerator minus the denominator is 9k^2 j^2.
Thus the determinant is negative for every k>=2. This is already a
rank-one dyadic marked input, not a hypothetical continuous example.

For k=2 the matrix is [[1,10],[10,84]], of determinant -16. If one tries
to restrict to ordinary primitive source words, take G=2I, x=e_1 and
y=4e_1+e_2 instead. The matrix is [[1,84],[84,6545]], of determinant
-511. The first counterexample needs no primitive-word restriction.

## The original polynomial also fails on a single real sphere

Let D>=3 be the ordinary real dimension and normalize the norm-k sphere
to the unit sphere. Write u=<x,y>/k and d=2k-1. Up to a positive scalar,
the polynomial P_k(ku) is monic and begins

    u^d - [(k-1)(2k-1)/(6k)] u^(d-2) + lower terms.          (3)

Let Q_j be the zonal Gegenbauer polynomial with Q_j(1)=1; its monic
version of degree d begins

    u^d - [d(d-1)/(2(D+2d-4))] u^(d-2) + lower terms.

The coefficient of the monic degree-(d-2) harmonic in (3) is therefore

    (k-1)(2k-1) [1/(D+4k-6) - 1/(6k)].                    (4)

It is negative whenever D>2k+6. Schoenberg's characterization requires
all Gegenbauer coefficients of a positive-definite zonal sphere kernel
to be nonnegative. Hence the original kernel fails sphere positivity
in these dimensions. For k=2 its degree-one coefficient, in the
normalization P_2(2u)=(4u^3-u)/3, is (10-D)/(3(D+2)).

Consequently a correction preserving every pairing on this entire real
sphere cannot repair the kernel. A correction preserving only diagonal
norms, or only pairings on actual integral shell points, is a different
operation and is not excluded by (4).

## The required positive angle and explicit feature dimension

If a lattice has minimum k and x,y are distinct nonantipodal minimum
words, then q(x+y),q(x-y)>=k. Thus

                         |<x,y>| <= k/2.                   (5)

In particular the angle 1-1/k need not be killed when k>2. Nevertheless
the angle 1/2 is required by actual rank-one dyadic inputs for every even
k. Take L=(1-zeta)R inside the coefficient cube and metric (k/2)q_0.
The ideal has index two and is precisely the vectors with even
coefficient sum: evaluation at zeta=1 modulo two proves containment,
and the index proves equality. Its coefficient minimum is two. For
n>=4, x=e_1+e_2 and y=e_1+e_3 belong to it and have norm k and inner
product k/2. This includes k=6.

Here is a quantitative bound for any polynomial replacement kernel.
Suppose K(u) is nonzero, positive definite on the entire real unit
sphere, and K(a)=0 for some 0<a<1. Schoenberg gives

                  K(u)=sum_j c_j Q_j(u),  c_j>=0.           (6)

The recurrence already used in [FINITE_HARMONIC_JOIN](../../FINITE_HARMONIC_JOIN.md)
is

    u Q_i = a_i Q_(i+1) + b_i Q_(i-1),
    a_i=(D-2+i)/(D-2+2i),  b_i=i/(D-2+2i).

In the orthonormal basis, the Jacobi off-diagonal is

    beta_i^2 = a_i b_(i+1)
      = (D+i-2)(i+1)/((D+2i-2)(D+2i)) <= (i+1)/D.          (7)

For the inequality, subtract D(D+i-2) from
(D+2i-2)(D+2i); the result is i(3D+4i-4)>=0.
The largest zero of Q_j is the largest eigenvalue of its j-by-j Jacobi
truncation. Its operator norm is at most twice its largest off-diagonal,
so that zero is at most 2 sqrt((j-1)/D). For j=1 the zero is zero.
If j-1<D a^2/4, Q_j(a)>0. Since (6) has nonnegative coefficients and
is nonzero, its zero at a therefore requires a nonzero block with

                         j >= 1 + D a^2/4.                 (8)

At a=1/2, j>=1+D/16. The addition formula shows that a nonzero
degree-j block contributes its full harmonic dimension to the kernel
rank:

    h_j = binom(D+j-1,j) - binom(D+j-3,j-2).

For j>=D/16 this is exp(Omega(D)). Every explicit finite-dimensional
Hilbert feature representation of this kernel has dimension at least
its kernel rank. Thus an explicit universal rotational PSD kernel
orthogonalizing this necessary shortest-shell angle cannot have
polynomial, or quasipolynomial, feature rank at fixed even k.

The word "rotational" here means full O(D)-invariance: pairings depend
only on the normalized real inner product. It does not mean invariance
under the input's much smaller scalar group generated by J. The result
assumes the zero K(1/2)=0; it does not by itself exclude a construction
that identifies different shell vectors and supplies a separately
priced valid decoder. An implicit circuit for a large-rank kernel also
needs its own algorithmic analysis, rather than an explicit-rank bound.

## Source and constructive boundary

The primary characterization is I. J. Schoenberg,
[Positive definite functions on spheres, Duke Math. J. 9 (1942), 96--108](https://doi.org/10.1215/S0012-7094-42-00908-6).
Its precise statement was checked in the accessible
[DeCorte--Pikhurko Theorem 4.1, printed p. 6100](https://opikhurko.warwick.ac.uk/E/DecortePikhurko16imrn.pdf).
The recurrence, addition formula and harmonic-dimension accounting
already appear in the repository's finite harmonic join. Equations
(2), (4) and (7)--(8) are the scoped elementary consequences used here.

The published [Lemma 28.1](../../research_sources/anthropic_lattices/papers/01-quasi-polynomial-quantum-algorithms.txt)
keeps the positive monomial coefficient blocks of the unnormalized
polynomial in (1). On the unknown shell their Gram is at least
(2k-1)! times the identity. This is a useful shell-mass bound; it does
not normalize that positive block to an integral norm-one lattice or
acquire the unknown shell's span.

There is an existing positive, input-dependent alternative when its
residue menu is affordable: [Hermitian profile isotropic covers](../../HERMITIAN_PROFILE_ISOTROPIC_COVER.md)
use the full known profile h, make the metric H/h integral on acquired
isotropic-residue preimages, and apply the norm-one solver. The present
note does not bound that menu or replace its acquisition. It motivates
metric-dependent, J-only, or shared-variable corrections rather than
claiming that tensor methods or norm-one reductions are impossible.
