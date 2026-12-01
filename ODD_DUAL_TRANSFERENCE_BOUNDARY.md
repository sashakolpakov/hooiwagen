# A quadratic odd-dual transference boundary at ring rank one

Independent Socratic discussion note, 2026-11-30, audited and extended
by the separate research architect. Mathematical proof using the
external theorem cited below; not a Lean formalization or an explicit
construction. The final section supplies a polynomial input-height
bound for the existential family in the Gram-and-action input model.

## Statement

For every sufficiently large power of two D, there is a rank-one module
over R=Z[zeta_(2D)], with an integral positive definite invariant Gram
matrix G, an integral scalar-action matrix J, and an integer threshold
B>=1, all of total bit length polynomial in D, such that, for

    K=(1-J)L,    C=L\K,

the primitive instance is a promised NO instance and

    B min_{ell in D_C} ell^T G^{-1} ell >= D^2/200000.       (1)

Here J is multiplication by zeta_(2D), and D_C consists of integral
covectors even on K and odd on C. In particular, a universal upper
bound D polylog(D) for this product is false, even at ring rank one.

## External input and simultaneous primal/dual minima

Use [Theorem 1 of Nihar Gargava and Maryna Viazovska,
*Mean Value for Random Ideal Lattices*, arXiv:2411.14973v3](https://arxiv.org/pdf/2411.14973v3).

For a cyclotomic field F and a centered Euclidean ball of volume V,
the mean number of nonzero points of a Haar-random unit-covolume ideal
lattice is V+O(sqrt(V) Delta_F^(-eta)), with uniform constants and
eta>0, as [F:Q] tends to infinity. The Arakelov class group and its
Haar measure are defined in Section 1.1 of that paper.

Take F=Q(zeta_(2D)), where D is a power of two. Its degree is D.
Endow F tensor R with the Euclidean form Tr(x conjugate(x)).

Duality preserves the Haar distribution of ideal lattices. Explicitly,
write a lattice as gI, for an invertible archimedean scalar g and a
fractional ideal I, and let d_F^{-1} be the codifferent. Its Euclidean
dual is

    (gI)^* = conjugate(g)^{-1} d_F^{-1} conjugate(I)^{-1}.   (2)

Indeed, y belongs to the dual exactly when
Tr(y conjugate(g) conjugate(I)) is integral. On the Arakelov class
group, (2) is the composition of conjugation, group inversion, and
translation by the fixed codifferent class. Each preserves Haar
probability. The unique unit-covolume representative is sent to its
Euclidean dual, also of covolume one.

Choose V=1/8 and let r_D be the radius of a D-dimensional ball of
that volume. For a Haar-random ideal lattice Lambda, let N(Lambda)
count its nonzero vectors in the open ball of radius r_D. The
external theorem and (2) give

    E[N(Lambda)+N(Lambda^*)] = 1/4+o(1) < 1.

The random variable is a nonnegative integer. Therefore, for every
sufficiently large D there exists Lambda such that both counts vanish:

    lambda_1(Lambda)^2 >= r_D^2,
    lambda_1(Lambda^*)^2 >= r_D^2.                         (3)

Using an open ball avoids a boundary-count convention. Its mean is
the same as the theorem's radial counting convention. Indeed, on
each ideal-class component the length of any fixed nonzero ideal
vector is a nonconstant analytic function of the norm-one
archimedean magnitudes when D>=4; every fixed-radius level set has
Haar measure zero. There are only countably many such vectors and
finitely many ideal classes. The strict lower bound D/200 below
therefore follows from (3) without any boundary assumption.

If v_D is the unit-ball volume, then

    r_D^2 = (1/(8v_D))^(2/D)
          >= 8^(-2/D) D/(2 pi e)
          >= D/(16 pi e) > D/200,                        (4)

using v_D <= (2 pi e/D)^(D/2), D>=2, and 16 pi e<200.
Neither independence of Lambda and Lambda^* nor a class-number
assumption is used.

## Rational invariant approximation and an integer threshold

Choose a Z-basis of the fractional ideal underlying Lambda and let
G_0 be the real Gram matrix of Lambda in that basis. Multiplication
by zeta_(2D) gives an integer matrix J satisfying

    J^D=-I,     J^T G_0 J=G_0.

Choose a symmetric rational matrix A with

    (3/4)G_0 <= A <= (5/4)G_0

in Loewner order. Such A exists by density and positive definiteness.
Average over the finite scalar action:

    H = (1/(2D)) sum_{j=0}^{2D-1} (J^j)^T A J^j.

Then H is rational, positive definite, J-invariant, and satisfies the
same two Loewner inequalities, because J preserves G_0. Equations
(3)--(4), together with reversal of Loewner order under inversion,
imply, for every nonzero integral coordinate vector v and covector ell,

    v^T H v > 3D/800,
    ell^T H^{-1} ell > D/250.                             (5)

Choose a positive integer Q clearing all denominators of H, and
increase it by an integer factor if necessary so that QD>=800.
Set

    G=QH,       B=floor(QD/400).

Then G is integral and J-invariant, B>=1, and

    QD/800 <= B <= QD/400 < 3QD/800 < lambda_1(L,G)^2.     (6)

Since K is a sublattice of L, (6) implies lambda_1(K,G)^2>B.
It also excludes every point of C from the ball q_G<=B.

For a rank-one ideal over this cyclotomic ring,

    [L:(1-J)L] = |Norm_(F/Q)(1-zeta_(2D))| = 2.

Thus C is precisely the unique nonzero primitive coset. Its odd dual
coset is nonempty, and every ell in it is a nonzero integral covector.
Using (5)--(6),

    min_{ell in D_C} ell^T G^{-1}ell > D/(250Q),
    B min_{ell in D_C} ell^T G^{-1}ell > D^2/200000.

This proves (1). The module may be free or nonfree; no assumption
about its ideal class is needed.

## Optional consequences for the existing real SOS encodings

These consequences use the independently audited spherical-moment
lemma in the accompanying Gaussian-pool obstruction note. They concern
the same inequalities ell(x)^2-1>=0, not exact odd-integer equalities.

The spherical lemma says that on q_G(x)=B, for every polynomial p
of degree at most t,

    E[ell(x)^2 p(x)^2]
      >= (B ell^T G^{-1}ell / C_t) E[p(x)^2],
    C_t=4(t(t+D-2)+D).

Because (1) applies to EVERY odd covector, for a sufficiently small
absolute alpha>0 and all sufficiently large D, taking t=floor(alpha D)
gives C_t<=D^2/200000. The sphere expectation therefore rules out
quadratic-module infeasibility certificates through degree 2t+2, even
when the entire odd-covector family is available. Every individual
certificate uses only finitely many of those generators. The ball
generator B-q vanishes; a redundant coordinate-ball generator is
nonnegative on the same support.

For the full preordering, the audited product-localizer argument is
nonnegative whenever

    B min_{ell in D_C} ell^T G^{-1}ell >= 2(t+1) C_t.

The right side is O(t^2 D) for t<=D. Consequently t=floor(beta sqrt(D))
works for a sufficiently small absolute beta>0 and sufficiently large
D. This gives an Omega(sqrt(D)) degree obstruction for the full
preordering generated by these inequalities and the ball constraints.

The next section controls the full Gram-and-action input height, so
these degree obstructions also exceed every fixed polylogarithm of
that input length. They do not rule out encodings enforcing exact
oddness, additional arithmetic constraints, or an exact-SVP
algorithm using other methods.

## Architect extension: polynomial input height

The original Socratic argument did not bound the input height. The
following basis choice supplies that bound without constructing or
recognizing a good ideal lattice algorithmically. Only the numerical
input (D,G,J,B) is being bounded; no small algebraic presentation of
the initially chosen ideal is required by this input model.

Keep the unit-covolume real ideal lattice Lambda from (3). Its
primal and dual minima are both greater than sqrt(D/200), by (4).
The same covering transference inequality used in the Gaussian-pool
notes gives

    rho(Lambda) <= D/[2 lambda_1(Lambda^*)] < sqrt(50D).

Voronoi-neighbor differences of length at most 2rho generate the
lattice. This follows by following a generic path through its
Voronoi cells, as in the exact parity-generation note. Select D
linearly independent such vectors w_1,...,w_D. Thus

    ||w_i|| < sqrt(200D).

There is a Z-basis b_1,...,b_D of Lambda with

    ||b_i|| <= sum_j ||w_j|| < sqrt(200) D^(3/2).         (7)

For completeness, let W be the matrix of the w_i in physical
coordinates, and set Gamma=W^{-1}Lambda. It is a finite-index
superlattice of Z^D. If m=[Gamma:Z^D], then mGamma is an integer
lattice containing mZ^D. A triangular HNF basis of mGamma has
diagonal entries at most m and reduced off-diagonal entries of
absolute value at most m. Dividing by m gives a basis of Gamma
with every coefficient of absolute value at most one. Transporting
by W proves (7). This argument is an existence proof and does not
require an efficient Voronoi algorithm or advance knowledge of the
w_i.

Use this basis for G_0 and for the integral action J. Set

    P=200D^4,             gamma=P^{-(D-1)}.

Since Lambda has covolume one, det G_0=1. Equation (7) gives

    lambda_max(G_0) <= trace(G_0) <= P,
    lambda_min(G_0) >= gamma.                            (8)

For the second inequality, the product of all D eigenvalues is one
and the other D-1 eigenvalues are at most P. Every J^j preserves
G_0, hence

    ||J^j||_op <= sqrt(lambda_max(G_0)/lambda_min(G_0))
                <= P^(D/2).                             (9)

Consequently each integer entry of J, and indeed of every J^j,
has O(D log(D+2)) bits.

Choose a power of two T satisfying

    2D P^(D-1) <= T < 4D P^(D-1).

Round each symmetric entry of G_0 to the nearest multiple of 1/T,
obtaining a symmetric rational matrix A. Its error obeys

    ||A-G_0||_op <= D/(2T) <= gamma/4.

Equations (8) therefore imply (3/4)G_0<=A<=(5/4)G_0, as required
in the earlier rationalization. Its entries have
O(D log(D+2)) bits. Form the same invariant average

    H=(1/(2D)) sum_{j=0}^{2D-1} (J^j)^T A J^j.

Its denominator divides 2DT, and it still satisfies
(3/4)G_0<=H<=(5/4)G_0. In particular its entries have absolute
value at most (5/4)P. Take the explicit clearing factor

    Q=800DT,             G=QH,
    B=floor(QD/400)=2D^2T.

Then G and J are integer matrices, QD>=800, and all the inequalities
in (5)--(6) remain valid. The entries of G and the integer B also
have O(D log(D+2)) bits. Thus the full dense matrix input has
O(D^3 log(D+2)) bits, including J and the dimension.

This establishes existence, for every sufficiently large power of
two D, of inputs of polynomial bit length satisfying the quadratic
odd-dual lower bound (1). In particular, the all-odd-covector
quadratic-module degree lower bound Omega(D), and the full
preordering degree lower bound Omega(sqrt(D)), exclude a uniform
polylogarithmic-in-input-length degree bound for these specific real
inequality encodings. Even an unlimited selector of shorter valid
odd covectors cannot remove this family of obstructions, since (1)
holds for every odd covector.

No step supplies a uniform procedure for finding the Haar point,
its short basis, or these bad inputs. The conclusion is existential
and concerns the specified SOS and preordering certificate systems.
It does not refute the desired quasipolynomial quantum exact-SVP
algorithm.
