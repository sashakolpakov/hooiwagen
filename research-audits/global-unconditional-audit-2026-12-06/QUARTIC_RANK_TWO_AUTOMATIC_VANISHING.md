# Automatic quartic vanishing on a rank-two canonical piece

For an integral unimodular projective dyadic cyclotomic module of ring
rank two, the middle catalecticant vanishes identically on a rank-two
first canonical piece of its fourth invariant power. Freeness is not
required. Together with the previous rank-one argument, the vanishing
premise is therefore automatic whenever that first piece has rank at
most two.

The proof uses an input-derived real structure on the canonical
rational space, a norm bound for a real binary cubic, its integral
discriminant, and semistability of the first canonical piece. The
real structure need not preserve the integral module. We first give
the proof in a free oriented chart, then apply the determinant-twisted
construction to the general projective source. The proof incurs no
polarization denominator and uses no tensor-semistability theorem.
It does not bound the rank of the first canonical piece, and it
supplies no optimizer for the resulting quadratic CM order.

The root, proof auditor, Socratic peer and as-of auditor completed
full saved-text review and returned PASS, including the projective
extension. This is an analytic note: no mathematical program, source
routine, experiment or replay was run.

## Input, metrics and the statement

Let K=Q(zeta_(2n)), n>=4 dyadic, and R=O_K. Let L be a free
integral unimodular marked R-module of rank two, with Hermitian form H
and its normalized-trace metric. Write

    Gamma = Gamma_R^4 L,
    Dline = (det_R L)^6,
    a4 = 96^(1/5).

Gamma is the permutation-invariant submodule of the balanced fourth
tensor power, with its inherited metric and single scalar marking.
In a local basis of L, let E_i be the orbit sum with i copies of its
second basis vector. The polynomial law

    J(sum_(i=0)^4 a_i E_i)
      = det [[a0,a1,a2],[a1,a2,a3],[a2,a3,a4]]             (1)

has degree three and takes values in Dline. Its coefficients are
integral in every local basis, and it transforms with determinant
weight six. These conventions, including nonfree local saturation,
are those of the
[canonical catalecticant note](CANONICAL_CATALECTICANT_VANISHING.md).
The symbol a4 for the numerical slope bound is distinct from the
coordinate a_4 in (1).

The determinant line of the free unimodular L has an acquired
unitary trivialization vol:det_R L -> R. It gives an integral
antiunitary T satisfying

    H(y,T x) = vol(x wedge y),       T^2 = -Id.

This is the existing
[determinant-line construction](../../SYMMETRY_SHELL_MEASUREMENTS.md#determinant-readings).
Consequently T_[4]=Gamma^4(T) is an antilinear isometric involution
of Gamma. The argument also applies to a projective input supplied
with this same integral unitary determinant trivialization; no such
trivialization is assumed for every nonfree input.

Let S be the first canonical submodule of Gamma and assume its
R-rank is two. Canonical invariance under isometries makes S_K
K-linear and T_[4]-stable. S is saturated and semistable. For any
Hermitian module M write nd(M) for ordinary covolume to the reciprocal
of ordinary rank, and delta(M)=nd(M)^2. Then

    delta = delta(S) <= nd(Gamma)^2 = a4.                 (2)

The determinant formula in (2) is
det(G_Gamma)=96^n because det(G_L)=1.

**Claim.** J restricted to S_K is the zero polynomial.

## A selfadjoint realization and its two norm bounds

Work at one complex embedding. Choose an H-orthonormal basis of L
with vol(e1 wedge e2)=1. In that basis T e1=e2 and T e2=-e1.
A T_[4]-fixed tensor therefore has

    a4 = conjugate(a0),
    a3 = -conjugate(a1),
    a2 real.

Associate to its coefficients the matrix

    M(a) = [[a2,-2a1,a0],
            [a3,-2a2,a1],
            [a4,-2a3,a2]].                               (3)

The orbit-sum basis of Gamma^2 L has metric diag(1,2,1).
Conjugating (3) by diag(1,sqrt(2),1) gives a selfadjoint matrix
when the displayed fixed-point identities hold. All Hilbert--Schmidt
norms below are in this orthonormal realization, equivalently in
the stated Gamma^2 metric. Direct expansion
and the inherited tensor metric give

    tr M = 0,
    det M = 2 J(a),
    ||M||_HS^2 = 2|a0|^2+8|a1|^2+6a2^2 = ||a||^2.        (4)

The map on this real fixed space is an isometry. Its range has real
dimension five inside the traceless selfadjoint matrices. We do not
identify the whole eight-dimensional space of traceless Hermitian
matrices with real symmetric matrices; that identification is
unnecessary for the following estimates.

On the real Hilbert space of traceless selfadjoint 3 by 3 matrices,
put Q(M)=tr(M^2). Newton's identities give

    det M = tr(M^3)/3,
    tr(M^4) = Q(M)^2/2,
    grad(det)(M) = M^2 - (Q(M)/3) Id,
    ||grad(det)(M)||^2 = Q(M)^2/6.                         (5)

Projection of this gradient onto a real subspace can only decrease
its norm. Also the eigenvalue inequality for a traceless selfadjoint
3 by 3 matrix gives

    |det M| <= Q(M)^(3/2)/(3 sqrt(6)).

For completeness, with eigenvalues summing to zero and squared sum
one, the extrema of their product occur at two equal eigenvalues;
the squared product is then 1/54. By homogeneity and (4),

    |J(a)| <= ||a||^3/(6 sqrt(6))                         (6)

on the real fixed space.

The T_[4]-fixed real part of S_K at this embedding has dimension
two. Choose a real orthonormal basis of it. The restriction
g=det M is a real homogeneous binary cubic. On its unit circle,
write g=h3+h1, where h3 and h1 have Fourier frequencies three and
one, with amplitudes A3 and A1. Homogeneity and (5) imply

    9 g(theta)^2 + g'(theta)^2 <= 1/6.

Averaging over the circle yields

    9 A3^2 + 5 A1^2 <= 1/6.                              (7)

For a binary cubic f=a x^3+b x^2 y+c x y^2+d y^3, its squared
Bombieri norm is |a|^2+|b|^2/3+|c|^2/3+|d|^2. The harmonic cubics
x^3-3xy^2 and 3x^2y-y^3 have squared norm four; the cubics
(x^2+y^2)x and (x^2+y^2)y have squared norm 4/3. These two pairs
are mutually orthogonal in that norm. Thus (7) gives

    ||g||_Bombieri^2 = 4 A3^2 + (4/3) A1^2 <= 2/27,
    ||J|S||_Bombieri^2 <= 1/54.                           (8)

These are norms of the complex cubic in the same orthonormal basis.
Its coefficients happen to be real because of T_[4]; no bound on
only a real sphere is silently substituted for a complex-sphere
bound. Equation (8) follows by the explicit harmonic calculation.

## The integral binary-cubic discriminant must vanish

We use the following elementary bound for any complex binary cubic:

    |Disc(f)| <= (27/4) ||f||_Bombieri^4.                  (9)

Here Disc(f)=b^2 c^2-4ac^3-4b^3d-27a^2d^2+18abcd in the
coefficient convention above. To prove (9), regard f as a symmetric
2 by 2 by 2 tensor with entries

    t000=a,   t001=t010=t100=b/3,
    t011=t101=t110=c/3,   t111=d.

Its Hilbert squared norm is exactly ||f||_Bombieri^2. Let A,B be
its two 2 by 2 slices, and put p(u,v)=det(uA+vB). Expansion gives
Disc(f)=-27 Disc(p). If epsilon=[[0,1],[-1,0]], the symmetric
bilinear form K0=epsilon tensor epsilon on the four slice entries
is an isometry, with z^T K0 z=2 det(z). Let X have those two slice
vectors as its rows. Then

    Disc(p) = -det(X K0 X^T).

Exterior Cauchy--Schwarz and the arithmetic-geometric mean bound
for the two eigenvalues of X X* give

    |det(X K0 X^T)| <= det(X X*)
                    <= (tr(X X*)/2)^2.

This proves (9), including singular or zero slices.

Combining (8) and (9), at every embedding,

    |Disc(J|S)| <= 1/432                                (10)

in unit determinant-line coordinates. The discriminant is an
integral polynomial in the coefficients of the integral cubic law.
Its change-of-basis weight is six, so it is an integral map

    (det_R S)^6 --> Dline^4 = (det_R L)^24.              (11)

This is a map of projective rank-one modules, not a computation in
an assumed principal basis of S. Local coefficient integrality and
the integral discriminant formula make (11) global. There is no
polarization multiplier in (11).

The target of (11) has normalized determinant one. For a rank-two
S, nd(det_R S)=delta(S). If (11) were nonzero, its integral image
would have normalized determinant at least one. The pointwise
operator bound (10), together with the determinant/product formula,
would therefore imply

    delta^6 >= 432.

This contradicts (2), since

    a4^6 = 96^(6/5) < 432;
    equivalently 96^6 < 432^5, or 2^10 < 3^9.            (12)

Hence the discriminant of J restricted to S_K is zero.

## A nonzero cubic with a repeated root is also impossible

Suppose f=J|S is nonzero. A binary cubic of discriminant zero over
a characteristic-zero field has a unique repeated projective root.
That root is K-rational: a nonrational repeated irreducible factor
would already contribute degree at least four. Consequently

    f = c l^2 m,                                        (13)

where l,m are nonzero K-linear forms; m may equal l.
The involution T_[4] preserves the cubic up to its natural
conjugation on Dline. It preserves root multiplicities, so both
the repeated root and the remaining root are individually stable.

Let Q_l and Q_m be the saturated rank-one quotients of S by these
two kernels, equipped with their quotient metrics. Express (13)
using the quotient maps S -> Q_l and S -> Q_m. Its coefficient is
an integral map

    c: Q_l^2 tensor Q_m --> Dline.                       (14)

Indeed, over each DVR of R, a quotient map has a primitive row of
coefficients. The product l^2 m is primitive by Gauss's lemma.
Since f has integral coefficients, its scalar coefficient is
integral in the local target line. This proves (14) at every
prime, including the ramified dyadic prime, and hence globally.

At each archimedean place, the quotient lines inherit real
structures from T_[4]. Choose their real unit vectors. The two
quotient covectors are then real and have norm one, by the
definition of the quotient metrics. For any two real unit
covectors,

    sup_(x^2+y^2=1) |l(x,y)^2 m(x,y)| >= 2/(3 sqrt(3)).  (15)

To see this, take l=x and m=alpha x+beta y with
alpha^2+beta^2=1. Evaluating at x=sqrt(2/3) and both choices
y=+/-1/sqrt(3) gives a maximum at least

    (2/(3 sqrt(3))) (sqrt(2)|alpha|+|beta|)
       >= 2/(3 sqrt(3)).

Combining (6), (13) and (15), the operator norm of (14) is at most

    ||c|| <= 1/(4 sqrt(2)).

A nonzero integral map to Dline, whose normalized determinant is
one, must consequently satisfy

    delta(Q_l)^2 delta(Q_m) >= 32.                       (16)

This follows by squaring the determinant inequality for
Q_l^2 tensor Q_m; its normalized determinant is
delta(Q_l) sqrt(delta(Q_m)).

Semistability of S bounds each rank-one quotient by
delta(Q_l),delta(Q_m)<=delta. Explicitly, for a saturated kernel
C, the quotient-metric determinant identity gives
delta(C) delta(Q)=delta(S)^2, while semistability gives
delta(C)>=delta(S). Therefore (16) contradicts

    delta^3 <= 96^(3/5) < 32,                            (17)

where the final strict inequality follows from 3^3<2^10 after
raising to the fifth power and cancelling 2^15. The argument
also covers a triple root, with Q_l=Q_m. Thus f cannot be
nonzero, proving the claim.

## Acquisition, consequences and remaining scope

The complete Gamma module, inherited metric and canonical
filtration are the existing input-derived constructions. Gamma
has constant ring rank five. Their published quasipolynomial
source cost in n and fixed polynomial dependence on the original
written bit length are unchanged. The unitary determinant
trivialization and T are the already priced rank-two symmetry
construction. No tensor-power source call is made in this proof.

For an independent exact validation on an acquired rank-two S,
substitute a K-basis of S_K into (1) and expand the four
coefficients of its binary cubic. Checking their vanishing is
polynomial in the acquired written data, with a fixed original-bit
exponent. The proof above establishes that this test must pass
for the stated source and canonical piece; it is not a new
unverified vanishing promise. Local bases in the proof do not
require global principalization of S.

The earlier
[rank-one argument](QUADRATIC_ENDPOINT_DIFFERENT_BOUND.md)
proves automatic vanishing in rank one. The
[quartic common-annihilator theorem](QUARTIC_CANONICAL_COMMON_ANNIHILATOR.md)
then supplies reduced support of length at most two whenever the
first piece has rank at most two. For the present free unimodular
source, the antiunitary symmetry excludes a single pure-power
site and exchanges the two sites. The existing
[quadratic-site transfer](QUADRATIC_SITE_MINIMUM_TRANSFER.md)
therefore acquires the metric-compatible quadratic algebra, its
actual multiplier order, the invertible ideal model and the exact
transported metric. This transport retains the whole original
lattice; it needs no premise that the sites contain an original
minimum. The
[endpoint different bounds](QUADRATIC_ENDPOINT_DIFFERENT_BOUND.md)
also apply on these rank-one and rank-two branches.

Nothing here proves that the first canonical piece has rank at
most two. Ranks three through five remain outside this argument.
Nor does exact transport price optimization over an arbitrary
quadratic CM order. The result strengthens the proved low-rank
branch, rather than completing unconditional exact SVP.

## Projective nonfree inputs via the determinant twist

The companion
[determinant-twisted construction](DETERMINANT_TWISTED_CANONICAL_REAL_STRUCTURE.md)
extends this conclusion to integral unimodular projective binary
L without a principal determinant-line promise. Its needed facts
are precise: if D=det_R L, the natural antilinear isometry has
target L tensor conjugate(D), where nd(D)=1. Degree-zero line
twisting preserves the slopes of every R-submodule, so it
transports the canonical flag. In a rational determinant chart
with positive squared metric d, the corresponding T0 satisfies
T0^2=-1/d, and

    U = d^2 Gamma^4(T0)

is a rational antiunitary involution preserving S_K. It satisfies
J(Ux)=conjugate(J(x)) in that chart. U need not preserve the
integral module S; no such assertion is used.

The proof above needs an antiunitary real structure only on S_K
and its archimedean quotient lines. All integral polynomial maps,
primitive quotient maps and target determinant metrics remain
those of the original projective modules. Thus (3)--(17) apply
unchanged using U in place of T_[4], while the integral target
(det L)^24 still has normalized determinant one. This proves the
same automatic rank-two vanishing for the projective nonfree
inputs covered by that companion construction. The associated
rank-one and quadratic-transfer extensions are established there.

## Relation to the preceding work

The integral quartic law, its canonical slope bound and the old
polarization-sensitive criterion are in
[CANONICAL_CATALECTICANT_VANISHING](CANONICAL_CATALECTICANT_VANISHING.md).
The rank-one criterion, common-support arithmetic, antiunitary
construction and exact CM transfer are the linked prior notes.
The new composition is the real-plane Bombieri bound, the
discriminant-line argument, and the repeated-root quotient
argument. The matrix, gradient, binary-cubic discriminant and
Gauss-lemma calculations are proved explicitly above; no external
classification or tensor-semistability result is invoked.
