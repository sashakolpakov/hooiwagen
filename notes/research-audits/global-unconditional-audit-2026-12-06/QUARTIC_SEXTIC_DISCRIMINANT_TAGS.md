# Discriminant-normalized sextic covariants of the canonical quartic

**Review status:** author, root, Socratic peer and results auditor completed
full saved reviews of this repository copy through (12), including the sharp
bounds and explicit notation, all PASS. The mathematical text is frozen;
no review corrections remain. No mathematical program, experiment, verifier,
producer, import, build or replay was run. Previously frozen mathematical
bodies are unchanged.

For the acquired free integral selfdual binary canonical rank-four source,
this classical sextic pair gives complete ordinary-six readout when its
exact tag denominator passes the measured contraction gate. The original
lattice is retained. No uniform passing gate or strict new passing-input
example relative to the earlier bank is proved. The
[covariant-plane companion](QUARTIC_COVARIANT_PLANE_SATURATION.md) relates
the sextic coefficient content to actual plane saturation.

## 1. Source and the integral normalizations

Retain the FREE integral selfdual binary R-module L over
K=Q(zeta_(2n)), R=O_K, n>=4 a power of two, the acquired unitary determinant
orientation, and the actual saturated canonical dual quartic C=A F.
The quartic F is U-real and squarefree. The fractional ideal A need
not be principal. Write I=I_cl(F), J=J_cl(F) and Delta=disc(F) in the
ordinary coefficient convention, so J^2+27Delta=4I^3. Set

    H=F_XX F_YY-F_XY^2,
    G=F_X H_Y-F_Y H_X,
    T=G/36, W=(T_XX T_YY-T_XY^2)/5.                  (1)

Here T has variable degree six and coefficient degree three in F;
W has variable degree eight and coefficient degree six in F. Both
are coefficient-integral polynomial laws in the ordinary coefficients
of F. In detail, H0=H/3 is integral and, modulo three,

    H0=-f2 F,

where f2 is the X^2Y^2 coefficient of F. The Jacobian of any two
quartics has every coefficient divisible by four: the pair of degree
indices i,j contributes 4(j-i) to the corresponding coefficient.
The displayed congruence makes Jac(F,H0) also divisible by three.
Thus G=3 Jac(F,H0) is divisible by 36.

For a binary form Q of degree d, write Q(X,Y)=X^d q(Y/X). Its
Hessian is

    (d-1) X^(2d-4)[d q q''-(d-1)(q')^2].

This polynomial identity proves divisibility by d-1 over the ordinary
integral coefficient ring. Taking d=6 proves integrality of W in (1).

Intrinsic determinant twists are retained. T takes values in the
third inverse determinant twist, and W in the eighth inverse twist;
the acquired unitary determinant generator trivializes them integrally
and isometrically. In a local integral chart changes of this
trivialization contribute only local units. Consequently

    A^3 T(z) subset R, A^6 W(z) subset R    (z in L). (2)

These containments do not assert that the sextic line A^3 T is saturated.

## 2. Squarefreeness and the exact unitary norm

The sextic T is squarefree whenever F is squarefree in characteristic
zero. Over an algebraic closure, the double transposition of any chosen
pairing of the four quartic roots is a projective involution. Its two
fixed points are not quartic roots. Move those fixed points to zero and
infinity; the roots become two opposite pairs. A further nonzero
diagonal scaling then puts the quartic into the form

    v(X^4+aX^2Y^2+Y^4), v!=0, a^2!=4.

In this chart direct differentiation gives

    G=288 v^3(4-a^2)XY(X^4-Y^4),
    T=8 v^3(4-a^2)XY(X^4-Y^4).                       (3)

This has six distinct projective zeros. Covariance under GL_2 and
nonzero scalar rescaling preserves this conclusion. In particular
G and T are not zero. No original minimum or original word is asserted
to lie on one of these six directions.

For any sextic Q=sum g_j X^(6-j)Y^j define the invariant quadratic
form

    B_6(Q)=sum_(j=0)^6 (-1)^j g_j g_(6-j)/binomial(6,j).

On the U-real locus, g_(6-j)=(-1)^j bar(g_j), so B_6(Q)=||Q||^2
for the dual Bombieri metric. The covariant G is U-real because
Jacobian and Hessian commute with conjugation and the determinant-one
matrix defining the real structure.

B_6(G) is a homogeneous degree-six SL_2-invariant in F. The classical
invariant ring says it is a linear combination of I^3 and J^2.
At F=X^4+Y^4, I=12,J=0 and G=1152XY(X^4-Y^4), so
B_6(G)=1152^2/3. At F=X^2Y^2, I=1,J=-2 and G=0.
The two calibrations give the polynomial identity

    B_6(G)=256 I^3-64 J^2=1728 Delta.

Therefore, at every embedding of the actual U-real source,

    ||G||^2=1728 Delta, ||T||^2=(4/3)Delta.           (4)

This norm proof uses the invariant identity, not an unpriced
orthonormal chart over K.

## 3. Two tags and their measured moment budget

Put d=(Delta)A^6, the actual nonzero integral quartic discriminant
ideal. For an original word define

    s(z)=T(z)^2/Delta, t(z)=W(z)/Delta.

Both tags belong to d^-1 by (2). At an embedding let h=H_L(z,z).
Cauchy--Schwarz for the degree-six symmetric tensor gives
|T(z)|^2<=||T||^2 h^6. At the unit vector (1,0),

    W(1,0)=12g0g2-5g1^2.

With S=||T||^2, the Bombieri weights 1,6,15 give

    12|g0g2|<=6sqrt(15)(|g0|^2+|g2|^2/15),
    5|g1|^2=30 |g1|^2/6.

Since 6sqrt(15)<30, |W(1,0)|<=30 S. An SU(2) change of
unitary chart and degree-eight homogeneity prove |W(z)|<=30 S h^4.
These generic tensor estimates give |s|<=(4/3)h^6 and |t|<=40h^4.

The ACTUAL quartic source has a stronger fixed-shape bound. The
[spectral-pair](QUARTIC_SPECTRAL_PAIR_BANK.md) operator in (2) identifies U-real
quartics with real traceless selfadjoint operators on the three-dimensional
U-real quadratic space. The SU(2) action induces the full SO(3) action
there. Diagonalize this real operator by an orientation-preserving
orthogonal matrix and lift it to SU(2). In the standard real quadratic
basis, diagonality of that displayed operator says f1=0 and f0 real;
U-reality then gives f3=0, f4=f0 and f2 real. Thus in an orthonormal
oriented chart every actual F has the form in (3), with v,a real.
Squarefreeness excludes v=0 and a=+/-2. This is an embeddingwise metric
argument, not acquisition of a field-valued unitary chart or integral frame.

For this form Delta=16v^6(4-a^2)^2. Formula (3) and direct
differentiation of XY(X^4-Y^4) give the normalized tags

    s=4X^2Y^2(X^4-Y^4)^2,
    t=-20(X^8+14X^4Y^4+Y^8).

They are independent of v,a. For |X|^2+|Y|^2=1 put
r=|X|^2 and u=r(1-r), so 0<=u<=1/4. The triangle inequality yields

    |s|<=4u(1-2u)^2<=8/27,
    |t|<=20[1-4u+16u^2]<=20.

The first cubic has its maximum at u=1/6; the bracketed quadratic is
convex and takes value one at both endpoints of this interval. Both
suprema are attained by suitable complex unit vectors. Homogeneity
therefore sharpens the actual-source estimates to

    |s(z)|<=(8/27)h^6, |t(z)|<=20h^4,
    q0(s(z))<=(64/729)av(h^12),
    q0(t(z))<=400 av(h^8).                           (5)

The existing complete positive-profile Fourier bank for ordinary
energy at most six computes a single integer budget

    R_6'=ceil max_h{(64/729)av(h^12),400av(h^8)}.     (6)

The Cohen profile bound proves that this written budget is bounded
independently of n at fixed ordinary cap six. Every profile prefix,
rejected candidate and exact moment computation remains charged as
in the quartic-Hessian prior. No constant-profile substitution is made.

## 4. Content and the exact all-word denominator

Let coeff_L(T) denote the coefficient ideal in local integral charts
of L, with the determinant twist trivialized by the unitary orientation.
It is acquired by the existing original-generator coefficient supplier.
Set

    c=A^3 coeff_L(T) subset R.

This ideal need not be the unit ideal. Define the scalar value ideals
V_T=span_R{T(z):z in L} and V_W=span_R{W(z):z in L}, and put

    S_num=V_T^2+V_W.

This is exactly the scalar span of T(z)^2 and W(z) on ALL original
words: the square-value ideal and V_T^2 have equal minimum valuations
at every prime. It is not a statement about ordered pairs or the
bounded-energy image.

At an odd prime the residue field has size at least 2n+1>6. A locally
primitive sextic therefore has a unit value. Since W is an integral
quadratic law in the sextic coefficients, this proves

    (S_num)_P=(A^-6 c^2)_P    for P away from two.

At the dyadic prime pi=1-zeta, the degree-six q-ordering sandwich
has exponent w2(6)=6-s2(6)=4. It gives
pi^4 coeff_L(T) subset V_T locally. Squaring this inclusion and using
coefficient integrality of W yields

    pi^8 A^-6 c^2 subset S_num subset A^-6 c^2.

Consequently for an exactly acquired integer 0<=e<=8,

    S_num=pi^e A^-6 c^2,
    span_R{s(z),t(z):z in L}=pi^e c^2 d^-1.          (7)

Acquire V_T and V_W with the existing degree-at-most-eight binary
value-module supplier, using 45 lower-simplex features and the exact
original generators. Both degrees six and eight satisfy degree<=2n
even at n=4. Then square the scalar ideal V_T and add V_W. No
degree-twelve value enumeration is needed. All operations have fixed
polynomial written-bit cost; e is read from exact ideal valuations.

The least-norm integral ideal containing all tag values in its inverse is

    a=(R+pi^e c^2 d^-1)^-1=d/(d+pi^e c^2).          (8)

This is the exact integral denominator for the two unrestricted scalar
images. In particular d subset a, so every contraction passing for d
also passes for a, without changing tag values or the radius (6).
No assertion e=0 is made. The primitive sextic
X^2Y^2(X+Y)^2 and its divided Hessian vanish on every F_2-vector,
so the simple quartic all-value argument does not apply to arbitrary
primitive sextics. This residue example is not asserted to occur for
an actual Jacobian sextic.

## 5. Complete finite fibres, including zero readings

The forms T and W have no common projective zero. In an affine chart,
at a simple root of the sextic the Hessian formula in Section 1 reduces
to -25(q')^2, which is nonzero in characteristic zero; division by
five changes no zero. The other chart covers infinity.

Let (s,t) be a proposed ordered pair of tags. For nonzero s,t, all
directions of corresponding nonzero words satisfy

    t^3 Delta T(X,Y)^4-s^2 W(X,Y)^3=0.               (9)

This is a nonzero degree-24 binary form: proportionality of the two
terms would contradict coprimality. Acquire its at most 24 K-rational
projective roots. For a direction represented by b, neither T(b) nor
W(b) is zero. Set

    lambda^4=s W(b)/(t T(b)^2).                     (10)

Take all field roots and verify the original two tag equations.
Their desired values are lambda^12=s Delta/T(b)^2 and
lambda^8=t Delta/W(b); (9) makes (10) compatible with both. Thus
there are at most 24*4=96 nonzero proposals in this case.

If s=0,t!=0, use the six T-root directions and solve the eighth-power
equation from W, giving at most 48 proposals. If t=0,s!=0, use the
at most eight W-root directions and solve the twelfth-power equation
from T, giving at most 96 proposals. The pair (0,0) has no nonzero
solution; the zero word is handled separately. Repeated roots of W
or the direction equation cause no difficulty: retain distinct
directions and take all field scaling roots.

Consequently every ordered tag pair yields at most 96 nonzero word
proposals. Fixed-degree factorization, root extraction, exact original
L-membership, all original energy tests, duplicate removal and every
failed branch have fixed polynomial written-bit cost per pair.

## 6. Measured contraction and precise coverage

For the actual denominator a in (8) and an acquired standard subfield
K_m with ring R_m, test

    a_m=a intersect R_m, Norm(a_m)^2<=C0^m, C0>=1.  (11)

Under this measured gate, the existing contraction supplier lists the
complete a^-1 coefficient ball through squared energy R_6'. List all
ordered tag pairs, apply Section 5, and retain precisely the original
words of ordinary energy at most six. The complete nonzero ball is
obtained. Its least-energy member is a global minimum; an empty ball
certifies only mu(L)>6. A failed contraction is branch refusal.

The charged cost, apart from the prior canonical-source acquisition,
has the form

    [2^{O(log^2(2n))}
     +exp O(R_6' C0[log(2n)+m log(2R_6' C0)])]
      poly(original and budget written bits).       (12)

The polynomial bit exponent is absolute. All covariants, derivative
maps, exact ideals and field-root outputs have fixed-degree polynomial
height. Thus polylogarithmic m AND C0 give complete QP ordinary-six
readout. The discriminant ideal has a bounded absolute norm root by
the cubic-resolvent prior, but no uniformly small-degree contraction
is inferred. This also does not prove the rank-four canonical branch
covers every source, or solve an unrestricted numerical minimum.

## 7. Prior credit and what is new in the composition

The closest primary normalization is Cremona--Fisher,
[On the equivalence of binary quartics, Section 1](https://johncremona.github.io/papers/quartequiv.pdf).
Their ordinary-coefficient sextic g6 is exactly T in (1), and their
quartic g4 is -H/3. Their discriminant is 27 times our ordinary Delta.
Thus the integral covariants themselves are classical; the displayed
factor proof also checks them independently in the retained convention.

The sextic Jacobian and its preservation of nonsingularity are
classical. See W. Duke, On elliptic curves and binary quartic forms,
[Section 5, (5.3) and Lemma 2/(5.8)](https://www.math.ucla.edu/~wdduke/preprints/elliptic.pdf).
Its Gaussian coefficient conventions and normalizations differ;
our integrality, metric constants and polynomial identities are
derived above instead of importing its constants. Characteristic-zero
quartic invariant generation is also recorded in Fisher--Radicevic,
[Section 1, page 803](https://www.numdam.org/item/10.5802/jtnb.1050.pdf).

The existing [symmetry-shell measurements](../../SYMMETRY_SHELL_MEASUREMENTS.md) supplies the finite-fibre
measurement principle. [quartic-Hessian readout](QUARTIC_HESSIAN_TAG_ORDINARY_BALL.md) supplies
the actual canonical source, nonconstant-profile moment budget and
fractional-tag contraction composition. [Hessian and apolar tensor readout](HESSIAN_AND_APOLAR_TENSOR_READOUT.md)
already uses classical covariants for input-dependent directions.
[divided-power value acquisition](DIVIDED_POWER_Q_ORDERING_VALUE_ACQUISITION.md) supplies the exact
coefficient/value module and its dyadic exponent. The reduced integral
denominator construction is the same as in
[reduced quartic tag denominators](QUARTIC_REDUCED_TAG_DENOMINATORS.md).

The new composition here is the actual discriminant denominator,
integral normalized sextic pair, exact unitary bounds, retained
sextic content/value correction, and constant finite readout. No
generic new finite-fibre principle, uniform contraction, acquisition
of a minimum direction, or unrestricted minimum algorithm is asserted.

Final full saved repository-copy reviews: author PASS, root PASS,
Socratic peer PASS, results auditor PASS. These include the sharp bounds,
explicit notation and primary-normalization credit. Previously frozen
mathematical bodies are unchanged.
