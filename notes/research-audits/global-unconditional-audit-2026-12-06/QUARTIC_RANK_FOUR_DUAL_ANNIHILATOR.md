# A rank-four canonical piece has a squarefree dual quartic

For an integral unimodular projective binary dyadic lattice, suppose
the first canonical piece of its fourth invariant power has ring
rank four. Its rank-one annihilator in the dual is then a squarefree
binary quartic: it has four distinct geometric zeros. A repeated-root
annihilator would supply an endpoint plane of too small a slope inside
the canonical piece, contradicting semistability.
Its cubic invariant J is also nonzero, by the integral invariant
comparison below.

The proof retains the actual quadratic multiplier order and its
different. In particular, it does not discard dyadic saturation or
assume that a coefficient ideal is principal. The result does not
exclude rank four, force any of the four zeros to be rational over the
original field, or place an original minimum at one of those zeros.

The root, proof auditor, Socratic peer and as-of auditor completed full
saved-text reviews and returned PASS, including the J-nonvanishing
refinement (15)--(16) and the structural companion links. This is an
analytic note; no mathematical program, source call, experiment or
historical replay was executed.

## The actual dual line and its coefficient convention

Let K=Q(zeta_(2n)), n>=4 dyadic, and R=O_K. Let L be an integral
unimodular projective R-module of rank two with its positive Hermitian
form H and normalized-trace metric. Put

    Gamma=Gamma_R^4 L,       a4=96^(1/5).

Assume the first canonical submodule S of Gamma has R-rank four.
It is saturated and semistable, and

    delta=nd(S)^2 <= a4,       det(G_Gamma)=96^n.

Give Q=Gamma/S the quotient metric, and let

    C=Q^vee subset Gamma^vee

be its algebraic dual with the dual Hermitian metric. Thus C is
the actual saturated annihilator of S. The normalized determinant
of a module is ordinary covolume to the reciprocal of ordinary
rank; write delta(C)=nd(C)^2. Exact quotient determinants give

    delta(C)=delta^4/96 <= 96^(-1/5)=1/a4.                (1)

In a local basis of L, let E_i be the degree-four orbit sum with
i copies of the second vector. The functional with value z_i on
E_i is the ordinary polynomial

    F(X,Y)=sum_(i=0)^4 z_i X^(4-i)Y^i.                   (2)

Consequently Gamma^vee is exactly the coefficient-integral
degree-four polynomial module Sym^4(L^vee). In an orthonormal
source chart its squared norm is

    ||F||^2=sum_i |z_i|^2/binomial(4,i).

Equivalently, its Hermitian Riesz representative has orbit
coefficients conjugate(z_i)/binomial(4,i). Formula (2), not a
binomially weighted polynomial with coefficients z_i, is the
annihilator equation for original directions.

The
[determinant-twisted real structure](DETERMINANT_TWISTED_CANONICAL_REAL_STRUCTURE.md)
preserves S_K and its dual annihilator C_K. In an orthonormal
oriented chart the dual involution fixes precisely the forms with

    z4=conjugate(z0),
    z3=-conjugate(z1),
    z2 real.

On a stable rational line one may obtain a fixed rational generator
by the explicit Hilbert-90 step. The normalized involution need not
preserve the integral lattice C; the coefficient integrality in (2)
always refers to the original dual module.

## An integral discriminant improves the crude cubic denominator

Put a_i=z_i/binomial(4,i) in the orthonormal chart and define the
usual invariant expressions

    I=a0 a4-4a1 a3+3a2^2,
    J=a0 a2 a4+2a1 a2 a3-a0 a3^2-a4 a1^2-a2^3.

Individual terms of J in the z_i coordinates have denominators
6,48,16,16,216; the common denominator 432 is too costly for a
direct automatic cubic-vanishing argument. The ordinary quartic
discriminant, however, is coefficient-integral without that loss:

    Delta(F)=256(I^3-27J^2).                             (3)

For example, the coefficient-integral classical expressions are

    I_cl=12z0z4-3z1z3+z2^2=12I,
    J_cl=72z0z2z4+9z1z2z3-27z0z3^2-27z4z1^2-2z2^3=432J,
    Delta=(4 I_cl^3-J_cl^2)/27.

The final expression is the integral discriminant polynomial in
the five monomial coefficients. It is a degree-six polynomial law
with values in (det_R L)^(-12). Its restriction to the projective
line C is an integral map

    C^6 --> (det_R L)^(-12).                             (4)

On the fixed real form, I=||F||^2/2. The selfadjoint matrix bound
in the
[automatic quartic proof](QUARTIC_RANK_TWO_AUTOMATIC_VANISHING.md)
gives |J|<=||F||^3/(6 sqrt(6)). Hence

    0 <= Delta(F) <= 32 ||F||^6                          (5)

in unit determinant-line coordinates on that real form. Every
complex scalar multiple satisfies the corresponding absolute-value
bound, so the operator norm of (4) is at most 32 at every embedding.

If Delta is nonzero on C, the integral image of (4) has normalized
determinant at least one. The determinant formula therefore gives

    1 <= 32 delta(C)^3,
    32^(-1/3) <= delta(C) <= 96^(-1/5).                  (6)

These bounds overlap: 32*96^(-3/5)>1. They do not exclude a
nonzero discriminant. More precisely, let

    e_Delta=[(det_R L)^(-12):image(C^6 under Delta)]

when that image is nonzero. The target line has normalized
determinant one, so

    e_Delta^(1/n) <= 32 delta(C)^3
                    <= 32/96^(3/5).                     (7)

This is an explicit exponential index bound, not a quasipolynomial
menu of quartic zero sets. The next argument proves that the
nonzero case in (6)--(7) is in fact necessary for canonical rank four.

## A repeated root gives an orthogonal double pair

Suppose Delta(F)=0 for a nonzero generator F of C_K. Its zero
divisor on the original projective line is preserved by the
antiunitary projective action. That action has no fixed complex
line and sends every direction to its H-orthogonal direction.
Root multiplicities are preserved. A repeated root must therefore
have a distinct orthogonal mate of the same multiplicity.
Degree four forces exactly two sites, both of multiplicity two.

Their reduced quadratic is defined over K, because the repeated
factor divisor of F is intrinsic. The two-site diagonal algebra
E is quadratic etale over K and stable under the Hermitian adjoint.
In the nonsplit case it is CM. The
[exact quadratic-site construction](QUADRATIC_SITE_MINIMUM_TRANSFER.md)
and its determinant-twisted extension acquire the actual data

    O=E intersect End_Z(L),
    L=I as an invertible ideal over O,
    H(x,y)=Tr_(E/K)(beta x y^dagger),       beta>>0.

No enlargement to a maximal-order ideal is made. The quadratic
local argument proving invertibility over the actual multiplier
order applies to the projective original L as well.

In this chart the annihilator line consists exactly of scalar
multiples of N_(E/K)(z)^2. The zero set of that norm is the two
coordinate sites. This describes the entire functional line;
it makes no assertion that an individual site contains a minimum.

Write

    dfr=disc(O/R),       D=N_(K/Q)(dfr),       t=D^(1/n),
    A=N_(E/K)(I),        g=beta sigma(beta) in F_(>0),

where sigma is the nontrivial K-linear involution and A is the
relative norm ideal of the invertible O-ideal I. Here F_(>0)
denotes the totally positive elements of K^+, not the quartic
polynomial F in (2). Original unimodularity gives

    N_(K/Q)(g) N(A)^2 D=1.                              (8)

This includes the discriminant of the actual order. One may derive
(8) from the local Hermitian determinant or from
beta I I^dagger=Different^(-1).

## Exact saturation of the norm-square functional

At a DVR A_p of R, write O_p=A_p+A_p tau and I_p=v O_p.
The norm polynomial on this local basis is

    N(a+b tau)=a^2+Tr(tau)ab+N(tau)b^2.

It is coefficient-primitive because the coefficient of a^2 is
one. Its square is also primitive by Gauss's lemma, including
at ramified dyadic primes. Thus the scalars multiplying N(z)^2
that give coefficient-integral forms on I_p are exactly
N(v)^(-2) A_p. Globally the coefficient ideal of the saturated
annihilator line is

    A^(-2).                                             (9)

This is a local-to-global ideal identity; it assumes no global
generator of I or A.

At an embedding the two orthogonal coordinates have Hermitian
weights beta and sigma(beta). The norm-square polynomial is
their product squared, so its dual Bombieri squared norm is

    1/[6 (beta sigma(beta))^2]=1/(6g^2).                 (10)

The factor 1/6 is the middle monomial weight in the dual of the
invariant fourth power. Combining (8)--(10) with the ordinary
ideal-covolume formula proves the exact equality

    delta(C)=(1/6)[N(g)N(A)^2]^(-2/n)
             =D^(2/n)/6=t^2/6.                          (11)

In particular, replacing this coefficient ideal by a guessed
principal line, or omitting the order discriminant, would change
the slope used in the following contradiction.

## Semistability rules out the repeated-root branch

By (1) and (11),

    delta(S)=(96 delta(C))^(1/4)=2 sqrt(t).              (12)

The saturated endpoint fourth-power bank J4 lies in S: every
endpoint pure power is annihilated by N(z)^2. The exact
[endpoint different formula](QUADRATIC_ENDPOINT_DIFFERENT_BOUND.md)
gives

    J4=I^4 Different^3,
    det G_(J4)=D^3,
    delta(J4)=D^(3/(2n))=t^(3/2).                       (13)

J4 has R-rank two. It is saturated in S because it is the
intersection of the original Gamma with its endpoint rational
space. Semistability of S therefore requires

    t^(3/2) >= 2 sqrt(t),       hence t>=2.

Equation (12) then gives

    delta(S)>=2 sqrt(2)>96^(1/5),                        (14)

contradicting the first canonical slope bound. The strict numerical
comparison is exact: (2 sqrt(2))^10=2^15>96^2.

Consequently the dual annihilator quartic of a rank-four first
canonical piece is squarefree. Equations (6)--(7) apply to its
necessarily nonzero discriminant.

## The cubic invariant cannot vanish either

Suppose J_cl vanishes on C_K. Since Delta is nonzero by the
preceding theorem, I_cl is nonzero. Its integral restriction is

    I_cl:C^2 --> (det_R L)^(-4).

In any local generator of C and the determinant line,
Delta=4 I_cl^3/27 is integral. At every prime above three,
valuation comparison gives

    3 v(I_cl) >= 3 v(3),
    I_cl(C^2) subset 3 (det_R L)^(-4).                  (15)

This does not require that three be unramified: v(4)=0 at those
primes and v(27)=3v(3). At other primes the inclusion is just
the original integrality assertion.

On the U-real dual line, I_cl=6||F||^2 in unit determinant
coordinates. Thus the operator norm of this quadratic map of
lines is six. The target subline in (15) has normalized
determinant three, while the image has normalized determinant
at most 6 delta(C). Consequently

    3 <= 6 delta(C),
    delta(C)>=1/2 > 96^(-1/5),                         (16)

contradicting (1). Hence J and J_cl are nonzero on C_K.
The associated traceless selfadjoint cubic resolvent is therefore
separable and has no zero eigenvalue. This is an additional
arithmetic restriction, not a rational-root or optimization theorem.

## Acquisition and the remaining branch

The existing fixed-rank canonical supplier acquires S inside the
actual Gamma. Duality and integer normal forms acquire C with its
actual coefficient ideal and quotient-dual metric. Forming the
five polynomial coefficients, its discriminant, and testing its
zero ideal use fixed-degree field and module arithmetic. They
have polynomial written-bit cost and a fixed exponent of the
original input length, after the already charged quasipolynomial
canonical source. A nonzero scalar generator of C_K suffices for
the squarefreeness test; computing that generator does not
principalize the integral line C.

The repeated-root argument is a proof by contradiction, not a
new optimization call. The quadratic order and primitive norm
polynomial calculations in that argument are all the exact
previously priced operations. No approximate tensor-vector
guarantee or unpriced choice of a root is used.

The preceding low-rank theorem handles first quartic ranks one
and two. This note narrows rank four to a squarefree dual
quartic with the bounds (6)--(7). It does not supply rational
roots, a common apolar quadratic, an original minimum, or an
exact optimizer for the remaining rank-four case. The
[rank-three commutator construction](QUARTIC_RANK_THREE_COMMUTATOR_ORDER.md)
now acquires an actual quadratic order with a controlled
discriminant in rank three. The
[spectral pair bank](QUARTIC_SPECTRAL_PAIR_BANK.md) acquires a
finite bank in rank four and bounds the actual quadratic-order
discriminant whenever its cubic resolvent is reducible. These
structural transfers preserve whole-lattice minima without
requiring a minimum at an individual site. Exact optimization
over the resulting orders, the irreducible-resolvent image
constraints and a full semistable quartic bank remain open in
this route.

The integral polynomial dual is the one already used in
[binary-form descent](../../BINARY_FORM_DESCENT.md). The new
composition is its coefficient-integral discriminant bound and
the primitive norm-square calculation (9)--(11), followed by
the existing endpoint different formula and canonical
semistability. No tensor-semistability theorem is invoked.
