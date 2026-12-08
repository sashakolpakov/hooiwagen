# A uniform new divisor after tensoring a saturated scalar-slope bank

The complete linear scalar-slope norm module needs no further value
division after physical coefficient normalization. Its quadratic tensor
bank nevertheless does. At every dyadic relative degree e>=4, four
products of normalized polarizations have coefficient module A^4 but
value module exactly the index-two congruence module

    {v in A^4 : v_1+v_2+v_3+v_4 belongs to rho*A}.

Four explicit words acquire this entire dyadic module. The new divisor
is exactly one rho-layer, uniformly in e. The free-source global module
is the same congruence module by the existing odd-prime theorem. This
is an arithmetic gain from tensoring and reacquiring joint values; it
does not assert a geometric certificate at an SVP cap.

## The four tensor columns

Use A=Z_2[i], rho=1-i, B=A[zeta], zeta^e=i, pi=1-zeta, with e
dyadic and e>=4. Put r=e/4. Write

    N(x+Ty)=sum_(j=0)^e A_j(x,y) T^j,
    d_j=e/gcd(e,j),       G_j=A_j/d_j,

with d_0=d_e=1. The
[complete scalar-slope theorem](SCALAR_SLOPE_ALL_PRECISION_VALUE_MODULES.md)
proves that (G_0,...,G_e) has both coefficient and value module
A^(e+1). Define the four products and their sum

    U_1=G_0*G_(3r),       U_2=G_e*G_r,
    U_3=G_0*G_(2r),       U_4=G_e*G_(2r),
    F=U_1+U_2+U_3+U_4.                              (1)

These are genuine common-variable products; no independent copy of
the source word is introduced.

## First residue identity on every source word

For a unit x, put z=y/x in C_e=B/rho*B. The normalized-jet identity
and x^e=1 in C_e give G_j(x,y)=tau_e(z^j) modulo rho, including
the endpoint G_0=1 and G_e=augmentation(z). Frobenius maps z^r
to the subring F_2[pi^r]/pi^(4r), identified with C_4. The normalized
trace restricts to tau_4 on this subring.

Write u=z^r=a+b*p+c*p^2+d*p^3, with a,b,c,d in F_2 and p=pi^r.
Direct multiplication gives

    tau_4(u)=a+b+c+d,       tau_4(u^2)=a+b,
    tau_4(u^3)=a*(1+c+d)+b, tau_4(u^4)=a.

Consequently

    tau_4(u^3)+tau_4(u^4)*tau_4(u)
       +(1+tau_4(u^4))*tau_4(u^2)=0.                (2)

This is precisely F=0 modulo rho when x is a unit. The expression
in (1) is symmetric under x,y exchange and j<->e-j, so the case
of unit y follows. If both are nonunits, divide a common pi from
x,y. Every G_j scales by N(pi)=rho, so every U_i is divisible by
rho^2. We have proved F(B^2) subset rho*A on ALL source words.

The four products have distinct physical bidegrees
(5r,3r),(3r,5r),(6r,2r),(2r,6r). Their restrictions to Gaussian
scalar x,y have odd coefficients: binomial(e,j)/d_j is odd for
j=r,2r,3r. Thus each U_i is coefficient-primitive at rho and their
joint coefficient module is A^4. The formal residue of F contains
the four distinct monomials

    x^(5r)y^(3r)+x^(3r)y^(5r)+x^(6r)y^(2r)+x^(2r)y^(6r).

It is nonzero. Hence F/rho is a new value-integral polynomial that
is not coefficient-integral, even after complete coefficient saturation
of this four-column bank.

## An attaining word at every conductor

We use the already audited
[two-layer normalized-jet identity](TWO_LAYER_POLYNOMIAL_NORM_JETS.md).
For completeness, at x=1 it simplifies to

    G_j(1,y)=tau_e(y^j) modulo 2A,    0<=j<=e.       (3)

Indeed the adjugate multiplication element of 1+Ty is congruent to
(1+Ty)^(e-1) modulo 2B[T], since every mixed characteristic
coefficient is even. Applying the INTEGRAL normalized trace to
T*N'(1+Ty)/e gives the coefficient binomial(e-1,j-1)*tau_e(y^j).
For 0<j<e both binomial(e-1,j-1) and j/gcd(e,j) are odd, hence
one modulo 2A. The endpoints satisfy the same identity. This uses
the adjugate element inside B, not an unnormalized matrix trace.

Take y=pi^3. Since G_e=N(pi^3)=rho^3, it vanishes modulo 2A.
Thus (3) reduces (1) to

    F(1,pi^3)=tau_e(pi^(9r))+tau_e(pi^(6r)) modulo 2A.

In characteristic two, pi^r=(1-zeta)^r=1+zeta^r. Extracting the
constant coefficient in the Gaussian basis, and using Lucas parity,

    tau_e(pi^(6r))=1+i modulo 2A,
    tau_e(pi^(9r))=1+i^2=0 modulo 2A.

The relevant binomial coefficients reduce to binomial(6,4)=15,
binomial(9,4)=126 and binomial(9,8)=9. Therefore

    F(1,pi^3)=rho modulo rho^2 A,
    v_rho(F(1,pi^3))=1.                              (4)

At e=4, direct Newton identities give F(1,pi^3)=-37+19i,
consistent with (4). These are symbolic identities, not a numerical
producer run.

## Four rows acquire every mixture in this tensor bank

Evaluate U=(U_1,...,U_4) at x=1 and

    y=1, pi, 1+pi^2, pi^3.                            (5)

The Frobenius reduction to C_4 gives, respectively, the residue rows

    (1,1,1,1), (1,0,1,0), (0,0,1,1), (0,0,0,0).

The first three have rank three. Replace column four by F, an invertible
Gaussian column operation. Its value in each row is rho-divisible by
(2). The fourth row has all original entries divisible by rho, while
its F entry has valuation one by (4). Eliminating its first three
entries using the unit 3-by-3 minor changes that F entry only by
multiples of rho^2. Hence the four-row determinant has valuation one.

Their row module is contained in the complete value module V_U, which
is contained in the one-congruence module from (2). Both outside modules
have index two in A^4, proving

    V_U=span_A{the four rows (5)}
       ={v in A^4 : sum_i v_i belongs to rho*A}.       (6)

This is an exact all-precision module statement, not just a residue
rank calculation. Its dual adds precisely one generator F/rho to the
coefficient-integral bank. The finite-ring proof and four norm-polynomial
evaluations have polynomial bit cost in e; no source enumeration of
size 2^e is used.

## Free-source global module and the meaning of the gain

Now use A=Z[i], O_E^2 as the source, and the same global polynomials.
Each G_j is globally coefficient-primitive by the scalar theorem.
Products of primitive polynomials are primitive over the Gaussian UFD,
and the four bidegrees are disjoint. Thus the global coefficient module
of U is Z[i]^4.

To handle odd primes, express the G_j by exact rational interpolation
from scalar-slope norms N(x+t y), then express each U_i as a Gaussian-
rational combination of products of two such norms. Each product is
N((x+t y)(x+t' y)), with local degree k=2. Every odd Gaussian residue
size Q is greater than two. The existing unramified Q>k theorem makes
coefficient and value modules equal for that raw product bank at every
odd prime; exact rational projection preserves equality for U. Hence
the free global answer is

    V_U={v in Z[i]^4 : sum_i v_i belongs to rho*Z[i]}.   (7)

The four rows in (5) certify the dyadic localization, not necessarily
global generation on their own; (7) also uses the odd-prime theorem.
In particular the full Gaussian value ideal of F is exactly (rho).

Every integral polynomial combination of the completely normalized
LINEAR scalar-slope bank is coefficient-integral. F/rho is not.
Therefore taking its symmetric square or polynomial algebra without
new joint value saturation misses this correction. Tensoring followed
by exact joint reacquisition supplies a strictly larger integer-valued
lattice. This does not contradict the complete linear theorem: it is
a new degree-two tensor space, with common source correlations.

## Deterministic nonfree global resaturation

The construction also applies to the input-acquired coordinate pair of
[global scalar-slope normalization](GLOBAL_SCALAR_SLOPE_NORM_VALUE_MODULES.md).
Start with an arbitrary nonfree cyclotomic module and select actual
global words b_1,b_2 that form a local B-basis of two coordinate
summands at the dyadic prime. Write x,y for this pair of rational
coordinate forms. The four words b_1+y*b_2 from (5) belong to the
original module. Their local images are precisely the free-source
calibration points, even though the global coordinate image need not
be O_E^2.

Choose one nonzero Gaussian scalar b that clears the denominators of
all four tensor columns on the original lattice. This can be obtained
without physical monomial expansion: clear the local linear forms on
the original generators, raise that known scalar to degree 2e, and
include the divisors d_r=d_(3r)=4 and d_(2r)=2. Retain the exact
scaling and use the globally integral bank Q=b*U.

Acquire the global independent-embedding coefficient module C' for Q.
For an explicit compact construction, choose e+1 distinct Gaussian
integer slopes. Ordinary univariate interpolation expresses each G_j
as a Gaussian-rational combination of their raw linear norms. Products
use O(e^2) raw norm-product columns, each

    N((x+t*y)*(x+t'*y)),

of local degree two. Acquire their ideal-weighted C' by the existing
Hadamard/normal-form algorithm, then apply the exact rational column
map, including b and the recorded linear-form scalings. Component
descent commutes with this Gaussian-rational map. The Vandermonde
inverse, all known divisions, normal forms and output heights have
polynomial written-bit cost. No expansion into all e Gaussian source
coordinates or enumeration of all residue words occurs.

At the dyadic prime, independent embedding variables give

    C'_(rho)=b*diag(1/4,1/4,1/2,1/2)*A^4.             (8)

For example N(x)*A_(3r) has distinct monomials selecting y in 3r
embedding blocks, with coefficient one before division by four.
The other columns are analogous. Their four total bidegrees are
distinct, so no coefficient row couples the axes in (8). Unit local
source ideals and faithful Gaussian component extraction preserve this
calculation. Meanwhile (6) gives

    V_(rho)=b*{v in A^4:sum_i v_i belongs to rho*A}.

Multiplication by 4*rho sends every axis in (8) into this module.
At every odd prime, coefficient/value equality for local degree two
gives V=C', and 4*rho is a unit. Therefore globally

    4*rho*C' subset V subset C'.                     (9)

Let S be the global Gaussian span of the four ACTUAL calibration
rows of Q. Then S subset V and S_(rho)=V_(rho). Equality at all
prime localizations now proves the exact formula

    V=S+4*rho*C'.                                   (10)

Thus four norm-polynomial evaluations, the compact projected C', and
one Gaussian HNF acquire the COMPLETE global value module of every
mixture in this tensor bank. Dualize after the requested coefficient
transports; restore the common scalar b exactly. No large determinant
factorization, high-precision loop, or favorable sample is needed.
The glue multiplier 4*rho is constant, independent of conductor and
original chart height.

This is an input-uniform sparse tensor arithmetic operation on arbitrary
nonfree modules with an acquired dyadic pair. It does not show that the
corrected Fock or sharp capacity passes an arbitrary lattice threshold,
or that this post-norm zero relation has a finite lower-field line
readout. Those geometric and rigidity obligations remain separate.

The parent and peer independently derived the uniform relation and an
attaining-word proof. The independent proof auditor completed a
full-text review, including the x=1 trace identity modulo 2, the pi^3
attaining word, the valuation-one evaluation determinant, and both
global formulas. For the nonfree extension, the projected embedding
module in (8), the common scalar b, odd-prime degree-two equality and
actual calibration rows give exactly V=S+4*rho*C'. The factor 4*rho
has rho-valuation five and does not grow with chart height or conductor.
This is complete arithmetic normalization for the stated four-column
tensor space, not a geometric-capture or line-readout theorem. No
experiment or frozen artifact was run or changed.
