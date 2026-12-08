# The canonical cubic resolvent has an explicitly acquired small-discriminant order

The rank-four canonical quartic branch supplies an abstract cubic
resolvent order even when the original binary module and its dual
annihilator line are nonfree. The order is stable under the positive
adjoint involution. A congruence modulo three and one product/HNF step
acquire it with a fixed polynomial exponent in the written input bits.
Its relative discriminant root is at most

    c_n = 32/96^(3/5) - j_n^(2/n)/27,
    j_n = 4 if n=2 mod6, and 2 if n=4 mod6.

In particular it is bounded by

    c_* = 32/96^(3/5) - 1/27.

If the cubic is irreducible, its totally real cubic field must ramify
at an odd prime, and every such rational prime is at least seventeen.
In cyclotomic degrees four and eight these facts exclude the
irreducible branch.
They do not exclude it uniformly in the cyclotomic degree.

This is an ABSTRACT order in the spectral cubic algebra. It need not
act integrally on the invariant square, and it does not enlarge the
scalar stabilizer of the original projected image. No exact-SVP
optimizer or full-ideal interpretation of that image is obtained.

The general binary-quartic/cubic-resolvent construction, including
coefficient line bundles over an arbitrary base, is classical:
[Wood, Theorems 1.1 and 3.1, Proposition 6.3, and Section 7](https://arxiv.org/pdf/1007.5501).
The composition here supplies an explicit congruence implementation,
its adjoint compatibility, and quantitative canonical discriminant
and ramification consequences.

The author, root, proof auditor and Socratic peer completed full
saved-text reviews and returned PASS, including the mod-nine refinement
and degree-eight exclusion. The mathematical text is frozen.
No mathematical program, source call, experiment, build or replay was
executed.

## 1. Actual coefficient lines and spectral algebra

Let n>=4 be dyadic, K=Q(zeta_(2n)), R=O_K and F=K^+.
Let L be an integral unimodular projective Hermitian R-module of
rank two. Put Dline=det_R L, with nd(Dline)=1. Suppose the first
canonical piece of Gamma_R^4 L has ring rank four. Its saturated
dual annihilator is the projective line

    C=(Gamma_R^4 L/S)^vee,
    delta_C=nd(C)^2<=96^(-1/5).

The [rank-four dual-annihilator theorem](QUARTIC_RANK_FOUR_DUAL_ANNIHILATOR.md)
proves that its quartic discriminant and cubic invariant are nonzero.
Set

    B=C tensor_R Dline^2,       nd(B)^2=delta_C.             (1)

In a local basis e1,e2 of L, write omega=e1 wedge e2. A local
generator b=f tensor omega^2 of B has

    f(X,Y)=sum_(i=0)^4 z_i X^(4-i)Y^i.

These are the ORDINARY polynomial coefficients: f takes value z_i
on the degree-four invariant orbit sum E_i.

The natural contraction A:B->End_K(Gamma_K^2 L) is the one in
the [spectral-pair construction](QUARTIC_SPECTRAL_PAIR_BANK.md):

    A_b = [ z2/6    z3/2     z4    ]
          [ -z1/4   -z2/3    -z3/4 ]
          [ z0      z1/2     z2/6  ].                    (2)

Equivalently A=B_(2,omega)^(-1)B_f. The determinant-square twist
in (1) makes this basis independent. Its characteristic polynomial
has three distinct roots. Thus

    E3=K[A_b]

is a rank-three etale K-algebra, independent of the nonzero choice
of b. In the irreducible branch E3=K F3, where F3/F is the totally
real cubic eigenvalue field. No simultaneous splitting field is used.

The integral twisted real structure will be needed, not merely its
rational normalized version. Dual canonical functoriality gives
an integral conjugate-linear isometry C->C tensor Dline^4.
Tensoring with Dline^2 and using bar(Dline)=Dline^(-1) produces
an integral antiunitary involution

    tau_B:B->B,       A_(tau_B b)=A_b^dagger.               (3)

The cancellation and square-one assertion can be checked in a
unitary local chart and are intrinsic. This is the dual form of
[determinant-twisted canonical real structure](DETERMINANT_TWISTED_CANONICAL_REAL_STRUCTURE.md).
In particular dagger restricts to the positive involution on E3.
No integral trivialization of Dline or C is being assumed.

## 2. The integral shift and its exact covariance

Put

    t_b=(z2/3)Id-2A_b.

Expanding its characteristic polynomial gives

    R_f(T)=T^3-z2 T^2+(z1z3-4z0z4)T
           +(4z0z2z4-z0z3^2-z4z1^2),
    disc(R_f)=Delta(f).                                  (4)

Consequently R[t_b] is a free rank-three local order with basis
1,t_b,t_b^2. Its integrality as an ABSTRACT algebra follows from
the monic equation; it does not say that the matrix t_b preserves
Gamma_R^2 L. Indeed (2) leaves half-integral off-diagonal entries.

Here is the covariance that makes these orders glue. Use the
substitution convention

    g=[alpha beta; gamma delta],
    f'=u f(alpha X+beta Y,gamma X+delta Y),
    lambda=u(det g)^2,

where g is an invertible local integral matrix and u is a local
unit changing the generator of C. After transporting quadratic
coordinates, A_(b')=lambda A_b. The coefficient identity is

    z2'-lambda z2
      =3u[2z0 alpha^2 beta^2
           +z1 alpha beta(alpha delta+beta gamma)
           +2z2 alpha beta gamma delta
           +z3 gamma delta(alpha delta+beta gamma)
           +2z4 gamma^2 delta^2].                        (5)

It follows that

    t_(b')=lambda t_b+(z2'-lambda z2)/3.                  (6)

The multiplier is a unit and the shift is integral. Therefore
R[t_(b')]=R[t_b] on every overlap. This proves gluing without
assuming either projective module is free.

The resulting order O3 is locally monogenic; it need not have a
single global generator. Its local basis change on 1,t,t^2 has
determinant lambda^3. If

    I_Delta=image(Delta:B^6->R),

then its exact relative discriminant ideal is

    disc_R(O3)=I_Delta.                                  (7)

This is the scalar version of Delta:C^6->Dline^(-12).
The local transformations in (5)--(7) retain all coefficient ideals.
Wood's general construction already includes this nonfree setting;
the displayed formulas identify the order inside the acquired
spectral algebra.

## 3. A global congruence/HNF construction

Equation (5) defines a natural R-linear middle-coefficient map

    kappa:B->R/3R,       kappa(f tensor omega^2)=z2 mod3.

There is also an intrinsic way to compute it. The known map 12A
is integral on Gamma_R^2 L. At the primes over three, divide that
map by the unit two. Formula (2) then gives

    6A_b = kappa(b)Id mod3.                              (8)

All off-diagonal entries vanish, and -2z2=z2 modulo three.
Thus kappa is obtained by linear algebra over F3 in the written
R/3R module and scalar-action matrices. This does not require
enumerating a residue field or factoring an input integer.

Acquire the following ordinary integer lattice in E3:

    F1={ (a/3)Id-2A_b :
          b in B, a in R, a mod3=kappa(b)}.               (9)

It is the image of an explicit congruence module of ordinary rank
2n. Locally b=u b0 and a=u z2+3r, so

    F1=R+Rt_(b0).

Consequently

    O3=F1+F1 F1.                                        (10)

Here F1 F1 denotes the R-module, equivalently the integer module
after including its R action, generated by products. Locally the
right side has basis 1,t,t^2 and is already closed under
multiplication by (4). No iterative order-completion algorithm
is hidden in (10).

Congruence HNF gives F1; pairwise products of its O(n) integer
basis elements followed by HNF give O3, of ordinary rank 3n.
All algebra degrees relative to K are at most three. Matrix,
ideal and coefficient bit lengths are polynomial in the written
input. This is fixed-polynomial postprocessing after the already
charged canonical source call.

For adjoint stability, Gamma_R^2 L is Hermitian selfdual at
three: its local orbit weights are 1,2,1, all units there.
Unimodularity of L and (3) therefore imply, by taking dagger in
(8),

    kappa(tau_B b)=bar(kappa(b)).

Applying dagger to (9) sends (a,b) to (bar(a),tau_B b), which
satisfies the same congruence. Hence

    F1^dagger=F1,       O3^dagger=O3.                     (11)

This proves integral adjoint compatibility directly. Rational
selfadjointness of an eigenvalue generator alone would not prove
(11). Equivalently, local Hermitian duality is an integral GL2
change at paired primes, and (6) supplies its integral shift.

## 4. The canonical metric bound, including the nonzero cubic invariant

The coefficient-integral classical invariants are

    I_cl=12z0z4-3z1z3+z2^2,
    J_cl=72z0z2z4+9z1z2z3-27z0z3^2-27z4z1^2-2z2^3,
    Delta=(4I_cl^3-J_cl^2)/27.

After the determinant twists they are integral laws

    I_cl:B^2->R,       J_cl:B^3->R,       Delta:B^6->R.

In a unitary chart, for a tau_B-real b,

    I_cl(b)=6||b||^2,
    Delta(b)+J_cl(b)^2/27=32||b||^6,
    Delta(b)>0.                                         (12)

All norms here are in the ACTUAL metric of B. The unitary chart
establishes an embeddingwise identity; it is not an integral
change of basis. A rational determinant frame of squared norm d
gives ||f tensor omega^2||=d||f||, exactly the scale needed in (12).

Choose a nonzero tau_B-fixed rational b0 and write B=a b0 for
its fractional R-ideal a. Put

    I_J=image(J_cl:B^3->R),
    D3=N_(K/Q)(disc_R O3),       J3=N_(K/Q)(I_J).

These are positive integers: both laws are nonzero in the present
canonical branch. Explicitly their ideals are a^6 Delta(b0) and
a^3 J_cl(b0). Also

    delta_C=N(a)^(2/n) (product_sigma ||b0||_sigma^2)^(1/n).

For positive embeddingwise arrays x,y, geometric-mean
superadditivity says GM(x)+GM(y)<=GM(x+y). Apply it to (12),
including the common factor N(a)^(6/n). This gives the exact
aggregate inequality

    D3^(1/n)+J3^(2/n)/27 <= 32 delta_C^3.                 (13)

Since J3>=1,

    D3^(1/n)<=32 delta_C^3-1/27
             <=c_*:=32/96^(3/5)-1/27.                   (14)

Dropping the second term recovers the earlier bound
32 delta_C^3. No extra evenness of J_cl is assumed. For example,
the integral U-real polynomial X^3Y+X^2Y^2-XY^3 has J_cl=-11;
this example only guards against a divisibility inference and
is not asserted to be a small-slope canonical annihilator.

### A congruence forces a nonunit cubic-invariant image

There is a stronger arithmetic lower bound for J3 which does
not require J_cl to be even. Its exact coefficient formula gives

    J_cl(b)=-2z2^3 mod9.                                (14a)

For this congruence choose a rational generator b of B which
generates the module at BOTH primes over three. Also choose a
rational basis of L which is an integral basis at both primes.
Such choices exist by the projective-module Chinese remainder
argument: choose bases in the two residue-field components of
L/3L and B/3B and lift them. This does not principalize either
module globally. It is only a normalization for the proof.

Write B=a b. Then the fractional ideal a is prime to three,
and every z_i of f=b tensor omega^(-2) lies in R localized at
the primes over three. In particular N(a) is a rational
3-adic unit. This b need not be tau_B-fixed; the invariant
ideal I_J and its norm are independent of that choice.

If 3 does not divide J3, (14a) implies that z2 is a unit at
both primes over three. The field norm is a determinant over
Z localized at three, so it preserves congruences modulo nine.
As n is even, the exact ideal norm identity therefore gives

    J3=N(a)^3 N_(K/Q)(J_cl(b))
       =2^n [N(a) N_(K/Q)(z2)]^3 mod9
       =+2^n or -2^n mod9.                              (14b)

The quantity in brackets is a rational 3-adic unit, whose cube
is +1 or -1 modulo nine. All congruences in (14b) are in
Z localized at three; their left side is the positive INTEGER
norm of the integral ideal I_J. Thus no denominator or absolute
norm sign is discarded.

If 3 divides J3 instead, a prime over three has residue degree
n/2, so J3>=3^(n/2)>=9. Finally, powers of two n>=4 satisfy
n=2 or4 modulo six. In the first case (14b) gives residues
4 or5 modulo nine; in the second it gives residues 2 or7.
Consequently

    J3>=j_n,
    j_n=4 if n=2 mod6, and j_n=2 if n=4 mod6,
    D3^(1/n)<=c_n:=32/96^(3/5)-j_n^(2/n)/27.             (14c)

This strengthens the aggregate bound (13) on the actual
nonfree coefficient line. It is not a claim of a scalar
divisibility factor for every local value of J_cl.

The order discriminant in (14) bounds the maximal-field relative
discriminant as well. Computing (7), I_J and their norms uses the
acquired order and ideal matrices; no maximal-order construction
is necessary for the inequality.

## 5. An irreducible totally real cubic cannot ramify only at two

Suppose E3 is a field, so E3=K F3 for the totally real cubic
extension F3/F. At odd primes K/F is unramified. Ramification
of F3/F persists under this unramified base change. It is
therefore enough to show that F3/F cannot be unramified outside two.

The needed class-group input is stronger than odd class number.
[Horie, Proposition 3](https://www.jstage.jst.go.jp/article/tmj/59/2/59_2_259/_pdf/-char/en)
proves that the 3-primary class group of every real dyadic layer
is trivial; it is printed on page 289. His Theorem 3, page 280,
also gives the corresponding statement for the full dyadic
cyclotomic fields. We use this theorem, not Weber class number one.

Recall the existing dyadic facts: h(F) is odd, every totally
positive unit is a square, and the unique dyadic prime has a
totally positive generator

    pi=2-zeta_(2n)-zeta_(2n)^(-1).

As explained in the
[endpoint different classification](QUADRATIC_ENDPOINT_DIFFERENT_BOUND.md#5-conductor-bounds-and-concrete-exclusions),
these imply that the only nontrivial totally real quadratic
extension of F unramified outside two is F(sqrt(pi)), the next
real dyadic layer. Indeed a totally positive defining element
has ideal (pi)^e A^2 with e=0 or1; odd class number makes A
principal, and the remaining totally positive unit is a square.

If F3/F is cyclic, its only possible ramification under the
contrary hypothesis is at the unique dyadic prime. A cyclic
degree-three extension cannot ramify there: wild inertia is
a 2-group, and abelian tame inertia of order three would have
to divide the order of the multiplicative group of the two-element
residue field.
It would thus be everywhere finite-unramified, contradicting
Horie's theorem.

Otherwise its normal closure has group S3. Its quadratic
resolvent Fquad/F is totally real and unramified outside two, hence
is the next real dyadic layer. The normal closure is cyclic
of degree three over Fquad. That layer still has a unique dyadic
prime with two-element residue field, so the same inertia argument shows this
cyclic extension is everywhere finite-unramified. Horie's
theorem at the next layer again gives a contradiction.

The normal closure is totally real, so ordinary class groups
suffice; no unpriced narrow-class or ray-class calculation is
being invoked. We conclude that the irreducible spectral field
has at least one ODD ramified rational prime.                  (15)

## 6. Odd-prime restrictions and the degree-four/eight exclusions

The trace-pairing definition and (11) make disc_R(O3) stable
under conjugation. Let n=2^(a-1), m=n/2, and for odd p put

    s(p)=max(v2(p-1),v2(p+1)),
    f(p)=2^max(0,a-s(p)).

The number f(p) is its residue degree in F. Charging one
conjugation orbit of K-primes gives, exactly as in the
[existing order-ramification calculation](CANONICAL_ORDER_RAMIFICATION_RESTRICTIONS.md),

    p divides D3 ==> D3>=p^(2f(p)),
    D3^(1/n)>=p^(f(p)/m)>=p^(1/2^(s(p)-2)).              (16)

This statement applies to order nonmaximality as well as field
ramification. No whole rational-prime ideal is assumed to divide
the discriminant.

For p=3,5,11,13 the final bound is at least three. For p=7 it
is sqrt(7). Both exceed c_*. Therefore none of those primes
occurs in the order discriminant. Combining with (15), every
irreducible spectral field ramifies at an odd rational prime
at least seventeen.

For n=4, the primes three and five cost roots at least three
and five. Every other odd prime costs at least sqrt(p), hence
at least sqrt(7)>c_*. Thus there can be no odd ramification,
contradicting (15). The irreducible cubic branch is excluded
in cyclotomic degree four.

For n=8, (14c) has j_n=4 and hence subtraction sqrt(2)/27.
Put c0=32/96^(3/5), so c0^5=1024/27. Exact integer comparisons
give

    c0<207/100,       sqrt(2)>7/5,
    c8<207/100-7/135<203/100<17^(1/4).

For instance the first inequality is equivalent to
27*207^5>1024*100^5, and the last to 203^4<17*100^4.
The primes below seventeen were already excluded. Every odd
p>=17 has, by (16), root cost at least p^(2/n)=p^(1/4).
Thus no odd prime can ramify at n=8 either, contradicting (15).
The irreducible cubic branch is also excluded in degree eight.

There is no corresponding conclusion for all n. As n grows
through powers of two, c_n tends to c_*, which is larger than
17^(1/4). Larger primes with large v2(p-1) or v2(p+1) can
have still smaller conjugation-orbit costs. These are numerical
possibilities, not examples of actual canonical irreducible
fields. Neither these bounds nor Horie's class-number theorem
makes all remaining ramification disappear.

## 7. Exact scope and provenance

The source call acquiring the canonical quartic piece remains
charged separately. Everything from (1) through the order,
invariant ideals and explicit small-prime tests is fixed
polynomial in the resulting written arithmetic data. The
ramification conclusion is structural; it does not claim a
factorization-free listing of all ramified primes or all fields.

The order O3 is a new representation of the acquired cubic
spectral algebra, not an additional scalar action on the original
projected lattice. The
[exact scalar-stabilizer result](QUARTIC_SPECTRAL_PAIR_BANK.md#the-irreducible-image-has-exactly-the-original-scalar-multipliers)
still says that an irreducible spectral image has K as its
rational scalar algebra and R as its integral scalar order.
Replacing that proper image by a full O3-ideal would lose
original membership constraints.

Wood supplies the general quartic/resolvent construction;
the repository's canonical dual line, determinant twist and
spectral contraction supply the particular arithmetic input.
The explicit kappa/F1 implementation, the metric inequality
(13), the norm congruence (14b), and the stated ramification consequences are their
composition here. No uniform irreducible-branch exclusion,
minimum-capture statement or quasipolynomial exact optimizer
is claimed.
