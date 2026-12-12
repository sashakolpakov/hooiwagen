# An even-mean norm-field bound and the final dyadic twist

**Status:** proved analytic continuation. Author, root, proof auditor and
as-of auditor completed full saved repository-copy reviews, including
Section 5a/(18a)--(18c): PASS. No mathematical program, experiment, import, build,
producer or replay was executed.

Let K_n=Q(zeta_(2n)), n>=4 dyadic, R_n=O_(K_n), and F_n=K_n^+.
Use an acquired compatible quadratic CM FIELD E/K_n, its actual order
O, original invertible ideal I, positive metric coefficient beta and
original-coordinate map from [quadratic-site transfer](QUADRATIC_SITE_MINIMUM_TRANSFER.md).
For the word-readout statements retain its exact selfduality identity
beta I I^dagger=Different(O/R_n)^(-1); the value-field bounds themselves
do not require an original word to have been acquired.
Write delta_n for the MAXIMAL relative discriminant exponent at the
unique dyadic prime. The actual order can have additional conductor.

Suppose gamma is dagger-fixed and totally positive, with relative
trace six and integral norm u=N_(E/K_n)(gamma). If its normalized
average c=av_(K_n)(u) is EVEN, the smallest standard coefficient field
K_m containing u satisfies

    m <= max(4,2 delta_n).                              (1)

Consequently delta_n=O(log log n) gives complete QP original-word
readout for this ENTIRE even-mean integral slice, by the existing
[low-subfield norm processor](LOW_SUBFIELD_NORM_PROFILE_READOUT.md).
The original O,I,beta and original membership tests are retained.
This is a supplied local-discriminant regime, not a consequence of
the usual delta_n<n/324 gate alone.

The parity qualification is essential. For every dyadic m>=8 there
are positive integral trace-six values with norm

    u=3+zeta_(2m)+zeta_(2m)^(-1),

of minimal standard coefficient degree m, in a globally NONSPLIT
quadratic CM extension of every K_n with n>=2m, while delta_n=0.
Section 5 proves this family exactly and realizes it in an integral
selfdual projective binary lattice with a profile-six word. It does
not assert freeness, minimum status or a small full discriminant. Thus local-only
repetition of the [one-step norm descent](NONSPLIT_PROFILE_SIX_NORM_DESCENT.md)
is false in the odd-mean branch.

The acquisition and realization routines are prior results. The new
content is the exact local tower accounting, its even-mean coefficient
field consequence, the residual odd-mean coefficient restrictions,
and the explicit final-twist obstruction.

## 1. Exact tower accounting: only one final cancellation

Fix m>=2 dyadic and a nonzero d in K_m. Track K_s(sqrt(d)) for
s=m,2m,4m,..., allowing a split local algebra. Let delta_s be its
maximal local discriminant exponent. The next-dyadic extension
K_(2m)/K_m has quadratic character psi of conductor 2m, equivalently
relative discriminant 4R_m, in the normalization of
[projector/tower descent](QUADRATIC_PROJECTOR_MINIMUM_DESCENT.md).

If chi is the local quadratic character of d, the biquadratic
conductor-discriminant formula and discriminant transitivity give

    delta_(2m)=a(chi)+a(chi psi)-2m.                    (2)

Indeed the three-character sum is a(chi)+a(chi psi)+2m;
transitivity through K_(2m) subtracts twice 2m. The residue degree
is one, so the relative ideal norm preserves the exponent. Trivial
chi or chi=psi gives a split base change and satisfies (2) directly.
An unramified nontrivial chi is also covered. The local formulas
and their normalizations are recorded in
[order ramification restrictions](CANONICAL_ORDER_RAMIFICATION_RESTRICTIONS.md).

Every quadratic character of K_m has conductor at most 2m+1.
After removing a square, choose an integral radicand of valuation
zero or one; its order basis 1,sqrt(d) has discriminant 4d of
valuation at most 2m+1. The maximal discriminant divides it.
Characters with unequal conductors have product conductor equal
to the larger one. Therefore

    delta_m<2m   ==> delta_(2m)=delta_m;
    delta_m=2m   ==> delta_(2m)=a(chi psi)<=2m;
    delta_m=2m+1 ==> delta_(2m)=2m+2.                   (3)

Since 2m+2<4m for m>1, the next character has strictly greater
conductor. Hence

    delta_(2^j m)=delta_(2m) for every j>=1.             (4)

The m=1 first step is a fixed small-degree exception. If d belongs
to a minimal standard coefficient field K_m, all exponents are
unchanged on descent down to K_(2m). Only the final descent to K_m
can have equal-conductor cancellation.

For integral d=9-u with 0<d<9, one possible final twist is

    a_m=2+zeta_(2m)+zeta_(2m)^(-1),
    K_(2m)=K_m(sqrt(a_m)).                             (5)

The product a_m d gives the same quadratic algebra upstairs.
Its artificial values 6+/-sqrt(a_m d) are integral, positive and
of trace twelve because 0<a_m d<36. This changes only a value-field
description. It does not transport an original word, ideal or
metric, nor permit applying a profile-six theorem to profile twelve.

At odd primes the cyclotomic tower is unramified, so maximal odd
discriminant exponents extend unchanged. If delta_* is the stable
upper exponent, then

    D_(n,odd)=D_(m,odd)^(n/m),
    D_(n,max)=2^(delta_*) D_(m,odd)^(n/m), n>=2m.        (6)

The normalized odd discriminant root is invariant. An actual
nonmaximal order only enlarges the field discriminant.

## 2. Real radicands and the even-mean bound

Complete F_m and K_m at their unique dyadic primes. For m=2 take
F_2=Q. The absolute ramification index of F_m is m/2; K_m/F_m
has ramification index two and quadratic character chi_0 of
conductor two. For d in F_m^times,

    v_(K_m)(d)=2v_(F_m)(d),
    delta_m=a(chi)+a(chi chi_0)-2,                     (7)

where chi is the character of F_m(sqrt(d))/F_m. The second formula
follows by the same three-character and transitivity argument;
its split exceptional cases also hold directly.

If v_(F_m)(d) is even, remove an F_m-square to make d a unit.
The integral order with basis 1,sqrt(d) has discriminant of
valuation m, so a(chi)<=m. Since a(chi chi_0)<=max(a(chi),2),
(7) gives delta_m<=2m-2. If v_(F_m)(d) is odd, normalize d to
pi_F times a unit. Its Eisenstein basis is maximal: the terms
in a+b sqrt(d) have opposite valuation parities, so integrality
forces both coefficients integral. Its conductor is m+1>2,
and (7) gives delta_m=2m. Thus, including m=2,

    v_(F_m)(d) even ==> delta_m<=2m-2;
    v_(F_m)(d) odd  ==> delta_m=2m.                    (8)

For a real radicand the final cancellation in (3) is exactly
v_(K_m)(d)=2 modulo four.

Now return to an integral trace-six norm u with even mean c.
Gamma is maximal-order integral by X^2-6X+u; no actual-O
integrality is assumed. The central case gamma=3 has odd mean
u=9, so it is absent. Hence 0<u<9 and d=9-u>0 at every embedding,
and E=K_n(sqrt(d)).

Let K_m be the smallest standard field containing u. Integrality
descends because R_n intersect K_m=R_m, as do reality and the
positive bounds. There is nothing to prove when m<=4. Otherwise
write the integral real Fourier expansion

    u=c+sum_(1<=j<m/2) a_j t_j,
    t_j=zeta_(2m)^j+zeta_(2m)^(-j).

Modulo the dyadic prime every paired term vanishes. Since c is
even, d is a unit. Formula (8) gives delta_m<2m, so every tower
step preserves it and delta_m=delta_n. The algebra
E_m=K_m(sqrt(d)) is nonsplit, since a split algebra could not
become the nonsplit E upstairs. Its values 3+/-sqrt(d) are
integral positive trace-six values of norm u.

If delta_n<m/2, the proved
[primitive exclusion](NONSPLIT_PROFILE_SIX_NORM_DESCENT.md)
forces u into K_(m/2), contradicting minimality. This proves (1).
The same argument works without even mean whenever the minimal
coefficient field has v_(F_m)(9-u) even.

## 3. Exact composition with the existing readout

For delta_n=O(log log n), choose the largest standard coefficient
field of degree at most min(n,max(4,2delta_n)); the fixed small
degrees are handled directly. All possible fields in (1) lie
inside it. A supplied upper bound on delta_n can replace delta_n,
including the dyadic valuation of the actual order discriminant.
If computed, maximal-order and local arithmetic retain the existing
fixed-bit acquisition charges.

The [complete low-subfield processor](LOW_SUBFIELD_NORM_PROFILE_READOUT.md)
enumerates all positive integral norm candidates of house at most
nine in that coefficient field, tests X^2-6X+u in the ACTUAL E,
checks positivity and actual codifferent membership, and prices all
remaining ideal allocation, generator, phase and original-membership
tests. Filter the norm candidates to even mean. Its fixed-profile
bound has the form

    m_0^O(1) 2^O(9^(m_0)) poly(n,b),                  (9)

where m_0 is the chosen coefficient degree and b is the original
written input length; the polynomial exponent in b is fixed.
At m_0=O(log log n) this is QP. All failed candidates are charged.

This supplies complete original-word decision/search for the
even-mean integral trace-six slice. It is not a global minimum
algorithm. Neither the original ideal nor its metric descends.
The usual small-D hypothesis only yields delta_n<n/324; it does
not by itself make the degree bound (1) polylogarithmic.

## 4. Odd-mean final-twist pruning

Suppose now c is odd, u is noncentral, and its minimal coefficient
degree satisfies m>max(4,2delta_n). Then c is one of 1,3,5,7.
By (8) and minimality, v_(F_m)(d) must be odd, delta_m=2m,
and n>=2m. The exact tower identity gives

    d'=(2+t_1)d integral,
    delta(K_m(sqrt(d'))/K_m)=delta_n<m/2.              (10)

The twisted field is nonsplit; otherwise the original field would
split upstairs. The [integral-basis square-precision lemma](DYADIC_SPARSE_NORM_RIGIDITY.md)
shows that d' is square modulo 2R_m. This uses its integral radicand
and local discriminant, not a higher-profile primitive theorem.

In R_m/2R_m=F_2[x]/(x^m+1), the square image consists exactly of
even physical exponents. The odd part of d' is
(x+x^(-1))d_even. Write d_even=e(x^2); its constant is zero
because 9-c is even. Therefore

    (y+1)e(y)=0 in F_2[y]/(y^(m/2)+1).                 (11)

The kernel is spanned by 1+y+...+y^(m/2-1), whose constant is one.
Thus e=0. Disjoint paired Fourier supports imply that EVERY even
Fourier coefficient of u is even. The integral coefficient bound
sum a_j^2<=9 permits at most two such lags, each of magnitude two.

### Two even lags are impossible

Their normalized relative trace is e=c+2v, with
v=epsilon t_j+eta t_k, distinct even lags and signs epsilon,eta.
Then 0<e<9, av(v)=0 and av(v^2)=4. The variance bound
av(v^2)<=c(9-c)/4 excludes c=1 and7. For c=3 or5, equal two-adic
valuations r of j,k give a sign-flipping automorphism
zeta -> zeta^(1+m/2^r). Hence |v|<3/2 or |v|<2, again impossible.

For unequal valuations put M_i=av(v^i). Individual cubic traces
vanish, and at most one mixed cubic survives, when a frequency
is the fold of twice the other. Mixed fourth terms of types (3,1)
vanish. The (2,2) trace is four: a complementary-frequency collision
would require equal valuations. Individual fourth moments are six,
except for the single possible lag m/4, where it is four. Thus

    M_3 in {0,+6,-6},       M_4>=34.                   (12)

For -a<v<b, averaging (v+a)(b-v)(v-r)^2>=0 and optimizing the
real r, using M_1=0,M_2=4 and ab>4, gives

    M_4<=4ab+(b-a)M_3-(M_3-4(b-a))^2/(ab-4).           (13)

At c=3, (a,b)=(3/2,3), the right side is
18+(3/2)M_3-2(M_3-6)^2, at most27 on the three possibilities.
At c=5, (a,b)=(5/2,2), it is
20-M_3/2-(M_3+2)^2, at most16. Both contradict (12).

### The residual means and supports

For one even lag, e=c+2epsilon t_j has extreme conjugates
c+/-4cos(pi/s), where zeta^j has order2s and s>=4 is dyadic.
Positivity allows c=5; it allows c=3 only for s=4, j=m/4;
and it excludes c=1 and7. At c=3 the even part
e=3+/-2sqrt(2) is a totally positive UNIT. Write u=e+f with
f negated by the deck involution. Positivity gives |f|<e at
every embedding. Then f/e is integral of house less than one,
forcing f=0 by its integer norm. This contradicts minimal m>4.

With no even lag, write u=c+f. At c=1, |f|<1 is incompatible
with nonzero integral Fourier variance. At c=7, |f|<2 forces
one odd coefficient +/-1, so u=7+/-t_a. But d=2-/+t_a is a
square in K_(2m), contradicting nonsplit E upstairs. A constant
norm already has smaller coefficient field.

The remaining possibilities are therefore

    c=3: no even lag; at most four odd coefficients +/-1;
    c=5: no even lag, odd coefficient energy<=7;
         or one even coefficient +/-2, odd energy<=5.  (14)

At c=3, |f|<3 gives odd energy<=4; a coefficient of magnitude two
would be the only term and exceed this house bound for primitive
odd frequency and m>=8. At c=5 with no even lag, |f|<4 gives
energy<=7; with one even lag the full bound9 leaves energy<=5.
These are value-bank restrictions, not an ideal-realization theorem.

## 5. A genuine profile-six final-twist obstruction

For any dyadic m>=8 put t=zeta_(2m)+zeta_(2m)^(-1), and set

    u=3+t,        d=6-t,        psi=2+t,
    E_n=K_n(sqrt(d)),        n>=2m dyadic.              (15)

All conjugates of u lie in (1,5), and those of d in (4,8).
The integral values 3+/-sqrt(d) are positive with trace six
and norm u. The minimal standard coefficient degree of u is m.

Locally at two, d psi=16-(t-2)^2. Since
t-2=zeta^(-1)(zeta-1)^2, its valuation in K_m is two.
The integral candidate a=i(t-2) satisfies

    v_(K_m)(d psi-a^2)=4m>2(m+2)=2v_(K_m)(2a).          (16)

Hensel's square-root criterion makes d psi a square in the
dyadic completion. Since psi becomes square in K_(2m), E_n
is locally split at two for every n>=2m. Thus delta_n=0.

It remains to prove GLOBAL nonsplitting, including at every
higher tower. Put q=m/2 and alpha=3+2sqrt(2). Define positive
integers A_r,B_r by alpha^r=A_r+B_r sqrt(2), so
A_r^2-2B_r^2=1. The minimal polynomial of t is 2T_q(X/2),
where T_q is the Chebyshev polynomial. Consequently

    Norm_(F_m/Q)(d)=2A_q,
    Norm_(F_m/Q)(psi)=2,
    Norm_(F_m/Q)(d psi)=4A_q.                          (17)

Since q is a power of two at least four, the recurrence
A_(2r)=2A_r^2-1, starting from A_1=3, gives A_q=1 modulo3.
Thus 2A_q is not a square. Moreover the Pell identity gives

    A_q=4B_(q/2)^2+1,                                 (18)

strictly between consecutive squares. Hence 4A_q is not a
square either. A square root in K_m of a totally positive
radicand in F_m lies in F_m, and a root of an integral radicand
is integral. The two norm tests show that neither d nor d psi
is a square in K_m. Thus K_m(sqrt(d)) is neither split nor
the next cyclotomic extension. Since K_n/K_m is cyclic with
unique quadratic subfield K_(2m), d stays nonsquare for every
n>=2m.

The positive radicand makes E_n compatible CM. Thus this family
has positive integral trace-six values, mean three, arbitrarily
large minimal coefficient degree, and delta_n=0. The following
construction realizes those values in projective selfdual lattices.
No small full-discriminant or optimization lower bound is asserted.

### 5a. Actual projective selfdual realization at every n>=2m

The odd rational primes supporting the value and different come
in conjugate pairs already at K_(2m). Put eta=1+sqrt(2) and
phi=(1+sqrt(5))/2. The norm formulas are

    Norm_(F_m/Q)(d)=eta^m+eta^(-m),
    Norm_(F_m/Q)(u)=phi^m+phi^(-m).                    (18a)

The first is (17); the second follows from 2T_(m/2)(3/2)
and phi^2=(3+sqrt(5))/2. An odd prime dividing either
integer makes the corresponding reduced unit have order
exactly 4m: its 2m-th power is -1, and 4m is a power of two.

For eta, if 2 is square modulo p, eta lies in F_p, so
p=1 modulo 4m. If 2 is nonsquare, Frobenius takes eta to
-eta^(-1), implying p=2m-1 modulo 4m. But this is -1 modulo8,
where 2 IS a quadratic residue, a contradiction. Hence every
odd d-prime is 1 modulo 4m. For phi the same argument gives
p=1 or 2m-1 modulo 4m according as 5 is square or nonsquare.
The ramified case p=5 is impossible: the reduced phi=1/2
has order four, not 4m. Reductions are in an algebraic
closure of the finite field; all prime multiplicities are covered.

Neither subgroup generated by these residues modulo 4m contains
-1: they are {1} or {1,2m-1}. For n>=2m, reducing the
decomposition group <p> modulo 4m shows that complex conjugation
fixes NO K_n-prime above them. Every E_n-prime above them is
likewise exchanged by dagger, since dagger moves its base prime.

Let S_n be the maximal order of E_n and gamma=3+sqrt(d).
The integral ideal T=(gamma) Different(S_n/R_n) is dagger-stable.
Every odd prime in its support lies above a rational divisor
of one of the norms in (18a): the relative field discriminant
divides the order discriminant 4d, and Norm_(E_n/K_n)(gamma)=u.
At two, E_n is locally split, so the different is a unit;
gamma is a unit because v_(K_n)(sqrt(d))=n/m>0 and 3 is a unit.
Thus T has no dyadic factor and only dagger-exchanged odd support.

For each pair P,P^dagger choose one member and put its entire
target exponent into B. This gives an integral invertible
S_n-ideal satisfying B B^dagger=T. Set

    I=B^(-1),        beta=gamma,
    beta I I^dagger=Different(S_n/R_n)^(-1).            (18b)

The Hermitian form H(x,y)=Tr_(E_n/K_n)(beta x y^dagger) is
positive, integral and selfdual on I by the exact codifferent
identity (18b). The R_n-module I is projective of rank two.
Since B is integral, 1 belongs to I, and

    H(1,1)=6,       N_(E_n/K_n)(beta)=u.               (18c)

This constructs an actual marked integral selfdual binary input
with a constant-profile-six word, not a transformation of an
arbitrary supplied lattice. Field/order acquisition, factorization
and prime-ideal arithmetic have the existing fixed-bit charges of
[maximal-order readout](MAXIMAL_ORDER_PROFILE_READOUT.md); no search
through the orientations is required. It asserts neither freeness
nor that this word is shortest, nor any canonical-source condition.
In particular no D^324<2^n claim is made. The full odd discriminant
and original-module arithmetic remain essential to a uniform
argument beyond the local-only descent disproved here.

### 5b. The full discriminant is an exact squarefree-part question

The odd discriminant of this family can also be computed exactly.
Keep q=m/2 and A_q from (17), and define

    a_q=product_(p prime, v_p(A_q) odd) p.              (18d)

This is the ODD-EXPONENT squarefree part, not the product of all
prime divisors. Even positive multiplicities do not enter (18d).

Every odd p dividing A_q is 1 modulo 4m by Section 5a, and hence
splits completely in K_m. Exactly two primes above p divide d:
the residue values of zeta are the distinct roots 3+/-2sqrt(2)
of X^2-6X+1. Both have order 2m, since they are the squares
of the order-4m reductions of eta and its inverse. Complex
conjugation exchanges these two primes, and the real element d
has equal valuations at them. The identity
Norm_(K_m/Q)(d)=(2A_q)^2 therefore makes each valuation v_p(A_q).

At an odd local prime, the maximal quadratic discriminant exponent
is one precisely when the radicand valuation is odd. Removing a
local square leaves either a unit, whose order discriminant is a
unit, or a valuation-one Eisenstein radicand with maximal basis
1,sqrt(d). Thus the odd discriminant norm at K_m is a_q^2.
The tower is unramified at odd primes; the aggregate logarithmic
norm is multiplied by n/m. Since the dyadic exponent upstairs is
zero, the maximal relative field discriminant has absolute norm

    D_(n,max)=a_q^(2n/m),
    D_(n,max)^(1/n)=a_q^(2/m).                         (18e)

Consequently its strict small-discriminant gate is exactly

    D_(n,max)^324<2^n  iff  a_q^648<2^m.               (18f)

It is independent of the higher tower degree n. Nonmaximal orders
can only enlarge D by their conductor factor. The construction in
Section 5a itself uses the maximal order, so it adds no conductor.

Equation (18) proves that A_q is not a square. All its odd prime
divisors are 1 modulo 4m, and A_q is odd. Therefore

    a_q>=4m+1,
    D_(n,max)^(1/n)>=(4m+1)^(2/m).                    (18g)

This excludes the strict gate whenever (4m+1)^648>=2^m, but does
not exclude it uniformly as m grows. A uniform exclusion through
(18e) needs an additional bound a_q^648>=2^m. Exponential growth
of the full Pell value A_q does not prove that assertion, because
even prime multiplicities disappear from the discriminant. No
squarefreeness assumption or uniform exponential lower bound on
a_q is used here. In particular the family is not asserted to
pass the small-full-discriminant gate.

The exact discriminant calculation has author/root/peer saved
working-proof reviews with PASS. Repository-copy review of this
addition is recorded separately below.

## 6. Higher profiles do not inherit the even-mean theorem

The profile-six primitive exclusion is essential in Section 2.
Already at profile ten, an even mean and delta_n=0 do not force
a small coefficient field. For n>=8 set

    d=9+4t_1,       E=K_n(sqrt(d)),
    gamma=5+sqrt(d),  sigma(gamma)=5-sqrt(d).            (19)

All conjugates have 1<d<17<25. The integral element
omega=(1+sqrt(d))/2 satisfies
omega^2-omega-(2+t_1)=0, whose discriminant d is a dyadic unit.
Thus the maximal dyadic exponent is zero.

The minimal polynomial of t_1 has constant term two for n>=8:
start from X^4-4X^2+2, and square and subtract two at each next
degree. Its even degree gives Norm_(F_n/Q)(t_1)=2. Hence
Norm_(F_n/Q)(d)=2 modulo3. A square root of positive d in K_n
would lie in F_n and be integral, contradicting this nonsquare
integer norm. Therefore E is genuinely nonsplit and compatible CM.

The values in (19) are positive and integral, of trace ten and
norm 16-4t_1. That norm has even average sixteen and full standard
coefficient-field degree n. This value-field control rules out
silently substituting an arbitrary higher fixed profile into (1),
including when considering the artificial twist in Section 1.
No original lattice realization is asserted for this control.

## 7. Final scope and review record

The new positive algorithmic consequence is complete readout of the
even-mean integral profile-six slice when delta_n=O(log log n), with
the original order, ideal and metric retained and all failures charged.
For larger delta_n, (1) remains an exact field-degree bound. The
odd-mean pruning (14) is necessary, and (15)--(18c) show that local
dyadic data alone cannot force repeated descent of all such values.
No general QP allocation selector, nonintegral-value completeness,
or global minimum recovery is inferred.

Author, root, proof auditor and as-of auditor: full saved repository-copy
PASS for the published core, including the actual projective realization
(18a)--(18c), and for the subsequent exact-discriminant addition
(18d)--(18g). Mathematical text frozen.
