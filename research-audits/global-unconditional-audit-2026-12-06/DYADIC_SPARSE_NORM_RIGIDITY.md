# Dyadic discriminant forces a high-precision square radicand

Small actual discriminant forces precise dyadic square congruences on
an integral profile norm. These give coefficient and value-region
exclusions. An explicit sparse tower family also shows why local
precision alone cannot replace the full discriminant condition.

Author, root, proof auditor and as-of auditor completed full saved-text
reviews of this repository copy, including Section 2a, with PASS.
No mathematical program, experiment, import, producer, verifier, build
or replay was executed.

Let K=Q(zeta_(2n)), n>=4 dyadic, R=O_K. Its unique dyadic prime has
uniformizer pi and normalized valuation v_pi(2)=n. Let d in R be a
nonzero integral radicand, E=K[T]/(T^2-d) quadratic etale, and S its
maximal order. Let delta be the exponent of the maximal local relative
discriminant. If delta<2n, then

    d is a square modulo pi^{2n-delta+v_pi(d)}.      (1)

This is a necessary condition, not a field-splitting criterion.

## 1. Direct integral-basis proof

Over the COMPLETED local DVR A=hat(R_pi), choose an integral basis
1,omega of S tensor_R A.
Write t=Tr(omega), q=Norm(omega), Delta=t^2-4q. Its valuation is delta.
Since q is integral and delta<2n, necessarily 2v_pi(t)=delta.
The element theta=sqrt(d) is integral and trace zero. Write
theta=a+b omega with a,b in A. Then

    2a+bt=0,
    d=b^2 Delta/4,
    d-a^2=-b^2 q,
    2v_pi(b)=v_pi(d)+2n-delta.                     (2)

The last two identities prove (1). They also show delta and v_pi(d)
are even under these hypotheses. The proof covers a split completed
algebra as well as a field. In the split case take the usual integral
idempotent basis; Delta is a unit. The residue of a can be represented
by an element of R at the stated finite precision.

If O is a nonmaximal actual order and D=Norm_K(disc_R(O)), then its
dyadic exponent delta_O is at least delta. Thus (1) remains valid
with the weaker precision 2n-delta_O+v_pi(d), whenever delta_O<2n.
In particular D<2^n implies delta<n and

    d is a square modulo 2R.                       (3)

The proof uses maximal-order integrality of theta; it does not assume
theta belongs to the actual O. Written local bases and arithmetic have
the already charged fixed-bit acquisition cost. For the necessary
coefficient test (3), no local root acquisition is needed.

## 2. A sparse-norm restriction at profile six

Use the actual quadratic-order conventions of
[quadratic-site transfer](QUADRATIC_SITE_MINIMUM_TRANSFER.md).
Suppose gamma is an integral positive dagger-fixed relative-trace-six value, and
u=Norm_(E/K)(gamma) belongs to R. Put d=9-u and theta=gamma-3.
If gamma is noncentral, d is nonzero, and the preceding proof applies
to the actual quadratic value algebra. In the real basis write

    u=c+sum_{j=1}^{n/2-1} a_j (zeta^j+zeta^(-j)),
    c,a_j in Z.                                   (4)

In R/2R=F_2[X]/(X^n+1), the image of squaring consists exactly of
the polynomials with only EVEN exponents. Indeed squaring maps X^j
to X^{2j}, and reducing an exponent modulo even n preserves parity;
conversely each even monomial has a square preimage. Since 9 is
constant, (3) implies

    a_j is even whenever j is odd.                 (5)

There is no cancellation between the coefficients at j and n-j:
the real basis has j<n/2, and zeta^(-j)=-zeta^{n-j}.

The coefficient estimate in the
[complete value menu](QUADRATIC_NORM_TENSOR_PROFILE_EXCLUSION.md)
uses only integrality and 0<u<9: av(u^2)<9c and integer c give
sum a_j^2<=9 for nonconstant u. Hence at most TWO odd lags are nonzero, and every
nonzero odd-lag coefficient is +2 or -2. The positivity argument below
reduces TWO to ONE. This prunes that acquired
menu; it does not replace its remaining coefficient choices or solve
general quadratic-field realization.

For example u=6+zeta+zeta^(-1) has all conjugates strictly between
four and eight and d=3-zeta-zeta^(-1) has all conjugates between one
and five. Its odd coefficient is 1, so every actual quadratic value
order realizing this radicand has D>=2^n. This exclusion needs no
factorization estimate for its odd-prime norm.

Under D^324<2^n, (1) gives the stronger precision almost pi^{2n}, not
merely pi^n. Turning that precision into further cheap sparse
coefficient restrictions is open here; no global field exclusion is
asserted. Prior [dyadic square readout](../../DYADIC_SQUARE_READOUT.md)
and [low-dimensional norm windows](../../LOW_DIMENSIONAL_NORM_WINDOW.md)
already acquire supplied local square roots. The present observation
composes the local discriminant basis identity with the sparse norm menu.

### 2a. Positivity permits at most one odd lag

For an integral nonconstant norm u with 0<u<9 at every embedding,
two distinct odd-lag coefficients of magnitude two are impossible.
There are already at most two by the preceding coefficient cap. If
both occur, write their odd part as

    f=2(epsilon t_a+eta t_b),
    t_j=zeta^j+zeta^(-j), epsilon,eta in {+1,-1}.

The deck automorphism zeta -> -zeta fixes the even part and negates f.
Both values of u lie in (0,9), so |f|<9/2 at every embedding. At n=4
only one odd representative exists. For n>=8, Galois/sign normalization
of the distinct odd representatives gives f=+/-2g with

    g=t_1+s t_c,
    s=+/-1, c odd, 3<=c<n/2.

The normalized trace moments are

    av(g^2)=4,
    av(t_1^2 t_c^2)=4-2*1_{c=n/2-1},
    R=av(t_1^3 t_c+t_1 t_c^3)
      =2*1_{c=3}-2*1_{3c=n-1 or n+1},
    av(g^4)=36-12*1_{c=n/2-1}+4sR.

These follow by expanding t_a t_b=t_(a+b)+t_(a-b) and the power-basis
trace. At the complementary c=n/2-1, R=0; for n=8 its two contributions
cancel. Otherwise |R|<=2. Therefore av(g^4)>=24 in every case, and

    max_embedding |f|^2
       >=av(f^4)/av(f^2)>=24>81/4.

This contradicts |f|<9/2. Consequently under D<2^n the integral
profile-six norm has at most ONE nonzero odd real Fourier coefficient,
and that coefficient is +2 or -2. This is a necessary value restriction,
not a classification of all remaining even coefficients or fields.

## 3. A separate small-house restriction on nonsplit values

Assume E/K is a FIELD and gamma is noncentral, integral, positive and
dagger-fixed, with relative trace six. Put theta=gamma-3 and u=Norm(gamma).
Then E=K(theta), sigma(theta)=-theta and theta^2=9-u. If every embedding
of u is at least five, every conjugate of theta is real and lies in
[-2,2]. Choose a root xi of

    X^2-theta X+1=0.                               (6)

It is an algebraic integer and all its conjugates have modulus one.
Consequently xi is a root of unity: the monic polynomials of its powers
have bounded integral coefficients and bounded degree, so only finitely
many conjugates of powers occur, forcing two powers to coincide. This
is the elementary Kronecker argument. Also theta=xi+xi^(-1), so

    [K(xi):K]<=4.                                 (7)

Write 2n=2^a, a>=3, and let the EXACT order of xi be 2^b m, m odd.
The coprime-conductor degree formula gives

    [K(xi):K]=2^{max(0,b-a)} phi(m)<=4.

Thus m is 1,3 or5. When this degree is four, theta having degree two
over K means a nontrivial K-automorphism fixes theta. The two roots of
(6) force that automorphism to send xi to xi^(-1). It must fix the
shared roots of unity of order 2^{min(a,b)}; inversion does this only
when b<=1. Thus every degree-four case is eliminated except m=5,b<=1.
That remaining theta is a signed primitive fifth-root real trace,
with relative K-trace +1 or -1. It contradicts Tr_(E/K)(theta)=0.

In degree two, m=1 gives exactly the next dyadic field
K(zeta_(4n)). The other possibility is m=3,b<=a, where write
xi=v omega^e, with v a primitive 2^b-th root in K, omega a primitive
cube root and e=1 or2. The nontrivial K-automorphism exchanges omega
and omega^(-1), so

    Tr_(K(xi)/K)(theta)=-(v+v^(-1)).

This vanishes only when v^2=-1, hence b=2. Then theta=+sqrt(3) or
-sqrt(3), E=K(sqrt(3)) and u=6. Degree one cannot occur because
theta is nonzero and has relative trace zero. We have proved

    all conjugates of u>=5, E/K nonsplit
       => E=K(zeta_(4n)) or K(sqrt(3)).             (8)

The first field has maximal relative discriminant 4R, as in the
[exact phase classification](MAXIMAL_ORDER_PROFILE_READOUT.md).
The second is
ramified at every base prime over3 with exponent one, so its relative
discriminant norm is at least 3^n. Every actual order has larger or
equal discriminant. Therefore

    D<3^n, E/K nonsplit, gamma noncentral
       => SOME conjugate of u is strictly below5.  (9)

In particular (9) holds under the tiny-discriminant menu gate. This
is an exclusion of a region of the value bank, not a proof that all
remaining nonsplit values are absent. The split case is deliberately
excluded: nonconstant K-valued roots, for example 3 plus or minus
zeta+zeta^(-1), give split values with norms bounded below by five.

The argument uses only supplied value arithmetic, the elementary
Kronecker theorem and the already proved next-dyadic/odd-prime
discriminant formulas. It does not assume class number one or infer
a discriminant lower bound for arbitrary bounded radicands.

## 4. Exact dyadic defect of a sparse Fermat-norm candidate

Consider

    d=5+2(zeta+zeta^(-1)),
    u=4-2(zeta+zeta^(-1)).                         (10)

All conjugates of d and u are positive, d<9, and their sum is nine.
Also d=(2+zeta)(2+zeta^(-1)), so Norm_K(d)=(2^n+1)^2. This odd norm
alone need not give a useful squarefree discriminant bound. Nevertheless,
for n>=8 the EXACT maximal dyadic discriminant exponent is

    delta=n-2.                                    (11)

To prove it, put eta=1+zeta, i=zeta^(n/2), h=(1+i)eta and a=1+h.
Then v(eta)=1, v(1+i)=n/2, and a is a local unit. Since
d=1+2zeta^(-1)eta^2 and h^2=2i eta^2,

    d-a^2=2(zeta^(-1)-i)eta^2-2h.

The first term has valuation n+3: zeta^(-1)-i is a unit times
1-zeta^(n/2+1), and the exponent is odd. The second term has valuation
n+n/2+1, strictly larger for n>=8. Thus r=v(d-a^2)=n+3 is odd and
less than 2n.

This r is the maximal possible square precision. For another local
integral a', put b=a'-a. If v(b)<n, then
v((a+b)^2-a^2)=2v(b), an even integer. If v(b)>=n, that difference
has valuation at least 2n. Neither case can cancel the odd leading
error r. Any square approximating the unit d must itself be a unit,
so considering integral a' suffices.

For a direct integral-basis computation set s=(r-1)/2=(n+2)/2 and
omega=(sqrt(d)-a)/pi^s over the COMPLETED base DVR. Its equation is

    X^2+(2a/pi^s)X+(a^2-d)/pi^(2s)=0.

The linear coefficient has valuation n/2-1>0 and the constant has
valuation one. It is Eisenstein. Consequently omega is a uniformizer
of the ramified quadratic extension, and 1,omega is a maximal integral
basis: in b+c omega the two terms have valuations of opposite parity,
so integrality forces both base coefficients integral. The basis
discriminant is 4d/pi^(2s), of valuation 2n-2s=n-2. This proves (11)
without invoking a separate defect formula.

At n=4, zeta+zeta^(-1)=sqrt(2). Take c=i(1+sqrt(2)). Then
d-c^2=4(2+sqrt(2)) has dyadic valuation ten, exceeding 2v(2c)=8.
The elementary Hensel criterion therefore makes d a square in the
completed K, and its dyadic discriminant exponent is zero. The odd
part is exact: Norm_K(d)=17^2, the prime17 splits completely in K,
and the factors 2+zeta and 2+zeta^(-1) vanish at two distinct primes,
each to exponent one. The quadratic extension is tamely ramified
with discriminant exponent one at each, and unramified elsewhere.
Thus its maximal relative discriminant norm is 17^2.

For n>=8, every actual order in this quadratic field has D>=2^(n-2);
at n=4 it has D>=17^2. Hence (10) never satisfies D^324<2^n. This is
an explicit candidate exclusion, not a theorem about every sparse
norm or an enumeration of Fermat-number prime factors.

## 5. Sparse almost-mod-four does not force square modulo four

The full discriminant, not just its dyadic part, is essential for any
stronger upgrade from sparse local data. Fix K_0=Q(zeta_16), degree8,
and d_0=5+2(zeta_16+zeta_16^(-1)). Section4 gives local discriminant
exponent six. Its two odd discriminant primes lie above257, each to
exponent one: Norm_K0(d_0)=257^2, and 257 is prime with the two distinct
roots -2,-1/2 for the factors 2+zeta_16 and 2+zeta_16^(-1).

Embed this element up the standard dyadic tower into K=Q(zeta_(2n)),
where 8 divides n. Thus

    d=5+2(zeta^(n/8)+zeta^(-n/8)),
    u=4-2(zeta^(n/8)+zeta^(-n/8)).                 (12)

The maximal DYADIC discriminant exponent remains exactly SIX at every
tower level. Here is the local conductor-discriminant proof. At a step
from degree m to degree2m, the next-dyadic quadratic character has
conductor2m. The d-character has conductor6. Their conductors are
unequal, so the product character has conductor2m as well. The
biquadratic discriminant exponent over the lower base is 6+2m+2m.
Transitivity subtracts twice the next-dyadic discriminant exponent,
leaving6 for the relative upper quadratic extension. Residue degree
in this totally ramified tower is one, so this is the upper normalized
exponent itself. Induction proves the claim. These are precisely the
local quadratic conductor/discriminant and tower identities already
used in [canonical-order ramification restrictions](CANONICAL_ORDER_RAMIFICATION_RESTRICTIONS.md).

For n>=2048, this gives delta=6<n/324. Section1 shows that d is square
modulo pi^(2n-6). Nevertheless it is NOT square modulo4R: if d=a^2
modulo4, then (sqrt(d)-a)/2 is integral and its basis discriminant d
is a unit, forcing the quadratic algebra to be unramified or split,
contrary to its positive local discriminant exponent six.

This is already a real, positive, bounded, very sparse radicand. Its
square residue modulo2 is represented by a_0=1, and

    (d-a_0^2)/2 mod2=zeta^(n/8)+zeta^(-n/8)

has only TWO physical terms. Therefore no principle based solely on
bounded coefficient support, a sparse mod-two root and precision
2n-delta with delta<n/324 can force an exact mod-four square.

The example does not pass the FULL tiny-discriminant gate. The dyadic
tower is unramified at odd primes, so the odd discriminant ideal above
257 extends with unchanged local exponent. Its norm becomes

    257^(n/4),  D_max=2^6 257^(n/4).               (13)

Thus D_max^(1/n)>257^(1/4)>4. A useful further theorem must use this
global discriminant information, or a priced recursion in the actual
coefficient subfield. This counterexample does not rule out either.
The [small-coefficient-field readout](LOW_SUBFIELD_NORM_PROFILE_READOUT.md)
provides one complete QP branch when the norm lies in a field of
degree O(log log n), with fixed profile and the original module retained.

The local integral-basis proof, elementary Kronecker argument and
explicit examples are the proved scope here. No sparse-polynomial
Mahler bound is converted into an odd discriminant lower bound.
All four reviewers completed full saved-text reviews of this repository
copy, including Section 2a, with PASS. No mathematical execution was used.
