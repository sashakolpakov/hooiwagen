# Quartic invariant tensors and the full-real-form vanishing threshold

**Review status:** author, root, Socratic peer and as-of/results auditor
completed full saved reviews of this repository copy through (10): PASS.
The mathematical body is frozen.
No mathematical program, experiment, verifier, import, build or replay
was run. No previously published mathematical body was changed.

This addresses one precise proposed gate: bound a homogeneous invariant
law on the ENTIRE U-real unit sphere, and combine that bound with the
uniform canonical estimate delta_C<=delta_0=96^(-1/5). It proves that
this gate cannot force another equation in the coefficient-integral
invariant ring. A stated low-degree universal integer-valued extension
has the same limitation. This is not a statement about exact values on
an actual canonical line, tighter measured slopes, mixed covariants or
source-specific value-ideal corrections.

The argument retains the actual canonical source and does not provide
a new ordinary minimum or short-word acquisition algorithm.

## 1. Checked source and the common-degeneration bound

Let K=Q(zeta_(2n)), R=O_K, with n>=4 a power of two. Retain the
free integral selfdual binary source, its unitary determinant
orientation and actual canonical rank-four dual C=A F from
[the quartic-Hessian readout](QUARTIC_HESSIAN_TAG_ORDINARY_BALL.md).
Write delta_C=nd(C)^2. The generator F is U-real; A is an actual
fractional ideal and need not be principal. Write I,J for
the coefficient-integral classical invariants and Delta for the ordinary
quartic discriminant. The saved identities are

    I=6||F||^2>0, J!=0, Delta>0,
    J^2+27Delta=4I^3,
    b=(I)A^2, j=(J)A^3, d=(Delta)A^6 subset R.

The [cubic-resolvent prior](CUBIC_RESOLVENT_ORDER_AND_RAMIFICATION.md) proves

    N(d)^(1/n)+N(j)^(2/n)/27<=32delta_C^3.

Consequently g=j^2+d satisfies

    N(g)^(1/n)<=(27/28)32delta_C^3<2.                (1)

At delta_0, strictness is exactly 3^12<2^5*7^5, or
531441<537824. Away from two and three,

    v_P(g)=min(2v_P(j),3v_P(b)),

so every positive such exponent is at least two. The complete saved
[invariant normalization and lift proof](QUARTIC_INVARIANT_NORMALIZATION_AND_LIFT.md)
records the common ideal and bounded pencils.
No bounded-energy tag in g^(-1) follows merely from the ideal gcd.

## 2. The nullcone flag and a local minimal two-cycle

Over a DVR of residue characteristic at least five, let F be primitive
and suppose I=J=0 in the residue field. Then Delta=0 there. Over its
algebraic closure move a double root to Y=0 and write

    F=Y^2(aX^2+bXY+cY^2).

Its invariant I=a^2 forces a=0. Thus the residue quartic has a root of
multiplicity at least three. That projective root is unique and is
defined over the residue field: separable conjugates would violate
uniqueness, and a nontrivial inseparable degree in characteristic at
least five exceeds the quartic degree. This supplies an acquired local flag;
it does not yet supply an original lattice word on that flag.

Common invariant content need not be removable by local model scaling.
For a uniformizer pi take

    F=X^4+pi X Y^3+pi^2 Y^4.

Then I=12pi^2, J=-27pi^2 and
Delta=pi^4(256pi^2-27), so the form is primitive and squarefree, with
v(I)=v(J)=2 and v(Delta)=4. Under F'=lambda F o g, g in GL_2 of the
fraction field, the invariant scale is w=lambda det(g)^2:

    I(F')=w^2 I(F), J(F')=w^3 J(F).

If F' has integral coefficients, v(w)<0 is impossible, since it would
make v(J(F')) negative. This local model is already minimal for that
weighted invariant normalization despite nonzero common degeneration.
Moreover the two exact primitive models

    F_1=pi^(-2)F(pi X,Y)=pi^2 X^4+X Y^3+Y^4,
    pi^(-2)F_1(X,pi Y)=F                             (2)

form a nullcone-neighbor two-cycle. Both have unchanged I,J,Delta;
their residue forms have respectively a triple and a quadruple root.
Blindly following only the local flag on this ALREADY MINIMAL model
gives no strict invariant descent here. This does not contradict the
established minimization algorithm: its flag-descent termination
statement presumes a nonminimal model, as stated in Fisher--Radicevic,
[Section 1, page 803](https://www.numdam.org/item/10.5802/jtnb.1050.pdf).
This DVR example is NOT a canonical-source counterexample: it proves
neither the required global U-real realization nor rank-four canonical
semistability. Additional global information remains available.

## 3. The coefficient-integral invariant ring is saturated

Let z0,...,z4 be the ordinary monomial coefficients of a binary quartic.
Put

    R_0=Z[I,J,Delta]
       =Z[U,V,W]/(V^2-4U^3+27W).                    (3)

The map to Z[z0,...,z4] is injective over Q, and hence over Z. The
relation is monic in V, giving the Z[U,W]-basis 1,V. We prove injection
after reduction modulo EVERY rational prime.

For p>=5, set z1=z3=0, c=z2, t=z0z4. Then

    I=c^2+12t, J=72tc-2c^3=6Ic-8c^3.

I and c are independent, and J is a nonconstant polynomial in c over
Fp(I); hence I,J are algebraically independent. Since 27 is a unit,
this proves the required injection for (3) modulo p.

At p=2 instead set z0=z4=0, c=z2, t=z1z3. Then

    I=c^2+t, J=ct.

The substitution t=I-c^2 makes J=Ic-c^3 nonconstant over F2(I), again
proving independence. Here too 27 is a unit.

At p=3, specialize z1=z3=0 as above. Directly,

    I=c^2, J=c^3, Delta=t(c^2-t)^2.

The first two generate the cusp algebra F3[c^2,c^3], with sole relation
J^2=I^3. Delta is transcendental over F3(c), since it is a nonconstant
polynomial in the independent t. Thus the cusp algebra with independent
Delta injects, exactly as required for (3) modulo three.

If an element of R_0 is divisible by p in the full coefficient ring,
these injections say that it already belongs to pR_0. Repeating over
all denominator primes proves saturation in Q[I,J]. The classical
characteristic-zero invariant theorem therefore gives

    Z[z0,...,z4] intersect Q[I,J]=R_0.               (4)

The same proof holds over any number-field integer ring R: reduce at
its prime ideals, extend the displayed residue-field injections, and
remove denominators locally. Equivalently the coefficient-law invariant
kernel commutes with this flat base change. Hence the coefficient-
integral invariant ring over R is R[I,J,Delta].

The characteristic-zero antecedent, in these ordinary coefficient
conventions, is Fisher--Radicevic, *Some minimisation algorithms in
arithmetic invariant theory*, [Section 1, page 803](https://www.numdam.org/item/10.5802/jtnb.1050.pdf).
It displays I, J and Delta and their characteristic-zero generation.
The modular saturation proof above supplies the integral statement;
Q-generation alone would not give Z-generation.

Every homogeneous law of coefficient degree d is consequently

    I^u J^v P(I^3,Delta),
    0<=u<=2, 0<=v<=1, d=6k+2u+3v,                 (5)

where P is homogeneous of degree k over R. The pair u,v is determined
by d modulo six. Degrees with no nonnegative k have no such nonzero
law. In particular degree6k is EXACTLY R[I^3,Delta]_k.

## 4. A reciprocal-dyadic lower bound for integer polynomials

Let J_0=(1/11,1/7), contained in [0,4/27]. For nonzero p in Z[X]
of degree at most k>=1, choose a dyadic N so that D=N/2>k, and put

    alpha=zeta_(2N)+zeta_(2N)^(-1), beta=9+alpha.

The degree of alpha is D. Its conjugates lie strictly in (-2,2),
have average zero and are not all equal. Thus beta is a totally
positive algebraic integer, beta^(-1) has all conjugates in J_0,
and GM(beta)<9 by strict AM--GM. The polynomial

    Q(T)=(9+T)^k p(1/(9+T))

is a nonzero integer polynomial of degree at most k. Hence Q(alpha)
is a nonzero algebraic integer and |Norm Q(alpha)|>=1. If
M=sup_(x in J_0)|p(x)|, the norm identity gives

    M^D>=Norm(beta)^(-k), M^(1/k)>1/9.              (6)

This argument uses neither primality searches nor numerical evaluation;
an arbitrary sufficiently large auxiliary dyadic degree proves it.

For p in R[X], deg p<=k, form the nonzero integer polynomial
P_0(X)=product_(tau:K->C) p^tau(X), of degree at most nk. Applying the
same proof with degree bound nk and using sup(product)<=product(sup)
shows

    (product_tau sup_(J_0)|p^tau|)^(1/n)>9^(-k).    (7)

For k=0 use the integral norm of the nonzero constant; the corresponding
lower bound is one, possibly with equality.

This is a classical norm/resultant obstruction. The primary literature
provides stronger estimates: Aguirre--Peral, *The integer Chebyshev
constant of Farey intervals*, [Corollary 2 and Theorem 3](https://ddd.uab.cat/pub/pubmat/pubmat_a2007vEXTRA/pubmat_a2007vextrap11.pdf), gives
t_Z([0,1/m])>=1/(m+K) with K<2.
That imported numerical bound is NOT needed for the self-contained
dyadic proof (6)--(7).

## 5. All coefficient-integral invariant degrees in the declared gate

Let Lambda(F)=I(F)^u J(F)^v P(I(F)^3,Delta(F)) be a nonzero law as
in (5), and put p(X)=P(1,X). At each embedding let Omega_tau be its
supremum absolute value on the FULL U-real unit sphere of quartics.
That sphere realizes every x=Delta/I^3 in [0,4/27]. Indeed the U-real
family X^4+Y^4+aX^2Y^2, 0<=a<=2, has ratio continuously joining
4/27 to zero; normalization to unit norm does not change this ratio.
On the unit sphere I=6 and

    |J|^2=216(4-27x).

For x in J_0 this gives |J|>=sqrt(216/7). Applying (7), or the
constant case k=0, therefore yields

    GM(Omega_tau)>=6^u(216/7)^(v/2)24^k.            (8)

Strictness holds when k>0. The canonical worst-slope vanishing test
would need GM(Omega_tau) delta_0^(d/2)<1. Instead its lower bound
factors as

    (3^(4/5))^u (3^(6/5)/sqrt7)^v (3^(2/5))^k
       >=3^(d/15)>1                               (9)

for every nonconstant law. Here d=6k+2u+3v; the k factors agree,
the u comparison is strict, and the v comparison reduces to3>sqrt7.
Thus no coefficient-integral homogeneous invariant law of ANY degree
can make THIS full-real-form/worst-slope test pass. In particular the
proposed degree6k threshold 96^(3/5)/216 is below1/9, since96^3<24^5.

This does not assert that Lambda(F) is nonzero on an actual source,
or that its actual restriction has the full-sphere operator norm.
An exactly acquired vanishing value, a tighter measured delta_C or
information correlating its embeddingwise invariant ratios is outside
the test addressed by (9).

## 6. Universal integer-valued corrections below the residue threshold

Now let Lambda be a homogeneous SL_2-invariant polynomial of degree
d>0 with coefficients in K, integer-valued on ALL coefficient tuples
R^5. This is broader than coefficient integrality, but much narrower
than integrality only on the actual canonical line C.

Assume d<=2n. The saved q-ordering coefficient/value sandwich in
[the divided-power q-ordering acquisition](DIVIDED_POWER_Q_ORDERING_VALUE_ACQUISITION.md),
equations (2)--(3), applies
to this scalar polynomial bank on R^5. Every odd residue field has
size at least2n+1>d. With pi=1-zeta and w=d-s_2(d), it gives

    pi^w C_coeff subset V_values subset R.

Consequently pi^w Lambda is coefficient-integral, still invariant and
homogeneous of degree d. Apply (9) to that law. Since Norm(pi)=2, the
geometric-mean operator norm scales by2^(w/n), so

    GM(Omega_tau(Lambda)) delta_0^(d/2)
       >=3^(d/15) 2^(-w/n)
       >=(3^(1/15)2^(-1/n))^d >1                  (10)

whenever n>=16. The last inequality follows exactly from
3^16>2^15 and 2^(1/n)<=2^(1/16). Thus universal K-coefficient
integer-valued corrections in degree at most2n cannot repair the
declared full-real-form/worst-slope test in these dimensions.

There is no rational-factor n in w: this is the dyadic q-ordering
factorial, not an ordinary integer factorial. The coefficient/value
sandwich controls every fractional coefficient, so no assumption of
a principal coefficient ideal is needed. The degree cutoff is essential:
above2n, odd residue fields may contribute additional value defects.

## 7. Exact scope and a concrete next obligation

The lower bound concerns the geometric mean of EMBEDDINGWISE SUPREMA
on the full U-real sphere, paired with delta_0. It does not replace
the actual product of evaluations on a particular canonical F by that
supremum, and does not exclude a sharper measured slope or a restricted
archimedean range. The local two-cycle does not construct a global
canonical example or prove that semistability gives no stronger fact.

The remaining concrete arithmetic possibility is to prove the existence
of a genuinely useful larger value divisor on the ACTUAL coefficient
line C, or a bounded mixed covariant/linear combination yielding a
cheaper acquired tag ideal. The universal q-ordering estimate
on R^5 is not a bound on that source-specific gain. Alternatively a
global semistability argument could relate the canonically acquired
nullcone residue flags to restricted embeddingwise invariant ratios.
No such implication or uniformly useful correction is proved here.
Computing the value ideal of a specified law on a specified source is
already covered by the q-ordering acquisition prior; what remains is
the existence of a correction with the required geometric gain.

Author, root, Socratic peer and as-of/results auditor full saved reviews
of this repository copy through (10): PASS. The mathematical body is
frozen. Previously frozen mathematical bodies remain unchanged.
