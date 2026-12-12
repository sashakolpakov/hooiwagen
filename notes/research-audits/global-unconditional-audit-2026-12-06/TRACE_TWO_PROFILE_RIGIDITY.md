# Low-trace profiles and an acquired dyadic norm obstruction

Every integral marked dyadic module has only n possible Hermitian values
through squared energy two. This is a corollary of the existing
[SMALL_ENERGY theorem](../../SMALL_ENERGY.md), not new unrestricted SVP
coverage. It gives a polynomial-size profile bank at all ring ranks, three
input-derived trace observables distinguishing its members, and a compact
root polynomial. An elementary dyadic norm test also gives an exact
minimum-three certificate on a growing unary family.

## Exact list of positive integral field values

Let n>=2 be dyadic, zeta=zeta_(2n), E=Q(zeta), F=E^+, R=Z[zeta], and
av=Tr_(E/Q)/n. Put m=n/2. Every alpha in O_F has a unique expression

    alpha=a0+sum_(j=1)^(m-1) a_j (zeta^j+zeta^(-j)),  a_j in Z.       (1)

Conjugation in the integral power basis imposes a_(n-j)=-a_j and a_m=0.
The normalized trace is a0, so a totally positive integral alpha has
positive INTEGER normalized trace.

The complete list with av(alpha)<=2 is

    1;   2;   2 +/- (zeta^j+zeta^(-j)),   1<=j<m.    (2)

These are n distinct elements. The nonconstant ones equal |1+/-zeta^j|^2
and are totally positive: no embedding takes zeta^j to +/-1 in this range.
For trace one, AM--GM and the positive integer norm give
1=av(alpha)>=Norm_F(alpha)^(1/m)>=1, forcing alpha=1.

For trace two, (R,q_alpha), q_alpha(x)=av(alpha*x*conjugate(x)), has
integral pairings because av extracts the constant coefficient of an
integral cyclotomic word. Its coefficient-basis vectors have norm two;
the lattice is even and its minimum is exactly two. SMALL_ENERGY gives
an R-linear isometry onto ((pi^s),q0), 1<=s<=n/2, pi=1-zeta.
This isometry is multiplication by a in E. Since aR=(pi^s) is contained
in R, a is integral; metric equality gives a*conjugate(a)=alpha and
q0(a)=2. Thus a has exactly two nonzero coefficients, each +/-1, in the
orthonormal integral power basis. This proves (2), including alpha=2
when their positions differ by n/2. No new ADE action classification or
norm-factor oracle is needed for this deduction.

The source theorem uses the root-lattice classification in
[Elkies, pp. 2--3](https://people.math.harvard.edu/~elkies/M272.19/sep30.pdf)
and the prescribed-generator algorithm of
[Lenstra--Silverberg, Theorem 1.3, p. 2](https://arxiv.org/pdf/1706.07373).
The present finite-list deduction does not execute that algorithm.

## All ring ranks: three acquired observables

Let G be integral positive and J an integral G-isometry defining the
R-action, with minimal polynomial X^n+1. For an integral word x put

    q=x^T G x,   Q_j=x^T G J^j x,
    alpha=h(x,x)=sum_(j=0)^(n-1) Q_j zeta^j
         =q+sum_(j=1)^(m-1) Q_j(zeta^j+zeta^(-j)).    (3)

Here Q_(n-j)=-Q_j and Q_m=0. At every embedding a rational nonzero
E-coordinate vector remains nonzero. Positivity of the local Hermitian
metric makes alpha totally positive. Thus (2) holds through energy two
at EVERY ring rank and for arbitrary integral invariant metrics.

Paired power-basis elements are av-orthogonal with squared norm two, so

    C=av(alpha^2),
    S=(C-q^2)/2=sum_(j=1)^(m-1) Q_j^2               (4)

are integer-valued observables. Through energy two S is zero or one, and
q=1 forces S=0. Hence at most one nonconstant correlation is active, with
value +/-1. The equations S(S-1)=0 and (q-2)S=0 are valid on these
candidates. Their validity is arithmetic/root rigidity, not an inequality
on the continuous energy ball.

Put c=(1/2)sum_(j=1)^(m-1) j(zeta^j+zeta^(-j)) and acquire

    T=av(c alpha)=sum_(j=1)^(m-1) j Q_j.             (5)

This is integer-valued despite the displayed half, by coefficient
orthogonality. The THREE observables q,C,T distinguish all profiles:
(1,1,0) gives alpha=1; (2,4,0) gives alpha=2; and
(2,6,+/-j) gives alpha=2+/- (zeta^j+zeta^(-j)). Their full allowed list
has n entries and polynomial written size. At n=2 the nonconstant list
is empty. No value oracle for an unknown minimum is assumed.

The local polynomials h,h^2,c*h have degree at most four and are acquired
from G,J by polynomial-bit arithmetic. Their trace normalization factors
are explicit, so the [trace/norm processor](TRACE_NORM_BALL_POWER_ACQUISITION.md)
can use this constant-size observable family. Realizing a listed profile
by an integral word remains separate in higher rank.

## A compact exact root polynomial

Set D_0(Y)=Y and D_(r+1)(Y)=D_r(Y)^2-2. For n=2^a put

    F_n(Y)=product_(r=0)^(a-1) D_r(Y),
    Phi_n(A)=(A-1) F_n(A-2).                        (6)

The n-1 distinct roots of F_n are zeta^j+zeta^(-j), 1<=j<n:
D_r(zeta^j+zeta^(-j))=zeta^(2^r j)+zeta^(-2^r j), and one factor
vanishes for each such j. The degrees sum to n-1. Equivalently F_n is
the integer polynomial U_(n-1)(Y/2). Phi_n has exactly the n roots in (2).
The displayed circuit has O(log n) gates, although its numerical degree
is n and expansion/output costs remain charged.

For rational integral x, q(x) in {1,2} is therefore equivalent to
Phi_n(h(x,x))=0. It is also equivalent to the scalar equation

    av(Phi_n(h(x,x))^2)=0.                          (7)

The expression is nonnegative, integer-valued, and has physical degree
4n; one trace of a local polynomial suffices for its representation.
Rationality is important: arbitrary real embedding blocks can select
different roots independently and need not give a single field element.
Equation (7) encodes the low shells; constructing it is not an algorithm
for finding its integral zeros or certifying their absence.

## A dyadic norm obstruction with polynomial input cost

Assume n>=4. Write t=zeta+zeta^(-1) and rho=2-t=Norm_(E/F)(1-zeta).
Both t and rho have valuation one in F at its unique prime over two.
The residue field is F_2, and modulo rho^2 we have 2=0 and t=-rho!=0.
Also O_E=O_F+zeta O_F, locally and globally.

If y=a+b zeta is a unit in the dyadic completion of O_E, its residue is
a+b, so precisely one of a,b is a unit in O_F. A local unit square is
one modulo rho^2; a nonunit square is zero there. Since ab is divisible
by rho and t has valuation one,

    Norm_(E/F)(y)=a^2+ab*t+b^2 == 1 mod rho^2.        (8)

Thus a dyadic unit u not congruent to one modulo rho^2 is not a field
norm, even of a nonintegral element of E: norm valuation zero forces its
preimage to be a local unit. More generally, for h in F^* put
a=v_rho(h) and u=h/rho^a. Since rho is itself a norm, u!=1 mod rho^2
certifies that h is not a norm. This is a sufficient rejection test only.

It is computable in polynomial written time without odd-prime factoring.
The valuation is v_2(Norm_F(h)); exact field norm and rational two-adic
valuation give it. Divide by rho^a, with numerical |a| bounded by the
written norm height. In the integral power basis 1,t,...,t^(m-1), this
local unit has coefficients with odd denominators. Reduce them modulo
two and set t^2=0 to read its residue modulo rho^2. Scalar recharts
h -> h/(z*conjugate(z)) preserve this obstruction: after valuation
normalization their ratio is the norm of a dyadic unit and is one modulo
rho^2 by (8).

In a unary marked input every nonzero anchor v gives the field chart
x=yv with h(x,x)=h(v,v)*y*conjugate(y). If the scalar metric class is
not a field norm, no nonzero word can have any profile in (2), since
EVERY element of (2) is a field norm. Consequently the local test proves
that energies one and two are absent, irrespective of ideal principality.
An acquired vector of energy three then proves the exact minimum three.

For such an energy-three anchor there is no need even to construct a
fractional ideal chart or normalize a valuation. Write its profile as

    h(v,v)=3+sum_(j=1)^(m-1) c_j S_j(t),
    S_j(t)=zeta^j+zeta^(-j).

The recurrence S_0=2, S_1=t, S_(j+1)=t S_j-S_(j-1) shows
S_j==t mod rho^2 for odd j and zero for even j. Therefore

    sum_(odd j, 1<=j<m) v^T G J^j v == 1 mod 2      (9)

is an exact minimum-three certificate for ANY integral marked unary
input with q(v)=3. It is one nonradial integer correlation observable.
Computing the orbit and these pairings has polynomial written-bit cost;
no original-lattice short-word enumeration, class computation or
prescribed-generator call is used in this verification.

## A growing attained-energy-three family and a positivity boundary

For every dyadic n>=4 take the free unary module R with metric

    h=1+t+t^2,       q_h(x)=av(h*x*conjugate(x)).      (10)

It is positive at all embeddings, since t^2+t+1=(t+1/2)^2+3/4. The Gram
is integral and q_h(1)=3. Modulo rho^2, h=1+t!=1, so the preceding
input-derived test proves EXACT minimum three. Equivalently its odd-lag
sum in (9) is odd. This works in growing conductor degree without a
numerical-energy search. It is a genuine arbitrary-metric branch, not
coverage of every unary metric or ideal class.

For n>=8, h is not even a sum of integral Hermitian squares. First, (8)
already excludes a single field norm. Second, h is indecomposable into
totally positive integers: such a decomposition at trace three would
contain a trace-one summand, necessarily one. But at the embedding
zeta -> zeta^(n/2+1),

    t=-2 sin(pi/n) lies in (-1,0),
    h-1=t(t+1)<0.

Thus h-1 is not totally positive. Any sum of at least two nonzero
integral Hermitian squares would provide precisely such a decomposition.
This disproves a positivity-only extension asserting that every bounded-
trace integral profile is a sum of sparse integral norm squares. It does
not disprove a claim restricted to actual canonical-unitary profiles,
which already satisfy stronger local norm conditions.

For a separate exact n=8 arithmetic check, t has polynomial
t^4-4t^2+2. Reducing it modulo t^2+t+1 gives 5t+6, whose resultant with
t^2+t+1 is 31. Thus Norm_F(1+t+t^2)=31. Frobenius at 31 acts as
complex conjugation on zeta_16, giving an inert CM prime with odd
valuation, another obstruction to a field norm. The dyadic proof above
works uniformly and needs no factorization of this norm.

## The unitary degree-32 case and remaining obligations

For canonical unitary I with I*bar(I)=R, the old SMALL_ENERGY theorem
already says mu<=2 exactly when I admits a norm-one generator. Its
deterministic polynomial-time prescribed-generator procedure is a valid
mathematical route from the input. The repository does not implement that
general procedure. The dyadic nonnorm test here cannot replace it:
canonical metric h=1 is a field norm, and every anchor profile is a field
norm, so (9) necessarily declines.

In particular this note does not independently recompute the U193 cap-two
answer. The archived order-17 nontriviality proof in
[ENDOMORPHISM_TWIST_ACQUISITION](../../ENDOMORPHISM_TWIST_ACQUISITION.md#balanced-tensors-and-the-determinant-can-lose-the-unary-minimum)
uses the old short-vector/norm-one absence result. Reusing that class label
would recycle that proof rather than provide a fresh input-only exclusion.
A separately acquired prescribed-generator decision or independently
verified input-chart/complete cutoff decoder is needed for that purpose.
The subsequent frozen [sparse unary run](sparse-factor-unary-theta/README.md)
now supplies the latter: it recovers a verified coefficient chart from the
saved `(G,J)` alone and independently counts every denominator coset through
two. Its prefix is `[1,0,0]`, giving a fresh minimum-three proof together
with the input energy-three word. See the
[independent post-run audit](SPARSE_UNARY_POST_RUN_INDEPENDENT_AUDIT.md).
This new proof does not use the archived class-nontriviality argument.

The finite list (2) and three-observable classification are universal at
the stated cap, and the norm obstruction is a directly checkable unary
certificate. Neither bounds the profile complexity at growing caps or
solves integral Hermitian-value realization in higher rank. In particular,
the trace-three obstruction above explains why positivity alone does not
provide the desired general sparse norm-factor bank. No new benchmark or
frozen artifact was changed in deriving these statements.
