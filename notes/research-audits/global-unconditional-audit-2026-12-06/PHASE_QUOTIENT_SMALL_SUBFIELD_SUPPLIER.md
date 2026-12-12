# Complete unary balls from small-subfield descent of the phase quotient

**Review status:** author, root, Socratic peer and results auditor completed
full saved reviews of the working proof and final repository copy through
(9) and Section 6, all PASS. The mathematical body is frozen.
No mathematical program, experiment, verifier, build or replay was run.
Frozen repository files are unchanged.

Let the original integral unary cyclotomic lattice have arbitrary positive
metric and numerical squared-energy cap B. The phase quotient D=bar(I)/I
has its own integral selfdual coefficient metric, independent of that
original metric. If its acquired isometric descent has degree e, one can
list the COMPLETE NONZERO original ball through B in

    2^{O((1+e^2 B^2) log^2(2n))} poly(written input bits).       (1)

The exponent of the original written input length is absolute. In
particular e and B polylogarithmic in n give quasipolynomial acquisition.
The original ideal or metric need not descend. All inputs have a finite
measured e<=n, but bounded original minimum does not force small e.

## 1. An intrinsic, computable phase-quotient parameter

Let n>=2 be dyadic, K=Q(zeta_(2n)), R=O_K, pi=1-zeta, and let the
original unary lattice in its written rational chart be

    I, q(x)=av_K(alpha x bar(x)), P=alpha I bar(I) subset R,

where alpha is totally positive and the ordinary Gram is positive integral.
No free generator, principality or selfduality of this ORIGINAL input is
assumed. Let B>=1 be a written integer. Put

    D=bar(I)/I, D bar(D)=R, q_D(t)=av_K(t bar(t)).               (2)

Thus (D,q_D) is an acquired integral selfdual marked unary lattice,
and its valuation at the unique prime above two is zero.

For a standard dyadic subfield E=Q(zeta_(2e)), 2<=e<=n, set s=n/e.
If s>1, choose a generator rho of Gal(K/E), a cyclic group. Test for

    (u)=D/rho(D), u bar(u)=1.                                 (3)

The established norm-prescribed generator algorithm performs this test,
including failure, in polynomial written time. Its compatibility ideal
identity is automatic. For e=n the test is trivial, with u=1. Test
successive dyadic degrees e=2,4,...,n and retain the first passing one.
Call this e_D. A supplied passing degree is equally sufficient below.

This is exactly the existing hidden-subfield isometry test, applied to
D with weight one, rather than to the original weighted ideal I. See
[BOUNDED_PROFILE_DESCENT](../../BOUNDED_PROFILE_DESCENT.md)
and the constructive proof in
[block-descent.tex](../../../manuscripts/dyadic-decoding/block-descent.tex).
No class group or ideal factorization is computed by this recognition.

The parameter is independent of the unary chart. If I'=aI, then
D'=(bar(a)/a)D, and this multiplier is unitary. Thus the two coefficient-
metric phase lattices are marked-isometric and have the same passing
degrees. With alpha'=alpha/(a bar(a)), a correction t transforms to
t'=(bar(a)/a)t, leaving t'alpha'(ax)^2=t alpha x^2 unchanged.

## 2. The lower model is acquired without a ramified residual

Here is the constructive recognition specialized to (2). For s>1,
the relative norm N_(K/E)(u) is a unitary algebraic integer unit in E,
hence a root of unity. Norms of roots of unity of K onto those of E
are surjective: with zeta_E=zeta^s,

    N_(K/E)(zeta)=(-1)^(s+1)zeta_E,

which is still a primitive 2e-th root. Enumerating the at most 2n
root phases therefore finds eta with N_(K/E)(eta u)=1. Replace u by
eta u. This changes neither its ideal nor u bar(u)=1.

Hilbert 90, realized as rational linear algebra, supplies a nonzero c
with c=u rho(c). Then

    beta=c bar(c) in E^+,
    D_0=c^(-1)D is rho-stable,
    beta D_0 bar(D_0)=R.                                    (4)

At every odd prime, K/E is unramified, so rho-stability makes the
valuation pattern an extended E-ideal. At the dyadic prime, writing
v_K and v_E for normalized prime valuations gives

    2v_K(c)=s v_E(beta), v_E(beta) is even,
    v_K(D_0)=-v_K(c) is divisible by s.                       (5)

The even valuation holds because beta belongs to the real subfield E^+
and E/E^+ is totally ramified of degree two at two (also for E=Q(i)).
Thus the dyadic pattern extends as well. Exact contraction and extension
give the acquired fractional E-ideal J=D_0 intersect E, with

    D=c J R, beta J bar(J)=O_E.                              (6)

For s=1 simply take c=1, J=D and beta=1. All modules, c, beta and their
coordinate maps have polynomial bit size by rational kernels and HNF.
The valuation argument proves the extension identity; the acquisition
itself uses contraction and exact checks, not factorization.

Equivalently, the existing general recognizer returns a chart
D=c pi^r J R with 0<=r<s and beta=c bar(c) in E^+. Since v_K(D)=0,
(5) forces r=0. This is why its generic ramified correction is absent
for this particular input D.

The acquired lower weighted lattice (J,q_beta), where
q_beta(z)=av_E(beta z bar(z)), is positive integral and selfdual by (6).
Multiplication by c is an isometry from its orthogonal scalar extension
to the coefficient-metric lattice D. No comparable descent of the
ORIGINAL alpha-weighted I has been assumed or deduced.

## 3. Acquire one correction with uniformly bounded house

Run exact ordinary SVP on the acquired E-lattice (J,q_beta), of ordinary
dimension e, to obtain a nonzero z. This costs 2^{O(e)} times a fixed
polynomial in the written data; the rational-Gram interface is already
priced in
[SUBFIELD_HEIGHT_CYCLE_CVP](../../SUBFIELD_HEIGHT_CYCLE_CVP.md)
using [Micciancio--Voulgaris](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf).
Its determinant is one, so the elementary Minkowski cube bound gives

    q_beta(z)<=e.

Put t=c z in D. Its positive profile t bar(t)=beta z bar(z) belongs
to E and has average at most e. Positivity at the e embeddings gives

    |tau(t)|^2<=e q_beta(z)<=e^2,
    |tau(t)|<=e for EVERY embedding tau of K.                  (7)

The output t and its field coefficients have polynomial written height:
an exact e-dimensional SVP output is bounded in coordinates by
the acquired inverse Gram and the radius e. Neither a small scalar
denominator nor a short original vector was supplied to obtain t.

## 4. Complete original-square acquisition and readout

For every original x in I define

    U=t alpha x^2.

Since t belongs to D, its value is integral:

    U in t alpha I^2 subset D alpha I^2=P subset R.

Writing h=alpha x bar(x), (7) gives the mean-absolute bound

    A_K(U)=av_K(|t|h)<=e q(x)<=eB.                            (8)

Use the deterministic Fourier-prefix supplier of
[FOURIER_SQUARE_RECOVERY](../../FOURIER_SQUARE_RECOVERY.md)
at budget eB. It produces a written superset containing every integral
U of that budget in 2^{O((1+e^2B^2)log^2(2n))} poly(input bits),
including all retained prefixes and failed candidates. Each coefficient
is an integer in [-eB,eB], hence each tag has O(n log(2eB)) bits.

For every nonzero candidate U, extract all roots in K of

    X^2-U/(t alpha).

There are at most two. Check ORIGINAL ideal membership and ORIGINAL
energy at most B, and deduplicate. Every original nonzero word through
B appears through its own U in (8); every accepted output is genuine.
This lists the complete nonzero ball, including every phase and profile.
Zero may be appended separately. Superset leaves require no exact
mean-absolute comparison because final original checks are decisive.

All tests, failed roots, field arithmetic and coordinate maps have fixed
polynomial bit exponents. The at most log_2 n recognition tests and the
2^{O(e)} lower SVP cost are absorbed by (1). This proves the stated
uniform joint dependence on e and the NUMERICAL cap B. Arbitrary binary
B is not thereby reduced to a polylogarithmic numerical value.

## 5. A sufficient mixed-Galois phase test

Let n>=4, tau(zeta)=zeta^5, j be complex conjugation, and let d be
dyadic with 1<=d<=n/4. For sigma=j^epsilon tau^(d c), epsilon in {0,1}
and c odd modulo n/(2d), put M=I sigma(I).
Suppose the established phase test gives t_0 with

    (t_0)=bar(M)/M=D sigma(D), t_0 bar(t_0)=1.

Then

    u=t_0/sigma(t_0),
    (u)=D/sigma^2(D), u bar(u)=1.                             (9)

Thus (3) passes with rho=sigma^2 and E=Q(zeta_(8d)), of degree e=4d.
At the order-two endpoint E=K the test is the trivial terminal one.
The leading complete-ball bound is consequently
2^{O((1+d^2B^2)log^2(2n))} poly(input bits), improving the earlier
mixed-tag averaging composition's d^2B^4 exponent.

For d=1 this mixed phase test collapses exactly to the old unitary
square-phase family, as proved in
[MIXED_GALOIS_FULL_TAG_READOUT](MIXED_GALOIS_FULL_TAG_READOUT.md).
That note's arbitrary-rank supplied-matrix recovery and exact averaging
remain independently valid. The present acquired supplier is unary.

For d>1, the published order-17 ideal I_0=p/bar(p) in Q(zeta_64),
p=(193,zeta_64-94), supplies a recognition example. Its certified
g=tau_32^(-2) acts by 2, so tau_32^8=g^(-4) acts by -1 modulo 17.
Every dyadic extension of this ideal passes the mixed test at d=8,
while the old UNITARY square-phase test fails. This holds for every
positive integral original metric on that ideal. It is only a separation
of these recognition tests: the prior also handles the example using
the weight-three relation 2+jg or the NONUNIT correction 193^2, whose
Fourier budget is 193^2B. No strict separation from all prior algorithms
is asserted. See
[SHORT_GALOIS_CLASS_RELATIONS](../../SHORT_GALOIS_CLASS_RELATIONS.md)
and [WITTPIC_ALLOCATION](../../WITTPIC_ALLOCATION.md).

The underlying isometric descent and Fourier square readout are prior.
The new composition applies descent to the auxiliary SELFDUAL phase
quotient independently of the original metric, proves the acquired
lower model has no ramified residual, and obtains the explicit house
bound (7) that makes the original complete-square supplier affordable.

## 6. Why a uniformly small measured degree is not automatic

The existing bounded-minimum family in the final section of
[SHORT_GALOIS_CLASS_RELATIONS](../../SHORT_GALOIS_CLASS_RELATIONS.md)
makes this limitation precise. For sufficiently large dyadic n, choose
a polynomial-size rational prime p fully split in K, one prime Q above
it, and I=Q/bar(Q) with coefficient metric. Binary collisions modulo Q
give its minimum an absolute constant upper bound. Here D=I^(-2).

For a proper standard E containing i, a nontrivial generator rho of
Gal(K/E) differs from both 1 and j. The fully split prime orbit is free,
so Q,bar(Q),rho(Q),rho(bar(Q)) are four distinct primes. The ideal
D/rho(D) is nontrivial with denominator norm p^4. A unitary generator
would have denominator norm at least (7/2)^(n/8) by the established
[odd Frobenius height bound](../../CLASS_COFACTOR_HEIGHT.md),
which exceeds p^4 for sufficiently large n. Thus every proper-field
test (3) fails on this family and e_D=n, despite bounded minimum.

This is a limitation of the measured phase-descent parameter, not a
general hardness result: the same family is handled by the prior
[finite-index method](../../COMMENSURABLE_ORTHOGONAL_SVP.md).
The complete measured-family theorem (1) therefore does not by itself
close the unrestricted positive primitive supplier or global minimum
problem. Its numerical e and B conditions remain explicit.
