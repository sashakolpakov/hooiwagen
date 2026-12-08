# Nonsplit squared norm tags and complete profile-six readout

For an acquired compatible NONSPLIT quadratic presentation of a FREE
integral selfdual binary dyadic lattice, every constant-profile-six
word supplies a scalar tag in the inverse ACTUAL order discriminant,
of coefficient energy at most81. At ANY discriminant, a supplied tag
leaves at most8(n+1) maximal-ideal trials, followed by polynomial
prescribed-generator, phase and ORIGINAL-module checks. Values may be
nonintegral. A measured discriminant contraction supplies the entire
tag ball by finite coefficient enumeration. If

    a_m=d intersection R_m, Norm(a_m)^(2/m)<=C,

the entire ORIGINAL profile-six shell is recovered in

    exp(O(C log(2n)+C m log(2C)))
                  poly(original written bits+bits(C)),

with an absolute bit exponent. Polylogarithmic C,m give QP readout;
fixed C and m=O(log n) give polynomial readout. No original module or
ideal-class descent is required. This concerns constant Hermitian
profile six, not arbitrary numerical minima or uniform tag acquisition.

**Review status:** FINAL/FROZEN. Author, root, Socratic peer and results
auditor completed full saved-copy reviews with PASS through(18), including
the local norm cases, complete phases, exact tensor image, contraction
acquisition, parameter/bit costs and final minimum-recovery scope.
No mathematical program,
experiment, import, verifier, producer or build was executed.

## 1. Actual input and determinant orientation

Let n>=4 be dyadic, K=Q(zeta_(2n)), R=O_K, and
q_0(x)=av_K(x bar(x)), the ordinary coefficient squared norm.
Let E/K be a quadratic CM
FIELD, sigma its nontrivial K-automorphism, and dagger its positive
involution extending conjugation on K. The involutions commute.
Retain the exact acquired presentation

    O=actual dagger-stable multiplier order,
    I=actual invertible fractional O-ideal,
    H(x,y)=Tr_(E/K)(beta x y^dagger), beta>>0,
    beta I I^dagger=Different(O/R)^(-1).                (1)

The underlying R-lattice is free, integral and selfdual of rank two;
all original coordinates and membership conditions are retained. Put

    d=disc_R(O), D=Norm_R(d), S=maximal order of E,
    I_S=IS, Delta=Different(O/R)S.

The established [norm-tensor determinant construction](QUADRATIC_NORM_TENSOR_PROFILE_EXCLUSION.md)
identifies det_R(I) with
W subset E^-=ker Tr_(E/K) via x wedge y -> x sigma(y)-y sigma(x).
Its metric is N(beta)g h^dagger. Freeness and the dyadic positive-unit
square theorem make the priced unitary determinant test succeed:

    W=gR, g in E^-, N(beta)g g^dagger=1.               (2)

This is not an O-principalization of I. The same verified orientation
would suffice whenever supplied, but the stated free input guarantees it.

For an original H(z,z)=6 word set

    gamma=beta z z^dagger, v=N_(E/K)(z),
    t=v/g in E^-, a=t^2 in K,
    u=t t^dagger=N(beta)v bar(v)=gamma sigma(gamma).

Both gamma and sigma(gamma) are positive and sum to6. Therefore

    0<u<=9 embeddingwise, q_0(a)=av_K(u^2)<=81.         (3)

Locally write O=A+A tau, delta=tau-sigma(tau), I=bO and
g=N(b)delta epsilon with epsilon in A^*. If z=bw, then

    a=N(w)^2/(delta^2 epsilon^2), dA=delta^2 A.

Since N(w) is integral, a belongs to d^(-1). This uses the ACTUAL
nonmaximal order, as in the cited norm-tensor prior.

## 2. Exact reconstruction from a supplied squared tag

Supply nonzero a in K, written exactly. Reject unless a belongs to
d^(-1) and q_0(a)<=81. Since g^2 belongs to K, solve

    v^2=g^2 a over K.                                 (4)

For each of the at most two roots v put t=v/g and
u=N(beta)v bar(v). Solve X^2-6X+u over E and retain only roots with

    gamma^dagger=gamma, sigma(gamma)=6-gamma,
    gamma>>0, sigma(gamma)>>0.                        (5)

There are at most two retained values per v, including a possible
double root3. No integrality of gamma is assumed. Set

    T=(v)Norm_(E/K)(I_S)^(-1), an R-ideal,
    A_gamma=(gamma)Delta, an S-ideal.                  (6)

Reject unless both are integral and the necessary compatibility
identities hold, including T bar(T)=Norm(A_gamma). An original word
has integral maximal cofactor B=(z)I_S^(-1) satisfying

    Norm_(E/K)(B)=T, B B^dagger=A_gamma.               (7)

The fixed relative norm is the new constraint beyond value-only
allocation. It does not erase original conductor membership.

## 3. Complete local candidate count

Factor the integral targets. For P over p put j_P=v_P(B)>=0. The
relative norm convention is

    v_p Norm(B)=sum_(P over p) f(P/p)j_P.              (8)

The sigma and dagger permutations of primes are exact ideal data.

### Sigma-fixed primes

At an INERT p there is one prime of residue degree2, so
j_P=v_p(T)/2; odd v_p(T) rejects. At a RAMIFIED p the unique prime
has residue degree1, so j_P=v_p(T). Both are forced. Recheck the
dagger norm target with these exponents, whether dagger fixes P or
transports it to another base prime. Conductor size creates no choice.

### Sigma-split local gluing

At a split p the completed maximal order is A x A and

    O_p={(r,s):r=s modulo pi^c}, c=v_p(d)/2>=0.

The maximal relative discriminant is a unit here, and the actual
different extends with exponent c in each lane. Locally I=bO, so
cofactor valuations j_1,j_2 are equal below c, or both at least c.
For a prescribed sum s define

    R_c(s)={s/2} if s<2c and s even;
    R_c(s)=empty if s<2c and s odd;
    R_c(s)=[c,s-c] intersect Z if s>=2c.               (9)

These are the valuation possibilities. Their residue conditions are
still checked by final ORIGINAL I membership.

### Dagger-exchanged base primes

For p!=bar(p), label the lanes over bar(p) by dagger. Write

    g_i=v_(P_i)(gamma)=v_(P_i^dagger)(gamma),
    s=v_p(T), s'=v_bar(p)(T), x=j_1.

Then the opposite first-lane exponent is x'=c+g_1-x and

    s+s'=2c+g_1+g_2,
    x in R_c(s) intersect(c+g_1-R_c(s')).             (10)

If either g_i is negative, gamma_1+gamma_2=6 forces g_1=g_2=g<0.
Thus s+s'=2c+2g<2c; integrality of T makes both s,s' nonnegative
and below2c. Both sides are singleton or empty. More generally one
singleton side gives at most one choice.

Otherwise s=2c+r,s'=2c+r' with r,r'>=0, and x=c+b gives

    b in [0,r] intersect[g_1-c-r',g_1-c].

If nonempty, the integer cardinality is

    min(r,r',g_1-c,g_2-c)+1
          <=min(g_1,g_2)+1<=v_p(6)+1.                (11)

Nonemptiness itself forces g_i>=c>=0; the last bound follows from
gamma_1+gamma_2=6. Thus the signed-valuation case is covered.

### Dagger-fixed base primes

If p=bar(p) is sigma-split and dagger fixes both lanes, then
2j_i=c+g_i is forced. Test parity, nonnegativity, sum and(9).
If dagger exchanges the lanes, g_1=g_2=g and

    s=j_1+j_2=c+g.

For s<2c, (9) is singleton or empty, including every negative g.
For s>=2c, g>=c and j_1 lies in[c,g]. Its cardinality
g-c+1<=g+1<=v_p(6)+1 follows again from the trace identity.

The unique dyadic base prime is dagger-fixed and has v_p(6)=n.
There is exactly one exchanged pair above3, each with v_p(6)=1.
All other base primes have v_p(6)=0. Therefore

    at most2(n+1) B per(v,gamma),
    at most8(n+1) baseline trials per supplied a.       (12)

Build each B and verify both exact identities(7). Inconsistent forced
exponents reject. This verifies every overlap between the local cases.

## 4. All phases, original words and fixed-bit cost

For each B put F=I_S B and w=gamma/beta. Equation(1) implies
F F^dagger=wS. The existing Lenstra--Silverberg prescribed-generator
test either rejects or supplies z_0 with F=z_0S and z_0z_0^dagger=w.
Enumerate the ENTIRE group mu(E) and test z=epsilon z_0 for

    N_(E/K)(z)=v, beta z z^dagger=gamma,
    z in ORIGINAL I, H(z,z)=6.                       (13)

Apply the original coordinate inverse and remove duplicates. Full
phases matter: a phase can preserve gamma but change v and its tag.
The established phase classification gives |mu(E)| in{2n,4n,6n},
and detects the exceptional fields by exact quadratic root tests.

Every original word supplies roots(4)--(5) and its actual cofactor
passes the local list. Its prescribed-generator call succeeds, and
z/z_0 is an S-unit of dagger norm one, hence a root of unity by the
CM Kronecker argument. Thus(13) includes it. Conversely every accepted
word is original and exact. There are no zero-divisor endpoints in E;
a=0 cannot come from a profile-six word.

The precise prior arithmetic interface is the
[maximal-order readout](MAXIMAL_ORDER_PROFILE_READOUT.md), Sections2--3.
It prices maximal-order construction and ideal factoring
by quantum-polynomial arithmetic; prescribed-generator tests have
fixed polynomial written cost. Its primary references are
[Lenstra, Algorithms in algebraic number theory(1992), Theorems4.4--4.6 and4.9](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1992a/art.pdf),
and [Lenstra--Silverberg Theorem1.3](https://arxiv.org/html/1706.07373v3).
The complete phase list uses only
exact quadratic factoring in the written field.

All roots, positivity tests, ideals, prime permutations, valuations,
phase branches and failed ORIGINAL-membership tests are charged. At a
sigma-split prime only permutations, valuations and c=v_p(d)/2 are
needed; no computational completion or residue enumeration is required.
Prime powers have binary exponents and polynomial written ideal height.
The fixed polynomial exponent includes original and supplied-tag bits,
independently of the number or size of conductor primes. Amplification
is over the charged call count. This is a complete supplied-tag
processor, not yet tag acquisition.

## 5. Exact balanced-fourth-power image and metric

There is a K-linear functional on the invariant tensor power

    P_4:Gamma_R^4 I -> K, P_4(z^4)=N(z)^2/g^2.

In the local basis of Section1 its coefficient polynomial is
N(X+Y tau)^2/(delta^2 epsilon^2). The numerator has X^4 coefficient1,
so its coefficient ideal is primitive, including at2. The invariant
orbit-sum basis has as its functional values the ordinary polynomial
coefficients. Consequently, with no polarization denominator,

    P_4(Gamma_R^4 I)=d^(-1) EXACTLY.                  (14)

At a unitary splitting chart H=diag(beta_1,beta_2), g has coordinates
(g_0,-g_0), and beta_1beta_2|g_0|^2=1. The functional selects the
X^2Y^2 orbit tensor, of squared norm6 beta_1^2 beta_2^2, and divides
its coefficient by g_0^2. Thus the induced scalar quotient metric is

    q_image(a)=6q_0(a).                              (15)

A true fourth tensor has squared norm6^4=1296 and its image squared
norm at most486. The source tensor lattice is integral; its orthogonal
image(d^(-1),6q_0) need not be. This is not an integral-unit-feature
supplier. The next construction does not assume image integrality.

## 6. A discriminant contraction supplies the entire tag ball

Fix a written rational C>=1. For dyadic m=2,4,...,n let
K_m=Q(zeta_(2m)) be the standard embedded subfield and R_m its integer
ring. Acquire by lattice intersection and integer normal forms

    a_m=d intersection K_m=d intersection R_m,
    N_m=Norm_(R_m)(a_m),

and test the exact integer/rational-power inequality

    N_m^2<=C^m.                                      (16)

Choose a passing m. At m=n the exact normalized norm is D^(2/n),
the SQUARE of the discriminant root. Thus D^(1/n)<=C_* guarantees
a terminal pass with budget C=C_*^2, but not a small passing degree.
A failed degree/budget restriction is a refusal, not a NO answer.

Since a_mR is contained in d, inversion gives

    d^(-1) subset a_m^(-1)R
      =direct_sum_(0<=j<n/m) zeta^j a_m^(-1).

This is orthogonal for q_0. For x nonzero in a_m^(-1), integrality
of(x)a_m and AM--GM give q_(0,m)(x)>=N_m^(-2/m)>=1/C. A tag of
energy at most81 therefore occupies at most kappa=floor(81C) blocks.

The base ideal a_m^(-1) contains R_m with index N_m<=C^(m/2).
Enumerate its HNF/Smith cosets; center each representative coefficient
in[-1/2,1/2). A point of coefficient energy at most81 has all its
coefficients in[-9,9]. Its integer correction to the centered
representative therefore lies in{-9,...,9}^m. Enumerate all19^m
corrections, exact-test the radius and deduplicate. The entire base
ball is listed in at most

    M=N_m19^m<=(19sqrt(C))^m

trials, including empty cosets and rejected corrections. This is
elementary enumeration, not an assumed CVP or sampler. The priors are
[hidden sparse profile SVP's centered-coset enumeration](../../HIDDEN_SPARSE_PROFILE_SVP.md)
and the [bounded-profile block full-ball argument](../../BOUNDED_PROFILE_DESCENT.md);
the published split implementation is the
[fractional product-tag reduction](FRACTIONAL_SPLIT_PRODUCT_TAG_REDUCTION.md), Section7.

Place nonzero base points in at most min(kappa,n/m) distinct blocks,
include zero, and exact-test q_0<=81 and ORIGINAL d^(-1) membership.
There are at most(1+(n/m)M)^kappa placement/point trials. Decode every
nonzero surviving tag by Sections2--4. This lists the ENTIRE original
constant-profile-six shell in

    exp(O(C log(2n)+C m log(2C)))
                  poly(original written bits+bits(C)),             (17)

with an absolute original-bit exponent. All recognition, coset,
correction, placement, tag-root, ideal, generator and phase failures
are charged, as are duplicates and amplified arithmetic calls.

For height, D annihilates R/d, so DR is contained in d. Thus Da lies
in R for every accepted tag. Equation(3) bounds each power-basis
coefficient by9, giving O(n(1+log D)) bits. Contracted quotients are
annihilated by N_m; centered representatives have controlled
denominators. All base proposals and sparse assemblies have polynomial
written height. No input-height-dependent exponent is hidden in(17).

Polylogarithmic C,m give genuine QP complete profile-six readout.
Fixed C and m=O(log n) give polynomial readout. Unrestricted m gives
a priced exponential fallback. No descent of I, I_S or their classes
is required. If the odd part of d extends from R_m, write
d=p_n^r bR with 0<=r<n/m. Contraction is b when r=0 and p_m b
otherwise, so

    N_m^(2/m)=2^(2*1_(r>0)/m-2r/n)D^(2/n)
                  <=2D^(2/n).

In particular purely dyadic d has a passing m=2 with budget at most
2D^(2/n). These are sufficient corollaries, not premises needed for
the direct measured test(16).

The [prime-weight contraction companion](PRIME_WEIGHT_CONTRACTION_BOUND.md)
gives another explicit sufficient condition for a small passing degree.

## 7. Minimum recovery is separate and already proved

The published [projected-image minimum descent](QUADRATIC_PROJECTOR_MINIMUM_DESCENT.md)
gives the positive answer to quadratic-extension minimum recovery. For the
ACTUAL projected image M=P_+L on an extension site,

    q_E(P_+x)=q_K(x)/2, x=Tr_(E/K)(P_+x),
    mu(M)=mu(L)/2.                                    (18)

Every certified exact minimum of that image recovers an original
minimum by trace, with no additional site-capture premise. The image
retains the same ordinary dimension and all actual order conditions;
the identity itself does not price its optimizer. The present note
supplies only constant-Hermitian-profile-six readout under(16), not
arbitrary numerical minima or an unconditional all-input tag supplier.

The [tower-transfer theorem](TOWER_TRANSFER_PRESERVES_ORDER_GATES.md)
separately proves that scalar extension using the SAME acquired algebra preserves its actual
discriminant root. A newly acquired algebra or different tensor bank
is not excluded. The unrestricted global goal remains open.

Author, root, Socratic peer and results auditor: full final saved-copy
reviews PASS through(18). Source frozen after those reviews;
no mathematical execution occurred.
