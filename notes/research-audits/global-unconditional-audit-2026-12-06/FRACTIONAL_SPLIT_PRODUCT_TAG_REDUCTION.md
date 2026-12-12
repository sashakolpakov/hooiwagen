# Fractional product tags and complete readout from conductor contraction

For an already acquired compatible split quadratic presentation of a
FREE integral selfdual binary lattice, a measured conductor contraction
now supplies COMPLETE constant-profile-six readout. Let f be the actual
conductor and R_m the standard dyadic subfield ring. If

    a_m=f intersection R_m, (Norm_(R_m)(a_m))^(2/m)<=C,

the cost is

    exp(O(C log(2n)+C m log(2C)))
                         poly(original written bits + bits(C)),

with an absolute original-bit exponent. Thus polylogarithmic C and m
give a genuine QP algorithm. No extension equality, principal conductor,
or descent of the original module or projection ideals is assumed.
In particular, bounded actual discriminant root and low-degree descent
of the ODD conductor suffice, with arbitrary dyadic conductor exponent.
A purely dyadic conductor gives polynomial time at fixed discriminant
root bound. Section7 gives the explicit acquisition and exact filters.

The general reduction, valid at ANY discriminant, recovers the ENTIRE
constant-profile-six shell by filtering

    y in f^(-1), q_0(y)=av_K(y bar(y))<=9,

Here f is the conductor of the ACTUAL order.
Every supplied nonzero tag leaves at most FOUR joint allocation trials,
followed by polynomial prescribed-generator, phase and ORIGINAL-module
checks. The fixed polynomial bit exponent includes both the original
input and the supplied tag. The zero tag has the existing complete
endpoint readout. Component values need not be integral.

When the actual relative discriminant root is bounded, this full tag
ball has quasipolynomial CARDINALITY. A precisely specified narrow
Gaussian sampler would list it with quasipolynomially many samples.
The count alone supplies neither that sampler nor uniform tag listing.
Section7 and the existing D^18 theorem give separate constructive
regimes. Beyond them, unrestricted acquisition and the global
optimization theorem remain open.

**Review status:** FINAL/FROZEN. Author, root, Socratic peer and results
auditor completed full saved-copy reviews: PASS through(19), including
the height/proposal interface, constructive contraction theorem,
arbitrary dyadic exponent, prime-support corollaries and final scope.
No mathematical program, experiment, import, build, producer or replay
was executed.

## 1. Actual input and the complete tag reduction

Retain the input and determinant normalization of the
[free split product theorem](FREE_SPLIT_PROFILE_SIX_PRODUCT_READOUT.md):

    E=K x K, O the ACTUAL dagger-stable split order of conductor f,
    I an invertible O-ideal, beta I I^dagger=Different(O/R)^(-1),
    I free of R-rank two, K=Q(zeta_(2n)), n>=4 dyadic,
    beta_i J_i bar(J_i)=f^(-1), F=det_R(I)=f J_1 J_2,
    (g)=F, beta_1 beta_2 g bar(g)=1.

Write D=Norm_R(disc_R O)=Norm_R(f)^2. The coordinate map to the
original lattice and all original conductor conditions are retained.
For any mixed original word z with H(z,z)=6,

    y=z_1 z_2/g in f^(-1),
    gamma_i=beta_i z_i bar(z_i)>0,
    gamma_1+gamma_2=6, y bar(y)=gamma_1 gamma_2<=9

at every embedding. Thus every mixed word supplies a tag in the stated
ball, without any discriminant bound. Conversely the algorithm below
accepts only exact original words. A complete listing of that ball,
together with the endpoint routine, therefore gives complete output.

The determinant generator g is acquired by the already-priced unitary
line test. Supply a NONZERO rational element y in K, written exactly.
There is a complete quantum-polynomial readout of all original words
z with H(z,z)=6 and z_1 z_2/g=y, at ANY discriminant. The polynomial
bit bound includes the written size of y. This statement is conditional
on supplying y, not merely its norm or denominator ideal.

Compute u=y bar(y), solve X^2-6X+u over K, and keep both ordered
totally positive real root pairs (gamma_1,gamma_2). No integrality of
these roots is assumed. Reject unless the ideal targets

    T=(y)f, D_i=(gamma_i)f

are integral and T bar(T)=D_1 D_2. For an original word,

    B_i=(z_i)J_i^(-1) are integral,
    B_1 B_2=T, B_i bar(B_i)=D_i.                    (1)

These are exactly the targets in the published integral-tag decoder.

## 2. Signed value valuations do not enlarge the allocation count

At a base conjugate pair p,bar(p), write

    c=v_p(f)>=0,
    g_i=v_p(gamma_i)=v_bar(p)(gamma_i),
    s=v_p(T)>=0, s'=v_bar(p)(T)>=0,
    x=v_p(B_1), x'=c+g_1-x.

Reality gives the equality of value valuations. The ideal identities
give s+s'=2c+g_1+g_2. Local invertibility of I writes it as aO, where
O consists of the pairs congruent modulo p^c. Consequently, at either
base prime, the two cofactor valuations are equal below c; otherwise
both are at least c. Define

    R_c(s)={s/2} if s<2c and s is even;
    R_c(s)=empty if s<2c and s is odd;
    R_c(s)=[c,s-c] intersect Z if s>=2c.

The necessary and retained local candidates are exactly

    x in R_c(s) intersect (c+g_1-R_c(s')).          (2)

Here "exactly" describes these VALUATION conditions; original residue
membership is still checked after reconstructing the word.

The derivation of (2) never used g_i>=0. If one g_i is negative,
gamma_1+gamma_2=6 and v_p(6)>=0 force

    g_1=g_2=g<0.

Thus s+s'=2c+2g<2c. Since s,s'>=0, BOTH s and s' are below 2c.
Both sides of (2) are singletons or empty. Every negative-value prime
therefore has at most one choice.

More generally, a singleton side already gives at most one choice.
If both s,s'>=2c, write s=2c+r,s'=2c+r',x=c+t. Then

    t in [0,r] intersect [g_1-c-r',g_1-c].          (3)

If nonempty, the number of integers is

    min(r,r',g_1-c,g_2-c)+1
       <= min(g_1,g_2)+1 <= v_p(6)+1.              (4)

Nonemptiness itself forces g_1,g_2>=c>=0, so the last inequality
uses integral LOCAL values only where that is justified.

At a dagger-fixed base prime the norm identities force 2v_p(B_i)=c+g_i;
test parity, product and the same original gluing condition. The unique
dyadic prime is fixed. Above three there is exactly one exchanged pair
of R-primes, with v_p(6)=1. Every other exchanged pair has at most one
choice. Hence there are at most TWO global B_1 candidates for EACH
retained ordered value pair, just as in the published decoder. Since
the quadratic has at most two ordered pairs, a supplied y gives at most
four such baseline trials before original membership checks.

## 3. Complete phases, original membership and cost

For each retained B_1 set B_2=T B_1^(-1), and recheck all integrality
and norm identities. The prescribed-generator test on J_1 B_1 with
target gamma_1/beta_1 either rejects or gives z_1^0. Every generator
with that target is epsilon z_1^0 for one of the 2n roots of unity.
Set

    z_1=epsilon z_1^0, z_2=g y/z_1.                 (5)

The product and norm identities give the correct second ideal and
value. Nevertheless check both values and membership in ORIGINAL I,
and apply the original coordinate inverse. Every word with this tag
appears by its actual B_1 and phase, and every accepted word is exact.
Fractional prescribed norms are allowed by the existing unary interface.
These are the same prescribed-generator and phase operations used in
the [maximal-order readout](MAXIMAL_ORDER_PROFILE_READOUT.md); no new
class or residue selector is assumed.

Ideal factorization has charged quantum-polynomial bit cost. Negative
valuations and conductor exponents have polynomial description length;
the candidate count, not just its encoding, is at most two per ordered
value pair (at most four per supplied tag). The exact
roots, generator calls, 2n phases, all rejections and membership tests
have fixed polynomial exponent in the original bits and supplied-tag
bits. Amplification charges every arithmetic call and failed branch.
The tag y=0 uses the actual two axis intersections and the already-priced
[endpoint routine](SPLIT_ENDPOINT_PROFILE_SIX_TEST.md). For complete
output retain BOTH possible three-prime cofactor ideals, or transport
between them in the correct direction by the known norm-one ratio,
and include all root phases, as in the complete endpoint clarification
of the free split product theorem.

The sole use of D^18<2^n in the published complete algorithm was to
ACQUIRE the O(n^9) integral tag bank. Sections 1--3 here do not replace
that acquisition step at larger D.

## 4. The natural balanced tensor image is generally nonintegral

Let V=K I. The mixed-product linear map on the invariant tensor square
is characterized by

    P:Gamma_R^2 I -> K, P(z tensor z)=z_1 z_2/g.

At p choose I=aO with local basis b_0=(a_1,a_2),
b_1=(0,pi^c a_2). The orbit-sum basis of Gamma^2 I is b_0^2,
b_0 tensor b_1+b_1 tensor b_0,b_1^2. Since g locally generates
pi^c a_1 a_2, their P-images are respectively

    unit*pi^(-c), unit, 0.

The two units here are compatible with the same local generator;
their precise values do not affect the generated fractional ideal.
Therefore the actual image is EXACTLY

    P(Gamma_R^2 I)=f^(-1).                         (6)

In the orthogonal site chart, the mixed orbit tensor has norm squared
2 beta_1 beta_2. Determinant normalization makes the induced quotient
metric on the y-coordinate exactly

    q_tag(y)=2 av_K(y bar(y)).                      (7)

The source tensor lattice with its inherited metric is integral. Its
orthogonal image (6)--(7) need not be integral. A true profile-six word
supplies a source tensor of squared norm36 and a projected tag of
squared norm at most18. Neither observation makes these unit vectors
in an acquired positive integral lattice.

Concrete control: take original L=R^2 with standard metric and the
orthogonal sites (1,2),(-2,1). Their split coordinates have

    beta_1=beta_2=5, J_1=J_2=(1/5)R,
    f=5R, g=1/5.

The original word (sqrt(-2),2) has CONSTANT profile six. Its normalized
tag is

    y=(12-6sqrt(-2))/5, y bar(y)=216/25<9.           (8)

It is nonintegral: the numerator's quadratic-field norm216 is prime to5.
The entire projected image is (1/5)R with metric2|y|^2, and its minimum2/25 is
nonintegral. Thus neither freeness, original selfduality, nor the
constant profile alone implies integrality of this projected feature.
This example does not obstruct a different corrected feature map.

## 5. Exact integral retention and the remaining operation

There is an integral phase-sensitive feature retaining the full original
module. With the original integral free-source antiunitary T, put

    C_z=z z^*-3I, U_z=i C_z.

For H(z,z)=6 one has

    C_z^dagger=C_z, Tr C_z=0, C_z^2=9I,
    U_z T=T U_z, U_z^dagger=-U_z, U_z^2=-9I.        (9)

Thus U_z belongs to the acquired pure right-endomorphism lattice, with
reduced norm9 and normalized K-Hilbert--Schmidt energy18. In a unitary
split chart the diagonal entries of C_z are plus and minus
(gamma_1-gamma_2)/2, and its off-diagonal
magnitude is |y|. Acquiring C_z gives an original eigenline whose
constant-profile-six shell is handled by the unary routine. It does NOT
directly fix y: replacing z by epsilon z leaves C_z unchanged but
multiplies y by epsilon^2. The acquired line and complete unary readout
retain these phases instead of discarding them.

Existence of this norm-nine pure-order element is the already-known
structure in the [global norm-six frame audit](../sparse-prime-charts/GLOBAL_NORM_SIX_FRAME_AUDIT.md)
and [balanced-pair acquisition equations](BALANCED_PAIR_ACQUISITION_EQUATIONS.md),
not a new operation that finds it.

The [degree-two feature audit](DEGREE_TWO_FEATURE_INTEGRALITY.md)
proves failures of the naive degree-two unit-shell Gram. Its section8
supplies an integral higher-degree repair CONDITIONAL on exact subset
moments. The [joint tensor processor](SMALL_MEASUREMENT_JOINT_TENSOR_PROCESSOR.md)
acquires exact fractional image and value modules, but leaves
integer-fiber minimum/readout acquisition separate. The
[scalar norm-one cover](SCALAR_ENERGY_NORM_ONE_COVER.md) likewise requires
an acquired suitable residue sublattice before integral scaling can
invoke the unit-vector interface. None of these interfaces currently
acquires the needed tag, norm-nine operator or useful subset moment bank
uniformly here.

Sections1--3 give the discriminant-independent CONDITIONAL decoder.
Section7 acquires its full tag bank under a measured conductor gate.
Unrestricted tag/feature acquisition and global optimization remain open.

## 6. Bounded discriminant root gives a QP tag COUNT, not its listing

The count is the existing reverse-Minkowski argument in
[critical-band Gaussian sampling](../../CRITICAL_BAND_GAUSSIAN_SAMPLING.md),
using the primary [Regev--Stephens-Davidowitz theorem](https://annals.math.princeton.edu/2024/199-1/p01).
The [visible-denominator frame construction](../../VISIBLE_DENOMINATOR_SHORTEST_FRAMES.md)
has the same normalized ideal-lattice stability mechanism. The Socratic
peer identified this specialization and the author checked it independently.

Let Lambda=f^(-1) with the standard coefficient energy q_0. Its ordinary
Gram determinant is D^(-1), so its normalized covolume is

    ell=D^(-1/(2n)), c=D^(1/n).

Multiplication by zeta is an isometry with irreducible rational action.
Uniqueness of the first canonical rational space therefore makes the
whole rank-n lattice semistable. After scaling vectors by ell^(-1), it
has determinant one and every sublattice has covolume at least one.
For t=10(log_2(n)+2), reverse Minkowski consequently gives

    sum_(y in f^-1) exp(-pi c t^2 q_0(y)) <= 3/2,
    |{y in f^-1:q_0(y)<=9}| <= (3/2)exp(9pi c t^2). (10)

For a written rational C>=c, the same statements hold with C replacing
c: the larger scaling preserves every required sublattice determinant
inequality. This avoids constructing an algebraic scaling in a sampler
input. Thus a fixed bound Droot<=C gives a quasipolynomial number of
possible fractional tags, exp(O(C log^2 n)), despite nonintegrality.

There is an exact conditional sampling interface. If one can acquire
independent centered samples on f^-1 with weights

    exp(-pi C t^2 q_0(y)),

each y of q_0(y)<=9 has probability at least

    p_*=(2/3)exp(-9pi C t^2).                       (11)

At most ceil(p_*^(-1) log(1/(p_* epsilon))) samples list the entire
ball with failure probability at most epsilon, by the union bound and
the cardinality bound1/p_*. Conditional total-variation error at most
p_*/2 per call can be accommodated by doubling the sample budget.
All draws and exact energy/decoder tests are charged. With a QP-time
implementation of THIS narrow sampler and fixed C, equations(1)--(5)
and the endpoint routine would therefore give complete free split
profile-six output in QP time at that bound.

The accepted-tag height bound is explicit. Since Norm_R(f)R is contained
in f, every y in f^(-1) has Norm_R(f)y in R. The power basis of R is
orthonormal for q_0, so q_0(y)<=9 bounds each rational coefficient of y
by three in absolute value. Such a tag has written size
O(n(1+log D)), fixed-polynomial in the original written input.
Also t is an integer because n is dyadic. The sufficient sampling
accuracy above requires O(C log^2 n+log(1/epsilon)) bits of logarithmic
total-variation precision. The assumed sampler must charge its running
time, output lengths and any finite-support truncation needed for that
accuracy, INCLUDING rejected draws outside the ball. The accepted-tag
bound alone does not price these draws. Neither the count nor the coupon
bound supplies these operations or their cost.

Full-ball sampling is SUFFICIENT, not necessary. For decision or finding
one word, it suffices to acquire a QP-cost proposal rule that assigns
probability at least exp(-polylog(n)) to some genuine tag on every
positive mixed query. Repeating it independently a charged QP number of times and
applying the exact decoder gives bounded-error decision/search; the
endpoint routine handles the other positive queries. A deterministic
QP bank guaranteed to contain one genuine tag is sufficient as well.
All proposal descriptions, failed proposals and exact checks remain
charged. Such a rule need not be Gaussian, and need not cover the whole
tag ball. No such unconditional proposal supplier is established here.

The cited prior explicitly does NOT supply this narrow sampler. Nor
does a small output count itself supply a listing algorithm. The separate
published module list decoder B(a), documented in
[the published boundary](../../PUBLISHED_BOUNDARY.md) and its
[pinned primary statement](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414), guarantees a
radius on the normalized-determinant scale divided by its approximation
factor, not the radius3 needed here. Neither wider smoothing samples nor that guarantee may be
silently substituted. Equation(10) rules out an information-count
obstruction at bounded Droot, while leaving the acquisition operation
precisely open. It also concerns only the already acquired free split
presentation and constant profile six, not arbitrary numerical minima.

## 7. A measured contraction supplies the complete tag ball

Fix a written rational C>=1; its encoding is included in the polynomial
bit costs, with the original-lattice bit exponent still absolute.
For each dyadic m=2,4,...,n, acquire

    a_m=f intersection K_m=f intersection R_m,
    N_m=Norm_(R_m)(a_m), c_m=N_m^(2/m),

and test the exact integer/rational-power gate

    N_m^2<=C^m.                                    (12)

The contraction is an integral R_m-ideal, computed by lattice
intersection in the standard embedded field. The equality of the two
intersections uses integrality of f and R intersection K_m=R_m.
Integer normal forms and ideal norms have fixed polynomial bit cost;
there is no odd-prime factorization or principal-generator search in
this recognition. Choose the first passing m. At m=n, c_n=D^(1/n),
so a supplied root bound D^(1/n)<=C guarantees a passing terminal
degree, although that degree may be too large for QP work. Failure
within a chosen smaller-m or C budget is a branch refusal, not a NO
answer for the original lattice.

### The original tag lattice lies in a small-field block lattice

The inclusion a_m R subset f ALWAYS holds. Since both are invertible
ideals of R, inversion reverses the inclusion. Put s=n/m and write
a=a_m. Then

    f^(-1) subset a^(-1)R
       =direct_sum_(0<=j<s) zeta^j a^(-1).         (13)

The standard relative power basis makes this sum orthogonal for q_0:
normalized trace kills its cross terms. No equality aR=f is needed.
The larger lattice in (13) is only a search domain; every assembled
tag is tested in the ORIGINAL f^(-1).

For nonzero x in a^(-1), the ideal (x)a is integral. Hence
|Norm_(K_m/Q)(x)|>=N_m^(-1), and arithmetic--geometric mean gives

    q_(0,m)(x)>=N_m^(-2/m)=1/c_m>=1/C.              (14)

A tag of total q_0<=9 therefore occupies at most kappa=floor(9C)
nonzero blocks in (13).

### Elementary listing of the complete base ball

The fractional ideal a^(-1) contains R_m, with finite quotient

    [a^(-1):R_m]=N_m<=C^(m/2).                    (15)

Acquire the quotient by integer normal forms and enumerate its N_m
cosets. Center the power-basis coefficients of each representative r
in [-1/2,1/2) by subtracting an element of R_m. Any point x=r+z in
that coset with q_(0,m)(x)<=9 has every coefficient of x in [-3,3].
Since z is integral and each coefficient of r is in [-1/2,1/2), every
coefficient of z is one of -3,-2,...,3. Enumerate all these 7^m
corrections, exact-check the radius and deduplicate. This lists the
ENTIRE base ball, not merely its shortest shell, with at most

    M=N_m 7^m<=(7sqrt(C))^m                       (16)

trials, including all rejected cosets and corrections.

This is the existing centered-coset coefficient enumeration in
[hidden sparse profile SVP](../../HIDDEN_SPARSE_PROFILE_SVP.md).
The prior [bounded-profile full-ball argument](../../BOUNDED_PROFILE_DESCENT.md)
also combines an enlarged block lattice, sparse assembly and exact
ramified membership tests. The separate
[subfield residue/CVP method](../../SUBFIELD_HEIGHT_CYCLE_CVP.md), using
[Micciancio--Voulgaris](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf),
is another way to list the base ball. The elementary enumeration above
already prices the operation without an external CVP call.

### Sparse assembly and complete original-word recovery

Place nonzero base-ball points in at most min(kappa,s) distinct blocks,
include zero, and retain exactly the sums having q_0<=9 and membership
in f^(-1). Equations(13)--(14) prove completeness for EVERY original
tag. Counting placements, block choices and rejected combinations by
(1+s M)^kappa gives total work

    exp(O(C log(2n)+C m log(2C)))
                 poly(original written bits + bits(C)).           (17)

Apply Sections1--3 to every retained nonzero tag and run the complete
endpoint routine once. The output is the ENTIRE original constant-
profile-six shell. Projection ideal classes and original conductor
residues are handled by that decoder; neither is required to descend.

The contraction, quotient bases and centered representatives have
polynomial written height. The finite quotient is annihilated by N_m,
so centered coordinates have denominator dividing N_m. The bounded
corrections and sparse assembly retain polynomial written height, and
the accepted-tag bound in Section6 applies. Thus the polynomial bit
exponent in (17) is absolute, independent of C and m. All recognition
trials, base enumeration failures, placements, duplicate processing and
failed decoder branches are charged. Amplify quantum arithmetic over
the full charged call count. There is no coefficient-box exponent
depending on the original input height.

For fixed C, (17) is n^{O_C(1)}2^{O_C(m)} times the same fixed
polynomial in original bits. It is QP when C,m<=polylog(n), and
polynomial when C is fixed and m=O(log n). With unrestricted m it
remains a priced exponential fallback, not a uniform QP algorithm.

### Odd-conductor descent and the purely dyadic case

Here is a sufficient arithmetic condition for a small contraction.
Let p_n and p_m be the unique dyadic primes in R and R_m. Suppose
the ODD part of f extends from R_m. Write c_2=v_(p_n)(f), s=n/m,
r=c_2 mod s and 0<=r<s. Then there is an integral ideal b of R_m
such that

    f=p_n^r bR,
    a_m=b if r=0, and a_m=p_m b if r>0.             (18)

Indeed p_m R=p_n^s, so contracting the residual dyadic factor rounds
its exponent upward once exactly when r>0. At odd primes extension
and contraction preserve b. Norms give

    c_m=2^(2*1_(r>0)/m-2r/n) D^(1/n)
                  <=2 D^(1/n), m>=2.              (19)

Thus an actual root bound D^(1/n)<=C_* and low-degree odd-conductor
descent satisfy (12) with budget C=2C_*. No dyadic exponent is
discarded, and no separate ramified decoder is required. If desired,
recognize the stated descent itself by contracting f p_n^(-r) and
checking its extension by HNF; the main contraction test needs only
(12). If f is purely dyadic, m=2 always works in (18)--(19), giving
polynomial-time complete readout at every fixed C_*.

There is also a prior prime-support criterion. For odd rational p put

    d(p)=2^(v_2(p-1)-1) if p=1 modulo4,
    d(p)=2^(v_2(p+1)) if p=3 modulo4,

clipped at n. The dyadic prime-descent calculation in
[bounded profile descent](../../BOUNDED_PROFILE_DESCENT.md) shows that
every R-prime above p is extended from R_(d(p)). Taking the largest
such dyadic degree therefore makes every odd conductor prime and its
arbitrary exponent descend. If all odd supporting rational primes are
at most P, that common degree is at most P+1, or two when the odd
support is empty. Equations(18)--(19) then give complete QP readout
when Droot is bounded and P<=polylog(n), with no constraint on the
dyadic exponent. This is a sufficient support corollary; the directly
tested contraction condition (12) is broader and needs no factorization
of that support.

This recognized arithmetic regime does not require D^18<2^n.
Conversely, the published small-D theorem does not require a small
contraction field. The two sufficient regimes keep their own scope;
neither is asserted to contain the other in full. Neither constructs
a compatible split presentation on every input or optimizes arbitrary
numerical minima.

## Review and remaining scope

The determinant/product normalization, nonnegative-valuation decoder,
endpoint completion and small-discriminant integral tag bank are prior
results of the free split product theorem. The extension here handles
negative component valuations and isolates the complete fractional tag
ball at arbitrary discriminant. Reverse Minkowski supplies its general
count. The measured contraction gate in Section7 supplies a complete
list constructively; outside affordable recognized cases, the sampler,
proposal-bank or other listing operation remains open.

All original ideal, metric, phase and residue conditions remain in the
readout. This does not acquire a split presentation on every input,
replace a nonfree determinant, find arbitrary numerical minima, or
complete the unrestricted unconditional global QP goal.

Author, root, Socratic peer and results auditor: full final saved-copy
reviews PASS through(19), including the complete endpoints, four-trial
bound, phase caveat, height/proposal interface, measured contraction
acquisition, all parameter/bit costs and precise remaining scope.
Source frozen after those reviews; no mathematical execution occurred.
