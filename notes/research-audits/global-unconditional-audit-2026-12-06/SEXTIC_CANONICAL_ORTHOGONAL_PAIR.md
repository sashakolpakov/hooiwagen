# A low-rank canonical sextic piece acquires an orthogonal pair

This note proves a new conditional branch of the canonical-tensor
reduction. For an integral unimodular projective binary dyadic lattice,
if the first canonical piece of its sixth invariant power has ring
rank one or two, its middle catalecticant vanishes identically. The
piece then has a common pair of distinct orthogonal geometric
directions in the original binary space, possibly defined over a
quadratic extension. The actual quadratic multiplier order of that pair has
a dimension-only discriminant bound strictly below 2 in root norm.

The source need not be free. This is an acquired structural branch,
not a proof that the first canonical rank is at most two. It supplies
the whole-lattice quadratic-order reinterpretation, preserving every
original word and minimum; it does not supply a quasipolynomial
optimizer over that order.

The author, root, Socratic peer and as-of auditor completed full
saved-text review and returned PASS. No mathematical program, source
routine, experiment or replay was executed. The proof below does not invoke the
tensor-semistability preprint used by the general catalecticant
criterion.

## 1. The acquired module and its real structure

Let n>=4 be dyadic, K=Q(zeta_(2n)), R=O_K and F=K^+.
Let L be an integral unimodular projective R-module of rank two,
with positive Hermitian metric H. Its ordinary metric is normalized
trace, and det(G_L)=1. Put Dline=det_R L, so nd(Dline)=1.

Acquire the actual invariant module

    Gamma=Gamma_R^6 L=(L tensor_R ... tensor_R L)^(S_6)

with its inherited metric and single scalar marking. In a local
basis e_1,e_2 write E_i for the orbit sum with i copies of e_2.
The existing divided-power supplier includes the coefficient ideals
of nonfree modules. In an orthonormal chart its Gram is
diag(binomial(6,i)), and

    det(G_Gamma)=162000^n,
    a6=nd(Gamma)^2=162000^(1/7),
    162000=product_(i=0)^6 binomial(6,i).                 (1)

Let S be its saturated first canonical submodule, of ring rank j.
Write delta=nd(S)^2. The canonical construction gives

    delta<=a6,
    S is semistable.                                    (2)

We treat j=1 and j=2. All canonical rational spaces are K-linear
by uniqueness and the scalar isometry.

The determinant-twisted real structure from
[the projective real-structure audit](DETERMINANT_TWISTED_CANONICAL_REAL_STRUCTURE.md)
extends to this even degree. In a rational determinant frame of
squared norm d, the source antiunitary T_0 satisfies T_0^2=-d^(-1),
and

    U_6=d^3 Gamma^6(T_0)                                 (3)

is a rational antiunitary involution. The degree-zero determinant
line twist preserves all canonical slopes, so U_6(S_K)=S_K.
This does not assert that U_6 preserves the integral module S.
At an orthonormal complex source chart, U_6-fixed coefficients obey

    a_(6-i)=(-1)^i conjugate(a_i).

The polynomial law

    D(T)=det(a_(i+j))_(0<=i,j<=3),
    D:Gamma --> P=Dline^12                              (4)

is coefficient-integral and homogeneous of degree four. Its
relative GL_2 weight is twelve. The usual local formulas glue over
projective modules, and nd(P)=1. In the rational chart (3), the
scalar d^12 and determinant character d^(-12) cancel, so the law
is real on the fixed space, in the compatible target real frame.

## 2. A positive quartic diagonal bound

Work at one complex place in orthonormal source coordinates. Put

    C_(i,j)=sqrt(binomial(3,i)binomial(3,j)) a_(i+j),
    J_(i,j)=(-1)^i [i+j=3],             0<=i,j<=3.

The fixed-coefficient relation gives C J=J conjugate(C). Also
J^2=-Id, det J=1 and C is symmetric. Thus A=JC is skew-Hermitian
and commutes with the antiunitary J followed by conjugation.
That antiunitary has square -Id and pairs the eigenvalues as
i lambda_1,-i lambda_1,i lambda_2,-i lambda_2, with real lambdas.
Vandermonde's identity gives

    ||A||_HS^2=||C||_HS^2=q(T),
    det A=9 D(T)=lambda_1^2 lambda_2^2.

Consequently, on the U_6-real space,

    0<=D(T)<=q(T)^2/144.                                 (5)

Indeed q=2(lambda_1^2+lambda_2^2). This is a pointwise bound in
the determinant-line metric of (4); no choice of principal
integral determinant frame is used.

If j=1 and D|S is nonzero, it is an integral map S^4->P of
operator norm at most 1/144. Product-formula comparison with its
nonzero integral image gives delta^2>=144, hence delta>=12>a6.
This contradicts (2). Therefore D|S=0 in rank one.

For j=2, choose a real orthonormal basis at each place. The
restriction f=D|S is a nonnegative binary quartic satisfying

    0<=f(x,y)<=M=1/144       when x^2+y^2=1.              (6)

The rest of the vanishing argument uses only (6), coefficient
integrality, and canonical semistability for the pure-power case.

## 3. The nonzero-discriminant branch

For an ordinary binary quartic

    f=a x^4+b x^3y+c x^2y^2+d x y^3+e y^4

use the integral invariants

    I=12ae-3bd+c^2,
    J=72ace+9bcd-27ad^2-27eb^2-2c^3,
    Disc(f)=(4I^3-J^2)/27.

The last expression is the ordinary integral discriminant
polynomial. On the unit circle write

    f(theta)=m+u_2 cos(2theta)+v_2 sin(2theta)
                 +u_4 cos(4theta)+v_4 sin(4theta),
    r_l^2=u_l^2+v_l^2.

Direct substitution into I gives

    I=16m^2-12r_2^2+48r_4^2.

Since 0<=f<=M, Parseval and f^2<=M f imply
m^2+(r_2^2+r_4^2)/2<=M m. Therefore

    I<=96M m-80m^2-60r_2^2<=(144/5)M^2.

A nonnegative real binary quartic has nonnegative discriminant:
if squarefree it has two conjugate pairs and no real roots;
otherwise the discriminant is zero. Thus

    0<=Disc(f)<= (442368/125) M^6.                        (7)

For the coefficient-integral law on a projective rank-two S,
the discriminant is an integral map

    (det_R S)^12 --> P^6.

If it is nonzero, (6)--(7) and nd(P)=1 give

    delta^12 >= 144^6/(442368/125)
              =125 * 2^10 * 3^9.                         (8)

This exceeds a6^12. Raising to the seventh power and cancelling
prime powers reduces the strict comparison to

    2^22 * 3^15 > 5^15.

For example 5/3<2 and 2^22>2^15 already prove it. This contradicts
(2), so Disc(f)=0.

## 4. Repeated factors, with the actual coefficient ideals

Assume f is nonzero and has zero discriminant. At every real
place a real root has even multiplicity, by nonnegativity.
There are three algebraic cases.

### A unique double root

The unique repeated projective root is K-rational and invariant
under the real structure. Let Kline be its saturated kernel line
in S and Qline=S/Kline. Locally choose a primitive adapted basis.
The polynomial has the form

    f=x^2(a x^2+b xy+c y^2),             c!=0.

Its transverse coefficient c is intrinsically an integral map

    Qline^2 tensor Kline^2=(det_R S)^2 --> P.

It is unaffected by changing a lift of the quotient basis; this
can also be read from the order-two associated-graded jet along
the kernel. At an orthonormal real adapted basis, c>0 and a>=0.
Evaluating at (1,1)/sqrt(2) and (1,-1)/sqrt(2) gives a+c<=4M.
Thus c<=4M=1/36. The nonzero integral map forces

    delta^2>=36,                 delta>=6>a6.             (9)

The last comparison follows from 6^7=279936>162000.

### A quadratic square

If the two repeated roots are distinct, write f=c_0 q^2 with a
squarefree quadratic q over K. This includes split and irreducible
quadratics. At each localization, let the coefficient ideal of q
be the ideal generated by its coefficients in a local basis of S.
These ideals glue to a fractional target line T: polynomial
coefficient content is unchanged under invertible integral changes
of the source basis. The law q:S->T is coefficient-integral.

Gauss's lemma over every DVR makes c_0 T^2->P integral. Give T
the Hermitian metric for which this map of rational lines is an
isometry. Since P has normalized determinant one,

    nd(T)>=1.

At each place q is real up to a phase: its square is real and
nonnegative. After removing this phase, (6) gives |q|<=1/12
on the unit circle. Both eigenvalues of its real quadratic matrix
therefore have absolute value at most 1/12. Its nonzero quadratic
discriminant has absolute value at most 1/36. It is the integral
map

    (det_R S)^2 --> T^2.

Its image has normalized determinant at least nd(T)^2>=1.
The same comparison proves (9). This coefficient-line argument
does not assume q has integral coefficients in a principal global
frame, or that the scalar c_0 is a square in K.

### A fourth power

The remaining case is f=c_0 ell^4. Its root is K-rational.
For the saturated quotient line Qline defined by ell, local Gauss
content gives an integral map Qline^4->P. Its norm is at most
1/144 by (6), so delta(Qline)>=12. Semistability of the rank-two
canonical S gives delta(Qline)<=delta, a contradiction.

These cases are exhaustive. A triple root must be K-rational and
real up to the induced involution; a distinct remaining real root
would make f change sign. Thus it can occur here only as a fourth
power. We have proved

    rank_R S<=2  ==>  D|S=0.                             (10)

No polarization multiplier or tensor-semistability theorem is
used in (7)--(10).

## 5. Singularity gives one common orthogonal pair

Let T be a nonzero U_6-fixed vector of S_K. Such vectors span S_K
over K; they can be acquired by rational linear equations over F.
The singular middle catalecticant gives an apolar annihilator of
degree at most three. Its minimum-degree generator is unique up
to scalar. Here is a direct justification of the particular
binary apolar fact needed, without a general classification.

Let p be a minimum-degree annihilator and q any annihilator of
degree at most three. Put h=gcd(p,q). If h does not annihilate T,
then T'=h(partial)T is a nonzero form of degree 6-deg(h), killed
by the coprime operators p/h and q/h. Two coprime binary forms of
degrees a,b generate every form of degree at least a+b-1: the
degree-(a+b-1) assertion is the invertible Sylvester resultant
map, and multiplication gives higher degrees. Here

    a+b-1<=5-2deg(h)<6-deg(h).

Thus all differential operators of degree deg(T') would kill T',
a contradiction in characteristic zero. Hence h annihilates T.
Minimality of p forces h to be a scalar multiple of p, proving
that p divides q and, in particular, uniqueness in minimum degree.
This is also the low-degree part of the classical binary apolar
description used in the
[existing tensor readout](HESSIAN_AND_APOLAR_TENSOR_READOUT.md).

The unique generator line is preserved by the induced source
antiunitary, so its projective root divisor is T_0-stable. At
every complex place T_0 has no fixed projective point and sends a
line to its Hermitian-orthogonal line. A stable divisor has even
degree. Its nonzero minimum degree at most three is consequently
two. The quadratic is squarefree: a repeated root would be a fixed
projective point. Its two primal sites are distinct and orthogonal.
As usual the primal site of a linear differential factor is its
kernel, rather than its coefficient vector.

Over a field naming the two sites, change coordinates so the
quadratic differential operator is a nonzero multiple of
partial_X partial_Y. Its kernel on sextics consists exactly of
the span of X^6 and Y^6. Thus T is a sum of two nonzero sixth
powers on the two sites. Neither coefficient vanishes, since a
single power would have a degree-one apolar annihilator. The pair
is K-defined as an unordered pair; its individual sites need not
be K-rational.

If j=2, take a U_6-real K-basis T_0',T_1' of S_K. Their site
pairs must agree. If they differ, they are disjoint: sharing a
site forces its unique orthogonal partner to be shared as well.
After extending the field to name the four sites, a generic real
linear combination has four distinct sixth-power summands, all
with nonzero coefficients. Its degree-two catalecticant factors as

    V_4 diag(weights) V_2^transpose,

where V_l is the degree-l Veronese evaluation matrix on those
sites. V_4 is injective on four distinct sites, while V_2 has
rank three. The catalecticant would therefore have rank three
and have no quadratic annihilator. This contradicts the preceding
argument for every nonzero real combination. A parameter avoiding
the finitely many coefficient cancellations can be chosen in F;
this is a proof of common support, not an algorithm requiring a
simultaneous splitting field.

Thus both ranks in (10) acquire a common orthogonal pair. Unlike
the moving quartic pencils, the degree-six evaluation dimensions
rule out moving pairs here.

## 6. Actual order and discriminant bounds

Acquire the algebra E of K-endomorphisms diagonal on the pair,
the actual multiplier order O=E intersect End_Z(L), and the
original ideal I and positive coefficient beta. The
[exact whole-lattice transfer](QUADRATIC_SITE_MINIMUM_TRANSFER.md)
includes split and nonsplit E, retains the actual nonmaximal order,
and preserves every original word and minimum. In particular,

    beta I I^dagger=Different(O/R)^(-1).

Put D_O=Norm_(K/Q)(disc(O/R)), and t=D_O^(1/n).
The [exact endpoint formula](QUADRATIC_ENDPOINT_DIFFERENT_BOUND.md)
gives for degree six

    J_6=I^6 Different^5,
    beta^6 J_6 J_6^dagger=Different^4,
    nd(J_6)^2=t^(5/2).                                  (11)

If j=2, saturation makes S the full endpoint module J_6. Hence

    t<=a6^(2/5),
    D_O^35<=162000^(2n),
    t<2.                                                (12)

The final inequality is the exact integer comparison
162000^2<2^35.

If j=1, take a U_6-fixed rational generator and write its endpoint
coefficient as x in E. It is regular: the fixed condition pairs
the two nonzero endpoint components. The equal weighted magnitudes
at every place imply

    h=beta^6 x x^dagger in F,             h>>0.

Write S=C x for its actual fractional R-ideal C. Its metric is
2h times the normalized-trace scalar metric. Since Cx O subset J_6,

    (h C conjugate(C)) O subset Different^4.

Taking norms gives Norm_K(h C conjugate(C))>=D_O^2. Thus

    delta>=2t^2,
    t<=sqrt(a6/2),
    8^n D_O^14<=10125^n.                                (13)

The determinant-twist scalar cancels in this fixed-generator
calculation exactly as in the rank-one quartic endpoint proof.
It does not require an integral U_6 or a principal coefficient
ideal C. All ideal norm comparisons also hold for a split quadratic
algebra.

## 7. Acquisition, validation and remaining scope

The invariant module has fixed ring rank seven. The existing
divided-power/HNF supplier and canonical-filtration source have
QP(n)*beta^C cost with a fixed original-bit exponent C. No source
call is made on a fourth tensor power of S. The ordinary module,
its metric, its canonical source record and all saturation data
remain charged.

The restriction D|S has at most five coefficients when j<=2.
It can be expanded and checked exactly in polynomial written-bit
time. A real basis is acquired by solving the rational fixed-space
equations; its rows need not be integral or short. The quadratic
apolar kernel is acquired by fixed-size field linear algebra.
Factoring that quadratic, or constructing its abstract quadratic
algebra, does not require enumerating a residue field or a class
group. The actual order, ideal and metric are then obtained by the
previous exact-transfer operations, with polynomial written-bit
cost after the canonical source call. Tests (12)--(13) can use
integer powers and do not require a numerical separation promise.

The prior [canonical catalecticant criterion](CANONICAL_CATALECTICANT_VANISHING.md)
already gives an acquired small-rank vanishing test with explicit
polarization costs. The present rank-two sextic proof uses its
degree-six positive diagonal, the integral binary-quartic
discriminant and repeated-root jets instead. The quartic automatic
branch, determinant twist, apolar readout, endpoint different and
whole-lattice transfer are credited in their links above. No new
general canonical-filtration or CM-order optimization theorem is
claimed.

Nothing here forces j<=2; ranks three through seven remain outside
this result. Failure of this branch is not an exact-SVP exclusion.
Success acquires a bounded-discriminant actual quadratic order,
not a supplied minimum line: all original words are retained by
the exact reinterpretation. The existing profile-six endpoint
recognition and complete codifferent menu can be applied, but their
general mixed-site optimizer is still not quasipolynomial.
