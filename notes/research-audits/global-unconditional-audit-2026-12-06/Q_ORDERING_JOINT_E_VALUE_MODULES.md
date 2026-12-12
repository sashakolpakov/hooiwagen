# Complete joint E-valued polynomial modules by q-ordering

This theorem develops the earlier
[next-continuation candidate](NEXT_CONTINUATION_Q_ORDERING_JOINT_VALUE_MODULES.md).
It acquires the full module of LOCAL E-polynomial values, including
ramified primes and arbitrary coefficient height. It therefore acquires
all integer-valued E-linear combinations before taking a relative norm.
It does not acquire the Gaussian joint module of already-taken norms.
No numerical experiment or frozen artifact is changed.

Ordinary P-ordering interpolation and the value/coefficient factorial
sandwich belong to classical Bhargava theory. See his
[P-ordering paper](https://collaborate.princeton.edu/en/publications/p-orderings-and-polynomial-functions-on-arbitrary-subsets-of-dede/)
and [fixed-divisor paper](https://www.sciencedirect.com/science/article/pii/S0022314X9892220X)
for their antecedents. Projective interpolation and homogeneous Newton
completion are also prior results: Johnson--Patterson, *Integers* 11
(2011), A21, Propositions 10, 11 and 14, Definition 12 and Lemma 13,
printed pages 5--6, give the projective ordering, homogeneous
integer-valued basis and unitriangular evaluation argument.
[Primary paper](https://math.colgate.edu/~integers/l21/l21.pdf#page=5).

The contribution recorded here is an acquired DVR/nonfree-module,
joint-value-module and bit-cost composition of those results, not a
claim of novelty for ordinary or projective interpolation. The exact
lower-set and algorithmic claims used here are proved below without
importing an unstated algorithm.

## Input, output, and scope

Let n>=2 be a power of two, E=Q(zeta_(2n)), O=Z[zeta_(2n)], and A=Z[i].
Thus [E:Q]=n; the maximal order, power basis, multiplication constants,
and primitive element are explicit. Let L have O-rank R, given in an
acquired E-coordinate chart by its ordinary lattice basis and marked
action. Give P ordinary polynomials in those R E-coordinates,

    F(X)=(F_1(X),...,F_P(X))=sum_(|nu|<=K) r_nu X^nu,
    r_nu in E^P.

K is a numerical total-degree bound and the coefficient array is part
of the written data. Put N=binomial(R+K,R). The output is the exact
fractional O-module

    V=span_O{F(x):x in L} subset E^P,                     (1)

with polynomial dependencies and its bilinear dual after quotienting
those dependencies. Cost is polynomial in N,n,P,R,K and written input
bits, using the existing charged
[deterministic pseudo-HNF interface](RELATIVE_DESCENT_COMPUTATION_AUDIT.md).
Thus K,P quasipolynomial and R polylogarithmic in n give QP(n) times a
FIXED polynomial in original written height.

For circuit input, acquiring this coefficient array and bounding its
expanded coefficient/output height are additional charged steps.
Numerical degree alone does not bound heights of circuit constants.
No polynomial-in-log(K) or unrestricted circuit-size claim is made.

## Local digit ordering

Let B=O_P be a DVR with uniformizer pi and residue size q. Choose
integral residue lifts c_0=0,c_1,...,c_(q-1). For j=sum_l j_l q^l put
a_j=sum_l c_(j_l) pi^l. Only lifts needed for j<=K are constructed.
Define

    w_q(j)=sum_(h>=1) floor(j/q^h),
    d_j=product_(0<=r<j)(a_j-a_r),
    phi_j(T)=product_(0<=r<j)(T-a_r)/d_j,
    phi_0=1.

For any x in B, at least floor(j/q^h) of the first j points agree
with x modulo pi^h, by counting their first h base-q digits. At x=a_j
the count is exactly floor(j/q^h). Summing over h proves

    v_pi(d_j)=w_q(j),   phi_j(B) subset B.                (2)

This uses neither unramified Frobenius nor ordinary-integer density.
Also phi_j(a_i)=0 for i<j and phi_j(a_j)=1.

## Lower Newton simplex and structural precision

For alpha put phi_alpha(X)=product_r phi_(alpha_r)(X_r) and
a_alpha=(a_(alpha_1),...,a_(alpha_R)). Use S_K={alpha>=0:|alpha|<=K}.
The leading monomial of phi_alpha is X^alpha/product_r d_(alpha_r);
every other exponent is coordinatewise smaller. These N polynomials
therefore form a basis of the total-degree-at-most-K space over E.

The matrix phi_alpha(a_beta), alpha,beta in S_K, is lower triangular
with diagonal one when ordered by total degree: a nonzero entry
requires alpha<=beta coordinatewise, and equal total degree then forces
alpha=beta. All entries are in B. In the Newton expansion
G=sum_alpha b_alpha phi_alpha, each row b_alpha is consequently a
B-linear combination of the N rows G(a_beta). Conversely all G(x)
are B-linear combinations of the b_alpha. Hence

    span_B G(B^R)=span_B{G(a_alpha):alpha in S_K}.         (3)

This is an exact module equality, also for fractional coefficient rows.
If C_B denotes the ordinary coefficient-row module and V_B the value
module, then V_B subset C_B. Furthermore

    sum_r w_q(alpha_r)
       =sum_(h>=1) sum_r floor(alpha_r/q^h)<=w_q(K).

The coefficient denominators of every phi_alpha have at most this
valuation. Expressing ordinary coefficients through the b_alpha gives

    pi^(w_q(K)) C_B subset V_B subset C_B.               (4)

In particular V_B=C_B when q>K. After normalizing the nonzero C_B to
B^h, precision a_P=w_q(K)+1 determines the full value module as an
inverse image modulo pi^a_P. This structural depth is independent of R
and original coefficient height. Known coordinate denominators can
require larger RAW precision; that separate cost is explicitly charged.

## Common-degree binary banks: K+1 projective values

This specializes the construction of Johnson--Patterson cited above;
their rational p-local setting has the same valuation sequence
b+w_p(b), b=floor(j/(p+1)). The following proof supplies the needed
residue-size-q DVR version and its vector-module consequences.

Suppose R=2 and every column is homogeneous of the SAME degree K.
There is a smaller complete evaluation set. Label the q+1 projective
residue directions by the q charts (c+pi*T,1) and the infinity chart
(1,pi*T). Cycle through these classes. Within each class use, in order,
the affine digit points a_0,a_1,... above. This defines primitive
vectors v_0,v_1,..., each with one coordinate exactly one.

For j previous vectors put b=floor(j/(q+1)). Every first-level class
contains either b or b+1 previous points. A primitive source in a
class containing l points has determinant-product valuation at least
l+w_q(l): determinants with other classes are units, while those in
its class are pi times the affine differences. The next chosen vector
lies in a class with exactly b points and attains b+w_q(b). Thus

    nu_j=b+w_q(b)
      =min_(primitive v) v_pi(product_(r<j) det(v_r,v)).  (5)

Let ell_r(X,Y)=det(v_r,(X,Y)). For each j choose m_j=X or Y with
m_j(v_j)=1, and set

    Phi_j(X,Y)=
      product_(r<j) ell_r(X,Y) * m_j(X,Y)^(K-j)
      / product_(r<j) ell_r(v_j),     0<=j<=K.

Equation (5) proves that Phi_j is integer-valued on primitive sources;
homogeneity gives the same assertion on all B^2. Their evaluations
Phi_j(v_i) are lower triangular with diagonal one. They form a basis
of the (K+1)-dimensional homogeneous binary space. Repeating the module
argument proves

    span_B G(B^2)=span_B{G(v_0),...,G(v_K)},
    pi^(nu_K) C_B subset V_B subset C_B.                 (6)

Thus only K+1 points and precision nu_K+1 are required, even for a bank
of many common-degree columns. The cutoff is q>=K, since then nu_K=0.
Mixed-degree binary banks use the lower-simplex theorem unless a
separate valid homogeneous representation is supplied.

For the FULL bank X^K,X^(K-1)Y,...,Y^K, the square evaluation matrix
has projective Vandermonde determinant, up to sign,

    product_(0<=r<j<=K) det(v_r,v_j).

Its row module is the complete value module by (6). Therefore its
index in the full coefficient module B^(K+1) has exact valuation

    length_B(C_B/V_B)=sum_(j=0)^K nu_j.                  (7)

This exact index assertion concerns the full monomial bank. An arbitrary
projected bank retains (6), but its index must be acquired from its
own evaluation matrix. For nonfree binary L, local ideal generators
normalize the full monomial coefficient module, so (7) applies to the
index relative to that coefficient module as well.
Consequently the global full-monomial index relative to its
ideal-weighted coefficient module is exactly

    [C:V]=product_P N(P)^(sum_(j=0)^K nu_j(N(P))).        (7a)

Only residue norms less than K contribute. Nonfree source-ideal factors
belong to C and are not omitted from an absolute determinant calculation.

## Global coefficient module and actual-word local charts

Acquire the nonfree pseudo-basis L=direct_sum_r I_r v_r using the
credited cyclotomic normal-form interface. In these coordinates form

    C=sum_(|nu|<=K) (product_r I_r^(nu_r)) r_nu subset E^P. (8)

An ideal times a row is acquired from an ordinary ideal basis. Exact
module compression after additions keeps the representation polynomial
in N,n,P and coefficient height. Fractional ideals and coefficients
are permitted, with cleared denominators retained exactly.

The E-row space of C is the space of ordinary coefficient rows. A
coefficient vector annihilating it is precisely a formal polynomial
identity. Select h independent polynomial columns, project onto them,
and retain the exact expressions for all dependent columns. On this
quotient C has full E-rank h. The case h=0 is the zero bank.

For a prime P choose u_r in I_r with v_P(u_r)=v_P(I_r). Such an element
is found among an acquired ordinary ideal basis: its minimum basis
valuation equals the ideal valuation. Then u_r v_r is an ACTUAL global
word in L, and these R words are a basis of L_P over B=O_P.

Choose a global pi in P outside P^2 by ideal membership tests, and
global integral representatives for the residue field. All digit
points a_j then lie in O. Consequently every evaluation word

    x_alpha=sum_r a_(alpha_r) u_r v_r                     (9)

is already an actual member of L; no approximate lifting or density
assumption is needed. In the homogeneous binary specialization use the
two coordinates of the projective v_j instead of a_alpha.

Substitution by the u_r shows that C_P is exactly the ordinary
coefficient module of this local polynomial bank. Acquire a local
basis of C_P in the same way from a pseudo-basis of C: choose actual
global module rows c_1,...,c_h attaining the corresponding ideal
valuations. With T the matrix of these rows, right multiplication by
T^-1 identifies C_P with B^h. The transformed local coefficients are
integral by construction. Evaluate (9), apply T^-1, and acquire their
row module modulo pi^(w_q(K)+1), or modulo pi^(nu_K+1) in (6).

The local theorem proves that these finitely many actual values
generate V_P exactly. One inclusion holds because they are global
values. The other holds because every global word has local coordinates
in B^R, so all its evaluations lie in the module (3). This proves the
global/local correspondence without silently replacing L by a larger
domain.

## Finite-prime recovery by integer normal forms

For N(P)>K, (4) gives V_P=C_P; these primes require no work. Enumerate
only rational primes p<=K and their primes P in the known dyadic
cyclotomic order, keeping those with N(P)<=K. Finite-field factoring at
these numerical small p, the ramified dyadic local data, and ideal
arithmetic have polynomial cost in n and numerical K. No input ideal,
large coefficient, or evaluation determinant is factored.

At a retained P, let U_P be the acquired normalized row module modulo
P^a_P. Define the global submodule of C by the finite condition

    {z in C : z T^-1 mod P^a_P belongs to U_P}.           (10)

An ordinary integer basis of C maps into the finite abelian quotient
((O/P^a_P)^h)/U_P. Its inverse image is acquired by integer Smith/Hermite
normal forms. Intersect these finitely many conditions inside C.
They are O-linear, so the resulting ordinary lattice is an O-module;
one may convert it back to pseudo-HNF. Localizations equal V_P at every
prime, hence the resulting module is exactly (1). No constructive
factorization of a large integer or hidden class-group oracle enters.

K=0 requires no prime correction and returns C. The common-degree
binary specialization may omit the additional primes N(P)=K, since
its structural depth there is zero.

## Original-bit and output-size accounting

The coefficient and module operations have matrix dimensions polynomial
in N,n,P,R. Ideal products in (8) have exponents totaling at most K,
so their bit heights grow polynomially in K and input height. Local
basis elements come from acquired global ideal bases. Uniformizers
and residue lifts have polynomial field/small-prime height, and digit
points use O(log(K+1)) digits. Their actual-word evaluations therefore
have polynomial bit height in N,n,P,R,K and the original written bits.
Normalizing C_P may introduce denominators depending on original
height. Their valuations and the extra raw precision they require are
computable from the written transformation and remain polynomial in
that height. They do not increase the structural depth w_q(K)+1.

There are at most n primes above each rational p, and at most nK
retained prime ideals. Each local computation uses N evaluations and
precision at most K+1. No enumeration of q^a_P input words occurs.
Residue-ring matrices can be represented by integer bases and compressed
with exact normal forms; their bit dimension is polynomial in n,h,a_P
and log p, rather than in the residue-ring cardinality.

There is also a useful global bound independent of original height:

    log [C:V] <= h sum_P w_(N(P))(K) log N(P)
                <= h*n*log(K!).                         (11)

For the second inequality, write N(P)=p^f and use
w_(p^f)(K)<=w_p(K) and sum_(P above p) f<=n, then Legendre's formula
sum_p w_p(K) log p=log(K!). Thus successive finite-index intersections
cannot hide an original-height exponent in their output. Relative to
an ordinary basis of C, their integer HNF matrices have entries bounded
by the final index; their logarithmic heights are bounded by (11).

Together with the cited polynomial pseudo-HNF interface this proves a
fixed polynomial bit bound in N,n,P,R,K and the original written bits.
The bound is not beta^O(R) for original height beta. At K,P<=QP(n) and
R<=polylog(n), N<= (K+1)^R is QP(n), yielding the stated
QP(n)*poly(beta) regime. Source-chart acquisition and coefficient-array
generation remain charged as specified in the input section.

The output is an exact module description with finite local validity
certificates. It does not assert that every reported global module
basis row is itself one polynomial evaluation. The local grid rows
are actual evaluations, and the localization argument proves the full
global module equality.

## Integer-valued coefficient space and norm-ray divisors

On the independent h-column quotient, the exact space of O-integer-valued
combinations is the bilinear dual

    V^#={c in E^h : z.c in O for every z in V}.           (12)

If a pseudo-basis is V=direct_sum_j J_j b_j and B has rows b_j, then
Bc belongs to direct_sum_j J_j^-1. This gives (12) by ideal inversion
and an exact E-linear change of coordinates. The pairing has no complex
conjugation. Restore original coefficient coordinates using the saved
column-dependency map; its kernel consists of formal identities.

For ANY subsequently supplied coefficient vector c, not only one in
V^#, the fractional ideal of E-values of f_c=c.F is exactly

    J_c=c.V=sum_j J_j (b_j.c).                           (13)

If it is zero, f_c is an identity. Otherwise the ideal generated by the
Gaussian relative norm values N_(E/Q(i))(f_c(x)) is exactly
N_(E/Q(i))(J_c). To prove equality, fix a Gaussian prime p. A local
grid generates J_c at every P above p, so some actual grid value attains
its minimal valuation. Module CRT combines these words to preserve
their values simultaneously at all those primes. Polynomial continuity
ensures a sufficient finite precision. Thus the minimal p-valuation
is precisely sum_(P above p) f_(P/p) v_P(J_c), which is the ideal norm
exponent. This proves equality even when J_c is fractional or nonprincipal.

There is a uniform source-precision bound for this CRT step: if c.C is
nonzero, (4) implies v_P(J_c)-v_P(c.C)<=w_q(K). Two source words whose
local basis coordinates agree modulo pi^(w_q(K)+1) therefore have
f_c-values differing by strictly more than the minimum valuation.
This preserves a chosen attaining value, even for a newly supplied c.

The Gaussian fractional ideal norm has an acquired generator gamma_c.
Consequently N(f_c)/gamma_c is a primitive integer-valued Gaussian ray,
up to a Gaussian unit. Computing the ideal image (13) and its norm uses
normal forms, not factorization of its potentially large norm. The
CRT argument proves completeness; it does not require enumerating all
primes dividing J_c. Given a specified prime, the attaining local
evaluation and a CRT witness can also be acquired with its input costs
charged.

This acquires the full O-integer-valued LOCAL coefficient lattice and
full normalization of every sum BEFORE norm. It does not acquire the
module generated by (N(F_1(x)),...,N(F_P(x))), nor the integer-valued
Gaussian combinations of those already-normed columns. Conjugated
SOURCE variables, traces, and other Galois-dependent functions are not
ordinary E-polynomials in the stated R variables and cannot be treated
as independent variables without a new domain/degree argument.

Neither (12) nor (13) solves shortest-vector selection in its coefficient
lattice or ensures a favorable geometric norm. A successful homogeneous
binary f_c retains finite E-line readout from the
[binary theorem](BINARY_HOMOGENEOUS_POLYNOMIAL_VALUE_DIVISORS.md).
Uniform successful certificate acquisition and recursive SVP coverage
remain separate. The proof auditor independently full-read this theorem
and accepted the lower simplex, projective specialization, actual-word
nonfree charts, index and height bounds, bilinear dual, and norm-CRT
composition. The [saved independent review](Q_ORDERING_GEOMETRIC_SELECTION_AUDIT.md)
also checks the geometric limitations separately. Root full-read both
notes and checked the arithmetic and geometric arguments. No numerical
run is asserted by this theorem.
