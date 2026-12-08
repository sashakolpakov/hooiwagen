# Norm-matrix rigidity and finite line recovery

The whole-slope selector searches for one norm polynomial in an acquired
relation space. A different use of the same polynomial equations can
recover finitely many possible line orbits even when no single slope
polynomial is a relation. The input to this readout is the actually
certified rational relation space, not the unknown ideal of all true
minimum relations.

## The exact target after isolation is a hyperplane

Let E be a dyadic CM field of degree 2m containing Q(i). In an acquired
rational E-chart write a word as v=(v1,v2). For common real parameters
a,b, set Z=a+i*b and

    P_ab(v)=product_(sigma in Gal(E/Q(i)))
                      |sigma(v1)-Z*sigma(v2)|^2.        (1)

These are the [whole-slope-family polynomials](GLOBAL_SLOPE_RELATION_SEARCH.md).
The common parameters are not conjugated. Their rational interpolation
grid spans a rational polynomial space V. More generally a homogeneous
degree-2ms norm bank with local bidegree (s,s) satisfies

    P(u*v)=Norm_(E/Q)(u)^s P(v)                         (2)

for every u in E and every bank polynomial P, including every real
linear combination of its columns.

Suppose a nonempty candidate set is contained in one E-line E*v and
V contains a polynomial nonzero at v. Then its TRUE relation space is

    R_true={P in V:P(v)=0}=ker(evaluation_v),

which has codimension exactly one. Equation (2) proves both directions:
nonzero scalars have nonzero norm, so vanishing at any nonzero point of
the line is equivalent to vanishing on the whole line. The full slope
bank satisfies the nonzero-evaluation condition: a nonzero word has
only finitely many vanishing finite slopes, unless v2=0, when none
vanish. It also contains the infinity polynomial Norm_E(v2).

The existing [deterministic positional isolation](../../INVARIANT_SEARCH_TO_VALUE.md)
constructs a perturbation preserving original minima and forcing all
perturbed minima onto one E-line. At its true minimum threshold the
preceding codimension-one conclusion therefore applies. It describes
the exact algebraic target, without requiring a value oracle to
construct the perturbation. It does not show that an affordable
certificate method has already acquired R_true.

## A rank-one rational matrix for every word

Define the univariate norm polynomial

    p_v(Z)=Norm_(E/Q(i))(v1-Z*v2)
          =sum_(j=0)^m b_j(v) Z^j in Q(i)[Z].           (3)

Put b=(b_0,...,b_m)^T and M(v)=b*conjugate(b)^T. Then

    P_ab(v)=|p_v(a+i*b)|^2
           =z(Z)^T M(v) conjugate(z(Z)),
    z(Z)=(1,Z,...,Z^m)^T.                              (4)

For v!=0, p_v is nonzero. M(v) is Hermitian PSD of rank one, its real
and imaginary entries are rational, and trace(M(v))>0 is rational.
Thus the normalized matrix Mhat(v)=M(v)/trace(M(v)) is also rational.
No square-root normalization is used.

The matrix depends only on the E-line, up to its Galois orbit: replacing
v by u*v multiplies p_v by Norm_(E/Q(i))(u), hence multiplies M(v) by
the positive rational Norm_(E/Q)(u). If v2!=0, p_v has degree exactly
m and roots sigma(v1/v2), with multiplicities. If v2=0, p_v is a
nonzero constant. Intermediate degree drops are not produced by actual
nonzero E-words.

For a rational grid point Z_l=a_l+i*b_l define

    C_l=conjugate(z(Z_l))*z(Z_l)^T.

Equation (4) is P_l(v)=Tr(M(v) C_l). An acquired rational relation
sum_l r_l P_l=0 therefore gives the linear matrix equation

    Tr(M C_r)=0,   C_r=sum_l r_l C_l.                   (5)

All coefficients are Gaussian-rational and are acquired by exact
interpolation and rational linear algebra. Polynomial identities in
the grid can first be removed using its acquired dual Gram. Only
relations certified on every candidate are used in (5).

For the full (2m+1)-by-(2m+1) rational parameter grid, these are complete
matrix coordinates: V has dimension (m+1)^2 over Q. The matrices C_l
span the Hermitian space, since a polynomial in a,b of degree at most
2m in each variable vanishing on that grid is zero; the invertible
substitution Z=a+i*b, conjugate(Z)=a-i*b then identifies its Hermitian
coefficients. There are no further physical linear identities. Over
the real embedding space the m pairs (sigma(v1),sigma(v2)) are
independent complex pairs, and their product of linear polynomials
represents every complex polynomial of degree at most m. Thus the
matrices b*b^* span all Hermitian matrices. Rational E-words are dense
in that real embedding space, so polynomial identities are unchanged.
Acquiring the full true relation hyperplane therefore leaves exactly
the one-dimensional matrix ray span{M(v)}.

## Finite normalized rank-one locus: an acquired readout theorem

Let S be the rational real vector space of Hermitian (m+1)-by-(m+1)
matrices satisfying all the acquired equations (5). Compute a rational
basis H_1,...,H_h and write M(y)=sum_j y_j H_j. Consider the REAL set

    X={y in R^h:Tr(M(y))=1,
                   every 2-by-2 minor of M(y) vanishes}. (6)

Complex minors mean that both their real and imaginary parts vanish.
No separate PSD oracle is required: a Hermitian matrix whose minors
vanish has rank at most one, and trace one forces its single nonzero
eigenvalue to be one. Consequently it is PSD. In particular, X is
compact in matrix coordinates and contains Mhat(v) for every actual
candidate word v.

**Theorem.** Given the relation space, one can determine whether X is
empty, finite, or positive-dimensional in exact real algebraic
arithmetic. If it is finite, one can acquire all its points and a
cover of every actual candidate by at most m times the number of
rational points proper E-lines (with infinity included). The bit
cost is polynomial in the written matrix heights times
2^poly(h), with polynomial additional factors in m. When h is
polylogarithmic in the original conductor degree n this is
quasipolynomial. A positive-dimensional outcome is an explicit
decline of this finite-locus readout, not a claim that no candidate
exists.

Here are concrete prices, including the real-dimension decision.
Clear denominators in the linear trace equation and in the real and
imaginary quadratic minor equations f_j(y). Replace them by the single
quartic

    F(y)=sum_j f_j(y)^2.                               (7)

Its real zero set is exactly X. The coefficient count in h variables
is polynomial in h, and construction and coefficient heights are
polynomial in m,h and the written heights. This step does not preserve
the complex zero set, and no complex-dimension test is substituted.

For each coordinate y_i, eliminate the other coordinates from
exists y_(not i):F(y)=0 by one-block real quantifier elimination. A
univariate sign decomposition tests whether its projection contains
an interval. X is finite exactly when all its coordinate projections
are finite. The one-block algorithm and its coefficient-height bounds
give a conservative 4^O(h^2) structural cost. This uses the critical
point/one-block algorithms, not doubly exponential generic CAD; see
[Basu's survey, Theorems 2.15--2.16 and Section 2.3, printed pages 11--12](https://www.math.purdue.edu/~sbasu/raag_survey2011.pdf).

In the finite case each point is a connected component. The classical
real algebraic component bound for a degree-four polynomial gives
at most 4*7^(h-1) points for h>=1; see [Basu--Roy, introduction, printed page 2](https://www.math.purdue.edu/~sbasu/revision-18-jun-2014.pdf).
Exact component sampling therefore acquires all points in joint real
univariate representations. Their degrees and coefficient heights have
singly exponential structural bounds. Using one joint sample field
avoids multiplying a separately constructed field degree for every
coordinate. Empty S or h=0 is handled directly by the trace equation.

For each sampled point, test exactly whether all real and imaginary
matrix entries are rational. This is ordinary algebraic-number
arithmetic and rational minimal-polynomial/root comparison. Discard
every nonrational ray: actual normalized word matrices are rational.
This is not a search for rational points on a positive-dimensional
variety; only a completely acquired finite algebraic set is filtered.

## Exact field-line readout, without a square root

For a retained rational matrix M, choose j with M_jj>0 and use its
j-th column as the coefficients of p(Z) in Q(i)[Z]. Rank one gives

    M=M_(:,j) M_(:,j)^*/M_jj.

Thus p is proportional to the polynomial defining the matrix ray.
For an actual word it is proportional to p_v in (3). A constant p
gives the infinity line v2=0. A nonconstant p of degree other than m
can be rejected as nonphysical.

For degree m, factor p over the explicitly known field E and acquire
all its E-roots alpha. This has deterministic polynomial bit cost in
the field degree, polynomial degree and written heights using exact
[number-field polynomial factorization](https://ir.cwi.nl/pub/2541/2541D.pdf).
Each root supplies the proper rational E-line

    v1=alpha*v2.                                      (8)

For every actual word, its own ratio v1/v2 is one of these roots;
therefore these lines cover all candidates producing the ray. There
are at most m distinct roots. If desired, discard an entire ray
unless p is proportional to Norm_(E/Q(i))(alpha-Z) for an acquired
root alpha. Norm determinants and proportionality tests have
polynomial bit cost. This stronger compatibility test cannot discard
an actual word: its factor Norm_(E/Q(i))(v2) is a nonzero scalar.

An exact HNF/kernel computation intersects each line with the original
integral lattice and transports the original metric. Spurious
children are harmless. The [all-child height refresh](ADAPTIVE_NORM_BANK_ACQUISITION.md)
retains a uniform height bound and rejects children unable to contain
a vector through the given threshold. Neither a normalized matrix
ray nor a field root alone is declared a shortest lattice word.

The same operation handles the empty finite locus or a finite locus
with no physical rational rays: then every putative nonzero candidate
would have a normalized rational matrix in the locus, a contradiction.

## A strict readout gain over single-family intersection

Let v^(1),v^(2) have finite ratios in disjoint Gal(E/Q(i)) orbits, and
let b_1,b_2 be the coefficient vectors of their norm polynomials.
They are independent. Suppose the acquired annihilator is exactly

    S=span_R{b_1 b_1^*, b_2 b_2^*}.                    (9)

For an injective two-column matrix B=[b_1,b_2], every element is
B diag(u1,u2) B^*. Its rank equals the number of nonzero u_i. The
trace-one rank-one locus therefore consists of exactly the two
normalized rays. The finite-locus readout acquires both line orbits.

But there is no single P_ab in the relation space: it would have to
vanish at both v^(1) and v^(2), so a+i*b would have to lie in both
disjoint ratio orbits. As an explicit algebraic example, use ratios
0 and 1, with norm polynomials proportional to Z^m and (1-Z)^m.
Thus the new readout can succeed at the same polynomial degree when
the earlier single-slope relation-intersection test declines. This
is an exact implication for an acquired relation space, not a claim
that (9) has been acquired on every input.

## The remaining quantified acquisition obligation

Let R_acq be the equations actually certified by profile boundaries,
integer-value/quotient-LLL arguments, or another fully priced proof.
At the isolated true minimum,

    R_acq subset R_true,
    codim_V R_true=1.

The second statement is a rigidity theorem. It does not replace the
first inclusion by equality. Exact polynomial identities among bank
values and the rank-one equations (6) hold for every E-word, including
words of arbitrarily large energy. Closing those identities under
polynomial multiplication or real radicals cannot by itself select
the isolated short line.

The concrete sufficient acquisition target for this readout is:
from the marked input and threshold, certify enough rational linear
relations that the annihilator dimension h is polylogarithmic and
its normalized real rank-one locus is finite (or directly certify
emptiness). Full codimension-one capture is sufficient but not
necessary, as (9) demonstrates. All decisions after those acquired
relations are priced above.

An exact bounded-integer encoding plus the energy cap has, at the
true isolated minimum, a vanishing ideal whose intersection with V
is R_true. This semantic fact supplies neither a quasipolynomial
degree bound for deriving that intersection nor a compact arithmetic
proof of the required relations. The existing finite numerical-energy
certificate bounds do not give such a uniform bound when the energy
is large. Conversely, no impossibility of a compact tensor/arithmetic
derivation is asserted here.

Thresholds below the true minimum require an additional uniform
obligation. Their actual candidate sets are empty, so there is no
line hyperplane supplied by isolation; every polynomial vanishes
vacuously. A complete optimizer must still acquire a contradiction
or a finitely branching cover whose children are all rejected.
True-minimum rigidity alone does not price all threshold decisions.

No benchmark, frozen artifact, or existing solver was changed for
this note.
