# From a positive quadratic relation to linear norm-coefficient equations

This operation connects the absolute-norm matrix bank to the smaller
[Gaussian relative-norm coefficient bank](RELATIVE_NORM_POLYNOMIAL_LATTICE_ACQUISITION.md).
It uses already certified equations; it does not assume additional unknown
minimum relations. It can precede either gcd or finite-ray readout.

## A positive combination contains many linear equations

Let b(v) in Q(i)^r be the relative-norm coefficient column, and suppose
the Hermitian matrices C_1,...,C_k over Q(i) give acquired equations

    b(v)^* C_l b(v)=0

for every candidate. If real coefficients y_l give

    C=sum_l y_l C_l >=0,  Tr(C)=1,

then C b(v)=0 for every candidate: a PSD quadratic form is zero precisely
on its kernel. This is an exact linear consequence on physical coefficient
vectors, even when the acquired equations were quadratic in them. It does
not require a second strict dual-norm test on each resulting linear row.

For supplied rational y this is ordinary exact PSD testing and Gaussian
linear algebra. The construction below also searches a small written
relation span and permits algebraic y with exact coefficient descent.

## Acquire a positive combination in few parameters

Compute the characteristic coefficients e_j(y) from

    det(t I+C(y))=t^r+e_1(y)t^(r-1)+...+e_r(y).

Each is a rational polynomial of degree at most j in k real variables.
For Hermitian C, the following conditions are equivalent to C>=0:

    e_j(y)>=0 for j=1,...,r.

Necessity follows from its nonnegative eigenvalues. For sufficiency, a
negative eigenvalue would make det(tI+C) zero at some positive t, whereas
a monic polynomial with all these coefficients nonnegative is strictly
positive there. Thus no exponentially large list of principal minors is
needed. Add the equation e_1(y)=1 to exclude the zero matrix and fix scale.

Exact real sign sampling in k variables decides this system and acquires
a joint real algebraic sample when it is nonempty. With r inequalities
of degree at most r, its structural cost and algebraic degrees are
(r+1)^O(k+1), times a fixed polynomial in the input bit size. Expanded
coefficient construction has the same bound: there are at most
binomial(r+k,k) monomials per characteristic coefficient, and exact
evaluation/interpolation or division-free determinant arithmetic suffices.
Use the critical-point/sign-sampling algorithms and bit bounds in
[Basu, Theorem 2.15 and Section 2.3](https://www.math.purdue.edu/~sbasu/raag_survey2011.pdf),
including conversion of the algebraic sample to an ordinary joint real
univariate representation. This does not substitute generic CAD.

If the system is empty, this positive-combination operation declines. The
underlying quadratic equations may still have a finite real projective
locus, as covered by [few-quadratic readout](FEW_QUADRATIC_RELATION_READOUT.md).

## Descend an algebraic kernel to Gaussian-rational coefficients

Do not assume that a nonempty rational spectrahedron contains a rational
point. Let the acquired y lie in the joint real number field Q(theta),
of degree D, with theta represented by an irreducible polynomial and a
specified real root. Reduce all entries of C to its power basis:

    C=sum_(a=0)^(D-1) theta^a C^(a),  C^(a) in Q(i)^(r by r).

Because theta is real, Q(theta) intersects Q(i) in Q. Its degree over Q(i)
remains D, so these powers are independent over Q(i). For b in Q(i)^r,

    C b=0  iff  C^(a) b=0 for every a.

Stack these matrices and row-reduce over Q(i). Clearing each row's
denominators gives Gaussian-integer combinations of the original integral
coefficient columns. They vanish on all candidates by the PSD argument;
no unproved saturation or integrality premise is needed.

The field degree, coefficient heights, stacked row count and Gaussian
linear algebra all have (r+1)^O(k+1) structural cost with polynomial bit
dependence. If the common kernel is zero, there is no nonzero physical
norm polynomial and hence no nonzero candidate. Otherwise its rational
kernel basis can be used for gcd and subsequent quadratic readout. At
least one rational linear constraint is obtained, since C is nonzero.

Optionally find a maximum-rank PSD combination in this same fixed span:
among PSD trace-one matrices, rank at least j is equivalent to e_j>0.
At most r feasibility calls find the largest rank. If C has that rank,
then ker(C) is the common complex kernel of every PSD matrix in the span.
Indeed C+D is PSD for any such D, and a smaller kernel would contradict
maximal rank after trace renormalization. Coefficient descent gives the
rational part of this common kernel.

## Scope and cost of further iteration

One application, including all matrix and algebraic-number acquisition,
is priced above. It may reduce the coefficient space enough for direct
common-divisor readout or for the finite-ray theorems. It can also be
applied when the quadratic relation space is too large for few-quadratic
sampling but contains a written small subspan with a positive member.

Further PSD combinations can appear after restriction to the acquired
kernel. That suggests facial reduction, but this note does not claim a
uniform polynomial bit-height bound for an unrestricted sequence of such
algebraic descents. Nor does it assume that a useful small subspan can
always be selected. A finite or positive-dimensional kernel is not itself
a short vector. No new numerical experiment or sampler implementation is
claimed here.

The Socratic peer independently checked the characteristic-coefficient
PSD test, algebraic coefficient descent and maximum-rank kernel argument.
