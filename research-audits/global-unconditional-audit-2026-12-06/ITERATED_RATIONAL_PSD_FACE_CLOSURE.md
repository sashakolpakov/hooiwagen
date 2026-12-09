# Complete rational PSD-face closure for a small relation span

Analytical proof audit, 8 December 2026. No mathematical program,
experiment, verifier, build, import or replay is run. The author, root,
Socratic peer and results auditor completed full working-copy and
final-copy reviews through (7), Sections 1--7: all PASS. The source is
frozen; no existing frozen source is changed.

The existing positive-relation processor acquires an algebraic PSD stress
and descends its kernel to Gaussian-rational coordinates. The following
composition prices its entire iteration when the ORIGINAL relation span
has small dimension. Each successful step reduces that dimension. All
intermediate spaces remain rational, so no tower of algebraic fields is
formed. The output is the smallest rational support face containing all
rational feasible PSD moments, not the convex hull of rational word
solutions and not a supplier of the initial relations.

## 1. Input and the precise arithmetic face

Let N>=1 and let C_1,...,C_t be linearly independent Hermitian N-by-N
matrices over Q(i), with rational input bit length at most H. Linear independence here
is over Q in the real vector space of Hermitian matrices; rational
vectorization of real and imaginary entries acquires such a basis from
any supplied list. Define

    M_Q={X in Herm_N(Q(i)) : X>=0, Tr(C_j X)=0 for all j},
    K_* = sum_(X in M_Q) im_(Q(i))(X).                    (1)

The sum is a Q(i)-subspace of Q(i)^N. The PSD face supported on K_*
is the smallest rational support face containing M_Q. Every rational
vector b satisfying b* C_j b=0 has bb* in M_Q, hence lies in K_*.

In the intended application, the C_j equations have already been
certified for every candidate feature vector b(x). The feature vector
may consist of original Gaussian coordinates, relative-norm
coefficients, or another explicitly acquired rational feature bank.
No empirical consensus is substituted for certification.

We acquire K_* in

    (N+1)^{O((t+1)^3)} poly(H)                            (2)

bit operations, with an absolute exponent on the original bit length.
The same bound controls output heights and the written intermediate
objects. Thus N quasipolynomial and t polylogarithmic in n give a
quasipolynomial operation. The statement allows t=0, when K_*=Q(i)^N.

## 2. One exact step, credited to the existing processor

Maintain a rational full-column matrix R whose image is the current
space K, starting with R=I. Restrict the original relation matrices to
K, and choose a rational basis D_1,...,D_q of their span:

    span_Q{D_j}=span_Q{R* C_j R},     q<=t.

If K=0 or q=0, stop. Otherwise search for real y with

    D(y)=sum_j y_j D_j >=0,       Tr D(y)=1.              (3)

For a Hermitian pencil, PSD is equivalent to nonnegativity of every
coefficient e_j(y) in det(zI+D(y)). These coefficients have degree at
most dim(K) in q variables. If a Hermitian matrix had a negative
eigenvalue, that polynomial would have a positive root; a monic
polynomial with all coefficients nonnegative cannot. This avoids a
list of exponentially many principal minors.

Exact real-algebraic sampling decides (3) and returns a joint algebraic
sample if it is feasible. It is NOT assumed that a rational sample
exists. The existing [positive-relation processor](POSITIVE_RELATION_COEFFICIENT_DESCENT.md)
gives this operation and the following coefficient descent.

Represent the sample in a real number field Q(theta) and write

    D(y)=sum_(a=0)^(d-1) theta^a D^(a),
    D^(a) in Herm_dim(K)(Q(i)).

Because Q(theta) is real, its intersection with Q(i) is Q. The displayed
powers are therefore independent over Q(i). Acquire by rational linear
algebra

    W = intersection_a ker_(Q(i))(D^(a))
      = ker(D(y)) intersect Q(i)^dim(K).                 (4)

Let Q be a rational basis matrix of W. Replace R by RQ and repeat.
After coefficient descent discard the algebraic field of this step;
the next step starts with rational matrices only. A maximum-rank PSD
stress may be used, but is unnecessary for the bound or completeness.

## 3. Preservation and at most t successful steps

Suppose a rational feasible moment X has range in the current K.
A rational left inverse of R gives X=R X_K R*, where X_K is rational
Hermitian PSD. Its traces against every D_j are zero. Thus

    Tr(D(y) X_K)=0.

For two PSD matrices, zero trace of their product implies that their
product is zero. For example, D(y)^(1/2) X_K D(y)^(1/2) is PSD of zero
trace, hence zero, which gives the assertion. Therefore every rational
column of X_K belongs to (4). Every member of M_Q is preserved by the
restriction. The same argument applies directly to bb* for candidate
feature vectors.

The nonzero stress D(y) vanishes as a matrix after restriction to W.
Consider the rational restriction map from the q-dimensional rational
Hermitian relation span to Herm(W). Its real scalar extension has a
nonzero kernel, containing D(y). A rational matrix has the same rank
over Q and R, so its rational rank also drops. Consequently

    q_next <= q-1.                                      (5)

There are at most t successful reductions. In particular, the number
of rounds is controlled by the supplied relation dimension, not by
the potentially much larger ambient feature dimension. Each successful
step also strictly reduces the rational ambient space, since D(y)!=0.

## 4. Terminal completeness and its precise limitation

Suppose the terminal space K is nonzero. Its restricted relation span
W_0 contains no nonzero PSD matrix: otherwise its trace normalization
would have made (3) feasible. The semidefinite alternative gives

    T>0,       Tr(TD)=0 for every D in W_0.               (6)

One elementary proof projects the compact convex set of PSD trace-one
matrices orthogonally onto W_0^perp. Its image does not contain zero;
strict separation from zero gives a positive-definite member of
W_0^perp. Since W_0 is rational, rational points are dense in this
orthogonal linear space. Positive definiteness is open, so T in (6)
can be chosen over Q(i).

Then X=R T R* belongs to M_Q and has range exactly K. Preservation
showed K_* subset K; this one rational moment gives K subset K_*.
Thus the acquired terminal space is exactly (1), independently of the
choices of stresses. If the process reaches K=0, preservation proves
M_Q={0}, and the same equality holds. No acquisition of the terminal
positive-definite T is needed or asserted by this proof.

The restriction to RATIONAL moments is essential. Algebraic kernel
descent may discard an irrationally supported real feasible moment.
Also, rational PSD moments are more general than rational rank-one
moments. For example, the single relation diag(1,-3) has the rational
positive-definite moment diag(3,1), but no nonzero b in Q(i)^2 solves
|b_1|^2=3|b_2|^2: a Gaussian-rational norm has even valuation at 3.
The processor is complete for iterative PSD-kernel consequences of
the stated relation span, not for every arithmetic consequence of
the quadratic equations.

## 5. Fixed original-bit exponent through the whole iteration

We use a deliberately conservative primary bound, avoiding an
unproved height assertion for repeated exact SDP calls. Basu's survey,
[Theorem 3.6 and the paragraph immediately following it](https://www.math.purdue.edu/~sbasu/raag_survey2011.pdf#page=18)
(printed p.18), gives real-algebraic component samples for q-variable semialgebraic
sets with arithmetic cost s^(q+1) d^{O(q^2)} and intermediate/output
integer coefficient bit lengths H_in d^{O(q^2)}.
Its application here has O(N) polynomial conditions, degree at most N,
and at most t real variables. This is a sampling bound with controlled
output heights, not generic cylindrical algebraic decomposition.

Characteristic coefficients can be constructed by exact interpolation
or division-free determinant arithmetic. They have at most
binomial(N+t,t) monomials and bit lengths bounded by a polynomial in
N,t times the current rational matrix height. Clear denominators before
sampling. Joint univariate representation, selection of the required
real component and reduction to one number field retain the same
conservative structural bound, after increasing the absolute constants.

Rational coefficient descent and nullspace computation use matrices
of size at most (N+1)^{O((t+1)^2)}. Determinant/minor bounds give
rational kernel bases with bit length linear in the input entry bit
length times a polynomial in these dimensions. The same linear height
property holds for multiplication of R by a new kernel basis and for
restriction/rebasing of the rational relation matrices.

Consequently, for a sufficiently large absolute constant c, a bound
H_j on all current rational heights can be chosen to obey

    H_(j+1)+1 <= (N+1)^{c(t+1)^2}(H_j+1).                (7)

There are at most t successful steps by (5), and one final feasibility
call. Hence H_j <= (N+1)^{O((t+1)^3)}(H+1). Arithmetic on these integers
has a fixed polynomial exponent. Combining this with the sampling and
linear-algebra counts proves (2). We do not repeatedly raise the
original input height to an exponent depending on t. No algebraic field
from one step is joined to the field of another step.

## 6. A strict improvement over a single stress step

Take the two rational Hermitian matrices

    C_1=diag(1,0,0),
    C_2=[[0,1,0],[1,0,0],[0,0,1]].

A PSD combination aC_1+bC_2 has zero second diagonal entry. Positivity
then forces its second row to vanish, so b=0 and a>=0. Even the initial
maximum-rank PSD stress therefore has only the first coordinate in
its range. Its kernel is span(e_2,e_3).

On that kernel, C_2 restricts to diag(0,1). The next step removes e_3,
leaving K_*=span(e_2). This proves that complete iteration can acquire
new rational equations beyond the maximal PSD stress in the original
span. It is an example of the processor, not a new marked-lattice
sampler or a universal relation-bank construction.

## 7. Tensor-bank composition and what remains unacquired

[Positive relation coefficient descent](POSITIVE_RELATION_COEFFICIENT_DESCENT.md)
already prices one algebraic stress, rational coefficient descent and
the maximum-rank option; it explicitly leaves unrestricted iteration
unpriced. The additional
point here is (5) together with the linear height bound (7) when the
ORIGINAL relation dimension is small. [RANSAC PSD-face conditioning](RANSAC_PSD_FACE_CONDITIONING.md)
already gives rational preconditioning for a declared relation bank.
This exact closure does not depend on random stress weights or their
positive mass.

The kernel and coefficient-acquisition operations in
[sparse tensor dictionary acquisition](SPARSE_TENSOR_DICTIONARY_ACQUISITION.md),
[holomorphic tensor power amplification](HOLOMORPHIC_TENSOR_POWER_AMPLIFICATION.md)
and [powered convex coefficient acquisition](POWERED_CONVEX_COEFFICIENT_ACQUISITION.md)
can supply certified relations on explicitly priced supports. Applying this closure to a small
acquired relation subspan adds (2) to their costs. All their numerical
degree, support, margin, normalization and original-bit charges remain.
It does not enlarge a mere full-field covariance into the actual
Gaussian integral image or remove an original ideal-class condition.

If the features are original Gaussian word coordinates and a separately
acquired restriction leaves a terminal space of complex dimension k,
intersecting it with the original lattice and a requested affine class
prices readout by exact ordinary dimension-2k CVP. A class-filtered
original module also permits SVP under the original primitive promise.
An all-input implementation gates k before optimization and verifies
original membership, class and energy. This is useful only when that
small space has actually been acquired.

In particular, equations certified for ALL words of a positive primitive
query preserve the whole root-of-unity orbit of every target. Those
words span an ordinary n-dimensional K-line, hence complex Gaussian
dimension n/2. Their rational face cannot itself have polylogarithmic
original dimension. Breaking that orbit requires a separately priced
selection or phase gauge. With nonlinear norm/tensor features, a small
terminal coefficient space still needs its appropriate original-word
readout theorem. No useful initial relation bank, original short word,
integer PSD moment, or uniform positive hit mass is acquired here.

The author, root, Socratic peer and results auditor completed full
working-copy and final-copy reviews through (7), Sections 1--7: all
PASS. The source is frozen. This review record does not itself authorize
publication or infer an unrestricted short-word or integer-point supplier.
