# Exact small-edge norm decisions at the Gaussian base

At the largest relative block F=Q(i), an edge of s trace factors
has an exact sharp-norm decision in s^O(s) times polynomial written
bit cost. The decision includes equality, with no favorable-margin
promise. It uses the rational covariance of the factor outputs and
existential real algebra, not an expanded ambient tensor or a product
of independent algebraic maxima. This is a theoretical supplier;
no quantifier-elimination implementation or candidate run is claimed.

## Inputs and exact projection

Use the [orbit theorem](EXACT_FOUR_BLOCK_ORBIT_PRODUCT_GATE.md) with
E=Q(zeta_(2n)), h=n/2, original E-rank r, and F=Q(i). Let G be the
positive rational Gram matrix in the original integer basis of L,
of size N=rn. Fix beta!=0 and ell_j=Tr_(E/F)(beta*zeta^j x).
Let A=ell_0(L), acquired exactly from original basis images.

For a nonempty edge S of s distinct indices, form the rational
2s-by-N output matrix P_S: successive rows are the real and imaginary
parts of ell_j on the original basis, for j in S. The h complex trace
covectors are F-linearly independent. Therefore P_S has real rank 2s.
No complex square roots or Hermitian convention conversion is needed.

Set

    K_S=P_S G^(-1) P_S^T.

This is positive definite and rational. For every real output vector
y, the minimum original energy of a real source vector with P_S x=y is

    min_(P_S x=y) x^T G x = y^T K_S^(-1) y.       (1)

Indeed x_*=G^(-1)P_S^T K_S^(-1)y maps to y. Every other preimage is
x_*+z with P_S z=0; x_*^T G z=y^T K_S^(-1)P_S z=0. Expanding its
energy proves (1), including attainment. These are ambient real
preimages; no claim that x_* is an integer word is used.

The all-h simultaneous-attainer theorem gives the COMPLETE value
ideal of p_S=product_(j in S) ell_j on L:

    J_S=A^s.                                     (2)

Let a=Norm_(Q(i)/Q)(A)>0, a rational number when A is fractional.
After division by a generator of A^s, p_S has Gaussian-integer
values, whose nonzero squared norms are at least one.

## One exact semialgebraic decision

For B>0, define two rational polynomials in 2s real variables:

    p_1(y)=B-y^T K_S^(-1)y,
    p_2(y)=product_(j=0)^(s-1)(y_(2j)^2+y_(2j+1)^2)-a^s.

The edge passes its EXACT strict whole-ball test if and only if

    { y : p_1(y)>=0 and p_2(y)>=0 } is empty.     (3)

By (1), this is exactly the absence of an ambient source point of
energy at most B whose normalized product squared magnitude is at
least one. Compactness of the ellipsoid ensures that (3) is equivalent
to a strictly smaller maximum. A maximum exactly equal to one is
therefore a refusal, not an unresolved numerical comparison.

When (3) is empty, every actual through-cap word has p_S=0 by
Gaussian integrality. When it is nonempty, it only refuses this
particular strict whole-ball product certificate; it neither gives
an integer counterexample nor excludes other bounds or polynomials.
Since J_(p_S^d)=J_S^d, it also refuses every pure same-variable power
under this same exact whole-ball test.

## Complexity and provenance of the real-algebra operation

There are two weak inequalities, 2s variables, maximum degree 2s,
and exactly 2^s monomials in the product part. Clear denominators by
positive integers. Matrix inversion and a^s have coefficient-bit
growth polynomial in N,s and the original written height. The
explicit product expansion costs 2^s times that polynomial, already
within the claimed structural budget.

Renegar's existential real-algebra decision bound gives

    s^O(s) * L^O(1),                             (4)

where L bounds coefficient bit length. The precise version used is
stated as Theorem 7.8, printed page 33, in
[De--Diakonikolas--Servedio](https://www1.cs.columbia.edu/~rocco/Public/dds-khintchine-journal.pdf):
fixed sign conditions for rational polynomials are decided in
coefficient-bit polynomial time times (number times degree)^O(variables).
That primary PDF was opened and the theorem text checked. Its cited
[Renegar paper](https://www.sciencedirect.com/science/article/pii/S0747717110800033)
was not retrievable through the browser; no claim of independently
reading the inaccessible original is made.

The dependence on original coefficient height has a FIXED polynomial
exponent. No separation margin, floating norm estimate, algebraic
compositum of n maxima, or square-root feature representation enters
(3). An actual implementation may impose an external process budget;
a timeout is incomplete, not a mathematical refusal.

For one beta, precompute all h Gaussian output rows and their rational
covariance once. Every K_S is the corresponding principal submatrix.
All edges of size at most t+1 can then be exactly decided in

    h^O(t+1) * (t+1)^O(t+1) * poly(original bits,
                                  written beta bits).

This is quasipolynomial for t polylogarithmic in n. Exact scalar image
ideals are reused through (2); no per-edge arithmetic saturation is
missing.

## Composition and the remaining selector

Pass these exactly decided edges to the
[support-cover processor](SPARSE_ORBIT_SUBSET_VALUE_AND_READOUT.md).
For a SUPPLIED E-independent frame of r covectors, it is now fully
decidable in the displayed budget whether every (t+1)-subset contains
a passed edge in each orbit block. If so, the processor acquires at
most binomial(h,t)^r children of ordinary dimension at most 2rt and
solves them by exact LLL enumeration in 2^O((rt)^2) bit-polynomial work.
This closes the per-frame norm/coverage/readout operations without a
margin assumption or unpriced child solver.

It does not prove an input-uniform method to find a frame satisfying
that combinatorial condition. The explicit frame selection problem
remains; this note does not replace it with an assumed good index.

The peer and parent independently checked the real projection,
normalization and two-inequality formulation. Parent and independent
auditor completed full-text reviews, including the cited complexity
statement; see the [combined audit](SPARSE_ORBIT_READOUT_INDEPENDENT_AUDIT.md).
No candidate arithmetic or historical execution.
