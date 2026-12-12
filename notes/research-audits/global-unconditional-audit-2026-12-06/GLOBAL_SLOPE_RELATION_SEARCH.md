# Searching a whole lower-field slope family inside acquired relations

For a unary dyadic input of degree n>=4, this operation searches a
two-real-parameter family of potential descent equations. It does not
test only a chosen basis of equations or a finite bank of candidate
lines. A successful search gives either a verified exclusion or at most
n/4 genuine rank-one children over the half field. Existence of a
successful equation at every node remains unproved.

## Acquire the family from the marked input

Let E be the half CM field, F=E^+, and m=[F:Q]=n/4, so E=F(i).
Compute a rational E-chart x=(z_1,z_2) of the input vector space using
the marked scalar. This is rational module linear algebra, not a
principal integral ideal chart. Retain the original integer lattice
in these coordinates. A known common denominator d_0 makes both
d_0*z_j integral over E on every input lattice word.

For real formal parameters a,b, define

    P_(a,b)(x)=product_(sigma:F->R)
                |sigma(z_1)-(a+i*b)*sigma(z_2)|².      (1)

Every sigma is extended to E by fixing i. The parameters a,b are held
COMMON across the factors, rather than conjugated by sigma. Formula
(1) is a rational polynomial in the original rational coordinates and
in a,b: it is the field norm of the local form with a,b treated as
formal indeterminates. Its parameter degree is at most 2m, and its
x-degree is 2m. Multiplying by d_0^(2m) makes every integer-grid
specialization coefficientwise integral. This scalar does not affect
its zero set or relation-space membership.

For a positive written exponent s, the power P_(a,b)^s has both
x-degree and parameter-degree bound D=2ms. Interpolation on the
integer grid 0<=a,b<=D uses (D+1)² columns and acquires the entire
parameter polynomial with polynomial coefficient heights. Each grid
column is a repeated product of an explicit Hermitian norm form, so
the [local product kernels](COMPACT_HIGH_DEGREE_PROFILE_ACQUISITION.md)
acquire all pairings at polynomial cost in the unary half-field rank
two case. Constant and energy padding are added as previously proved.
The circle/all-sector corrections also apply. Numerical s is charged;
no polynomial-in-log(s) output bound is claimed.

The number of columns is polynomial in D. The number of integer
observables remains the separately chosen polylogarithmic parameter
of the compact profile procedure. This construction does not prescribe
a growing number of integer coordinates merely to accommodate the grid.

## Search the full real family

Acquire a rational equation space R by the explicit algebraic-coefficient
descent in [NORM_FACTOR_BOUNDARY_RECOGNITION](NORM_FACTOR_BOUNDARY_RECOGNITION.md).
Every actual candidate in the boundary group satisfies every equation
in R. Remove padding by row-space intersection, including the polynomial
identities supplied by the nullspace of the dual Gram.

Interpolation writes P_(a,b)^s as a column combination with rational
polynomial coefficient vector c(a,b). Membership in R is computed
modulo these known column identities. Exact rational linear algebra
gives a matrix A for which

    P_(a,b)^s belongs to R tensor_Q R_real
                         iff A*c(a,b)=0.              (2)

These are polynomial equations in two real variables, of degree O(D),
with explicitly acquired coefficient heights. Exact real semialgebraic
feasibility and algebraic sampling have polynomial written-bit cost
at this fixed variable count. This uses no integer-parameter search
or rational-point oracle. The relevant singly exponential sampling and
bit bounds are [Basu, Theorems 2.15--2.16 and section 2.3, pages 11--12](https://www.math.purdue.edu/~sbasu/raag_survey2011.pdf).
Use one joint algebraic sample representation for a,b; there is no
separate multiplication of field degrees for independently selected
coordinates. Include the point at infinity separately by
testing the acquired column P_infinity=Norm_(F/Q)(|z_2|²), or its s-th
power, for membership in R. It is also a leading parameter coefficient
of the interpolated family.

If (2) has no real solution and the infinity test fails, this family
does not provide a relation. This searches the entire declared family,
without testing only an arbitrary basis of R. It does not exclude other
norm factors or other boundary certificates.

## Every algebraic sample has priced rational readout

Let (a,b) be any acquired real algebraic sample and alpha=a+i*b.
Every factor in (1) is nonnegative at a real input word. Thus for an
E-word, P_(a,b)=0 implies sigma(z_1)=alpha*sigma(z_2) for some sigma.
If the word is nonzero, sigma(z_2) cannot vanish, so alpha must belong
to E. Equivalently a,b must both belong to F. An algebraic sample
outside E therefore excludes every nonzero rational word in the group.

Exact field-membership arithmetic decides a,b in F and recovers their
coordinates. One method factors their minimal polynomials over F and
compares the selected isolated real roots with the linear factors.
Number-field factorization has polynomial written-bit cost; see
[A. K. Lenstra's algorithm](https://ir.cwi.nl/pub/2541/2541D.pdf).
The fixed-dimensional sample already has polynomially bounded degree
and height. These quantities are charged, not assumed constant.

If alpha belongs to E, every candidate lies in at most m lines

    z_1=sigma^(-1)(alpha)*z_2,
                  sigma in Gal(E/Q(i)).               (3)

Remove repeated slopes by exact comparison. The infinity relation gives
z_2=0. Convert each line into the original rational coordinates, intersect
it with the input lattice by integer kernel/HNF arithmetic, and transport
the metric and half-field scalar. These are genuine unary half-field
children, with polynomial acquired coordinate heights. No arbitrary
multivariate zero-set factorization is needed.

## Existing isolation and the remaining capture statement

[INVARIANT_SEARCH_TO_VALUE](../../INVARIANT_SEARCH_TO_VALUE.md) already
constructs a deterministic polynomial-bit E-invariant positional
perturbation. Constructing it needs no value oracle. Every perturbed
minimizer is an original minimizer, and all perturbed minimizers have
the same E-Hermitian matrix, hence lie on one E-line. The source's value
oracle decodes that matrix and line; it is not needed to prove their
existence.

Thus one slope-family member, including infinity, vanishes on all true
perturbed minimizers. This removes an unknown-number-of-lines issue in
the true minimum vanishing ideal. It does NOT put that polynomial in
the equation space acquired by a compact profile family. The missing
global statement is capture of a useful slope relation in that acquired
space, or another priced resolution of its eligible interior profiles.

After selecting lines, retain the original metric on the children.
All children are source sublattices, and at least one contains an
original minimum if the relation covers the perturbed minima.
Spurious children need a budgeted height refresh: LLL-reduce each
rank-one E-child in the original metric and discard it if any reduced
basis norm exceeds 2^(d_child-1)*B. A word through B would supply
d_child independent scalar rotations through B, contradicting the LLL
bound in terms of the last successive minimum. Retained bases have
bounded original norm and polynomial original-coordinate height.

Each successful conductor-halving step has at most n/4 children.
Repeated successful steps have O(log n) depth and exp(O(log² n))
branch growth. This prices the descent operation; it does not prove
that every required relation search succeeds. Product families and
higher-rank parameter searches are separate extensions.

The root, critical peer and proof auditor checked real-extension
membership, algebraic readout, height refresh and the isolation
distinction. No numerical experiment is asserted in this note.
