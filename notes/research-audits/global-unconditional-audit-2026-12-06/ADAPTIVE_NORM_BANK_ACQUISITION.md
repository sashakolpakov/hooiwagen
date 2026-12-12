# Acquiring norm-product banks from boundary relations

This mathematical integration design combines the
[complete two-parameter slope search](GLOBAL_SLOPE_RELATION_SEARCH.md)
with the [compact profile operation](COMPACT_HIGH_DEGREE_PROFILE_ACQUISITION.md).
It searches an entire parameterized family inside an acquired relation
space, rather than assuming useful field lines or testing only a basis
of that relation space. The remaining global issue is whether a small
profile construction always acquires a useful relation. No new optimizer
benchmark was run for this audit.

## What is already executable

The repository already has input-derived line proposals. In
[native_resolvent_pair_intersection.py](../../../code/experiments/native_resolvent_pair_intersection.py),
exact LLL supplies donors; rotated pair sums enlarge the bank; modular
incidence screening is followed by exact field kernels; each distinct
saturated line is priced by exact search. The fixed replay records
6,628 donors, 391 distinct lines and 5,319 child nodes. These are saved-
source assertions, not a run performed for this audit.
[rotated_subline_lll.py](../../../code/experiments/rotated_subline_lll.py) also
derives new lines from quadratic equations in two donor charts.

The [covariance field-rank cut](../../COVARIANCE_FIELD_RANK_CUT.md) proves
preservation from concentrated **true native** root moments. Its
[finite implementation](../../../code/experiments/covariance_field_rank_cut.py)
acquires those moments by energy catalogues and a chosen weight gate.
Replacing them by the covariance of LLL columns loses that preservation
proof. With positive donor weights the covariance kernel is just the
common kernel of those donors; it says nothing about an unseen shortest
word without an additional argument.

The frozen [affine-orbit extension](../dyadic-single-row/AFFINE_ORBIT_EXTENSION.md)
misses every shortest word for its specified 3/4-LLL columns, signed-pair
targets and orbit cosets. Its separate 0.99-LLL comparison succeeds, so
this is not a lower bound for all basis reduction. The
[profile-guide audit](../dyadic-single-row/PROFILE_GUIDE_ACQUISITION_AUDIT.md)
separately excludes a written cone of column profiles and explicitly
does not exclude arbitrary signed-pair profiles.

The general [strict-improvement backend](marked-prefix-pruning/README.md)
has exact arithmetic, atomic attaining incumbents and bounded search.
It does not acquire compact profile faces or parameterized field-line
banks. The [all-rank norm implementation](all-rank-norm-kernel/README.md)
checks a single-polynomial contraction; it is not an implementation of
the entire mixed-product/profile/real-feasibility pipeline below.

## A complete search within a product family

Let E be a standard dyadic CM field, F=E^+, m=[F:Q], and let the current
rational vector space have E-rank R>=2. Rational linear algebra on the
marked action computes an E-chart z in E^R. No free integral module or
short vector is supplied. Keep the actual integer lattice and metric.

For each of s factors choose a pivot p_l in {1,...,R}. Introduce complex
parameters alpha_lj=a_lj+i*b_lj, j!=p_l, with all a_lj,b_lj real. Put

    P_alpha(z)=product_l product_(sigma:F->R)
                |sigma(z_(p_l))-sum_(j!=p_l) alpha_lj*sigma(z_j)|^2.   (1)

Every sigma extends to E by fixing i. Parameters are held fixed across
embeddings. An algebraic specialization of (1) need not equal an
ordinary E-coefficient norm polynomial, which conjugates its coefficients.

There are h=2s(R-1) real parameters. The z-degree and total parameter
degree are 2ms; each parameter has degree at most 2m. A common integer
d_0 clears the input chart. Multiplication by d_0^(2ms) makes every
integer-grid specialization coefficientwise integral. The rectangular
grid {0,...,2m}^h contains

    p = (2m+1)^(2s(R-1))                                        (2)

columns. Tensor-product Lagrange interpolation expresses the entire
family as a polynomial coefficient vector w(alpha) in these rational
columns. It never expands a global polynomial in the physical variables.
Each grid column is a product of s local Hermitian norms. The existing
local product contraction prices its pairings in (s+1)^O(R) field
operations, with numerical degree, column count, field arithmetic and
output bits charged.

An acquired integer divisor may normalize an individual grid column.
Put its known scaling back into w(alpha); independently normalized
columns must not be interpolated as if their scalings were common.

Suppose a rational relation space U in these column coordinates is
already known to vanish on a group of eligible words. Include the
column identities obtained from the exact dual Gram. For a rational
matrix A with kernel U, family membership is exactly

    A*w(alpha)=0.                                               (3)

The raw tensor Lagrange weights can have total degree 2mh. Their terms
above degree 2ms represent zero polynomials in the physical variables,
so their coefficient vectors are column identities. Since A annihilates
all those identities, exact cancellation leaves A*w of degree at most
2ms. One may instead retain the harmless conservative bound 2mh.
The rational equations have h real variables.
Exact real algebraic sampling either proves that the family misses U
or supplies a sample satisfying (3). This searches combinations
throughout U, not just its basis. No member of the family is identically
zero: each local linear form has its pivot coefficient equal to one.

Use a singly exponential real-algebraic sampling algorithm, not general
CAD. The number of tests is at most p, so the arithmetic bound is
(p*2ms)^O(h), with corresponding degree and height bounds on a joint
rational univariate representation of the sample. Intermediate integer
bit height is the incoming height times (2ms)^O(h), up to the structural
factors. See Theorems 2.15--2.16 and section 2.3 of
[Basu's survey](https://www.math.purdue.edu/~sbasu/raag_survey2011.pdf).
Use the one joint sample field; do not multiply a separate algebraic
degree for every parameter. Its compositum with E has degree at most
[E:Q] times that joint degree.

Including local kernels, exact output arithmetic and all R^s projective
pivot charts, the cost is quasipolynomial when sR is polylogarithmic in
the original conductor degree n and node heights are refreshed as below.
Written coefficient height has a polynomial dependence with a fixed
exponent; s and R must not grow with log(height). The operation does
not scan numerical energy or a numerical residue group. For R=2,s=1
this is the slope operation; the second pivot includes infinity.

Products acquire a bank simultaneously. Every collection of at most s
E-hyperplanes is contained in the zero set of a corresponding member:
insert their normalized E-covectors and use the identity-embedding
factor. This does not assert that U contains that member, nor that this
family equals the family of ordinary norms with conjugated E-coefficients.

## Exact readout at arbitrary E-rank

Keep the selected real embeddings of an algebraic sample, and construct
the actual compositum Omega=E(a_lj,b_lj). Fix an E-basis containing one;
do not assume linear disjointness. If an E-rational word satisfies (1),
one factor indexed by l,sigma vanishes:

    sigma(z_(p_l))-sum_j alpha_lj*sigma(z_j)=0 in Omega.          (4)

Expand this equation in the E-basis of Omega. Apply sigma^(-1) only to
the resulting E-coefficient rows, not directly to outside-E parameters.
The rows define an explicit E-linear subspace W_(l,sigma) in the original
E^R. It is proper because the pivot coefficient in (4) is one.

There are at most ms such subspaces, and their union contains every
eligible word in the group. Intersect them with the actual integer
lattice by exact kernels/HNF, retain the original metric and all
lift-back coordinates, and discard zero children. Every returned vector
is then an original lattice vector. All sample/compositum heights,
normal forms, metric transports and child calls are charged.

At R=2, an alpha outside E forces both coordinates to vanish; an alpha
in E supplies the conjugate E-lines in the slope theorem. The emptiness
shortcut fails at higher rank: equal alpha_2=alpha_3 outside E still
permit z_1=0,z_2=-z_3. Coefficient descent handles this and returns the
proper E-subspace. No principality is used in either case.

## Refresh every child in the original chart

Retain the original integral coordinates, positive Gram G_0, cap B,
and scalar matrices. Let M be any E-stable homogeneous child, including
a wrong branch with no word through B. Exact Gram-LLL with parameter
3/4 gives a size-reduced basis b_1,...,b_d and squared Gram--Schmidt
lengths d_i, measured in G_0.

If d_d>B, every word of energy at most B has last coefficient zero.
Let W span b_1,...,b_(d-1), and let S represent a generating E-scalar
of degree f=[E:Q]. Replace the rational child space by its invariant core

    C=intersection_(j=0,...,f-1) S^(-j) W.                     (5)

Every through-B word survives: all its scalar rotations have the same
energy and are also in W. The core is E-stable since S^f=-I, and proper
since C is contained in the proper W. Replace M by M intersect C,
preserving any finite-index conditions, and repeat. This equals the
original lattice intersect C when M was already its saturated subspace
intersection, as for the decoded children here. Each step decreases E-rank, so there are at
most R steps. Zero core means that this child has no through-B word.

At termination d_d<=B. LLL gives d_i<=2^(d-i)B, and size reduction gives

    q_0(b_i) <= d*2^d*B,
    ||b_i||_2^2 <= Tr(G_0^(-1))*d*2^d*B.                     (6)

Consequently the final basis, its original-coordinate lift, induced
Gram and scalar action have bit heights polynomial in the original
input and log(B+1), independently of earlier sample heights. This
argument does not assume that a shortest vector spans the whole child.

Intermediate work also needs a bound. Integer kernels, rational
inverses, normal forms and exact LLL have output bit heights linear in
the incoming coefficient height times a dimension polynomial, with
the fixed metric/action heights added. Across at most R core steps,
the bound is dimension^O(R) times polynomial incoming height. Thus the
refresh costs quasipolynomial time for R polylogarithmic in n. Merely
iterating an unspecified polynomial-time routine would not establish
this height claim.

The LLL-prefix and original-chart refresh antecedent is
[Isolated affine renewal](../../ISOLATED_AFFINE_RENEWAL.md#keeping-modular-information-between-attempts).
[Conductor graph](../../CONDUCTOR_GRAPH.md) and
[Conductor directions](../../CONDUCTOR_DIRECTIONS.md) refresh field
children after a canonical-filtration cutoff. Formula (5) instead uses
the elementary invariant core for the present homogeneous children.
It is not a canonical-filtration algorithm.

## Integration and the remaining coverage statement

A safe integration starts from the original exact LLL incumbent. Cheap
donor lines may improve it, and every such attempt is charged. A donor
menu with M entries and at most t signed summands has at most
(2M+1)^t raw proposals, so this proposal stage is quasipolynomial for
t polylogarithmic in n. That bound supplies no shortest-vector sparsity
theorem. Its failures remain observations, not exclusion certificates.

For the structured path, construct the interpolation columns directly
from G,J and the rational chart, without a donor list. Use the compact
profile algorithm with its separately bounded number k of integer
observables. A verified empty profile excludes its pattern. A boundary
group supplies rational equations, including column identities; search
(3) and decode a successful product by (4). A failed family search
reports exactly that failure. An interior relaxed profile or an
unrecognized boundary is not a NO certificate.

After every decoded child apply (5)--(6), then work at the **same field**
until its field rank becomes one. Only then halve the conductor, which
changes rank one to rank two, and cut back to rank one before halving
again. Starting at ring rank r, a path has at most
r-1+log_2(n) successful rank-cut stages, and never needs rank above
max(r,2). A successful s-product gives at most sm children per boundary
group; it suffices to use one successful projective chart. All other
chart tests and failed attempts still count toward acquisition cost.

If the compact profile procedure uniformly produces only its priced
number of groups, resolves every eligible interior profile by a verified
word, valid exclusion or proved covering pattern, and every remaining
boundary group admits a successful
product-family relation with s and k polylogarithmic in n, this schedule,
the refreshed heights and fixed-dimensional terminal search give a
quasipolynomial-in-n total bound times a fixed polynomial in written
height, at initial rank fixed or polylogarithmic in n.
The implication is conditional on that uniform **relation capture**
property. Finding every low-rank covariance kernel is unnecessary;
one covering relation per reached group suffices.

The [invariant positional perturbation](../../INVARIANT_SEARCH_TO_VALUE.md)
already isolates an E-line of minimizers by an input-only construction.
Thus a relevant slope relation exists in its true minimum vanishing
ideal. Its exact-value decoding step remains an oracle dependency.
Nothing here proves that a compact PSD/profile face captures that
relation. Integral/profile false positives and a nonempty relative
interior can still prevent the needed face from appearing.

There is already a concrete obstruction to one naive integration:
the [basic linear norm-value profile](BASIC_LINEAR_NORM_PROFILE_BOUNDARY.md)
has an acquired boundary locus of dimension at most its number of norm
observables. With fewer than the invariant scalar-orbit dimension,
it leaves actual minimum profiles in the relative interior, regardless
of shift height or tensor degree, under that note's stated reference
hypotheses. The general quadratic norm aggregates/comparison observables
allowed here are outside that restricted family; merely adding larger
linear norm values is not the missing relation-capture theorem.

The exact fallback remains available and preserves correctness. A
timeout returns its attaining incumbent as incomplete; neither a
failed donor menu nor a failed family search certifies optimality.
This is a concrete input-only acquisition design with a priced
selection/readout stage, not an unconditional global QP SVP algorithm.

The subsequent [frozen slope-family control](slope-family-selector/README.md)
implements the finite rank-two membership/readout step. From 25 rational
grid columns and mixed rational relations it acquired b=0,a^2=2 and two
E-lines, even though no nonzero rational combination of the supplied
relations is a pure coefficient tensor. Its supplied relation spaces,
failed-family control and fixed-degree implementation limits are explicit.
It does not implement the all-rank product-family theorem or acquire
those relations from a global profile search.
