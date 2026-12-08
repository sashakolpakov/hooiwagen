# Sparse projective catalogs and acquired tensor multiplicities

This continuation develops the user's sparse-subset tensor suggestion
into a complete rank-two arithmetic operation, an acquired multiplicity
optimizer, and two independently checked implementations. The unrestricted
exact-SVP goal remains open. The fixed-dictionary margin guarantee and
the Gaussian-constant metric subclass are not counted as that goal.

The [previous continuation](HIGH_PRECISION_AND_GLOBAL_JET_CONTINUATION.md)
handles higher-precision norm jets and complete global low-index jet
saturation. Its sparse-divisor compiler has now completed; its pending
section was replaced by measured results. No earlier executable or
frozen experiment was rerun.

## Sparse subsets change a real certificate decision

The [joint-divisor compiler](joint-divisor-geometry-compiler/README.md)
receives original G,J only for the declared six-factor metric family.
It tests all 41 subsets of sizes one through three. No singleton or
pair has the desired first-layer division; eight of twenty triples do.
Four complementary partitions are acquired, and the chosen pair of
triple divisions gives the whole product division by rho^2, equivalent
up to a unit to division by two.

That changes squared geometric scores from 16/9 and 256/81 to 4/9 and
64/81. Both inputs now have strict certificates and complete saturated
line readout, proving minimum 2^65. The higher-degree score 16384/6561
still fails, and a valid unsupported metric also remains UNKNOWN.
The family already had other exact proofs; this is a new completed
arithmetic-to-geometry acquisition path on it.

One sealed run took 1.154209167 seconds including independent checking.
The checker used independent field norms and kernel contractions,
verified the complete 6,561-word reference at the first cap, and rejected
three corruptions. Main-case checking used 306 field norms; corruption
replays made the total 510. All frozen bindings passed read-only review.

## A universal small catalog replaces exponential residue search

The [projective-tree theorem](PROJECTIVE_TRIE_PRODUCT_VALUE_DIVISORS.md)
applies to every supplied binary product over a DVR. Remove each row's
individual content and follow its unique projective kernel through
residue digits. At a disk with any empty child, one source in that child
has componentwise no larger valuations than every continuation in an
occupied child. Keep that witness and stop the disk. Otherwise every
child is occupied and strictly partitions the active factor set.

Only fully occupied disks branch. For t written factors the tree has
O(t) nodes and leaves, depth at most t, and O(t^2) stored valuation
entries. One catalog serves ALL nonnegative multiplicity vectors.
Near-coincident roots and enormous weights do not cause long unary
searches. This improves the previous exponential-in-t weighted catalog
at module rank two.

The [global composition](GLOBAL_BINARY_PRODUCT_VALUE_DIVISORS.md)
acquires individual image ideals on arbitrary nonfree modules, then
visits only residue primes of size below t for extra product content.
Local bases come from global words; module CRT proves equality of the
global value ideal. Relative norm valuations use residue degrees.
The full product-ray divisor is acquired classically in polynomial time
in t, field degree and written bits. Large powers remain factored;
expanded divisor bits and geometric tensor degree are still charged.
The [independent audit](BINARY_PRODUCT_DIVISOR_INDEPENDENT_AUDIT.md)
checks the complete composition.

The arithmetic gain is quantified. After individual content is removed,
any dyadic primitive binary product of total weight K has extra valuation
strictly below 2K/3. Full depth-b covers have K=3*2^(b-1) and exact divisor
exponent 2^b-1, attaining the integer bound. Gaussian representatives over
a larger ramified cyclotomic source instead have exactly the minimum of
their three first-class weight totals. These concern product arithmetic,
not limitations on mixed contractions, new directions or SOS references.
The [efficiency note](RESIDUE_COVER_TENSOR_EFFICIENCY.md) proves them and
gives the corrected capacity used by tensor powers.

## The new arithmetic implementation passed

The [ramified projective catalog](ramified-projective-value-catalog/README.md)
implements the operation over Q(zeta8) and Q(zeta16). Ten inputs include
complete covers, mixed root depths, nonzero row contents, a shear with
1027-bit written coefficients, Gaussian lifts and a missing residue
class. Forty weight queries include 129-bit multiplicities.

The constructor acquired 62 terminal vectors in 105 nodes, with 43
branches, 218 root-digit offers, 66 unit inverses and maximum prefix
length four. It performed 568 uncapped calibration-row evaluations and
2,272 weighted terms. No numerical-weight or residue-quotient loop occurs
in the producer.

The independent checker uses a different field basis and enumerates
37,728 finite projective points only for these small controls. It performs
447,312 capped row valuations and 242,032 componentwise domination tests.
Every capped vector dominates an actual returned witness. This verifies
the universal catalog beyond the forty displayed queries. All three
corruptions are rejected. The full run took 3.130881208 seconds; separate
fixture/hash preparation took 0.015396166 seconds. Nested timings are
not added again. All 12 frozen hashes and 16/22 inventory entries pass
the [read-only post-review](ramified-projective-value-catalog/INDEPENDENT_REVIEW.md).

This implementation certifies local dyadic normalization on its written
free binary source. Global image-ideal and CRT acquisition are proved
separately, and no quantum execution or SVP solve is claimed for this test.

## Select tensor multiplicities through a convex objective

The [weight-acquisition theorem](CONVEX_BINARY_PRODUCT_WEIGHT_ACQUISITION.md)
uses the universal catalog to price every real nonnegative weight vector.
For a fixed dictionary ell_i, cap B, relative degree e, individual norm
contents delta_i and residual divisor exponents d_p(w), define on the
simplex sum w_i=1

    G(w)=e log B
       +sum_sigma max_(h_sigma(z)=1) sum_i w_i log|ell_i,sigma(z)|^2
       -sum_i w_i log|delta_i|^2
       -sum_p log N(p) d_p(w).

Local geometric maxima are convex; the d_p are minima of finitely many
linear functions and are concave. Therefore G is convex. For integer
weights s with total K, the EXACT corrected whole-ball ratio is
exp(K G(s/K)). This includes the newly acquired joint content.

There is a priced algorithm for choosing the weights. After dual-norm
normalization, rank-two sphere logarithmic means equal -1, giving a
uniform range and controlled slopes inside a truncated simplex. The
local logarithmic stationary equations have degree O(t) in FOUR real
variables, independent of weight denominators. The objective is constant
on each connected stationary component, so real-algebraic component
sampling supplies approximate values and supporting slopes.

Explicit projected approximate-subgradient descent and rational rounding
then find integer tensor weights whenever min G<=-eta. The numerical
degree and work are polynomial in t,e,written bits and 1/eta. Increasing
that degree until it dominates the Fock dimension factor gives a strict
EXACT rational kernel test. Both [peer](CONVEX_BINARY_WEIGHT_INDEPENDENT_AUDIT.md)
and [auditor](CONVEX_BINARY_PRODUCT_WEIGHT_INDEPENDENT_AUDIT.md) checked the
full proof. No numerical optimizer or quantum run is asserted here.

This removes weight enumeration on a supplied dictionary with a priced
margin. A decline is not a cap exclusion or proof against weaker margins.
For t and 1/eta quasipolynomial in the conductor, all work has the required
QP(conductor) times fixed-polynomial original-bit dependence.

## Local sums can introduce new factor directions

The [binary homogeneous polynomial extension](BINARY_HOMOGENEOUS_POLYNOMIAL_VALUE_DIVISORS.md)
now normalizes any written f(X,Y), including sums before the relative
norm is taken. It does not require its factors as input. After removing
coefficient content, a nonroot residue gives a unit value immediately.
Otherwise every residue direction is a root. At multiplicity m, Taylor
substitution and removal of content kappa leave residual degree at most
kappa<=m. Multiplicity budgets partition the degree, giving O(K) tree
nodes for numerical degree K, with exact attaining source words.

On a nonfree pseudo-basis L=I_1 v_1 direct_sum I_2 v_2, acquire the
coefficient ideal sum_j a_j I_1^j I_2^(K-j). It supplies all baseline
prime content. Only residue primes of size below K can add a fixed
divisor; the local trees and module CRT give the full global norm-value
divisor. The polynomial/HNF preprocessing and expanded coefficient bits
are charged. No large-value factorization is needed in this branch.

Thus normalization and finite E-line readout are priced for a supplied
binary homogeneous local polynomial, including one whose factors were
not in the original dictionary. This is not joint normalization of an
arbitrary sum of global norm columns. Selecting a polynomial with a
successful geometric bound remains separate. No new experiment is
claimed for this mathematical extension. Root full-read the theorem and
its [independent audit](BINARY_POLYNOMIAL_VALUE_DIVISOR_INDEPENDENT_AUDIT.md),
including sharp content bounds and the circuit output-height qualification.

## A positive uniform metric subclass

For every Gaussian-constant binary Hermitian metric, the
[four-vertex construction](UNIFORM_GAUSSIAN_BINARY_TENSOR_COVER.md)
acquires a strict tensor cover at every cyclotomic conductor. A fully
priced Gaussian minimum/basis computation puts the metric above a convex
combination of four D4 vertex metrics. Their six-factor certificates have
uniform pointwise margin. Rounding weights to denominator 128 preserves
enough of it: degree 768, at most 24 factors, and same-variable Fock
reacquisition give score below 769/65536 locally, hence its e-th power
globally. All line children have exact canonical scalar readout.

This is a uniform tensor-acquisition theorem for the declared subclass,
which the existing Gaussian solver already solved coefficientwise.
For a varying E-valued metric, independently chosen embedding charts
need not form one integral global coordinate map. Their gluing costs,
image ideals and denominators are not supplied by the four-vertex proof.

## Socratic resolution and the exact remaining requirement

**Root:** Can sparse subsets contribute a useful division even when all
individual and pair tests fail?

**Implementer and auditor:** Yes. Eight acquired triples give the new
division and two completed geometric decisions in the sealed compiler.

**Root:** Must higher precision or binary multiplicity cause exponential
residue acquisition?

**Peer:** In the binary product case, empty projective children dominate
all their occupied descendants. The full universal catalog is polynomial.
The auditor checked global image ideals, primes and nonfree-module CRT.

**Root:** Can the tensor weights themselves be acquired without enumerating
every candidate multiplicity vector?

**Peer and auditor:** Yes. Corrected sharp log capacity is convex. The
fixed-rank stationary-component oracle and explicit projected descent
give a complete fixed-dictionary, prescribed-margin acquisition operation.

The remaining global statement is now quantitative: for every relevant
marked input/cap, acquire an affordable dictionary with

    min_(w in Delta) G(w) <= -1/QP(conductor),

or a separately priced boundary, mixture or exclusion certificate, and
complete all required recursive readout. Neither the existence of an
isolated minimum line nor polynomial rigidity proves this inequality.

On actual E-valued lattice words, a norm-product vanishes exactly on the
union of its E-factor kernels. At an isolated minimum cap, a strictly
passing pure product must therefore have a factor
annihilating the surviving minimum line. Multiplicity optimization does
not introduce a new factor direction. Mixtures formed before taking the
norm can introduce new directions; their complete binary homogeneous
ray normalization is now priced above, while their successful coefficient
selection remains open. This observation concerns
pure product dictionaries only and is not an ambient tensor-dimension
obstruction or a rejection of sparse tensor/SOS correction.

JL compression remains useful for contractions on acquired sparse
feature spaces. Exact divisibility and final exact contraction protect
acceptance. A near-isometry alone does not supply the dictionary inequality
above. The global goal remains active; no conditional result or finite
benchmark is counted as its completion.

The [final read-only review](PROJECTIVE_CONTINUATION_FINAL_REVIEW.md)
passes all 25 frozen hashes, 19 source ASTs, inventories, 14 case bindings,
saved word/weight checks and 269 local document links. Its first markup
failure is preserved; no numerical experiment was rerun.
