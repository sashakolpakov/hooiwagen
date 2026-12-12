# Sparse high multiplicities and powered coefficient acquisition

The user's sparse-tensor suggestion yields two unconditional acquisition
operations with charged quasipolynomial cost: exact value normalization
depends on the number of distinct factors, and recomputed tensor powers
turn sparse coefficient acquisition into integer convex optimization.
Neither is a global arbitrary-input SVP theorem. The remaining global
assertion is quantitative certificate coverage, not a coefficient-guessing
oracle on a supplied small support.

## What was proved and independently checked

The [weighted distinct-factor theorem](WEIGHTED_DISTINCT_FACTOR_VALUE_NORMALIZATION.md)
normalizes products with t distinct linear factors and arbitrary positive
multiplicities. At each relevant residue prime, a depth-at-most-t recursion
constructs a valuation catalog valid for EVERY multiplicity vector. This
costs t^O(Rt) times polynomial field and written-bit factors, including on
nonfree modules. Large powers retain their explicit output-bit cost.
Homogeneous factors need extra content only at residue sizes less than t;
affine factors need sizes at most t. Two homogeneous factors have no extra
joint content, even in characteristic two.

The [high-multiplicity processor](SPARSE_HIGH_MULTIPLICITY_TENSOR_PROCESSOR.md)
therefore permits quasipolynomial numerical degree with only polylogarithmic
distinct factors and relation support. Local Sym^K(C^R) contractions cost
(K+1)^O(R); no tensor over all embeddings is materialized. Enumeration is
over multiplicity vectors, not ordered factor lists. The recursive tensor-JL
screen remains available with exact validation.

The [sphere amplification theorem](HOLOMORPHIC_TENSOR_POWER_AMPLIFICATION.md)
proves, for local degree k, rank R and m relative embeddings,

    C(P)^d <= ||P^d||_Fock^2 <= binomial(kd+R-1,R-1)^m C(P)^d,

where C(P) is the sharp continuous pointwise constant. Recomputing powers
therefore approaches the best pointwise reference. An explicit inverse-
margin degree bound is charged; an arbitrarily tiny margin is not free.
For the six-factor example, the square has threshold ratio 128/231 while
the inherited square would have 16/9. For the rounded graph, the fourth
power gives 1024/1225 while the inherited fourth power gives 16.

The [powered convex acquisition theorem](POWERED_CONVEX_COEFFICIENT_ACQUISITION.md)
then searches coefficients themselves. On u columns, F_d(c)=||P_c^d||^2
is a rational convex polynomial in at most 2u integer variables. Its exact
multinomial expansion costs (d+1)^O(u), and a Jensen ellipsoid bounds every
passing vector without a guessed coefficient box. Exact bounded-dimensional
integer convex optimization finds all passing independent equations and
approximates the best pointwise constant on the written coefficient lattice.
Only physical identities are quotiented; powered Schur projections can
lose convexity. Both independent audits confirm this distinction:
[peer](POWERED_MIXTURE_OPTIMIZATION_AUDIT.md),
[auditor](POWERED_CONVEX_INDEPENDENT_AUDIT.md).

The [global-sphere extension](GLOBAL_SPHERE_AFFINE_POWER_ACQUISITION.md)
permits affine holomorphic hypotheses and mixtures of unequal degrees on
the actual energy ball. A local generating polynomial, relative field norm
and explicit factorial weights acquire its exact moment Gram without an
ambient tensor. Branch-specific value normalization and the input-derived
parity partition can therefore be used in the convex coefficient search.

The [global-ball extension](GLOBAL_BALL_NONHOLOMORPHIC_POWER_ACQUISITION.md)
goes further: holomorphy is unnecessary. Projecting a sphere with two extra
real coordinates gives uniform measure on the actual energy ball. Its
reproducing-kernel dimension supplies an explicit power approximation for
any represented real polynomial. Relative norms of local polynomials in
x and conjugate(x) have compact Wick-moment contractions, so the same
convex integer search works for these sparse banks as well. Normalizers
must be verified separately. The integrated Gram is positive; its separate
degree coefficients can be indefinite and do not inherit a tensor-JL
construction automatically.

The [trace-and-norm extension](TRACE_NORM_BALL_POWER_ACQUISITION.md)
adds a small number of trace observables without making every embedding
summand a searched coefficient. Truncated exponential generating functions,
Wick contractions and exact field norms compute their moments. The integer
energy q is cheaper still: multiplying a degree-ell moment by q^r changes
it by B^r(N+ell)/(N+ell+r). An input-derived binomial bank in the energy
progression supplies sound divisors without an integer-valuedness oracle.
The note also proves its boundary limit: an integer-valued radial multiplier
that is nonzero at the critical level cannot reduce a homogeneous
polynomial's sharp boundary norm. New arithmetic divisions or nonradial
observables remain necessary when that bound obstructs the base bank.

## New executed evidence

The [weighted catalog control](weighted-content-catalog/README.md) passes
in 0.1290 seconds including startup and independent checking. Five fixed
cases give 306 positive-weight comparisons against 7,141 exhaustive residue
checks; three corruptions are rejected. A 1001-bit near-coincident input
needs only two residue levels, and 201-bit multiplicities use the same
catalog. The five frozen sources remain unchanged.

The [powered coefficient control](powered-mixture-acquisition/README.md)
passes in 1.0498 seconds including startup. On the Gaussian dictionary
(f+x^6,x^6), it completely examines 625 coefficient-box points and filters
20 nonzero points in the provably containing ellipsoid. The original norm
has no strict coefficient certificate. The recomputed square acquires four
vectors, spanning f over Z[i], all at ratio 128/231. Thirteen exact product-
Gram entries agree between two constructions. The two frozen sources are
unchanged. This is tiny exhaustive coefficient acquisition, not a benchmark
of the general Lenstra-type optimizer.

The [general marked rank-two processor](arithmetic-rounded-products/README.md)
has now passed its one frozen run and independent checker: 33.2215 seconds
for execution/checking, plus 0.2926 seconds of fixture construction/sealing.
It certifies three minima, 2, 2 and 3, on the free n=8 coupled input and the
n=8 and n=16 finite-index inputs. Five UNKNOWN outcomes remain. It acquires
44 image ideals, including 31 fractional ones, and exercises normalization
on both nonfree modules. All 18 frozen hashes and three corruption controls
pass. These successes use single rays; none of its 40 tested pairs passes.

The fresh chart misses the earlier regression's useful pair, although its
energy rounding is correct. This is a retained failure of the fixed bank,
not a contradiction of the archived graph certificate. On U193 plus 8R,
the processor finds a valid cover but its child search reaches the node
limit; the attained energy 3 remains uncertified by this run. The n=16
finite-index child does finish in 177 nodes and proves minimum 3 above its
determinant floor. All GP outputs are unimodular, but only four satisfy the
specified strict LLL inequalities; no timeout fallback was exercised.

The final [ball-moment control](ball-moment-kernel-control/README.md)
passes in 0.1862 seconds including independent checking. Four fixed cases
verify relative-norm Wick contractions against literal integration. For
the supplied primitive odd-energy polynomial (q-1)(q-3)/8 at cap 3, the
universal real-ball reference fails at 273/160, its recomputed square
passes at 8019/20480, and its fourth power passes at
53811135/2399141888. Inherited powers of the original bound still fail.
The zero levels of this example already follow from its odd energy grid;
this is a controlled kernel test, not a new difficult minimum proof or
input-only bank discovery. All eight source hashes and three corruption
checks pass. A separate control verifies ball mean 1/3 versus sphere mean
zero for the nonzero polynomial 1-|z|^2.

## Socratic challenges retained

**Root:** Does the degree itself make sparse tensoring unaffordable?

**Peer:** No. Count distinct factors, multiplicity vectors and sparse
mixtures. Local contractions remain polynomial in numerical degree at
fixed rank. Weighted normalization has bounded precision independent of
the powers. Charge the printed divisor and coefficient bit lengths.

**Root:** We can verify a favorable polynomial. Can we acquire its unknown
coefficients without a pointwise optimization oracle?

**Peer and auditor:** Yes, on each declared support. Sphere integration
makes the powered norm convex in coefficients. Integer optimization and
uniform sphere bounds acquire an approximate pointwise optimum. The same
ellipsoid controls the heights of all strict certificates.

**Auditor:** Does quotienting by every newly known equation preserve that
convexity?

**Root and peer:** No. A two-variable quadratic example disproves it.
Retain all integer coefficient variables and exclude the primitive span
of known equations by linear coordinate branches. This captures every
originally passing integer lift within at most 2u rank increases.

**Root:** Can energy rounding and a better orthogonal frame close coverage?

**Peer and auditor:** They solve the recorded graph, but not every input.
The [frame-index theorem](ORTHOGONAL_FRAME_INDEX_AND_CONTENT.md) gives
kappa=c/(R^(Rm)VC) with C dividing c, hence a precise ceiling for that
single product model. A previously verified unitary ideal survives small
isolation perturbations above it. This does not obstruct overcomplete
mixtures or affine arithmetic conditioning. The
[parity partition](FRAME_ISOLATION_AND_PARITY_AUDIT.md) is a new input-only
way to obtain branch-specific normalization while retaining original
kernel readout.

## The global assertion still needed

For every marked integral input and relevant threshold, construct or
enumerate within the budget supports whose normalized coefficient lattice
contains equations with sharp pointwise ratio at most 1-delta, where the
inverse margin and numerical tensor degree fit the quasipolynomial budget,
and whose common zeros force an already priced finite locus or exclusion.
Isolation supplies true equations on the short-word set. It does not by
itself bound their norm on the full continuous energy ball. The new search
now optimizes that norm on each affordable support; uniform support strength
and useful readout coverage remain to be proved.

The general processor also makes the readout requirement concrete: a valid
field-line cover does not finish the task when its unary child is still
unresolved. A global result must price that optimization too, or acquire
stronger equations that lead directly to a proved finite readout.

No conditional global result is counted as completion. No quantum routine
was run, and all preceding frozen successes and failures are retained.

The final [root artifact verification](../../../code/research-audits/global-unconditional-audit-2026-12-06/sparse_power_acquisition_verification.json)
passed in 0.229 seconds without importing an optimizer or rerunning old
checks. It verifies 66 frozen hashes, parses 50 distinct Python sources,
checks 162 local links, rederives the coefficient-search outcomes and the
three real-ball power ratios, and checks every saved rank-two incumbent
against its original Gram. Document hashes are point-in-time snapshots;
subsequent explanatory links and the trace note do not alter frozen runs.
