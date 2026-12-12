# Tensor composition and global minimum selection

The requested unrestricted quasipolynomial exact-SVP theorem remains unproved.
This continuation incorporates the user's correction about tensoring SOS and
records constructive operations, checked implementations and remaining work.

## The correction and constructive response

The [all-level grid bounds](ALL_LEVEL_GRID_SOS_BOUNDARY.md) concern degree in
specified hierarchies. They do not bound arithmetic-circuit size or shared
proof size. Counterexamples to tensoring input lattices do not settle tensoring
certificates. The [useful tricks ledger](USEFUL_TRICKS_LEDGER.md) preserves this
distinction for subsequent work.

The [circuit proof construction](COMPACT_TENSOR_PROOF_CIRCUITS.md) retains SOS
products and equality derivations without expanded monomial lists. The
[small dual Gram and composition theorem](COMPACT_TENSOR_GRAM_AND_COMPOSITION.md)
prices factored kernels, signed local Gram corrections and powered lower-bound
composition. [Exact diagonal examples](TENSOR_DIAGONAL_AMPLIFICATION_EXAMPLE.md)
demonstrate strict improvements over specified cones, with energy-rounding and
full-odd-portfolio limitations stated explicitly.

The [frozen Boolean implementation](compact-tensor-circuits/README.md) passed
in 0.380 seconds including startup. At 127 variables it builds a degree-128
proof using 67,828 circuit nodes and a largest constant of 713 bits. Construction,
serialization and deterministic checking took 0.180 seconds. The independent
checker imports no builder, and rejects a corrupted transcript. Full coefficient
expansion is restricted to the three- and five-variable controls. This proves
practical compression for that family, not arbitrary lattice coverage.

The [compact dual-Gram implementation](compact-tensor-certificates/README.md)
also passed its 25-case frozen panel in 1.818 seconds. Independent small
expansions checked 216 dual entries and 192 principal minors. Repeated-factor
kernels reached degree 1,024, including a supplied 64-dimensional certificate
whose full symmetric space has about 1.55e103 dimensions. Its structured
contraction took 0.03784 seconds; a nonorthogonal degree-1,024 case took 1.175
seconds and 526,336 attempted transitions. All deliberate declines and both
resource stops remain recorded. These are verification results for supplied
portfolios, not a general acquisition or completeness result.

## The Socratic exchange reaches a lattice-specific operation

The user challenged the inference from low-degree failure to failure of
tensoring. Root and peer accepted the distinction and required a concrete
compact representation. The peer supplied normalized permanent kernels and
their repeated-factor recurrence. The proof auditor then required same-variable
consistency and Veronese-null corrections; explicit square identities and the
shared Boolean proof construction validated those operations.

Root next challenged certificate acquisition from the actual lattice input.
The resulting [global norm kernel](GLOBAL_NORM_TENSOR_KERNEL.md) constructs
orbit-determinant polynomials from arbitrary marked rank-one inputs, including
nonprincipal ideals. A block plus rank-one structure gives a resultant formula
for tensor kernels, with polynomial bit cost and no permanent oracle.

Root identified a common-component ceiling for positive mixtures of translated
norms. The peer verified its scope. Mixed odd differences cancel that component
while retaining global arithmetic; products with the original norm give a
specified new portfolio whose Gram remains affordable. Its uniform successful
coverage has not been proved. A full rotation orbit also makes the finite
weight optimization circulant, permitting an exact definiteness test instead
of an unpriced SDP. Before its proposed real-lattice run, the proof auditor
found another shared component, P0 t^n, which forces failure of that particular
uncorrected portfolio for every scale. The run was stopped before execution.
The positive norm-kernel acquisition theorem remains valid. A structured null
correction escapes this fixed-Gram cap in an explicit Gaussian control.
Further preflights bound the specified invariant-only and rotating-null
portfolios; the [independent audit](COMPACT_TENSOR_INDEPENDENT_AUDIT.md)
records their exact scope. Those caps do not apply to arbitrary compact
Gram corrections, and no theorem-forced benchmark was executed.

The [deterministic norm-correction theorem](NORM_POLYNOMIAL_GRAM_CORRECTION.md)
gives a positive global rank-one result: a polynomial-size SOS proof circuit
for q^n−det(G)P0² on every marked rank-one input, with polynomial-bit constants.
Trace-dual rational LDL supplies weighted field-square leaves; balanced dyadic
AM–GM composes them. A rational matrix-SOS representation retains products
using Kronecker and congruence gates, without expanding square lists. This
constructively removes the fixed-Gram loss and recovers the determinant floor.
It does not improve that floor or establish the requested optimizer. This
general proof compiler has not been implemented in the timing panels.

## Practical pruning and other selection checks

The [pruning proof](INCREMENTAL_ENERGY_AND_ORBIT_CERTIFICATES.md) gives affine
prefix-energy contents, an all-rank Smith determinant floor, and an exact
four-orbit Fischer cut. The [frozen nine-case comparison](marked-prefix-pruning/README.md)
passed all artifact checks in 39.64 seconds; 30 of 36 main searches completed
and six remain explicitly incomplete. All 72 saved original-basis witnesses
and 21 frozen source hashes passed independent checks.

The global energy grid cut norm-97 node entries from 1,071 to 637, and its
large-scale version from 1,867 to 637. Stronger cuts had substantial overhead:
I193's baseline completed 63,289 nodes in 0.884 seconds of GP search, whereas
prefix and Fischer modes timed out. The dimension-64 minimum-six fixture
remained incomplete in all modes. Every main initial public-basis incumbent
already attained its archived minimum, so these runs measure certification.
Separate interruption controls exercised improvements and witness retention.

The independently checked exponential core applies to these precise fixed-basis
rules, not compact tensor proofs or all quantum algorithms. The
[quantum-wrapper audit](QUANTUM_FIXED_THRESHOLD_BACKTRACKING.md) prices valid
backtracking constructions; their tree-size bounds do not give a quasipolynomial
guarantee here. Square roots of dynamic benchmark node counts are not justified
quantum timings.

The [metric-selection audit](METRIC_SELECTION_COST_AUDIT.md) separately checks
acquisition of support, a metric endpoint that selects generators rather than
the source minimum, and the cost of specified smooth-theta references. None is
a general impossibility theorem. No quantum routine was executed.

The remaining global task is a successful, uniformly affordable minimum-selection
or certificate-finding algorithm on every required input. The new compact
norm and proof operations are retained as tools for that task.

The [final provenance check](../../../code/research-audits/global-unconditional-audit-2026-12-06/tensor_continuation_verification.json) passed all
36 frozen source hashes, 20 Python syntax checks and 134 local links across
26 documents. It reruns no solver or benchmark. Frozen failures, interrupted
searches and the unrun prototype status remain preserved.
