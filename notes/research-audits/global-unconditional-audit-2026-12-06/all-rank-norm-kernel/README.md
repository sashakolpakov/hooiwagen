# Exact all-rank half-norm tensor kernels

The single frozen run passed in **1.926 seconds**, including fixture
construction, input validation, all independent checks and process startup.
The 30-second cap was not reached. No source correction or timing rerun was
needed. See the [protocol](PROTOCOL.md), [frozen hashes](../../../../code/research-audits/global-unconditional-audit-2026-12-06/all-rank-norm-kernel/freeze.json),
[process record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/all-rank-norm-kernel/process.json), [saved summary](../../../../code/research-audits/global-unconditional-audit-2026-12-06/all-rank-norm-kernel/run/summary.json), and
[read-only record review](../../../../code/research-audits/global-unconditional-audit-2026-12-06/all-rank-norm-kernel/root_record_review.json).

The implementation computes the input-derived degree-n half-norm kernel
proved in [the all-rank theorem](../ALL_RANK_HERMITIAN_TENSOR_KERNEL.md).
It uses exact signed Pfaffians and interpolation. Its [independent checker](../../../../code/research-audits/global-unconditional-audit-2026-12-06/all-rank-norm-kernel/check.py)
uses real-subfield multiplication determinants, and for n=2,4 additionally
contracts explicitly expanded polynomials against the augmented inverse metric.
The checker imports no production backend.

The fixed panel completed 42 kernels on 14 marked inputs, with dyadic degrees
2 through 32 and ring ranks 1,2,3. All 450 independent norm evaluations and
24 explicit tensor pairings agreed. Seven unimodular basis transports preserved
the answers, including dense marked matrices and a specified 40-bit shear.
The largest written Gram/action coefficient had 112 bits. Standalone negative
and zero norms passed, and an altered profile coefficient was rejected.

At the largest dimension, the degree-32 symmetric space of the augmented
65-dimensional vector space would have 29,701,747,773,016,666,409,906,415
coordinates. None was allocated. The maximum stored profile coefficient/value
size was 346 bits, and the slowest individual kernel took 0.211 seconds.
These bit counts exclude hidden native-arithmetic temporaries.

The inputs in this panel are free modules. Mathematical validity includes
nonfree modules, but this experiment supplies no empirical nonfree coverage.
The product-kernel implementation has separate [small controls](../product-and-floor-controls/README.md).
This panel implements neither SOS compilation nor successful certificate
selection; it establishes a practical contraction operation, not an SVP solver.
