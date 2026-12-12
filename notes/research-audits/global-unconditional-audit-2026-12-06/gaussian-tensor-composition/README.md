# A checked 64-dimensional tensor minimum certificate

The corrected frozen composition run passed in **0.291 seconds**, including
dependency checks, construction, both written bases, corruption checks and
startup. It certifies squared minimum **54** for a degree-32, rank-two graph
built over the archived nonprincipal-source ideal. The exact Smith/orbit floor
and the ordinary energy content are both **2**.

The proof composes the archived base minimum 3 with the Gaussian factor
minimum 18 using [binary Gaussian minimum multiplicativity](../GAUSSIAN_BINARY_MINIMUM_MULTIPLICATIVITY.md).
Those earlier minimum discoveries remain explicit dependencies. This run
acquires the compound Gram/action and a shortest vector, verifies their
geometry and provenance, and performs no new base or factor search.

The base is the canonical degree-32 ideal at p=193, r=94. Its rational physical
basis is checked against all 32 split-root conditions per column, including
the distinguished p² condition: 1,024 modular evaluations in total. Its
determinant identifies it with the ideal underlying the saved theta proof.
The archived physical vector -1-X³+X17 is converted to integral base
coordinates and its energy 3 is checked directly.

On the base put T=J^16 and form y=(I+4T)x+16z. The factor certificate
excludes energies below 18 and supplies (x,y)=(1,1+4i). Tensoring the two
shortest witnesses gives an original-basis vector of energy 54. The new Gram
is independently constructed through block Hermitian algebra and a rational
Euclidean embedding. Their equality, integrality, positive definiteness,
graph membership and full conductor action are checked exactly.

Both the natural basis and a dense GL64(Z) transport pass. The transport
includes a 32-bit shear; the largest Gram/action entry has 176 bits. Altered
Gram, action and witness controls are all rejected. The
[structural review](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-tensor-composition/structural_review.json) computes Smith invariants 2
(32 copies) and 128 (32 copies), giving the marked floor 2; it also rechecks
all 29 version-two hashes. That separate read-only check took 0.099 seconds
and reran no search or composition.

## Preserved first failure and costs

The [first attempt](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-tensor-composition/process.json) failed in 0.343 seconds while binding an
archived source-hash map: the initial checker compared that map to a single
hash string. All archived hashes themselves matched. No base acquisition
or graph geometry ran before the failure. Its frozen source and stderr are
preserved unchanged.

The [version-two protocol](V2_PROTOCOL.md) corrects that one schema assertion
to compare the complete maps. It uses distinct sources, freeze and output
paths. The [corrected process](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-tensor-composition/process_v2.json) passed in 0.291 seconds,
with 0.151 seconds inside the worker. The two attempts together cost 0.634
seconds, in addition to the separately reported structural review. Prior
minimum-discovery costs are recorded in their original audit directories.

[Original protocol](PROTOCOL.md), [original freeze](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-tensor-composition/freeze.json),
[original error](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-tensor-composition/process.stderr), [corrected source](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-tensor-composition/run_v2.py),
[corrected freeze](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-tensor-composition/freeze_v2.json), [full compound inputs and witnesses](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-tensor-composition/run_v2/inputs_and_witnesses.json),
and [result summary](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-tensor-composition/run_v2/summary.json) are retained.

This demonstrates exact certificate composition on a larger marked input.
An arbitrary hidden tensor decomposition and an unrestricted base minimum
still require their own acquisition algorithms. The description
"nonprincipal-source" refers to the base; the Steinitz class of its direct
square is not asserted.
