# Checked compact proofs at growing degree

The single frozen panel passed in **0.380 seconds**, including process startup.
It constructs and deterministically verifies the shared Boolean-cardinality
proofs in [the mathematical note](../COMPACT_TENSOR_PROOF_CIRCUITS.md).
It does not solve marked lattice SVP or establish short proofs for arbitrary
lattice inputs.

| Boolean variables | Proof degree after zero simplification | Circuit nodes | Largest constant, bits | Serialized bytes | Construction + serialization + checking, seconds |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 4 | 124 | 5 | 2,085 | 0.00073 |
| 15 | 16 | 1,300 | 42 | 22,913 | 0.01109 |
| 63 | 64 | 17,524 | 293 | 358,131 | 0.05776 |
| 127 | 128 | 67,828 | 713 | 1,470,848 | 0.17966 |

The largest case used 0.03047 seconds to construct the proof, 0.04063 seconds
to serialize and reload it, and 0.10856 seconds for deterministic verification.
These are single classical measurements, not quantum timings or an asymptotic
performance estimate. The worker, including the additional small controls,
took 0.2773 seconds; the 30-second aggregate cap was not reached.

The [builder](../../../../code/research-audits/global-unconditional-audit-2026-12-06/compact-tensor-circuits/build_cardinality.py) stores shared arithmetic gates and a local
derivation transcript. The [independent checker](../../../../code/research-audits/global-unconditional-audit-2026-12-06/compact-tensor-circuits/check_cardinality.py) imports
no builder code. It checks topological validity, exact rational constants,
every local product update, linkage between successive cardinalities, and the
final divided-difference identity giving minus one. The local derivations
establish equality-ideal membership. No general implicit-matrix PSD test,
randomized polynomial identity test, or enumeration of Boolean assignments
is used in this verification.

The raw syntactic formal degrees in the saved circuits are 6, 18, 66 and 130:
the builder retains gates multiplying literal zero. Propagating those known
zeros gives the proof degrees 4, 16, 64 and 128 shown above. Both quantities
are retained in the results. This distinction does not hide any extra work.

Independent full rational coefficient expansion at three and five variables
returns exactly the constant minus one. The intermediate ideal polynomials
have respectively 34 and 461 nonzero monomials. A corrupted local transcript
reference is rejected. Expansion is confined to those two controls; the large
proofs are checked through their local derivations.

[Protocol](PROTOCOL.md), [five source hashes](../../../../code/research-audits/global-unconditional-audit-2026-12-06/compact-tensor-circuits/freeze.json),
[all results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/compact-tensor-circuits/results.json), and [process record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/compact-tensor-circuits/process.json) are preserved.
The four serialized proof circuits are linked by filename and SHA-256 in the
results. The one-shot runner refuses to replace an existing frozen run.

This establishes a constructive, affordable high-degree proof family and
validates the representation distinction behind the user's tensoring proposal.
Generalizing its shared arithmetic structure to every marked lattice input,
and finding a useful certificate there, remains research work.
