# Exact minimum six from modular support and sign certificates

The single frozen run certified **minimum 6** for the previously unresolved
degree-8 dense Q4 graph. The whole new run, including independent checking,
took **0.794005 seconds**. All 15 sealed hashes and all three corruption
controls passed. No timeout, exception or incomplete coverage occurred.

The result closes a genuine prior failure: the
[basis-direction bank](../basis-direction-product-bank/README.md) found no
passing certificate, and the
[orthogonal-sum processor](../orthogonal-sum-readout/README.md) found no
integral projector. Those frozen UNKNOWN results remain unchanged. This is a
separate modular readout, not a rerun or alteration of either experiment.

## Input-only acquisition and complete proof

Input consisted only of the original G,J,n,id and the previously verified
metric basis U. No row H, modulus, minimum, short word or earlier certificate
was supplied. The processor recovered and verified the physical Q4 graph
from its Gram blocks, and checked the scalar action. It recomputed an
energy-six witness from U. All 2,496 fixed signed basis combinations with at
most three nonzero coefficients were priced; none improved that incumbent.

For energy at most five, every odd physical coefficient is ±1, and there can
be at most one nonzero even coefficient, necessarily ±2. Binary syndromes
therefore acquire the complete parity-support list. The meet-in-the-middle
halves range over all positions, and their ordered disjoint join gives each
support once. Signs on a fixed support satisfy one exact linear system over
F2, obtained from the original congruence modulo four. Every inconsistent
system has a saved left-null witness; the producer never enumerates its signs.

| Operation or result | Count |
|---|---:|
| Sparse basis-vector hypotheses | 2,496 |
| Subsets entered into syndrome tables | 697 |
| Syndrome XORs | 1,936 |
| Matching syndrome pairs | 300 |
| Rejected noncanonical ordered joins | 278 |
| Accepted parity supports | 22 |
| Weight-four parity supports | 14 |
| Weight-five parity supports | 8 |
| Complete lift contexts | 38 |
| Inconsistent lift contexts | 38 |
| GF2 elimination row XORs | 205 |

There are no nonzero parity supports of weights one through three. The 38
contexts are the 22 nonzero supports plus 16 all-even single-coordinate
contexts of energy four. Every one is impossible modulo four. Hence no
nonzero graph word has energy at most five. The independently checked
original-coordinate witness has energy six, proving the exact minimum.

The independent checker reconstructs all 256 systematic binary graph words,
covering the supports by a different algorithm. It checks all 496 sign
assignments represented by the 38 contexts, every left-null identity, the
original Gram energy, and every proposal/join/context counter. Removing
support coverage, corrupting a left-null obstruction, and zeroing the claimed
original witness were each rejected.

The producer does enumerate the declared sparse incumbent hypotheses and
binary support subsets. It does not invoke an earlier SVP solver or enumerate
the complete signed coefficient ball. Independent sign enumeration is
separately accounted above. The proof concerns one minimum and does not claim
to enumerate its complete shortest-vector shell.

## Cost, antecedents and limits

| Timing scope | Seconds |
|---|---:|
| Whole new wrapper, including checker | 0.794005 |
| Producer process | 0.231962 |
| Producer internal work | 0.079009 |
| Solver internal work | 0.077163 |
| Independent checker process | 0.492224 |
| Independent checker internal work | 0.427970 |
| New input copy and sealing | 0.009099 |
| Reused original metric preparation | 0.033351 |

Process times include their startup and imports. Top-level wrapper interpreter
startup is not separately measured. New wrapper, sealing and the specifically
reused preparation total 0.836455 seconds. Replacing that preparation by the
conservative full old worker 1.024754 seconds and old fixture/seal 0.292569 seconds
gives 2.120426 seconds. Do not add preparation again to that overlapping old
worker envelope. The final producer certificate occupies 10,611 bytes.

The sign identity is inherited from
[HIDDEN_QUATERNARY_DECODING](../../../HIDDEN_QUATERNARY_DECODING.md) and its
[replay audit](../../../HIDDEN_QUATERNARY_REPLAY_AUDIT.md). Earlier
[uniform graph experiments](../../../../code/experiments/uniform_ring_graph.py)
enumerate small finite-ring or physical words. The
[numerical-energy SA theorem](../SPARSE_ENERGY_SA_BOUND.md) already proves
bounded-support completeness with cost depending on energy. The new artifact
implements their useful combination as a complete input-recognized support
join, simultaneous sign solver and independently verified minimum certificate.

For cap 5, subset tables have cubic size in physical dimension, but matched
joins and surviving contexts have their separately charged costs; they need
not be cubic. Allowing the cap to grow changes the exponent. The present
implementation recognizes a canonical Q4 coefficient chart and declines
unsupported presentations. It does not acquire arbitrary metric embeddings
or establish unrestricted quasipolynomial SVP.

The degree 16 graph remains unresolved. Its separate
[preflight](CASE3_PREFLIGHT.md) explains why the current orthogonal-pair model
and the literal three-square product cannot certify the saved threshold.
The [six-slot transfer](../COUPLED_GRAPH_SIX_SLOT_TRANSFER.md) retains the
coupling but still has an unperformed, expensive closed-trajectory search.

## Artifacts and bindings

- [Protocol](PROTOCOL.md), [proposal](PROPOSAL.md), [manifest](../../../../code/research-audits/global-unconditional-audit-2026-12-06/graph-syndrome-lift/freeze.json),
  [input](../../../../code/research-audits/global-unconditional-audit-2026-12-06/graph-syndrome-lift/input.json), [producer](../../../../code/research-audits/global-unconditional-audit-2026-12-06/graph-syndrome-lift/solver.py).
- [Full certificate](../../../../code/research-audits/global-unconditional-audit-2026-12-06/graph-syndrome-lift/run/result.json), [process/result binding](../../../../code/research-audits/global-unconditional-audit-2026-12-06/graph-syndrome-lift/run/results.json),
  [independent results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/graph-syndrome-lift/run/independent_results.json),
  [read-only postreview](INDEPENDENT_REVIEW.md).

```
freeze.json                 02b7851f7a0d9fb3f05a398457f2c230d8596d37c8a6c066e9a60dff473ee4e2
input.json                  c196972db3e4ac5557f824440bf8421d2cca477d58dda0c6bcd6dee6c30df758
run/results.json            d5fbedb69bc792b2c97ed68a73eecfee9b8c4f64fbc4d49cebae7f5763683cd7
run/result.json             af5d699c2901ff380d32580102ff93bbcc1df32557c7648d06cb268e0d78be42
run/independent_results.json 40ae9c226e551f36a28a10843270034bf6054898b1b3d896179f5fc0018c765d
```
