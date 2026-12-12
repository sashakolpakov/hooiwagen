# Full-cap implicit rank acquisition

The single sealed threshold-44 run completed and passed independent
verification, but did not exclude the remaining short vectors. The recorded
lattice still satisfies **34 <= minimum squared length <= 45**; its exact
minimum is UNKNOWN. No closure DP was run and no new short word was claimed.

The [fixed protocol](PROTOCOL.md) tested a new complete implicit-graph
operation: stop zero runs only after their nonnegative accumulated cost
exceeds the cap; acquire monotone ranks without storing a global edge list;
then eliminate nodes whose rank differs from their negative's rank or whose
rank fiber contains no internal edge. A genuine nonempty twisted closure
must survive both tests. The [design argument](DESIGN.md) was independently
reviewed before execution.

## Complete acquisition, large surviving fiber

| Item | Count |
|---|---:|
| Positive anchors acquired afresh | 1,329,427 |
| Signed nodes | 2,139,655 |
| Eligible signed nonzero actions | 23,929,686 |
| Prefixes actually processed | 55,867,572 |
| Suffix prefixes excluded by nonnegative cost | 327,007,404 |
| Actions cut at first over-cap prefix | 23,892,528 |
| Actions completed through length 16 | 37,158 |
| Retained edges streamed | 26,595,698 |
| Acquired rank fibers | 130,995 |
| Rank fibers with an internal edge | 1 |
| Nodes passing rank equality alone | 2,008,673 |
| Final surviving nodes | 2,008,661 |
| Final surviving positive anchors | 1,250,692 |

Every action was included, including actions whose first step already
exceeded the cap. Processed and certified-omitted prefixes sum to the full
382,874,976-prefix schedule. There was no heuristic truncation, terminal
pruning or saturated subtraction. The internal-edge condition removed 12
additional equality-matching nodes, but one large cyclic rank fiber remains.
There are 41 self-negative states in the acquired signed set.

The complete stream contains 25,058,494 equal-rank edges. These statements
do not assert that an energy-at-most-44 word exists: the rank conditions are
necessary, and do not enforce the total length-16 and energy requirements.
The large surviving group demonstrates the limitation of this particular
rank certificate, not hardness of other arithmetic readouts.

## Storage and verification

The producer's explicit graph buffers occupied 132,038,880 bytes, below the
fixed 192-MiB graph-buffer ceiling. This is a counted allocation, not a total
process-RSS measurement. Its maximum DFS-frame count was 1,329,832 and
maximum Tarjan stack count 2,008,663; these stack counts are producer
instrumentation. The latter algorithm now exercised nontrivial components,
unlike the preceding singleton-only threshold-33 result.

No global edge file was written. The positive-anchor bitset is 622,592 bytes
and the dense little-endian rank file is 19,922,944 bytes. All other records
contain source bindings, process logs, counters and small checkpoints. The
final inventory has 23 artifacts totaling 20,701,697 bytes, with no temporary
files. The format would have needed 319,148,376 bytes for a 12-byte list of
the retained edges; that list was avoided entirely.

The independent C++ checker uses explicit nearest-y minimization and a
separately derived zero-transition table. It verifies every positive-anchor
bit against all four immutable arrays (19,922,944 scalar reads), every dense
rank/sentinel entry, every retained-edge inequality, every internal-edge
rank flag, and all survivor counts. It reconstructs neither SCCs nor a
closure DP. Soundness requires only the checked monotone inequalities and
the complete stream, not SCC maximality.

The producer's fresh scan separately made 8,981,962 conditional value reads,
with h1<=44 at 1,333,742 states. Both methods agree on all 1,329,427 anchors.
The checker rejected three local corruptions: an anchor bit, a signed-node
rank replaced by the outside sentinel, and a cutoff counter. Four additional
potential reads belong to that corruption control. The original-coordinate
energy-45 word and inherited lower bound 34 were separately rebound.

[Saved results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-implicit-closure/run/results.json), the
[independent result](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-implicit-closure/run/independent_results.json), and the
[read-only postreview](INDEPENDENT_REVIEW.md) agree. All 41 frozen hashes
remain unchanged. No compilation, arithmetic or verification failed; no
time, prefix or allocation cap was reached. Partial/failure and exact-45
branches remain unexercised. No run was retried and no old main was rerun.

## Measured cost

| Component | Seconds |
|---|---:|
| New seal and input hashes, separately measured | 0.059183 |
| Producer preparation/hashes inside worker | 0.066045 |
| Producer compilation | 1.696089 |
| Compiled producer process | 2.538821 |
| Producer internal time through final record construction | 1.961784 |
| Whole producer process including startup | 4.402034 |
| Independent compilation | 1.069761 |
| Compiled independent stream process | 2.580667 |
| Whole independent checker process | 3.868067 |
| Whole new wrapper | 8.370310 |

Subtotals are nested and must not be added twice. The outer wrapper's own
interpreter startup is not separately measured. Compilation and hashing
were included in the fixed 120-second per-side and 250-second aggregate
limits. The internal producer time precedes process cleanup and final
publication; the enclosing process time includes those costs.

Including all six Bellman/acquisition/exclusion stages and their separate
seals gives 50.720771 seconds. Adding the precise original metric preparation
gives 50.783717 seconds. Alternatively, charging the entire containing old
worker and shared old fixture gives 54.577714 seconds. The old worker already
contains metric preparation, so these are alternative accounting envelopes.
No previous experiment was rerun to obtain inherited timings.

## Bindings and scope

The [manifest](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-implicit-closure/freeze.json) seals all source, protocol and inherited inputs.
Root and the proof auditor reviewed producer/backend and verification before
execution; the practical agent also read both independent sources. The
checker imports only a pinned prior independent provenance helper, never an
old main or producer arithmetic.

    freeze.json:
      f1826e4e9e39d0ee844bf47c949e4619919ee73c1034c2271b80ad106816171e
    run/results.json:
      87cac3a99e25bead8133113eca4c38188720ed335d803a4e05d74e8300048e22
    run/independent_results.json:
      90733cb7d1764b5fdb345afc1e1b88a7dff1e80bd9b92ff7b0e8939cb5fe2cb1
    run/anchors.bits:
      c861e928ff0efa303ebfb08d66e8ea9d87571bc929dc85ac93d57de1cfa2d410
    run/ranks.u32:
      e10422ebf9d43bf2b12dc1594d7874b17c920557790c6c735d0f27f5c679e300

This implements a complete bounded implicit rank acquisition and verifies
the full numerical threshold-44 graph without materializing its edges. It
does not bound retained-fiber closure cost, establish a new minimum, remove
numerical residue-state dependence, or prove the unrestricted QP target.
