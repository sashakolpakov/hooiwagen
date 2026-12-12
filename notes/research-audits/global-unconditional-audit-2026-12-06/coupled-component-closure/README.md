# Signed-component exclusion at threshold 33

The single sealed run excluded squared length 33 for the recorded coupled
degree-16, dimension-32 lattice. Its minimum now satisfies
**34 <= minimum <= 45**. The exact minimum remains UNKNOWN. No earlier
source, outcome, threshold gate or budget was changed.

This readout repairs a practical cost of the preceding sparse closure:
it checks a signed graph once before starting any per-anchor length/cost DP.
Negation is an orientation-preserving graph automorphism. Any path from a
state to its negative supplies, by negation, a return path. Such a closure
must lie entirely within a strongly connected component invariant under
negation. The [frozen protocol and proof](PROPOSAL.md) include midpoint ties,
self-negative states, and unrestricted intermediate zero-action states.

## Measured outcome

| Item | Count |
|---|---:|
| Positive anchors acquired afresh | 3,585 |
| Signed anchor nodes | 7,168 |
| Signed nonzero actions | 57,360 |
| All zero-run prefixes | 917,760 |
| Retained macroedges | 1,032 |
| Distinct condensation arcs | 1,024 |
| Strongly connected components | 7,168 |
| Cyclic components | 0 |
| Components retained for closure | 0 |
| Per-start tables / closure offers | 0 / 0 |

Every component is a singleton without a self-loop; the whole retained graph
is acyclic. All 3,585 candidate starts are therefore excluded simultaneously.
There are no self-negative nodes in this acquired locus. Nontrivial SCC trees,
retained-component DP, self-negative cyclic singletons, witness reconstruction,
and budget/partial branches were reviewed but not exercised in this run.

The new array filter visited 4,980,736 boundary indices. Its h1<=33 gate
retained 133,353, and it performed 5,380,795 signed value reads. No anchor
indices were supplied to the solver. All 917,760 prefixes were computed,
including zero runs past intermediate anchors. Of these, 895,412 failed
endpoint membership, 864,380 exceeded the energy cap, and 843,064 failed
both. The complete prefix digest covers 13,766,400 canonical bytes; retained
edges occupy 12,384 bytes.

The component certificate saves every node and edge negation partner,
component labels, in/out proof trees, and a topological order of the
condensation graph. Sorting used 2,064 edge-partner records and checked 1,032
pairs. Both Kosaraju traversals visited all 7,168 nodes and 1,032 edges.
Each proof-tree traversal also inspected 1,032 edges; there are zero tree
links because all components are singletons. The four inventoried artifacts
are the anchor list, graph metadata, binary edges and component certificate.
There are no temporary artifacts or closure tables.

Threshold 33 was the only admitted threshold under the new, predetermined
1,000,000-prefix gate. Threshold 34 requires 5,060,352 prefixes and was
declined, along with all higher candidates through 44. Those declined loci
were not acquired or tested. This separate protocol does not revise the
preceding batch's 1,000-anchor gate or replay thresholds 31 and 32.

## Independent verification

The checker independently rebuilt every transition/prefix using explicit
nearest-y minimization and pending-check updates. It computed SCCs with
iterative Tarjan, separately from the producer's Kosaraju and its tree/order
certificate, and checked all signed edge partners. The absence of any
retained component made one-digit closure DP unnecessary; its counter is zero.

Anchor completeness uses the preceding sealed histogram and 14,340 direct
potential reads, with four additional reads for an altered-anchor control.
All four immutable arrays were hashed against their saved inventory, totaling
39,845,888 bytes; there was no second full numerical array scan. Three
corruptions were rejected: an anchor value, a component partition, and a
signed edge partner. The scan's gate count is producer instrumentation,
checked through identities and bounds rather than numerically recounted.

[Saved results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-component-closure/run/results.json) and the
[independent result](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-component-closure/run/independent_results.json) agree. All 33 frozen hashes
remained unchanged. No source, arithmetic or verification failure occurred;
no resource cap was reached and no retry was made.
The [post-run independent review](INDEPENDENT_REVIEW.md) rechecked saved hashes
and bindings only; it did not rerun either implementation.

## Cost and provenance

| Component | Seconds |
|---|---:|
| New seal, separately measured | 0.032275 |
| Producer process including startup | 5.109619 |
| Producer worker internally | 5.023011 |
| Core acquisition/readout internally | 5.020765 |
| Independent checker process including startup | 6.156002 |
| Independent checker internally | 6.082006 |
| New whole wrapper | 11.332503 |

These are nested measurements, not additive timings. The outer wrapper's
own interpreter startup is not separately measured. Limits were fixed at
60 seconds per producer/checker, 130 seconds aggregate, 10 million producer
closure offers and 10 million combined independent digit/macro-replay offers,
and 32,000,000 completed local-table bytes. Actual closure offers and table
bytes were zero; acquisition, sorting, component certification, hashing and
I/O remained fully charged inside the wall-clock limits.

The five-stage Bellman, gap-cover, threshold-30, threshold-31/32 and this
component readout cost 42.291278 seconds including their separately measured
seals. Adding the precise original metric preparation gives 42.354224 seconds.
Charging the entire containing old worker and shared fixture instead gives
a conservative 46.148220-second envelope. These are alternative totals; the
old worker already includes metric preparation. No previous experiment was
rerun to obtain this accounting.

The [manifest](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-component-closure/freeze.json) binds the fresh source and inherited proof/input
records. Root, proof auditor and practical agent all reviewed the sources
before sealing. The independent checker reuses pinned arithmetic helpers
from the earlier independent checker, never its main or saved optimizer
outputs as a replacement for the new check.

    freeze.json:
      8aaaecbc4ea332be9cd170cd349b0a191b15dfea4152090121f2d7c00893291c
    run/results.json:
      51394fbd71fe2ade6579df645bcfb2f8cd4e3b2b3b6f9dc47ed72b055f11b1ff
    run/independent_results.json:
      b79179e13175133dfe69f315cd44dcd2c212ce622d1674e43ae4e7481ef4b2b6
    run/components.json:
      8e6825a8743493cd64fa3d3157b2cc5bb9307b5dd96f3117ce55f51017c736cc

Signed-component pruning is a reusable complete structural exclusion before
length/cost closure. This run demonstrates that it can eliminate every start
in a larger admitted locus. It does not guarantee small anchor sets or small
surviving components, remove the numerical state-acquisition cost, solve the
larger declined loci, or establish unrestricted quasipolynomial SVP.
