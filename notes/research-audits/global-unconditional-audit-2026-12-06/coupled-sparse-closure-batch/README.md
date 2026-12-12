# Fixed sparse-closure batch

The single sealed batch excluded energies 31 and 32 for the recorded degree-16,
dimension-32 coupled graph. Its minimum squared length now satisfies
**33 <= minimum <= 45**. The exact minimum remains UNKNOWN. Threshold 33 was
declined by the predetermined 1,000-anchor gate. No threshold or budget changed
after execution.

The [frozen design and pre-run reviews](PROPOSAL.md) fixed the menu, one union
scan, graphs, compact tables, stop rules and resource caps. Earlier Bellman,
gap-cover and threshold-30 artifacts were used through verified hash bindings;
no old main or threshold-30 case was rerun.

## Outcomes

| Threshold | Positive anchors | Signed nodes | Actions | Zero-run prefixes | Retained edges | Completed starts | Result |
|---|---:|---:|---:|---:|---:|---:|---|
| 31 | 98 | 196 | 1,372 | 21,952 | 0 | 98 | Excluded |
| 32 | 780 | 1,560 | 12,480 | 199,680 | 210 | 780 | Excluded |
| 33 | 3,585 | — | — | — | — | 0 | Declined by size |

Every higher candidate through 44 was also size-declined by the fixed
cumulative count rule. This was not an adaptive threshold search.

One new array filter visited 4,980,736 boundary indices, applied the h1<=32
gate to 97,624, and made 5,273,608 signed value reads. It acquired all 780 union
anchors and both nested threshold sets without importing indices.

At 31, 21,848 prefixes failed endpoint membership, 20,550 exceeded the cap,
and 20,446 failed both. At 32 those counts were 195,850, 188,600 and 184,980.
Every zero-run length was considered, including runs past intermediate anchors.
Exactly 210 retained edges belong to threshold 32; their binary file has 2,520
bytes. All 221,632 tested prefixes are bound by deterministic digests and
independently regenerated.

The producer performed 105 macroedge attempts and 105 updates at 32, with no
ties, dominated proposals or subsequent cap/sign/length rejects. All 878 starts
completed; none reached its negative terminal at exact length 16. Nontrivial
macro relaxation was exercised. Successful witness reconstruction, early exact
stopping, budget exits and orphan recovery were not exercised.

The 878 uint8 tables occupy 21,012,136 bytes, with 983 finite entries; all other
bytes are the 255 infinity sentinel. That sentinel never enters cost arithmetic.
Whole graphs were saved once, not serialized for every start. The inventory
contains 1,761 published artifacts and no temporary files.

## Independent verification

The checker verified union completeness using 3,120 direct value reads and the
previously sealed histogram. It hashed all four current arrays against their
frozen inventory, without repeating the full numerical filter. Four further
spot reads belong to a corrupted-anchor control.

It independently rebuilt every prefix using nearest integral y and pending
check updates, then used a different one-digit DP to compare every table byte.
At 31 it attempted 1,387 actions and accepted 701; at 32 it attempted 13,274
and accepted 6,194. All 6,895 resulting finite state/layer entries were checked.
Macro bookkeeping was replayed separately for counters. Three corruptions were
rejected: an anchor value, a spurious edge in the empty first graph, and a
table byte. The producer's acquisition gate count was checked through identities
and bounds, not independently recounted.

[Saved results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-sparse-closure-batch/run/results.json), the
[independent result](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-sparse-closure-batch/run/independent_results.json), and the
[read-only postreview](INDEPENDENT_REVIEW.md) agree. No source, process or
verification failure occurred; neither the time nor operation cap was reached.
All 26 frozen hashes and all 1,761 inventory hashes remained unchanged.

## Cost and provenance

| Component | Seconds |
|---|---:|
| New seal, separately timed | 0.004451 |
| Producer process including startup | 3.355046 |
| Producer worker internally | 3.281075 |
| Core acquisition/readout internally | 3.280416 |
| Independent checker process including startup | 7.411564 |
| Independent checker internally | 7.327107 |
| New whole wrapper | 11.012647 |

Internal subtotals overlap their containing processes and are not summed.
The wrapper's own interpreter startup is not separately measured. The fixed
limits were 60 seconds per producer/checker, 130 seconds aggregate, and
10 million offered macroedges / independent one-digit actions respectively.
Actual counts were 105 and 14,661; prefix acquisition and I/O were separately
counted and included in the wall-clock limits.

The four-stage Bellman, gap-cover, threshold-30 closure and this batch cost
30.926500 seconds including all four separately measured seals. Adding the
precise original metric preparation gives 30.989446 seconds. Charging the
entire old worker and shared old fixture instead gives a conservative
34.783442-second envelope. These are alternative totals: the old worker already
contains its metric preparation. No older experiment was rerun for this accounting.

The [manifest](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-sparse-closure-batch/freeze.json) binds the source and inherited proof records.

    freeze.json:
      9b8d17844fd4293f4141ed34a482a22a6d672f50a97a6541ad7f478e0c15ec5e
    run/results.json:
      11d08206e6a20a4dd821f753a1045e36cd2cc2fe0bd437d413761151383267e9
    run/independent_results.json:
      51697bb1b732d57c7c480203121cabe33b9213b3b8b4c44cc999390c8673aeb3

The result is a complete exclusion for the two admitted thresholds. It does
not solve the larger, size-declined loci, establish the exact minimum, or prove
uniformly small loci and quasipolynomial closure for arbitrary inputs.
