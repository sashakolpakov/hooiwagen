# Exact closure of the threshold-30 sparse locus

The single fixed run excluded every graph word through energy 30. The certified
interval is now **31 <= minimum <= 45**; the exact minimum remains UNKNOWN.
No threshold increase, repeated run or additional Bellman pass occurred.
Earlier frozen outcomes remain unchanged.

The [protocol](PROTOCOL.md) fixed the threshold, schedules and budgets before
execution. A newly charged immutable-array scan acquired all ten states T
whose four Bellman increments are at most 30. Every nonzero x coefficient of
a through-30 word starts in T or -T according to its sign. Between nonzero
coefficients, zero actions have deterministic minimum-cost transitions.

The producer exhaustively considered a nonzero action followed by every zero
run of length 0,...,15, including runs passing an intermediate anchor. A genuine
word would give a length 16 path with negative terminal state. All such paths
were excluded. This is a complete threshold-30 readout, not a conclusion that
a surviving relaxation state by itself represents a lattice word.

## Recorded outcome and work

The scan visited all 4,980,736 boundary indices. Its h1<=30 gate retained
48,441 indices and required 5,126,059 signed value reads overall. It acquired
the ten anchor indices without importing them:

    164262, 164263, 164264, 335377, 336441,
    412534, 412535, 412536, 3407087, 4430713.

These give twenty signed states. All 140 sign-eligible nonzero actions and
2,240 zero-run prefixes were computed. Of those prefixes, 2,228 failed the
endpoint-anchor test and 2,146 exceeded energy 30; 2,134 failed both. Thus
**zero macroedges survived**. The twelve prefixes ending at a signed anchor
all cost more than 30. All ten start contexts completed with no closed path.

Consequently the producer's macro-DPs performed no edge relaxations. Their
nontrivial relaxation and successful witness-reconstruction branches were not
exercised. The independent checker used a different, one-coefficient-at-a-time
DP: it attempted 117 actions, accepted 47 transitions, and visited 47 finite
state/layer entries across all ten starts. Its last surviving layer was 4;
every exact length 16 closure failed. Zero actions were permitted away from
anchors, so this replay did not assume the producer's run compression.

Anchor completeness was independently proved with forty direct array reads:
ten distinct passing states exhaust the previously frozen histogram count ten.
The checker rebuilt all 140 actions/2,240 prefixes, compared every producer
anchor-layer minimum with its direct DP, and checked original graph/Gram
identities. Three corruptions were rejected; the corrupt-anchor control used
four additional direct reads. There was no second full array scan. The
acquisition gate count is producer instrumentation with checked identities and
bounds; it was not independently recounted.

All sources, compilation-free processes and checks completed without timeout
or failure. [Saved results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-sparse-anchor-closure/run/results.json) and the
[independent result](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-sparse-anchor-closure/run/independent_results.json) retain the full negative
threshold certificate and every tested prefix. The subsequent
[read-only review](INDEPENDENT_REVIEW.md) confirms all source/result bindings
without rerunning either computation.

## Timing and provenance

| Component | Seconds |
|---|---:|
| New source seal, separately measured | 0.003625 |
| Producer process including startup | 1.703765 |
| Producer worker internally | 1.606740 |
| Acquisition/graph/readout core internally | 1.587329 |
| Independent checker process including startup | 0.115954 |
| Independent checker internally | 0.043025 |
| New whole wrapper | 1.929149 |

Subcomponent times overlap and are not added twice. The acquisition and small
graph phases were measured together, not separately. The wrapper's own
interpreter startup is not separately measured. All times are below the fixed
20-second producer, 20-second checker and 45-second aggregate caps.

The inherited Bellman wrapper cost 16.775362 seconds, including compilation and
every-state independent replay; the intervening gap-cover process cost 1.175682
seconds. All three wrappers plus their separately measured seals total 19.909402
seconds. Including the precise original metric preparation gives 19.972349
seconds. Charging the entire old preparation worker and shared old fixture
instead gives a conservative 23.766345-second envelope. These are alternative
accounting totals; the old worker already contains its metric preparation.

The new [manifest](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-sparse-anchor-closure/freeze.json) binds eighteen unchanged files, transitively
binding original input, old source manifests and array hashes. No archived
answer or anchor list was used as producer input. The inherited upper 45 is
backed by the earlier input-derived witness, which the independent checker
rechecked in original G. No quantum routine was executed.

    freeze.json:
      06ff3fa211ed7ad630cdbb01943e9fba5b1a0d580b06576cc5795d43a5cf0a7b
    run/results.json:
      8c6d00b724b077ecd907d51993435072f747dcf34d0080ea8ef141652f3356b2
    run/independent_results.json:
      fbecfa21f6915046ecb617b6d1469e3f613a78362a472f7af5705b6b82596ffc

This demonstrates exact closure after acquiring a small necessary boundary
locus. Its cost includes that acquisition, the earlier potential construction
and the final coupled readout. Nothing here guarantees a small locus at larger
thresholds or on arbitrary inputs, so unrestricted QP SVP remains unresolved.
