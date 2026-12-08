# Budgeted sparse-closure batch: design before implementation

No implementation arithmetic, source execution, array filter or DP has run in
this directory. Preserve every earlier frozen source and result. The starting
authoritative interval is31..45, including the independently checked exclusion
through30. This is a new fixed batch, not a replay of threshold30.

## Menu and one anchor acquisition

Read the verified joint-gap histogram and consider integer thresholds31..44.
Accept exactly those whose cumulative anchor count is at most1,000. The saved
histogram predicts98 anchors at31,780 at32, and3,585 at33; hence the executable
menu is31,32, with33 and all larger candidates declined by the fixed size gate.
Record every menu decision; do not change the gate or add a threshold later.

Bind original G,J, prior Bellman input/preparation/results/full independent
replay and arrays, the gap-cover result, and the threshold30 exclusion. Verify
all source/result hashes before use. In ONE newly charged array scan acquire
the union of anchors through the maximum admitted threshold32. Since the
joint gap includes h1, skip the remaining three reads when h1>32. Store each
index, its four exact uint16-to-signed-int values, increments and joint maximum.
Derive both nested anchor sets from this single union; do not import indices.

For an admitted threshold T, write A_T for its positive anchor set. State
indices always use saved P=19, X=9. New nonzero actions satisfy
|x|<=floor(sqrt(2T)):7 at31 and8 at32. Signed anchor sets are A_T union(-A_T).
The first action is positive; exact total length16 and terminal-state negation
remain mandatory. One representative of a nearest-y tie suffices because its
energy and residue transition coincide.

## Exact graph and compact artifacts

For each threshold in ascending order, enumerate every sign-eligible nonzero
action at every signed anchor, then all zero-run lengths0,...,15. Do not stop
at an intermediate anchor. Construct each threshold's graph independently;
no old main or threshold30 case is called. Expected work before endpoint/cost
filtering is1,372 actions/21,952 prefixes at31 and12,480 actions/199,680 prefixes
at32. All tested work, including repeated operations between the two new
thresholds, is charged. No graph cache is assumed in the cost.

Save the complete retained edge list once per threshold as a little-endian
binary stream with format `<IbBIH`:start index,signed action,length,end
index,cost (the b field is signed;12 bytes per edge). Retain an edge iff its
endpoint is a signed anchor and its cumulative cost is at mostT. No y trace
is duplicated per start; any witness trace is reconstructed from the exact
transition rule.

Hash EVERY tested prefix in fixed order:ascending signed start index,
ascending eligible nonzero action, then length1..16. The canonical digest
record is `<IbBIIB`:start, signed action, length, end, cumulative cost, flags
(bit0:endpoint eligible;bit1:cost eligible). Save SHA256 and exact counters for
all prefixes, endpoint/cost/both rejects and retained edges. The independent
checker regenerates these exact records with explicit nearest-y minimization.
Digests bind the record stream; the lower-bound truth is checked independently
by exact one-digit DP, not inferred merely from matching hashes.

## Closure, stop rules and tables

For each positive anchor start in increasing saved-index order, compute the
exact minimum-cost macro-DP at lengths0,...,16. Use signed integer arithmetic;
only finite costs<=T are relaxed. Retain deterministic transition/rejection,
update/tie and processed-state counters. A completed start is written once:
its full cost table has17 rows and one column per sorted signed anchor, using
uint8 cost0..T or255 for infinity. Arithmetic never adds to the infinity byte.
Its metadata binds the table hash, byte count, start, negative terminal,
terminal cost, per-layer finite counts and work counters.

At most20,685,600 table bytes are needed for all780 starts at32, plus326,536
bytes for all98 starts at31 (upper bounds assume no signed-set overlaps).
Each start's table is at most26,520 bytes. Prefix graphs are never duplicated
in these files or repeatedly serialized in checkpoints. These complete tables,
the complete edge list and independently reproduced transition semantics are
the proof-relevant artifacts; no hidden full-space table is omitted.

Finish the current start before publishing its complete table. If its twisted
terminal is finite, reconstruct a length16 physical word and verify
k=(y-Hx)/8 is integral and its original-G energy equals the table cost. At31
the prior through30 exclusion already supplies the lower bound31. At32 first
require all98 threshold31 starts to have completed with no closure. A verified
word of the current threshold then proves the exact minimum; stop remaining
starts and all larger thresholds. A lower-cost verified word contradicts an
inherited certificate and is preserved as an inconsistency, not silently used.

If every start at a threshold is excluded, advance the certified lower bound
by one and continue to the next admitted threshold. Complete exclusion at32
gives33..45, after which33 is declined by the predetermined size gate. No
threshold increase follows from the result. If stopped during31, retain31..45;
if31 completed and32 stops, retain32..45. Partial current tables do not certify
exclusion. All unattempted, declined and budget-stopped contexts remain listed.

## Durability and explicit budgets

Producer cap60 seconds, checker cap60 seconds, aggregate130 seconds, including
startup, all scans, graph acquisition, DP, serialization and verification.
Soft deadlines at58 seconds leave publication margin. Source seal is timed
separately. Additionally cap the producer at10,000,000 offered macroedges and
the checker at10,000,000 one-digit action attempts across the entire batch.
Count attempted work before testing those caps; an exceeded cap leaves a
partial result and no completion claim. At most10,000,000 offers are processed;
a cap exit can record the next, unprocessed attempt as10,000,001.
Prefix generation and table I/O have
separate counters and remain inside the wall-clock budgets.

Publish retained edges, each completed start table and its metadata atomically
and exclusively. Use a small replaceable checkpoint containing stage,
threshold, completed-start count, current start/layer, proved lower bound,
upper bound and cumulative work, never the whole graph or prior tables.
Publication interrupted before both table and metadata complete leaves an
unclaimed orphan; retain it, hash it in final inventory, and do not count it
as a completed context. Preserve all process errors/timeouts. Exactly one
execution; no old main, restart, retry or budget change.

## Independent check

The checker reads the union's780 anchors directly from the arrays with3,120
value reads, then proves completeness from the sealed histogram counts780
and98. It independently constructs the two signed sets, all prefixes and
retained edges using explicit integer-y minimization and pending-check updates.
It uses one-digit length16 DP, with zeros allowed at every state and nonzeros
only at sign-compatible anchors, to compare every byte of every completed
producer anchor table. It verifies all original-coordinate witness words.

Digest comparisons support integrity; exact independently computed costs and
direct Gram identities determine certification. If verification reaches its
own budget, report verification incomplete and retain its checked prefix;
do not convert a producer-only completion into an independent PASS. Producer
acquisition gate counts retain their instrumentation-only label unless a
separate exact count is available; no second full array scan is hidden.

After a complete context exists, use three bounded corruption controls on
in-memory copies: alter one anchor value, alter a retained edge cost (or add a
spurious edge when empty), and alter one table value/completion claim. Reject
these without mutating saved files or repeating a full anchor acquisition.
Additional spot reads and control work are counted. A partial run does not
fail merely because a prerequisite artifact for a control is absent.

All new startup/readout costs and inherited Bellman, gap-cover and threshold30
exclusion costs are reported without double-counting nested subtotals. Sparse
loci at these thresholds are an acquired finite fact, not a universal QP claim.

## Pre-execution review attribution

Before sealing or any batch arithmetic, the root agent independently reviewed
the complete producer, acquisition, DP, wrappers, freeze code and checker.
The proof-audit agent separately approved the mathematics and source/runner
wiring and authored the independent one-digit checker. The practical agent
reviewed that checker, including its exact table comparisons, input bindings,
partial-run handling and original-coordinate witness validation. Two static
checker details were corrected before sealing: explicitly binding stored gap
to the recomputed maximum, and hashing the current arrays before spot reads.
All Python sources were AST-parsed only. No batch scan, prefix generation,
producer DP, checker DP or old main was executed during these reviews.
