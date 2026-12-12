# Signed components before length/cost closure

Design and source audit only. No new array filter, graph construction, component
calculation or DP has run. The authoritative interval remains33..45; all old
frozen outcomes and the earlier1,000-anchor size gate remain unchanged.

## Existing implementations and scope

The repository already implements iterative Kosaraju in
[translated_prefix_shell.py](../../../../code/experiments/translated_prefix_shell.py),
function `strong_components`, and uses SCCs for directed prefix comparison in
[PREFIX_RESPONSE_CYCLES.md](../../../PREFIX_RESPONSE_CYCLES.md). This proposal
does not claim a new SCC algorithm. It applies signed graph symmetry to the
complete macrographs from the
[sparse closure batch](../coupled-sparse-closure-batch/README.md).

## Exact symmetry

Let nu(s,p)=(-s modQ,-p). The pending-check transition is linear moduloQ, so
negating a state and action negates its successor. The local cost

    (p+x)^2 + (x^2+d^2)/2,
    d = center_(2Q)((1+2V0)x-2s0),

is unchanged. At a centered midpoint, deterministic y representatives need
not be literal negatives: they may differ byQ. Their costs and residue
transitions coincide, which is all the graph requires.

The full signed anchor set W=A_T union(-A_T) is closed under nu. The positive
action rule at A_T maps exactly to the negative action rule at -A_T. Zero runs
are also mapped to zero runs. Hence every retained edge

    (u,x,length,v,cost)

has a retained partner(nu(u),-x,length,nu(v),cost). This is an orientation-
preserving automorphism, not edge reversal. It relies on constructing ALL
zero-run lengths and using the full signed graph BEFORE imposing the first-
positive-action condition for an individual start.

## Why component pruning preserves every candidate

A genuine negacyclic closure gives a directed path u to nu(u). Negating that
path gives a path nu(u) to u. Their concatenation is a directed cycle, so u,
nu(u), and every macroedge endpoint on that path lie in one strongly connected
component C. Negation maps SCCs to SCCs. If C contains one pair u,nu(u), then
nu(C)=C, since C and nu(C) intersect and SCCs partition the graph.

Therefore discard every SCC that is not invariant under negation. For retained
components, restrict length/cost DP to their internal edges and positive anchor
starts. All macroedge endpoints of a true closure remain inside its retained component; no
edge crossing the condensation DAG is needed. The first action must still be
positive, total length exactly 16, terminal nu(u), and total cost at most T.

This restriction applies to macroedge endpoints, not every intermediate
zero-action state. A zero run can pass through another component's anchor
without taking a nonzero action there. Keep the original full zero run; an
independent one-digit checker must allow zero actions at every state and
restrict only nonzero-action anchors to the selected component.

Self-negative states u=nu(u) COUNT as a pair. In particular, a singleton SCC
must not be discarded merely because it lacks two distinct vertices. A
singleton without a self-loop can separately be discarded because every
nonzero word requires a nonempty path. An invariant component with a directed
cycle is only a necessary condition: length and energy still require checking.

## Checkable component certificate

Save the complete retained edge stream and its existing prefix-completeness
certificate first. Then save node-to-component labels, component membership,
roots, and a condensation topological rank. For each component provide an
out-tree from its root and an in-tree to its root, using retained edge IDs and
strictly decreasing parent depths. The checker verifies every parent edge,
root, depth and node membership, and checks strict rank increase on every
cross-component edge. The two trees prove strong connectivity; the acyclic
quotient proves maximality.

Save the negation partner of every node/component, verify the involution and
all edge partners, and classify components by equality with their partner.
Partner-edge lookup can be acquired by deterministic sorting, priced at
O(E log E); component construction and certificate checks otherwise take
O(V+E) graph operations. An independent implementation may recompute SCCs as
well. No generic implicit connectivity oracle is assumed.

If no cyclic negation-invariant component survives, this is a complete
threshold exclusion without ANY per-start cost table. Otherwise save each
surviving component's sorted node map and local internal edges. Complete
uint8 tables use only that component's columns, with the previous255-infinity
convention and signed integer arithmetic. Original-coordinate witness checks,
first-positive action, and all smaller-threshold exclusions remain mandatory.

## Cost and candidate next fixed protocol

With A positive anchors, action bound X, and word length n, complete prefix
acquisition costs2AXn transition steps. Write V<=2A and E for retained edges.
After SCC acquisition, component-local closure costs at most

    O(n sum_C A_C E_C)

macroedge offers and(n+1)sum_C A_C V_C table bytes, where only cyclic,
negation-invariant components are included. A_C counts their positive starts.
These costs include all starts; they are not replaced by a minimum-over-starts
claim. Component processing preserves every physical choice, unlike selecting
only a convenient component. No bound on surviving component sizes is proved.

A concrete NEXT protocol could replace the old anchor-count gate by a new
predeclared1,000,000-prefix gate. Starting at the authoritative lower bound33,
the fixed histogram gives A33=3,585 and X33=8, hence917,760 prefix steps.
Threshold34 has A34=19,767 and5,060,352 prefix steps, so it and all higher
candidates are declined by this new gate. This would test threshold33 only;
it would neither change nor replay the frozen31/32 batch.

The proposed artifacts are one fresh union-anchor scan, one complete threshold33
graph, its partner/SCC/tree/condensation certificate, and only the necessary
component-local closure tables. Up to917,760 retained edges would occupy at
most11,013,120 bytes in the existing12-byte format. The complete prefix digest
would cover13,766,400 canonical bytes. No outcome or component sparsity is
predicted from these bounds.

Suggested fixed limits, subject to separate source/protocol review:60-second
producer,60-second checker,130-second aggregate;10 million closure offers per
side;32,000,000 total completed local-table bytes. All prefix generation,
partner sorting, forward/reverse graph construction, component certification,
serialization and failed/partial work are included. Use iterative SCC routines,
not recursion of unchecked depth. Preserve atomic completed artifacts and a
small checkpoint. An unfinished component cannot raise the global lower bound.

If every possible component is excluded, the interval becomes34..45. A
verified energy33 word plus the already proved lower bound33 gives exact33
and can stop remaining contexts. Otherwise report UNKNOWN with checked
component outcomes. The old Bellman construction, earlier exclusions and
all new acquisition/readout costs remain separately charged. There is no new
run authorization implicit in this design note.

The benefit is simultaneous removal of all starts that cannot belong to any
negation-twisted cycle. It does not make the original numerical state acquisition
free, guarantee small surviving SCCs, or prove unrestricted quasipolynomial SVP.

## Fixed implementation protocol, before execution

Root approved this separate threshold-33 experiment after the preceding design
review. The suggested menu and limits above are now fixed: only threshold 33;
one new immutable-array filter; a 1,000,000-prefix gate; 60 seconds each for
producer and independent checker; 130 seconds for the enclosing process;
10,000,000 offered closure edges/actions per side; and 32,000,000 completed
local-table bytes. Thresholds 34 through 44 remain prefix-size declined.
No threshold, dictionary or resource limit may change after sealing.

Source helpers from the frozen sparse-closure batch are copied into this new
directory and adapted here. No old main or numerical filter is invoked. The
manifest binds the old independent checker used only as a library by the new
checker, the immutable Bellman inputs/potentials and previous proof records.
The producer's fresh scan still uses the original P=19 index convention.
Threshold 33 permits actions through X=8; it does not change that index layout.

The graph uses the existing 12-byte retained-edge format and 15-byte prefix
digest format. `components.json` saves labels, vertex and edge negation
partners, in/out trees, component membership, and the condensation order.
Component IDs are ordered by their least vertex, and retained components and
their positive starts are processed in that fixed order. Each retained
`cNNNN.json` saves sorted local nodes and their global edge IDs. Its start
records `cNNNN_sNNNN.json` bind a 17-by-local-node uint8 table. Finite entries
are at most 33; the sentinel 255 never enters arithmetic. Witness edge paths
refer to the component's local edge list and are reconstructed against the
original integer Gram matrix.

Before each start, its full table size is tested against the cumulative
32,000,000-byte limit. A budget interruption does not publish an unfinished
table or raise the global lower bound. Complete tables and summaries publish
atomically; temporary/orphan files and partial work remain inventoried. A
small replaceable checkpoint records current component/start and operation
counters without repeatedly serializing the graph or all prior tables.
The lower bound stays 33 until every retained component is excluded. A word
of energy 33 gives exactness immediately using the inherited lower bound;
a contradictory smaller value is recorded as an inconsistency.

The independent checker reconstructs every macro prefix using explicit
nearest-y minimization, checks signed edge symmetry and the component/tree
certificate, and independently computes SCCs. It then uses a one-digit DP
for retained starts: zero actions are allowed at every intermediate state,
and only nonzero actions require a permitted anchor in that component.
Anchor completeness is checked against the sealed histogram with direct
spot reads, after binding all four arrays by hashes. No second full numerical
array filter is needed. Macro counters and their identities are distinguished
from the separate one-digit correctness check. Conservatively, the checker's
10,000,000-offer limit counts the sum of one-digit attempts and the secondary
macro-counter replay offers. Prefix construction is counted separately and
remains inside the same wall-clock cap.

Sealing and input/hash acquisition are measured separately from the enclosing
run. Previous Bellman, gap-cover and sparse exclusions and the original metric
preparation remain separately charged; nested timings are not added twice.
Root and the proof auditor must complete source review, and the practical
agent must read the independent checker, before the single authorized run.
As of this protocol amendment, only source copying/writing and reading have
occurred; no array filter, graph computation, component computation or DP has
been executed for this directory.
