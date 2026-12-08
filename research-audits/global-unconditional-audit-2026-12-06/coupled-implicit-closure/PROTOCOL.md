# Fixed full-cap-44 rank experiment, before execution

This is a new input-bound experiment for the sole unresolved degree-16,
dimension-32 graph. The inherited interval is 34..45. It invokes no earlier
main, numeric filter or closure solver, and changes no earlier frozen file.
The [design proof](DESIGN.md) gives the monotone-rank and nonnegative-cost
cutoff arguments. This protocol implements only rank acquisition/exclusion,
with no per-start or per-fiber closure DP.

Fix T=44, X=9, n=16, and the existing P=19 state encoding. Acquire all
positive anchors in one new scan of the four immutable Bellman arrays.
The frozen histogram requires 1,329,427 positive anchors. Form the signed
node set by negation and process nodes and actions deterministically.
Iterative Tarjan generates outgoing macroedges on demand. Every eligible
signed nonzero action is counted, even if its first step already exceeds T.
Keep every zero-run prefix through length 16 until the first accumulated
cost above T, then omit precisely its remaining suffix. Later local costs
are nonnegative. Retained edges are never materialized as a global list.

Fix 120 seconds each for producer and independent checker, including source
compilation and input hashing, and 250 seconds for the enclosing run.
Each complete graph traversal is limited to 400,000,000 processed prefixes;
the literal shape bound is 382,874,976. Fix 192 MiB for explicitly counted
graph buffers, using bounded flat arrays. No preliminary arithmetic probe,
threshold tuning, retries or larger-limit continuation is allowed.

## Exact output and stopping rules

Save `anchors.bits`: N=4,980,736 bits, least-significant bit first within each
byte, indicating positive anchors. Save `ranks.u32`: N little-endian uint32
values, with 0xffffffff outside the signed node set and a finite rank below
the signed node count everywhere inside. Tarjan's reverse component-pop
order supplies monotone ranks. The mathematical certificate needs only
r(u)<=r(v) on every retained edge, not SCC maximality.

The independent checker regenerates every required edge and cutoff using
explicit nearest-y minimization, verifies all rank inequalities, and checks
all signed node/negative pairs. It need not recompute SCCs. The cutoff proof
uses complete independent regeneration and exact count identities; no
omitted edge stream is trusted as a certificate. SHA256 binds the compact
bitset/rank files. Actual transition counters are compared; Tarjan's internal
stack/lowlink counters are separately labeled producer instrumentation.

During edge streaming, mark each rank fiber containing an internal edge
r(u)=r(v). A nonempty twisted path has such an edge and stays in one rank.
Retain only nodes satisfying r(u)=r(-u) whose rank fiber is marked. The
producer identifies these marked ranks as cyclic Tarjan components, using
component size or a singleton self-loop; the checker reconstructs the flags
from all edges, without trusting SCC maximality or an extra certificate file.
If NO signed node survives both tests, no through-44 twisted closure exists.
Together with the independently rechecked original-coordinate energy-45 word,
this proves minimum 45. Otherwise report UNKNOWN with interval 34..45 and
the acquired survivor counts; no further closure search is performed.
Self-negative states satisfy the equality test automatically, but a loopless
singleton has no internal edge and is excluded. Intermediate zero-action
states are unrestricted. A partial scan/traversal or missing rank file cannot
support any new exclusion and retains the inherited interval.

## Allocation and artifacts

The C++ producer uses positive/signed bitsets, three dense uint32 arrays,
active and rank-cyclic bitsets, a node list and node stack, fixed 24-byte DFS frames, and
zero-successor/zero-cost tables. It checks the full buffer-byte sum BEFORE
allocating traversal buffers. The shape-only maximum is 148,653,248 bytes,
below the fixed graph-buffer ceiling. This is not a total-RSS guarantee.
Input scanning uses fixed blocks; potential arrays are not retained beside
graph buffers. No hidden capacity-doubling vectors are used.

Count actions, processed prefixes, first over-cap cuts, full-length actions,
certified omitted suffix lengths, retained edges, visited nodes, stack maxima,
rank fibers, cyclic rank fibers, equality-only and final survivors, and all
explicit buffer bytes. A complete graph must
satisfy actions=2*A*X, prefixes+omitted=16*actions, and
cut_actions+full_actions=actions. An over-cap prefix at length 16 counts as
a cut, with zero omitted suffix; it does not also count as a full action.
Prefix limits charge attempted entries before processing, distinguishing any
over-budget final attempt.

Atomic checkpoints preserve work prefixes and UNKNOWN on timeout. Completed
binary files publish exclusively; interrupted temporary files remain
inventoried. No partial rank certificate is called complete. Compilation
logs/binary hashes, preparation/source bindings, graph counts, file hashes,
per-process times and enclosing times are saved. Previous Bellman/acquisition/
exclusion and original metric preparation costs remain separate; nested
costs are not added twice.

Root and proof auditor review source/protocol; the practical agent reads the
independent checker. Only source construction and AST/static inspection may
precede the one seal and one authorized run. At protocol creation no new
numeric scan, graph traversal or compilation has been executed.
