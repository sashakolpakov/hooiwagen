# Implicit signed closure: design-only preflight

No new filter, transition enumeration, component calculation or closure has
been run. This note uses only the frozen histogram, the already verified
transition formula and elementary size calculations. The current result
remains [34..45](../coupled-component-closure/README.md).

## The full-cap size is not inferred from threshold 33

For threshold 44 the frozen cumulative histogram contains A=1,329,427
positive anchors. The action bound is X=9, the word length is 16, and the
saved state universe has 4,980,736 indices (P=19, residue space 8^6).
Thus the literal signed schedule would have

    2 A X = 23,929,686 actions,
    16 * 2 A X = 382,874,976 zero-run prefixes.

There can be at most 2A=2,658,854 signed nodes. If every prefix were retained,
the existing 12-byte edge format would require 4,594,499,712 bytes. The 1,032
edges observed at threshold 33 do not justify assuming a similarly sparse
threshold-44 graph. Merely increasing the previous gate is not a bounded
storage plan.

## Exact early termination of a zero run

For a fixed signed nonzero action, compute its step and then zero actions in
the original order. Stop at the FIRST prefix whose accumulated cost exceeds
T. Every subsequent prefix is also too expensive: each physical transition
has the nonnegative cost

    (p+x)^2 + (x^2+d^2)/2,
    d = center_(16)((1+2V0)x-2s0).

This pruning does not use endpoint eligibility, remove an intermediate
anchor, change a terminal condition, or subtract a saturated infinity.
For zero actions specifically, the cost is

    p^2 + 2*center_(8)(s0)^2.

A checkable stream records the processed-prefix digest and, for each action,
its first over-cap length/cost (or completion through length 16). These
per-action records need only be hashed in canonical order, not all stored:
the independent checker regenerates each processed prefix and checks the
first over-cap condition and the identity

    processed prefixes + certified omitted suffix lengths = 16 * actions.

The generic nonnegativity identity proves the omitted suffixes cannot yield
edges. A completed proof must include every action, even if its first step
already exceeds T. Every zero-run prefix up to the cutoff remains eligible
for an endpoint check. This improves actual work when cutoffs occur; it does
not improve the 382,874,976-prefix worst-case upper bound by itself.

## Stream edges instead of retaining an unbounded graph

A compiled iterative traversal can generate outgoing edges on demand from
an anchor, its action iterator, current zero-run state, length and cost.
Precompute the 8^6 zero-state successors and their zero-p costs; use bitsets
for positive and signed anchor membership. The graph need not be stored as
CSR arrays or millions of Python objects. An iterative SCC algorithm still
visits every retained edge and every required prefix; this cost is charged.

For the exclusion certificate, even exact SCC maximality is unnecessary.
It suffices to save an integer rank r(u) and check, for EVERY generated edge,

    r(u) <= r(v).                                        (1)

SCC condensation order supplies such ranks, but another acquired monotone
rank is equally sound. Suppose a physical twisted closure gives a path
u to -u. Its negated path goes from -u to u. By (1), both endpoint ranks
are equal, and every vertex on either path has that same rank. In particular
every used anchor v satisfies

    r(v) = r(-v).

Consequently discard all anchors failing this equality. Any surviving word
lies in a single rank fiber, restricted to the anchors that satisfy it.
The restriction applies only to macroedge endpoints/nonzero-action anchors;
intermediate zero states remain unrestricted. Self-negative states satisfy
the equality automatically and cannot be discarded for that reason.

The checker can therefore stream every edge once to verify (1), the signed
transition identity, the complete cutoff digest, and the rank/anchor domains.
It does not need a second SCC algorithm, spanning trees, an edge list, or a
claim that the supplied fibers are minimal SCCs. Coarse ranks may retain too
many candidates, but cannot incorrectly exclude one. Closure within retained
fibers remains a separately budgeted task; ranks alone do not solve it.

The proof auditor independently confirmed the monotone-rank argument and the
zero-prefix cutoff. This review used no numerical experiment.

Before implementation freeze, root added a further necessary condition:
the common rank must contain an internal edge. A nonempty twisted closure
cannot stay in an edgeless rank fiber. The checker can mark internal-edge
rank flags while streaming, then retain only equality-matching nodes in
marked fibers. This also excludes self-negative loopless singletons. The
producer obtains these flags from cyclic Tarjan components, but sound
verification still requires only ranks and regenerated edges, not SCC
maximality. The following allocation includes that extra bitset.

## Allocation and runtime limits that would need freezing

A conservative flat-array plan for a direct signed implementation is:

| Buffer family | Maximum bytes from the written input shape |
|---|---:|
| Positive and signed membership bitsets | 1,245,184 |
| Three dense uint32 state arrays (index, lowlink, final rank) | 59,768,832 |
| Active-stack and rank-cyclic bitsets | 1,245,184 |
| Signed node list plus Tarjan node stack | 21,270,832 |
| At most one 24-byte DFS frame per signed node | 63,812,496 |
| Residue zero-successor uint32 and zero-cost uint8 tables | 1,310,720 |
| Total declared graph buffers | 148,653,248 |

The four input potential arrays occupy 39,845,888 bytes and can be released
after the new anchor filter, before allocating traversal buffers. A proposed
192-MiB graph-buffer ceiling would leave room beyond the declared arrays;
this is not a claim about total process RSS. Actual code must use bounded
flat arrays, guard every capacity, avoid hidden vector-doubling copies, and
preserve an explicit UNKNOWN on allocation or time failure. This is a design
allocation, not a measured implementation.

A dense rank certificate uses 19,922,944 bytes, with a sentinel outside the
signed anchor set. The positive-anchor bitset uses 622,592 bytes. Cutoff and
edge streams can be hashed; the checker regenerates them. The inventory
therefore does not grow with a worst-case 4.6-GB edge list. Any retained-fiber
edges or closure tables require their own declared bounded allocation and
stop rule; they are not implicitly authorized by this storage estimate.

There is still no justified runtime promise under the earlier 60-second
limit: up to 382,874,976 prefix transitions remain possible per complete
enumeration, and implicit traversal plus independent certificate checking
are separate charged enumerations. Compilation alone does not turn these
counts into measured seconds. A future fixed full-cap experiment could use
an explicit hard time/transition budget and return UNKNOWN, but source,
protocol and independent verification must first be reviewed. No such new
run is authorized or performed by this note.

If a complete threshold-44 exclusion succeeds, the already verified energy-45
word makes the minimum exactly 45. A word of energy 34 makes it exactly 34
using the current lower bound. A first word between 35 and 44 only improves
the incumbent; it cannot establish exactness without excluding all smaller
remaining possibilities. Large retained fibers, even with a complete compact
rank certificate, may still prevent that readout within the budget.

The reusable improvement is a complete monotonic cutoff plus an O(V)-storage
rank certificate for signed-cycle pruning. It does not remove numerical
state dependence, guarantee useful ranks or small fibers, or establish the
unrestricted quasipolynomial goal.
