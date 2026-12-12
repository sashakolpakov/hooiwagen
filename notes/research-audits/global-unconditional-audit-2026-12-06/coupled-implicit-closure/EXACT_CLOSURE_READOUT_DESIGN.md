# Next exact readout: design only

No new search, reduction, transition scan or numerical probe has been run
for this note. The authoritative result remains **34 <= minimum <= 45**.
The completed [full-cap run](README.md) acquired a surviving cyclic rank
fiber with 2,008,661 signed nodes. Rank monotonicity alone does not enforce
the exact length 16 and total energy of a genuine twisted closure.

## Existing executable pieces

The repository already contains the relevant exact enumeration machinery.

* [exact_gram_ball.gp](../../../../code/experiments/exact_gram_ball.gp) verifies a
  unimodular Gram reduction, completes squares rationally, and uses integer
  square roots for complete coordinate intervals. It has no work limit and
  stores the full ball, so it should not be used unchanged for this task.
* [gp_exact_search.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/public-line-cone/gp_exact_search.py) performs strict
  one-witness search through the current incumbent minus one. It verifies
  the reduced Gram, exact triangular decomposition and original-coordinate
  word. Its external timeout retains only the initial printed word; it does
  not publish every later improvement or independently certify a large
  completed tree.
* [marked-prefix search.gp](../../../../code/research-audits/global-unconditional-audit-2026-12-06/marked-prefix-pruning/search.gp) already has
  exact node/time budgets and atomic original-coordinate incumbent
  checkpoints. Its [preparation](../../../../code/research-audits/global-unconditional-audit-2026-12-06/marked-prefix-pruning/prepare.gp)
  verifies the unimodular map and rational decomposition. The additional
  grid, affine and Fischer cuts are existing methods, not new proposals.
* [verify_unary](../../../../code/research-audits/global-unconditional-audit-2026-12-06/arithmetic-rounded-products/check_independent.py)
  independently reconstructs the rational coordinate tree, visit order,
  incumbent changes and node-limit stop for the earlier unary fallback.
  This is a suitable correctness antecedent for a full-Gram checker.
* [orbit_cone_v2.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/global-orbit-cone/orbit_cone_v2.py) also has exact
  bounded enumeration, but its complete-shell contract adds work that a
  one-witness fallback does not require.

Thus the smallest reusable implementation gap is a separately versioned
strict-search wrapper combining durable incumbent publication with an
independent complete-tree replay. No frozen implementation needs changing.

## Suggested finite calibration protocol, not yet implemented or executed

Use the original integral 32-by-32 Gram and marking, their recorded source
hashes, and the verified original-coordinate energy-45 word. The word is an
incumbent, not an assumed minimum. Bind the independently established lower
bound 34 separately. Charge inherited acquisition once, separately from new
work; do not rerun old mains or obtain a seed from an archived answer.

Reuse the recorded unimodular basis, checking it against the original input,
and acquire the exact rational square completion within a five-second
preparation budget. Do not repeat the same historical Gram-LLL call in the
expectation of an unproved improvement. A genuinely different reduction
would require its own specified operation and cost. LLL reducedness is an
optimization property, never a soundness prerequisite. Verify

    U^T G U = R^T diag(d_i) R,    d_i > 0,

with unit upper triangular R. Include marking validation and original-word
energy checks. No metric or conductor reduction is required for this
fallback.

The proposed first search is deliberately simple: deterministic ascending
integer coordinate order, exact square-completion intervals, and the
existing global energy-grid rounding. No new cone, projected profile or
approximate pruning is needed. At a fixed suffix with squared cost `used`,
free coordinate i has offset o and interval

    d_i (z_i + o)^2 <= best - 1 - used.

The interval is acquired with rational arithmetic and integer square roots.
Search all its integers. A verified improvement updates the best energy and
word together before any next budget check, then atomically publishes them.
All earlier exclusions remain sound after the incumbent decreases, because
they excluded a larger ball. Reaching energy 34 closes the result immediately
using the inherited lower certificate; otherwise complete exhaustion of the
strict ball proves the returned incumbent minimal. A budget exit preserves
only the witnessed upper bound and inherited lower bound.

A concrete reviewable allocation would be five seconds for preparation,
30 seconds and 1,000,000 processed tree nodes for the producer, 60 seconds
and 1,000,000 replayed nodes for the checker, and a 105-second outer cap.
Compilation, process startup, preparation verification and publication must
be included in their enclosing budgets. These are proposed limits, not
measured performance or a success prediction. Final values require a new
protocol and source review before any execution.

Store the preparation, chronological incumbent checkpoints, counters, stop
frontier, and a deterministic digest of the complete event stream. The
independent checker must reconstruct the coordinate intervals and every
visited branch from the original Gram, including incumbent reductions; a
producer digest or `complete` flag alone is not a coverage certificate.
Comparison of the independently generated digest/counters permits compact
records without storing one large JSON object per node. If the checker
cannot finish within its own cap, retain the word and an unverified search
completion record, with no new exclusion claim.

### What the saved tree geometry does and does not predict

The original [case-3 preparation](../../../../code/research-audits/global-unconditional-audit-2026-12-06/arithmetic-rounded-products/run/case_3.json)
contains the complete rational Gram-Schmidt pivots but no full-Gram search
tree. Its old reduction returned normally, with two verified basis records,
no timeout and no process error. Both `lll_complete` and the explicit
`lll_conditions` predicate are false. The recorded preparation took
0.06294658407568932 seconds. Neither normal return nor small preparation
time establishes a small enumeration tree.

An elementary saved-data bound is available without expanding any node.
At cap 44, an interval at level i has length at most
`2 sqrt(44/d_i)`, irrespective of its offset. Consequently it contains at
most

    w_i = 1 + floor(sqrt(176/d_i))

integers. The first-to-last pivot width bounds in the saved basis are

    2,2,2,2,3,3,3,3,3,3,3,3,3,4,4,4,
    4,5,4,5,4,5,5,5,5,5,5,5,6,6,6,7.

Reverse-order coordinate search therefore has the uniform upper bound

    1 + sum_{k=1}^{32} product_{i=32-k}^{31} w_i
      = 7,499,693,372,682,656,174 node entries.

This calculation reads only saved pivots and applies the displayed formula;
it performs no reduction, square completion, tree expansion or sampling.
It is a very loose upper bound: remaining-radius reductions and offsets
can remove almost all these branches. It proves neither that the actual
tree is large nor that the one-million-node allocation will suffice.

The previous [pruning ablation](../marked-prefix-pruning/README.md) completed
a different 32-dimensional I193 baseline in 63,289 nodes, while its
64-dimensional even baseline stopped at 100,001 attempted entries. These
are different metrics and radii, not a forecast or a throughput guarantee
for this case or its independent Python replay. There is **no honest
success or wall-time prediction** from the available records. The proposed
allocation is a fixed budget, not a claimed sufficient bound.

## Why a meet-in-the-middle switch is not yet a priced repair

An eight-plus-eight split must join paths with the same original start,
compatible middle state, negated final state, exact combined length 16 and
combined cost at most 44. A free-boundary minimum over all starts loses this
coupling. The surviving fiber alone permits over four trillion ordered
start/end pairs; this is a warning about an unrestricted dense table, not a
lower bound on the number of pairs actually reached.

The 26,595,698 streamed macroedges and their small individual descriptions do
not bound the number of eight-step summaries. A sparse path join is useful
only after its complete emitted-summary count, duplicate reduction, start
tags and failure budget are specified. The existing
[six-slot transfer](../COUPLED_GRAPH_SIX_SLOT_TRANSFER.md) already charges the
initial boundary and warns that closed-transfer contraction remains to be
priced. Replacing it by an unpriced trace, diagonal extraction, sparse power
or start-free table would leave the same gap.

The exact Gram fallback therefore has a clearer bounded certificate
interface than a new meet-in-the-middle experiment at present. Its tree can
still be enormous. It is numerical/exponential calibration on one supplied
32-dimensional input, not evidence for a uniform QP algorithm, a new
relation-capture theorem or a bound on arbitrary closed-transfer readout.

The structural missing statement remains falsifiable: acquire, from the
original arithmetic and metric, a compact representation preserving the
twisted diagonal of the length-16 energy transfer, with a proved bound on
all generated summaries and their written heights. The present SCC
certificate acquires useful necessary conditions but does not supply that
representation.
