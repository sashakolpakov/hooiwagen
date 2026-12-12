# Coupled Bellman potentials

The single sealed run completed and independently verified all four potential
arrays. **The algorithm result is UNKNOWN:** none of the fixed stopping tests
excludes the strict cap. Input-derived sparse search improved the verified
incumbent from 48 to 45. A subsequent deduction from the saved summaries proves
the interval **28 <= minimum <= 45**. All previous outcomes remain unchanged;
there was no retry, threshold tuning or old-main rerun.

This operation derives a finite-memory congruence from the original marked
Gram matrix and applies exact Bellman lower bounds to a coupled graph. The
local squared-distance transform eliminates a factor equal to the action
alphabet size from each layer update. It does not enumerate all pairs of
boundary states. The numerical residue factor Q^D remains, and a failed
potential certificate means UNKNOWN rather than a lower bound at the cap.

The input, acquisition, four-pass limit, controls and budgets are fixed in
[PROTOCOL.md](PROTOCOL.md), with the mathematical design in
[PROPOSAL.md](PROPOSAL.md). The graph/state correspondence and terminal
negation come from [the six-slot transfer proof](../COUPLED_GRAPH_SIX_SLOT_TRANSFER.md).
The exact parabola-envelope operation has existing repository antecedents:
[cyclic_syndrome_transform.py](../../../../code/experiments/cyclic_syndrome_transform.py)
and [joint_suffix_width.py](../../../../code/experiments/joint_suffix_width.py).
This is a new integration and fixed-instance test of those operations, not a
new distance-transform algorithm or a global quasipolynomial SVP claim.

Producer and checker independently reconstruct the lift/transition. The
producer centers d modulo2Q and uses integer-ceiling hull crossings; the
checker minimizes the integer y lift and uses rational real crossings.
Every completed potential array is replayed, not merely spot checked. Tiny
controls additionally compare both implementations with direct action/path
loops, including a nonconstant terminal potential at modulus four.

## Outcomes

[Preparation](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-bellman-potentials/run/preparation.json) checked all 20,864 sparse signed combinations
and all 8 geometric recurrence candidates. The sole improving proposal was
number 499, U column 8 minus column 22 (zero-based), with energy 45. The entire
schedule completed: one proposal has energy 45 and four have energy 48. The
original-coordinate witness is

    (-1,-1,2,-1,0,-1,0,0,1,-1,0,-1,1,0,0,1,
      0,0,0,1,-2,1,0,1,-1,1,0,-1,0,1,0,-1).

Energy content is 1, so the strict rounded cap is 44. Acquisition recovered
Q=8, U=1+X+...+X^6 and V=3+2X+4X^2+2X^3+3X^4, with memory 6. There are 262,144
residue states, 19 previous-coefficient values and 4,980,736 boundary states.
The fixed eligible set E contains 1,333,742 states. No eligibility pruning was
applied to transfer layers or terminals.

| Pass | Global minimum | Global maximum | Minimum increment on E | Excludes cap 44 |
|---|---:|---:|---:|---|
| 1 | 2 | 167 | 2 | No |
| 2 | 44 | 201 | 11 | No |
| 3 | 76 | 234 | 16 | No |
| 4 | 110 | 267 | 16 | No |

**Posthoc summary deduction, not a changed stopping rule.** Every genuine
anchored closed word through 44 of energy q and starting state u satisfies
h_k(u)<=h_(k-1)(u)+q for every k. Induction gives h_k(u)<=kq. The independently
replayed global minima therefore imply

    q >= max_k ceil(min_u h_k(u)/k) = max(2,22,26,28) = 28.

Words outside the tested cap already have energy>=45, and the x=0 nonzero
branch has energy>=128. Thus 28 is a global lower bound, with the verified
witness giving 45 as upper bound. This uses only the saved summaries; no
array, optimizer or checker was rerun. The frozen UNKNOWN result is unchanged.

All 64 layers completed. Main producer counters record 308,281,344 offered
parabolas, 147,895,867 hull removals, 318,767,104 value queries and 16,777,216
residue-state updates. Each update additionally forms 19 cost/successor entries;
the four terminal permutations cover 19,922,944 entries. Preprocessing creates
4,980,736 successor entries and 152 local costs. These are algorithmic counters,
not a count of every machine instruction.

Four saved arrays total 39,845,888 bytes. The independent checker compared all
19,922,944 entries using its separate exact replay. It also reconstructed the
original input, all sparse proposals, all recurrence trials, stopping logic and
witness. Rational value hulls and separate integer-crossing counter replay are
both included in its measured cost.

Both implementations passed 60 envelope controls with 604 direct value checks,
and the nonconstant Q=4 block control with 20,000 paths and 250 closed paths.
Three deliberate corruptions were rejected. There were no timeouts, compiler
errors, malformed records, incomplete passes or resource exits.

## Time and provenance

| Component | Seconds |
|---|---:|
| Input-copy/seal, separately measured | 0.019559 |
| Both compilations, including compiler startup | 2.808536 |
| Producer process, including startup and acquisition | 6.113632 |
| Producer preparation internally | 0.069847 |
| Native backend process, including controls/precomputation | 5.828176 |
| Independent checker process, including startup/replay | 7.640905 |
| Whole new wrapper, including compilation/verification | 16.775362 |

Internal subtotals overlap their containing process times and are not summed.
Backend setup/control subtotal is 0.084695 seconds; its four-pass completion
checkpoint is 5.420919 seconds. Checker internal time is 7.502252 seconds. The
wrapper's own interpreter startup is not separately measured.

Reused original metric preparation cost 0.062947 seconds, already included in
its old whole-worker 3.564374 seconds; old panel fixture/seal cost 0.292569 seconds
is shared. New wrapper+new seal+precise reused preparation is 16.857868 seconds.
Charging the entire old worker and old shared fixture instead gives a
conservative 20.651864-second envelope. No archived minimum or old optimizer
answer was supplied: only verified U and original G,J were copied. No quantum
routine was executed.

The [frozen manifest](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-bellman-potentials/freeze.json) binds 17 files; every hash remained unchanged
after the run. [Saved results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-bellman-potentials/run/results.json), the
[independent result](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-bellman-potentials/run/independent_results.json),
[read-only postreview](INDEPENDENT_REVIEW.md), and
[whole-process record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-bellman-potentials/run/process.json) preserve the complete outcome.
Each published array has its own SHA256 in the result inventory.

    freeze.json:
      26e0198a4c4f57edc34e1cc10905a5507586032d60eee5c3326bfe61cb77fb6e
    run/results.json:
      3e86356a7a154f83bceccab94fd8966c1d0168b9131ee06b81b9392cbbf79d28
    run/independent_results.json:
      1ea9336f3f2d87322c4e2ebf92316e8ba52d1d9be64537f2c07da6d295514df0

The practical gain is an exact O(n Q^D P) block primitive, a better public
witness, and the independently supported interval 28..45. Four blocks did not
close the boundary optimization. This does not establish a small number of
passes, a priced unrestricted boundary closure, or a global quasipolynomial
lattice algorithm.
