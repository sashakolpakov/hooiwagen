# Diagnosing benchmark runs without a recorded signed word

The published searches at ranks 52 and 54 stopped before reporting a
complete ball. Their literal HNFs already have certified minima inside
the search radii. I reproduced the ordered physical bases byte for
byte. In each basis the certified minimum has an integral coefficient
vector whose last entry can be taken positive and equal to two. The
integer lower forms admit both vectors, including rank 52 at equality
in the physical norm. [Exact witness and lower-form replay](archived-empty-proof-audit.json)

| Fixture | Squared search cap | Shortest certified or observed word on this HNF | Implication |
|---|---:|---:|---|
| 52 / 53 / 0 | 3,899,875 | 3,899,875, certified | The minimum equals the posted Approx leader. Its SVP cutoff is 3,879,098. Improvement requires a different input. |
| 54 / 81 / 8 | 3,750,699 | 3,612,681, certified | A verified acquisition can beat the posted SVP leader of 3,750,700. |
| 64 / 160 / 21 | 4,440,284 | 4,440,284, observed | Occupancy at the cap is known. The old 160-billion-node guard supplies neither a whole minimum nor an estimate of remaining work. |

The first two runs requested ten billion visits. The driver used
`check=True` and buffered the child output. Its failure path kept
neither the child diagnostic nor coefficient leaves, so the archived
return codes cannot distinguish exhaustion of the node guard from
another worker error. The rank-64 receipt explicitly says its guard
fired after 7,558.15 worker CPU seconds. Its preparation used a stock
stage and stays outside the end-to-end Hooiwagen queue.
[Published enumeration driver](../../../../count_panel.py) ·
[Measured guard and trial records](../hooiwagen-closed-ball.csv)

## A controlled change of basis

I isolated last coefficients 0, 1 and 2 in both published bases.
Every slice hit 50 million visits without a physical return. In
particular, starting directly in the slices containing the certified
words still reached the cap. Three width-38 Hooiwagen tours then
changed the bases on the same inputs. On both, the possible
nonnegative last coefficients fell from 0–11 to 0–4 in the checked
integer lower form. The known first words moved to the zero slice.
The rank-52 zero slice still hit the guard. The rank-54 zero slice
emitted squared length 3,612,681 before the guard, demonstrating that
a valid discovery can coexist with an unfinished exact traversal.
[Per-slice replays and counters](outer-strata-diagnosis.json)

A fresh stock-free rank-54 acquisition started with the original HNF
and supplied only the published score target and the zero suffix to the
worker. It recovered 3,612,681 against the posted 3,750,700. The selected
chain used 3.561 process CPU seconds, including 2.431 for the 60-million-
visit worker. It retains the signed word even though the zero fiber
stopped at its guard. Its parameters were selected after the diagnostic
experiment. The separate certified-minimum record predates this run.
[Signed replay and guarded scope](81-8-native-b38-outer0-60m.json)

An exact suffix split preserves the search. Fix the suffix coefficients,
subtract their integer triangular costs from the remaining budget,
and retain the sign state of their deepest nonzero coefficient. The
resulting fibers are disjoint and can run in any order. Log verified
physical words even when a fiber stops at its guard. Mark a fiber
complete only when its own traversal exhausts. With a saved frontier
covering every still-open node, the least lower cost over the frontier
can prove there is no unseen word strictly below an incumbent. Full
shell coverage also requires excluding equality in every open fiber.
[Fiber worker](diagnose_outer.cpp) · [Checked partial-return driver](outer_fiber.py)

## High-rank acquisition misses

The early projected tours at ranks 316 and 324 returned signed words
above their entry cutoffs. Both final frames span the same
determinant-(P) coefficient sections. The next width-44 pass produced
ordinary basis rows under the target, including before rotations.
These are finite-budget acquisition misses, established by actual
signed words available in the earlier search spaces.

| Rank | Width 30 | Width 38 | Width 44 | Approx cutoff |
|---|---:|---:|---:|---:|
| 316 | 615,630,390,372 | 235,615,064,971 | 80,107,060,301 | 104,630,305,405 |
| 324 | 714,201,430,717 | 257,856,280,597 | 105,361,105,377 | 109,905,486,275 |

An earlier preparation at rank 408 hit a 900-second wall guard before
producing a frame. The exact adaptive lift later finished a verified
276-coordinate frame. Its width-48 endpoint was still roughly 58 times
the squared cutoff. That case separates the preparation problem from
the remaining search problem.

In the held-out 316 and 324 chains, the initial phase scans consumed
25.542 and 30.703 CPU seconds after the exact frame checks. They
supplied no row operation to the next reducer. At 296, omitting the
parent phase outcomes on the same checked basis produced identical
refinement rows and signed outputs. The preparation-only path now
keeps verified raw rows and defers the phase scan to a targeted stage.
[Deferred readout check](deferred-readout-check.json)
