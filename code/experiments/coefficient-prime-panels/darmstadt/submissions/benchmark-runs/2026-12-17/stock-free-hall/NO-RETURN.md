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

The rank-56, index-87, seed-one repeat searched through its independently
certified squared minimum, 3,539,441. The native worker reached its
40-billion-visit guard after 1,782.10 CPU seconds and 4,610.94 seconds
elapsed on the prepared basis. Its only recorded leaf was zero. This
run measures the cost of the selected traversal before the guard.
[Verified timing receipt](../../../evidence/27792a03671690ab1995d744ce2aada47faa7219159a44bcc5953706d6ee257f.gz)

On rank 56, index 87, seed five, a second run changed only the order of
the paid HNF basis rows. It selected the deepest remaining row by maximizing
`1 / (G^-1)[j,j]`, where `G` is the remaining Gram matrix. The original
and reordered runs used the same published binary, cap 3,669,140, and the
same 10-billion-visit limit on the same host. Native CPU fell from 500.54
to 441.43 seconds. The exact permutation and descriptor checks took a
further 1.52 CPU seconds. Both traversals reached the guard and recorded
only zero, so the measurement is for the capped prefix.
[Original frame, exact order and terminal evidence](../../../evidence/3b6381c7f7fd291b92a5d44244fa185af7327442b328720ebdcd404e0ba48b7a.gz)

## Audit of the pruned-search misses

The hall database recorded 36 stock-free runs without a signed return.
The exact cutoffs and certified-minima database prove two bands empty.
Nineteen have a verified witness in the requested band and 15 remain
open by this audit. Across these runs, 90 individual pruned profiles
finished and 86 reached a node guard. [Census](pruned-miss-census.json) ·
[Census replay](audit_pruned_misses.py)

I reconstructed the shortest recorded in-band witness from each of
the 19 occupied bands in its saved original coefficient frame. For
the centered runs I tested every coefficient phase. Nine runs
excluded every tested representative under every attempted pruning
profile. In the other ten, 23 profile attempts admitted a tested
representative and every one of those attempts hit a node guard. This
separates two distinct decisions. Widen the profile to admit the
tested class in the first group. In the second group, budget more
visits or reorder and checkpoint the admitted fibers. These are
claims about the tested witnesses. Other words can have different
paths. [Exact suffix-price audit](pruned-witness-paths.json)

An exact rotation scan of archived words resolved one of the 15 open
runs. On rank 52, index 53, seed 5, the original Approx band was occupied.
The four archived pruning profiles all excluded the identified
3,847,578 witness. Its unpruned integer lower-form cost was admissible.
[Follow-up rotation and exact pruning audit](open-bands-rotation-audit.json)

## A result can be lost at hall routing

For an Approx replacement on a fixture with SVP cutoff \(L\), the
first eligible squared norm is \(L+1\). If the published leader has
displayed score \(s\), a strict displayed improvement requires squared
length at most \(s(s-1)\). Intersect that bound with the organizer
Approx limit and the strict squared-norm comparison before spending
any search time.

The check covered 3,254 hall windows on 1,627 distinct organizer
inputs. Ten extra inputs in the local register have empty Approx
replacement bands. They occur at ranks 66, 72 and 80. Each of those
dimensions still has another checked input with a nonempty band.
A nonempty band identifies squared scores worth searching.
[Frozen counts](fixture-windows-summary.json) ·
[Per-input windows](fixture-windows.csv.gz) ·
[Replay driver](fixture_windows.py)

Run `python3 fixture_windows.py ARCHIVE_DIR OUTPUT_DIR` with the
captured organizer archives named by rank, for example `408.zip`.
The driver checks each original member against its archived hash and
reads the published scores from the hall database. The saved CSV uses
the hall database at registry revision `22c8facd`.

On rank 52, index 53, seed 5, a new stock-free width-45 tour recovered
the certified SVP minimum 3,154,590, improving the previously ready
3,205,022 from this input. The width-52 continuation and a band-aware
phase scan recovered 3,847,578 for Approx, below the listed 3,899,875.
The acquisition started from the original HNF with only the target
band. The respective selected chains took 3.103 and 3.260 CPU seconds.
The latter excludes the separate 0.085 CPU width-45 band scan, which
returned no candidate.
[SVP acquisition](53-5-99-100-refined-995-1000-0-b45-t5-n500000.json) ·
[Approx acquisition](53-5-native-b45-b52-band.json) ·
[Independent single-phase replay](53-5-band-singles-replay.json)

Rank 60, index 93, seed 23 had four completed pruned profiles that
excluded the tested witness. A fresh stock-free width-45/55 basis
and band-specific phase readout returned 4,418,579 in 3.077
selected-chain CPU seconds. It beats the listed Approx leader of
4,434,614. On that same frame the ordinary minimum-per-row readout
selected rotation \(X^{10}\) of the winning row, at 4,354,907 in the
SVP band. Rotation \(X^{15}\) of that row is the Approx result.
Checking all 5,580 single rotations against the requested band
replayed it. Keep a separate incumbent for each hall band.
[Signed acquisition and fixed-frame control](rank60-93-23-theory/README.md)

The same band-aware readout had a finite miss on the held-out rank-70
input at index 71, seed 4. Both the width-55 bank and its width-64
continuation contained zero words in the target squared interval
[5,029,204, 5,096,280] among 4,970 single phases and 24,695,930
signed pairs per bank. The shortest positive length squared in each
bank was 5,125,325. Width 64 replaced 68 of 70 row orbits and added
8.669 CPU seconds for conditioning and readout. Joining the two banks
priced all 46,619,168 previously untested signed pairs in 0.500 CPU
seconds, with the same finite minimum across the union. Adding one
nearest-plane head correction per projected candidate also missed.
An exact calculation in full lattice coordinates proved that the
three in-band rotations of the archived witness cannot be written
as a signed pair with any correction in the first 51 rows of the
width-64 frame. With 52 free rows, one of the three becomes reachable
by a signed pair and an integral correction. The pair passed the
frozen half-cap projection filter, yet its nearest-plane correction
returned squared length 12,313,909. The true correction differs in
41 of 52 integer coefficients. More visits to the same rounding
rule would still miss this candidate. The exact price identifies
where an integral head search can help.
[Width 55](rank70-71-4-band-transfer/verified.json) ·
[Width 64](rank70-71-4-band-transfer/verified64.json) ·
[Cross-bank replay](rank70-71-4-band-transfer/cross-verified.json) ·
[Orbit comparison](rank70-71-4-band-transfer/bank-overlap.json) ·
[Exact receipt for head width](rank70-71-4-band-transfer/witness-head-reach.json) ·
[Projection audit](rank70-71-4-band-transfer/witness-head52-projection.json) ·
[Nearest-plane replay](rank70-71-4-band-transfer/witness-head52-babai.json)

The exact fixed-suffix worker recovered that orientation at squared
length 5,090,573 after 5,874,320 visits and 0.330 CPU seconds.
This pilot supplied the archived witness's suffix. The separate
blind selector ranked new suffixes using only the two prepared
phase banks. It searched 60 suffixes, with 59 complete and one at
the 12-million-visit guard, in 14.680 CPU seconds including selection.
The guarded suffix finished empty at 13,011,354 visits after increasing
its limit. The exact worker can recover the word when given its
suffix. Finding an occupied suffix without that information remains
the limiting step on this input.
[Known-suffix replay](rank70-71-4-band-transfer/pilot-coset-20000000.json) ·
[Blind trial](rank70-71-4-band-transfer/blind-cosets-result.json) ·
[Guarded suffix retry](rank70-71-4-band-transfer/blind-cosets-guard-rerun.json) ·
[Replay driver](rank70-71-4-band-transfer/replay_fixed_suffix.py)

Two full-width continuations of the same width-64 frame used the
ordinary and centered cyclic metrics. Their independently checked
finite minima were 5,125,325 and 5,122,969, still above 5,096,280,
after 4,899 singleton and 23,995,302 signed-pair checks per metric.
[Full-width matched trial](rank70-71-4-band-transfer/broaden70-verified.json)

From this directory, the fixed-suffix replay is

```sh
cd rank70-71-4-band-transfer
c++ -std=c++17 -O3 -I ../../../../.. fixed-suffix.cpp -o /tmp/hooiwagen-fixed-suffix
python3 replay_fixed_suffix.py /tmp/hooiwagen-fixed-suffix --blind
```

The Python replay uses python-flint, the literal HNF and the saved
basis. It rechecks the selected suffixes and their tree outcomes.

At rank 78, index 79, seed 21, two new centered Hooiwagen frames
also missed the narrower Approx interval [5,642,069, 5,655,712].
The exact scans covered 6,162 singles and 37,964,082 signed pairs
per frame. The weaker-to-stronger continuation improved the finite
minimum from 6,131,518 to 6,052,113, still 7.01% above the cap.
It leaves the original band unresolved.
[Frozen recipe and independent replay](rank78-79-21-band-trial/verified.json)

## A controlled change of basis

At rank 384, index 485, seed zero, a width-30 run on the
286-coordinate prefix reached its 500,000-swap guard and then failed
with coefficient overflow. Applying the fraction-free Gram reduction
at \(\delta=3/4\) to the same parent cost 68.236 CPU seconds. With the
same width, reduction parameter, tour count and node allowance, the
next width-30 run also reached its swap guard and then completed all
five tours. Its signed row of squared norm 17,910,076,090,488 is an
exact member of the original ideal, above the organizer cutoff
154,172,951,052. The extra exact pass changed the initial frame and
restored a usable endpoint. The original failure has no measured
worker time.
[Independent signed and exact-basis receipt](rank384-485-0-cold-native/independent-b30-signed.json)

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

The unchanged published-basis control was also allowed 20 billion
visits. It stopped at its node guard after 938.61 worker CPU seconds
and 2,215.01 elapsed seconds, with only the zero coefficient leaf.
An 80-billion-visit repeat on the same prepared basis and squared
cutoff also stopped at its node guard and returned only zero. That
worker took 4,189.51 CPU seconds. The certified word remains inside
the radius of both searches.
This comparison isolates a practical change of search method while
the target HNF and squared cutoff stay fixed. The published control
starts on an already prepared frame. The measured 3.561-second
acquisition includes its own preparation.
[Measured trial records](../hooiwagen-closed-ball.csv)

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

On rank 54 the published basis admitted 670,664 five-coordinate
suffixes at the original fixed-point scale. Increasing the scale
from \(2^{15}\) to \(2^{20}\), with exact checks on the new lower form
and the arithmetic range, reduced this to 516,656. At the original
scale the conditioned basis admitted 1,974 such suffixes. The
change in basis had the larger demonstrated effect on these first
five search levels. The proof also prices the volume inflation as
\(\sqrt{\det G/\prod_i w_i}\) when the triangular form has common
leading scale. These counts measure projected prefixes.
[Precision-only and conditioning controls](audit_lower_form_precision.py) ·
[Published frame counts](lower-precision-54-published.json) ·
[Conditioned frame counts](lower-precision-54-conditioned.json)

## High-rank acquisition misses

At rank 312, width 42 reached 177,667,279,695 on the 234-coordinate
frame. The width-48 continuation brought the best basis row to
89,190,028,978 and its best rotation to 88,900,120,303, under the
101,984,363,473 Approx cutoff. The five recorded stages total
412.930 CPU seconds including preparation.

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

At rank 330, width 48 missed the cutoff by 1.79% in squared length
on the checked 260-coordinate frame. The first insertion during a
width-56 continuation qualified. It arrived after 0.141 worker CPU
seconds on the paid frame. The best retained intermediate word
reached 47,586,912,942, 12.16% below the terminal readout's
54,173,114,749. The selected full chain used 534.025 CPU seconds.
[Streamed preparation and signed trajectory](331-stream-prefix/README.md)

An earlier preparation at rank 408 hit a 900-second wall guard before
producing a frame. The exact adaptive lift later finished a verified
276-coordinate frame. Its width-48 endpoint was still roughly 58 times
the squared cutoff. That case separates the preparation problem from
the remaining search problem.

The 296-coordinate adaptive follow-up reached a checked frame.
Its next width-36 reducer exhausted 500,000 swaps before a native
coefficient overflow. A direct replay recovered that diagnostic.
This guard calls for a more stable frame or wider exact arithmetic
before assigning additional time at those parameters.
[Captured native diagnostic](rank408-overflow-audit.json)

The rank-300 leader test illustrates a tighter selection target. The
full-basis procedure returned 3,978,662,825 after 727.186 CPU seconds
on its winning chain. The organizer Approx cap was 94,214,381,729,
and the listed leader was 1,120,973,393. Validity in the Approx band
therefore left a 3.55-fold squared-length gap to the record. The
leader was already about 14.9 times the full-support volume ceiling.
A tenfold geometric margin is a way to choose a next experiment.
This fixture gives an observed miss despite having that margin.
[Signed occupied-slot control](rank300-leader-control.json)

On rank 128, conductor 256, seed 1, the paid width-72 Hooiwagen
frame gave 21,980,734. All three finite pair readouts with head
correction missed the same-input Approx leader of 13,336,302. A
width-84 observer then retained an exact signed row at 21,500,296
after 56.932 native CPU seconds. That row meets the organizer
Approx cutoff. The tighter leader interval remains unfilled.
[Exact signed row and pair-readout scope](rank128-paid-readouts.json)

In the held-out 316 and 324 chains, the initial phase scans consumed
25.542 and 30.703 CPU seconds after the exact frame checks. They
supplied no row operation to the next reducer. At 296, omitting the
parent phase outcomes on the same checked basis produced identical
refinement rows and signed outputs. The preparation-only path now
keeps verified raw rows and defers the phase scan to a targeted stage.
[Deferred readout check](deferred-readout-check.json)
