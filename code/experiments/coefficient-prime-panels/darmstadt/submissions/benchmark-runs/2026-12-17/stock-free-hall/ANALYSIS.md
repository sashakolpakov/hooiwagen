# What the stock-free hall campaign shows

## Frozen results

The 17 December comparison records 21 end-to-end Hooiwagen entries on 17
dimensions. Thirteen fill empty slots and eight improve posted leaders.
The eight leader gains are 0.21–5.78% in squared norm, equivalent to
0.10–2.93% in length. Five SVP and three Approx-SVP leaders are beaten.
The other three SVP and ten Approx-SVP results fill vacancies. The
registry uses the exact squared length, the cutoffs for the submitted
index and seed, and the frozen leader for the dimension and hall. An
SVP-hall qualifier need not be a certified minimum. [Strict campaign
ledger](../../../STRICT-CAMPAIGN.csv) · [Whole-list
coverage](../../../WHOLE-LIST.md)

The archived stock-free trials cover 43 fixtures in 19 of the 277
advertised or previously posted dimensions. They comprise 90 completed
phase scans and 53 bounded pruned searches, 17 with signed returns.
Repeated stages on a fixture are counted separately. Eight of 135
occupied slots have a verified replacement and 13 of 419 empty slots
have a verified fill. These counts describe a selected campaign and
cannot estimate a success rate on new fixtures. [Trial and eligibility
database](../../../entries.sqlite3)

## Where the quality came from

The initial Gram preparation and phase scan missed on every one of the
eight selected seed-zero fixtures at ranks 196–238. Further reduction
crossed the Approx cutoff on all eight. The full-basis outcomes at
ranks 196, 198 and 220 use 3.88–4.72% of their squared cutoffs. The five
prefix outcomes use 61.06–91.85%. Rank 220 is the same-input check with
both routes recorded. A 160-coordinate section returned 41,692,625,590
after 92.90 summed winning-stage CPU seconds. The full 220-coordinate
run returned 2,146,854,187 after 143.65, a 19.42-fold drop in squared
norm. That run also used stronger tours. These clocks include the
recorded preparations and searches along each winning path. Extra
branches and data acquisition are outside those path totals.
[Signed frames, settings and clocks](README.md#projected-tours)

The winning source rows at ranks 224, 226, 228 and 238 were already
below the Approx cutoff before rotation. The final phase choice
improved their squared lengths by 0%, 1.77%, 0.12% and 0.20%. The
remaining room for this single-row phase pass is small on those
frames. A solver comparison requires the same original input, a
budget including preparation and all searched branches, and the same
policy for retaining intermediate words. The public leaderboard proves
the score comparison. Its entries supply no such timing control.

## What the determinant proves

The organizer ideal is the kernel of evaluation modulo its prime
modulus \(P\). Restricting to any coordinate support containing the
constant coefficient still maps onto \(\mathbf F_P\), since that
coefficient has evaluation weight one. The rank-\(d\) lattice on the
support consequently has Euclidean covolume \(P\). In particular
zero-padding every member of such a section gives a member of the
original ideal. An integral square basis on that support with correct
membership and absolute determinant \(P\) spans the entire section.

Write \(\kappa_d\) for the volume of the Euclidean unit ball. Minkowski's
convex body theorem certifies a nonzero word of squared length at most
\(T\) if \(\kappa_d T^{d/2}>2^dP\). This can be evaluated with integers
by substituting \(157/50\) for \(\pi\) in the volume and squaring the
inequality. The bound is an existence test, including when the search
frame is poorly conditioned. In a fixed support, every unimodular
basis change leaves this bound identical.

| Fixture | Support dimension | Certified squared ceiling | Best after the first five-tour pass | Approx cutoff |
|---|---:|---:|---:|---:|
| 282 / 283 / 0 | 212 | 5,221,480,685 | 234,667,005,415 | 83,357,596,414 |
| 288 / 323 / 0 | 216 | 5,532,200,875 | 275,966,985,774 | 86,682,102,051 |
| 292 / 293 / 0 | 219 | 5,626,426,497 | 331,472,345,240 | 89,337,420,263 |

The calculation already certifies a word at the respective Approx
upper ceilings on 184, 187 and 190 coordinates. The larger supports were
chosen for search headroom. The observed misses on these larger
supports establish that more headroom alone is insufficient at this
budget. The bound concerns the upper ceiling. An Approx-hall candidate
must also exceed the SVP cutoff of its fixture.

At large \(d\), the squared volume scale is approximately
\(\frac{2d}{\pi e}P^{2/d}\). The dependence on \(P^{2/d}\) explains why
a section suitable for a vacancy can still be too small for a tight
leader target. For another use of determinant, price the first \(k\)
rows after each tour. Their squared covolume is
\(\det(B_kB_k^\mathsf{T})\). This determinant can change after a tour even
when the covolume of the entire support is fixed. The corresponding
packing scale measures the space available to an actual head search.
It still supplies an existence bound rather than a node count.

## Fixed-support continuations

Both branches on each of the three inputs start from the checked frame after the
first width-30 pass. A further width-30 pass missed the cutoff. The
width-42 pass also missed, and its width-48 continuation filled all three
vacancies. The winning rows on all three inputs were in the required band
before any final rotation.

| Rank | Another width-30 pass | Width 42 | Width 42 then 48 | Winning path CPU |
|---|---:|---:|---:|---:|
| 282 | 164,973,941,282 | 85,685,094,770 | 41,727,061,423 | 274.951 s |
| 288 | 190,534,379,669 | 102,398,318,590 | 43,063,206,018 | at least 303.745 s |
| 292 | 190,990,459,463 | 106,253,585,779 | 56,769,079,872 | 314.383 s |

The fixed-support comparison isolates a change of the basis and search
schedule from a change of lattice. The winning branches consume
20.393, 23.465 and 23.346 more recorded CPU seconds than their width-30
branches. The rank-288 total includes 202.012 CPU seconds of initial
HNF preparation before the old integer-width guard fired. The resumed
phase receipt accounts for subsequent work. CPU spent in the
interrupted phase scan was unmetered. The present reader preserves all
single rotations when a wide orbit requires safer integer arithmetic.
[Checked stage pointers and clock decomposition](adaptive-frontier.json)

A separate search on the width-42 frames paired phases from different
basis rows and tried nearest-plane corrections in the first 32
integral rows. On all three inputs it returned the same lengths already
found on those frames. The test supports spending the next increment
on new basis reductions for these inputs. Wider head readouts or
other donor banks remain open.

The three entries bring the checked snapshot to 24 slots, with 16
vacancy fills and eight leader replacements. The stock-free archive
now has 161 measured stages in 22 dimensions. [Current campaign
export](../../../STRICT-CAMPAIGN.csv)

## Follow-up tests

1. **Choose the support against the target.** Compare smaller and
   larger supports at a fixed budget on the same HNF. Use a full frame
   as one arm for tight leaders. Compare a vacancy by its organizer
   cutoff and a replacement by the pinned leader. Log every paid
   preparation and each early signed word that clears its target.
2. **Price the search coordinates.** Record prefix Gram determinants
   and suffix Gram–Schmidt lengths. A small certified head packing
   ceiling shows that short words exist in the head. A small suffix
   pivot can still cause many trial coefficients. Record actual tree
   costs alongside both predictions, including preparations that
   fail before a tree starts.
3. **Keep transient physical words.** Retain a signed word whenever
   a row insertion produces a new physical incumbent. Check rank,
   coefficients and norm against the original HNF. The existing
   projected worker exports the final basis, so this is a direct
   test of whether intermediate gains are being discarded.
4. **Measure the ideal-specific readout separately.** Keep the paid
   basis identical across arms. Report the best ordinary basis row,
   single-row phases, and phases from different rows with integral
   head correction. A lower grade from the latter arms then has a
   concrete attribution.

Use a predeclared sample across ranks, indices and seeds for claims
about general performance. Track completed trials, signed returns,
eligibility and lead changes separately. Import eligible witnesses
into the hall database and complete proofs into the separate
minimum database.
