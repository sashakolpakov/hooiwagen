# What the stock-free hall campaign shows

## Frozen results

The 17 December comparison records 21 end-to-end Hooiwagen entries on 17
dimensions. Thirteen fill empty slots and eight improve posted leaders.
The eight leader gains are 0.21–5.78% in squared norm, equivalent to
0.10–2.93% in length. Five SVP and three Approx-SVP leaders are beaten.
The other three SVP and ten Approx-SVP results fill vacancies. The
registry uses the exact squared length, the cutoffs for the submitted
index and seed, and the frozen leader for the dimension and hall.
Certified minima require a separate proof. [Strict campaign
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

The same wider continuation also qualified at rank 294, conductor
343. Its 221-coordinate frame returned 53,141,989,085 against a
90,415,920,619 cutoff. The rank-294 run retains the initial
432,843,721,902 and intermediate 133,691,590,545 grades. The rank-296,
306, 310, 312 and cached-preparation 316/324 repeats fill six further
vacancies. At rank 54, preserving partial results after a basis change
independently recovered an already certified minimum and improved the
posted leader. The held-out rank-330 continuation crossed its
cutoff after a near miss at width 48. The checked snapshot contains
44 slots, 33 vacancy fills and eleven leader replacements, including
band-specific phase readouts at ranks 52 and 60.
[Campaign export](../../../STRICT-CAMPAIGN.csv) ·
[Guard and continuation evidence](NO-RETURN.md)

Rank 328 qualified from an adaptively lifted 260-coordinate frame on
the literal conductor-664 input. At each truncation write the ordered
reduced rows as $UH$, with integral unimodular $U$. Re-evaluating
the same $U$ on the next HNF column keeps the rows an exact basis of
the lattice at that precision. The lift backs off the bit increment when the
native coefficient guard fires. The final determinant and every
original HNF coefficient were checked.

The width-30, width-42 and width-48 stages returned squared lengths
934,050,383,314, 269,422,651,742 and 77,240,909,209. The last is a raw
row under the 112,771,586,355 cutoff. The measured chain consumed
161.605 CPU seconds including a 39.637-second final phase scan, which
left the winning row unchanged. The raw qualifier was already
verified after 121.968 CPU seconds on that chain. Early phase scans
were deferred. [Five-stage acquisition and verification](rank328-664-0-prefix/verified.json)

Rank 332 also qualified on an unchanged coordinate prefix. Width 48
returned 178,904,447,281, 55% above its Approx cutoff. The width-56
observer retained its first qualifying physical row after 18.522
native CPU seconds on the paid frame and recorded 84,959,992,689
after 70.290 native CPU seconds. Independent replay rechecked the
signed original coordinates and the exact determinant.
[Verified width-56 continuation](rank332-501-0-observed/verified.json)

Rank 348 tested the raw-row stopping rule from a frozen vacancy plan.
The checked width-56 terminal frame had five qualifying rows, and
its first was also the shortest at 94,082,007,191. The cold chain ran
in 198.649 CPU seconds with no phase scan. Rank 352's width-56
frame missed at 138,689,503,545, and its single-phase scan returned
no hit. Retaining intermediate physical rows during width 60
produced a qualifying 91,162,723,313. The retained event occurred
after 51.221 native CPU seconds on the prepared frame.
[Rank 348 chain](rank348-349-0-cold-native/result.json) ·
[Rank 352 replay](rank352-353-0-observed/verified.json)

Rank 356 produced exactly one qualifying raw row in the six saved
frames, at the last width-56 stage. The selection took 195.309 CPU
seconds from the original HNF. On rank 358, the corresponding
width-56 frame missed. A width-60 continuation produced a first
qualifying row after 0.310 native CPU seconds and a better row
at 58.312 seconds. The complete selected chain took 256.569 CPU
seconds. The two observations quantify how much work can follow a
first qualifier on the same tour.
[Rank 356 exact readout](rank356-537-0-cold-native/verified.json) ·
[Rank 358 trace replay](rank358-359-0-observed/verified.json)

Rank 366 crossed the cutoff in the third width-60 tour. It needed
56.668 native CPU seconds on its paid 290-coordinate frame to return
134,070,574,170. The best saved row, 131,094,452,048, followed at
58.132 native CPU seconds. Early stopping has a smaller time
opportunity on this fixture than on rank 358.
[Rank 366 observed replay](rank366-367-0-observed/verified.json)

## Exact improvements to the pipeline

**Read the physical word at insertion time.** On fixed width-58
trajectories at ranks 204 and 212, the best retained intermediate word
was 12.07% and 9.68% shorter squared than the best final-basis phase
return. Both remained above their public leaders. An output stream
preserves this gain without changing the row operations.
[Same-trajectory signed results](adaptive-followup/README.md#physical-outputs-during-projected-tours)

**Extend a paid prefix before recomputing a larger basis.** Express
the head of each newly appended HNF row in the old basis, round its
coordinates exactly, and subtract the corresponding integer row
combination. A nearest-plane correction further reduces the small
head. The old block stays intact. The new rows have an identity block
on the appended coordinates, so the determinant keeps absolute
value $P$. The exact verifier checks every resulting row against the
original fixture.

The rank-342 extension from 252 to 280 coordinates took 12.21 CPU
seconds, and the rank-408 extension from 276 to 316 took 22.11 CPU
seconds. The respective wider tours reached 192,490,591,759 and
2,377,837,228,324. Both initial continuations exceeded their Approx
cutoffs. Rank 342 then qualified at 76,324,354,398 during width 62
on the same 280 coordinates. The winning row appeared at 54.278
native CPU seconds on the paid width-56 terminal frame. The rank-408
extension reached a valid 316-coordinate frame and completed width
56, whereas the earlier 296-coordinate branch encountered a
coefficient guard during width 36. The frames and parameters differ.
[Exact extension driver](extend_prefix.py) ·
[Paired replay and wider-search outcomes](prefix-extension-checked.json) ·
[Rank 342 signed receipt](361-0-b62-observed-d280.json)

Increasing rank 408 from 316 to 392 supported coordinates preserved
the paid block and its exact determinant. The completed wider search
improved the shortest terminal row from 3,131,639,781,196 to
1,008,501,277,243. Its best observed row was 932,651,818,196 and
used 75 of the 76 added coordinates. This score is still 5.35 times
the organizer cutoff. The simple scheduling estimate obtained by
carrying the old ratio of squared length to the Minkowski ceiling
predicted about 120 billion. The measured terminal squared length
shows why that ratio needs recalibration after extending support.
[Rank 408 independent replay](rank408-409-0-width392/verified-392.json)

The next extension completed all 408 coordinates, giving a basis of
the full original ideal. Three width-64 tours visited 1,606,462,872
projected nodes and made 76,640 physical observations. The best
observed word was 522,939,470,494 at 118.842 native CPU seconds,
3.001 times the Approx cutoff of 174,252,958,096. The shortest terminal
row was 675,216,675,910. The 392-to-408 extension and observed search
took 188.91 CPU seconds after the paid frame. Both returned words
have zero coefficients on the 16 appended coordinates. This run
shows improved search within the previous coordinate support after
extension and wider tours. Completion applies to the scheduled
tours, with heuristic pruning in each projected window.
[Exact full-rank extension](rank408-409-0-width392/verified-extension-full408.json) ·
[Independent physical and timing receipt](rank408-409-0-width392/verified-full408.json) ·
[Native plan](rank408-409-0-width392/full408-native-plan.json) ·
[Native trace](rank408-409-0-width392/full408-trace.log.gz)

Another three tours at width 72 on the width-64 terminal frame reduced
the best observed squared length to 361,836,681,602 in 207.89 additional
CPU seconds including wrapping. The best terminal row was
432,477,166,691. Scanning all single rotations of the saved improvements
and terminal rows lowered the best grade to 359,674,687,623, still 2.06
times the cutoff. The selected steps through width 72 took 985.36 CPU
seconds, with independent validation measured separately.
[Width-72 signed replay and clocks](rank408-409-0-width392/verified-width72.json) ·
[Native trace](rank408-409-0-width392/width72-trace.log.gz)

An integral half of two signed phases requires the phases to agree
modulo two. At rank 408, a prime-conductor binary word can be normalized
by choosing the even-weight representative of its complementary
pair. The archived width-56, width-64 and width-72 banks supplied 1,266
rows and checkpoints, giving 1,257 signed rotation orbits and 1,257
binary rotation orbits. All parity matches were duplicate lifts of the
same signed donor. The resulting halves were zero or already in a
retained orbit. A wider parity-join test on this input needs additional
donors or a correction that changes the parity class.
[Exact parity-join coverage and timing](rank408-409-0-width392/parity-join-408.json) ·
[Independent partition replay](rank408-409-0-width392/verified-parity-join-408.json)

**Retain both the best observed frame and the terminal frame.**
At rank 380, the two width-60 frames had starting squared grades
242,863,172,592 and 281,300,710,167, respectively. Under the same
three-tour width-68 schedule, they reached 194,696,394,913 and
178,626,225,583. Each arm took about 97 CPU seconds. The frame from
the latter observation then qualified at 141,492,654,430 in width
76. On rank 382 the preserved width-68 frame also gave a qualifying
width-76 return. The rank-380 comparison supports using both starting
frames when the acquisition budget permits it.
[Matched rank-380 receipts](rank380-573-0-observed/matched-restart.json) ·
[Signed qualification](rank380-573-0-observed/verified.json)

The rank-344 literal input qualified after increasing the support
from 260 to 272. The original width-56 terminal frame returned
130,651,738,699, 5.48% above the Approx cutoff. A complete phase
scan left that finite minimum unchanged. The larger exact frame and
four observed tours took 79.34 measured CPU seconds after the paid
frame. The first qualifier used only the old 260 coordinates, which
demonstrates that adding rows changed the search even before an added
coordinate appeared in a return. The best squared length
73,738,582,107 uses all 12 added coordinates. No runtime comparison
with a cold 272-row preparation was measured.
[Smaller frame and phase check](rank344-519-0-prefix/verified-phase.json) ·
[Exact extension and signed observations](rank344-519-0-prefix/verified-observed-272.json)

**Cache the first-coordinate Gram functional.** A raw HNF row
\(c_i e_0+e_i\) first enters when the earlier rows span coordinates below
\(i\). If \(D_{j-1}\) is the leading Gram determinant before row \(j\),
cache \(D_{j-1}\langle e_0,b_j^*\rangle\). The new row then needs one
multiplication per earlier column. Adjacent swaps update the cache by
the same exact formulas as a deferred Gram row. On rank 204 this
removes 1,394,204 exact divisions and adds 413,080. The ordered basis
and native diagnostics reproduced byte for byte. The recorded old
and new preparation clocks are 73.281 and 66.334 CPU seconds, with
different starting points, so these figures leave the matched time
improvement open. The new native worker took 65.454 CPU seconds.
[Recurrence, signed checks and replay](adaptive-followup/README.md#exact-first-coordinate-functional)

**Replace the orbit Gram matrix with a correlation.** In
\(\mathbf Z[X]/(X^n+1)\), multiplying by \(X\) permutes coordinates with
signs. If \(q=\|a\|^2\) and \(C_k=\langle a,X^k a\rangle\), the least
nonzero squared length of two signed phases is obtained from
\(2(q-|C_k|)\) for relative shifts \(k\) below \(n\). One exact
polynomial product of the coefficient array and its reversal gives
every \(C_k\), by subtracting the wrapped convolution contribution.
This retains the original signed phase and tie rule, with no dense
orbit Gram matrix.

For prime conductor \(p\), represent a word by a cyclic array of
length \(p\) modulo the all-ones relation. Subtract the omitted entry
\(t\) to recover physical coordinates. If the array has sum \(S\)
and sum of squares \(R\), the squared norm is \(R-2St+pt^2\).
For a signed pair, one cyclic correlation computes its \(R\) for each
relative phase, after which the formula scans the possible omitted
entries. This gives a quadratic scan with linear temporary storage.
The twice-prime case uses the sign change \(X\mapsto -X\). On the
checked 128-row, 212-row and 219-row frames the new reader reproduced
every word and recipe. Phase-only CPU fell from 1.533 to 0.009 s at rank
128, from 6.147 to 0.934 s at rank 282 and from 7.042 to 1.018 s at
rank 292. Construction of the three bases is outside these clocks.
[Exact readout](phase_forms.py) · [Frame comparison](phase-comparison.json) ·
[Comparison command](phase_comparison.py)

For conductor \(p^k\), put \(b=p^{k-1}\). Each of the \(b\) residue
classes modulo \(b\) carries an all-ones relation. A common phase
chooses a consecutive omitted block of length \(b\). For omitted
entry \(t\) in a class of sum \(S_j\), add \(pt^2-2S_jt\) to the raw
squared sum. A sliding sum over that block evaluates every common
phase in linear work per relative phase. On the rank-294 \(7^3\)
fixture, all 221 words and recipes agreed with the general reader.
Phase CPU fell from 8.023 to 5.130 seconds.
[Prime-power readout](prime_power_phase.py) ·
[Original-frame comparison](prime-power-frame-comparison.json)

**Size the next section for a measured quality margin.** For the two
original rank-512/1,024 seed-zero inputs, the elementary volume test
first certifies the Approx upper cutoff at 323/625 coordinates. The
width-48 words at 282, 288 and 292 were about 8–10 times their sections'
certified ceilings. Testing a volume ceiling of one tenth the entry
target gives support sizes 293, 363 and 699 at ranks 408, 512 and 1,024
on the pinned inputs. This is a prospective sizing rule. Its factor
comes from three moderate-rank fixtures, and the higher-rank
acquisition experiments remain open.

On six further original inputs at ranks 378–508, the sufficient
volume test first passes at even support sizes 242–322. The
verified native searches still needed substantially larger supports
to approach the Approx cutoff. If a supported existence bound is
within a numerical Approx cap \(U\ge4L\), where \(L\) is the SVP
limit, an SVP-sized word would also give an eligible multiple.
The acquisition problem remains finding the original short word.
[Integer ceilings and routing argument](current-high-support-ceilings.md)

**Compare projected metrics on the same support.** At rank 396
the ordinary width-64 arm returned the shorter rotated word
on the same exact 332-coordinate basis. At rank 378 the centered
width-72 arm led after three complete tours, then the ordinary arm
led when both partial fourth tours were included. Both comparisons
kept exact physical grading and original HNF checks. These
measurements put the stopping rule on the same footing as the
metric when comparing returned grades.
[Metric identity, clocks and holdout](ambient-centered-support/README.md)

The saved ordinary frame from that rank-378 time guard then
qualified in width 80. Its exact original member at squared norm
147,877,203,918 came from the same 350-coordinate sublattice.
Keeping a verified checkpoint made continued acquisition possible
after the projected schedule hit its wall budget.
[Guarded restart and signed replay](rank378-379-0-observed/verified.json)

## Attempts on occupied Approx-SVP slots

The six routes below began with their original organizer HNFs
and reached the indicated squared norms under Hooiwagen-only
preparation and search. Each exceeded the exact replacement cap,
including the strict displayed-score comparison. The timed chains
contain completed preparations and terminal phase readouts.
The bounds leave shorter vectors possible.

| Rank / index / seed | Best squared norm | Replacement cap | Selected CPU seconds |
|---|---:|---:|---:|
| 100 / 101 / 0 | 10,129,332 | 8,835,756 | 127.48 |
| 106 / 214 / 0 | 12,414,647 | 8,794,190 | 39.85 |
| 110 / 121 / 0 | 13,382,951 | 10,333,010 | 43.58 |
| 120 / 310 / 0 | 16,922,426 | 11,052,300 | 60.72 |
| 130 / 131 / 0 | 23,705,167 | 14,741,760 | 218.51 |
| 140 / 213 / 0 | 32,270,076 | 19,258,932 | 263.58 |

[All 36 checked stages and their clock scope](leader-repeat-100-140/verified.json)

At rank 84, conductor 129, the matched seed-zero and seed-one
readouts retained 115 signed donor directions each and priced
3,441,490 nonzero signed relative pairs in total. Exact reconstruction
returned best squared grades 6,506,614 and 6,503,496 in the organizer
Approx band. The strict displayed-score cap is 6,049,140. The
16- and 32-row head corrections on the recorded single phases
and the passing pair phases completed 92,622 prescribed proposals,
with both readout grades retained as the best observed.
[Seed-zero pair readout](../../../evidence/97a16dde617e034352775566c40838518294c185fbe9d39c9362179b92934c67.gz) ·
[Seed-one pair readout](../../../evidence/0c83556e58372141cd1f299a980ec22001603bd8aee1866982a13e8ac44f3eb4.gz) ·
[Head-correction scopes](../../../evidence/48fe9faa6ef1b67b124d7f6fb99368c7544561689e5a49356aa3db59b41b933b.gz) ·
[Seed-one head readout](../../../evidence/c0ccfb9e00222c6d01da6bde23433d00de1f2d3f6e9333ca9bd9ac8e53df5195.gz)

On rank 88, index 115, seed zero, a broader readout priced
1,869,313 nonzero signed relative labels from the 127 verified
native and terminal donors. The lower bound for every physical
phase was 6,800,133, above the strict Approx target of 6,398,370
and the organizer SVP cutoff of 6,251,091. The earlier pair
trial covers 12,304 of these relative labels. The additional
1,857,009 labels were settled by the same exact primitive
projection in a 4.81-CPU-second readout. This covers the
uncorrected pairs of the frozen donor bank.
[Rank-88 original-HNF pair audit](../../../evidence/9edb6ba6a3219ca8f940b1c2196c64f9bd8b7c00d943a2a6a967c935963ab616.gz)

At rank 92, index 188, the two signed residue channels priced
all 1,319,830 nonzero signed relative labels from 118 verified
donors. Every global phase of these pairs has squared norm at
least 10,912,983. Both target bands are below that floor. A
complete length-94 signed correlation agreed with each
channel calculation. The bounded readout took 2.93 CPU seconds.
[Rank-92 phase audit](../../../evidence/e88fed90a1445dcc8bc666cb1dedebe469d7e8f100b0f941610045a001122f65.gz)

At rank 190, width 78 returned 122,275,000 and width 90
reduced the best basis-row square to 114,756,530, below the
posted leader of 118,302,679. The final rotation lowered it
by a further 0.17% to 114,566,261. This run crossed the target
during basis conditioning, with a smaller gain from the exact
ideal-specific readout.
[Rank-190 acquisition trace](rank190-191-0-leader/independent-signed.json)

At ranks 232, 252, 260, 262, 268 and 272, the complete original-input basis
reached the respective Approx leader target during width 56. In each
case the target was enforced on both squared norm and displayed
score. At ranks 232 and 262 a second atomic physical checkpoint
improved on the first qualifying word before shutdown. Retaining
each strictly better physical basis row preserves this gain without
requiring the remainder of a tour. These six acquisitions establish
the result on their named inputs. Further widths and fixture choices
still require measured trials. [Rank 232](rank232-233-0-observed/independent-signed.json) ·
[Rank 252](rank252-301-0-observed/independent-signed.json) ·
[Rank 260](rank260-393-0-observed/independent-signed.json) ·
[Rank 262](rank262-263-0-observed/verified.json) ·
[Rank 268](rank268-269-0-observed/verified.json) ·
[Rank 272](rank272-289-0-observed/verified.json)

Rank 408 reached 204,497,737,303 at width 80, 17.36% above the
cutoff. Its resumed width-88 tour returned 166,077,318,759 on the
same full-rank lattice. Every coordinate of that word is nonzero.
Scanning the 409 exact cyclic phases of that one row reduced the
grade to 165,826,467,447. The independent scan of all 166,872
row-and-phase combinations in the chosen basis found the same word.
The width-88 acquisition crossed the cutoff before the phase scan.
The receipt reports the first observation separately from the full
worker and validation clocks.
[Rank-408 acquisition chain](rank408-409-0-observed/verified.json) ·
[All selected basis phases](rank408-409-0-observed/all-selected-basis-phase.json)

On rank 300, index 341, seed zero, a width-88 search on the paid
192-row frame improved the squared norm from 3,978,662,825 to
3,174,810,301, a 20.20% reduction. The same-input replacement cap
is 1,120,943,880. The best signed row appeared at window 39 of
tour four after 366.27 native CPU seconds. The four tours used
447.97 native CPU seconds in total and left a terminal grade of
3,366,660,511. The exact scan of 850 retained phase recipes left the
best intermediate grade unchanged. The prior source cost was 727.19
CPU seconds. [Signed readback and complete timing](../../../evidence/99064f883b1ea03d6a8436418f3025e84c802ff6f6edac393f41367e5c90f6c7.gz)

On rank 192, index 576, seed zero, the width-54, 74 and 90 stages
improved the verified squared norm from 742,293,754 to 400,813,545 and
then 293,059,590. The final phase is in the organizer's Approx band.
It exceeds the posted rank-192 Approx leader by a factor of 4.77.
The full chain from the organizer HNF used 1,401.36 CPU seconds.
[Original-input receipt](../../../evidence/a1338044dad3b9fcde99a9103abd73e369a4ff95dff96497b14a97ce0c34d819.gz)

On rank 184, index 470, seed zero, width 78 improved the paid
checkpoint to 82,829,333, a 17.85% smaller squared norm. The new
signed word is in the organizer Approx band and is 1.568 times
the listed Approx leader. Widths 90 and 100 reused the improved
checked frame and returned no shorter observed row. The three
stages used 1,391.17 CPU seconds after the paid preparation.
[Signed readback and three stage timings](../../../evidence/45ea77ea87d0bbfffbecc6e18106319545a604d04afa08137437e5e8448c7834.gz)

The same original input also admits a degree-four chart over
the fifth-root subfield. Common-shift rounding bounds its
remainder's relative norm by 25/64. An independent integer
replay checked the 734 Euclidean divisions, the full physical
determinant and all 184 original rows. The chart, exact carry
and four physical widths used 204.83 CPU seconds in total.
The shortest observed signed word had squared norm 184,741,342,
within the organizer's Approx cutoff and above the strict
leader target of 52,831,092. The earlier paid frame retains the
better word on this input.
[Acquisition and timings](../../../evidence/afb60053a7d9b77682cf938874ed8821b19fb0358ba91c3fd661d7fc46b8ca90.gz) · [Exact chart and phase audit](../../../evidence/d622217d25e4cccc269677447e4d89dd0b6630095e25a9e16ba57998e085e4cb.gz)

Two matched width-72 warm tours started from the retained
width-78 frame. The ordinary arm used 86.46 native CPU seconds.
The arm with half of the two CRT marginal components removed
used 84.58. Both retained squared norm 82,829,333.
[Ordinary readout](../../../evidence/8fa2216532a930be5e4f3c3ec51cacd7e56d5ce4f038caf1f62458dd97980ac1.gz) · [Mixed grid metric](../../../evidence/db41f0fd00330d97e34bf2d4a0dacc5b5f9fcb06b3ef80937d4249781631d356.gz)

A separate readout priced all phases of 364 retained donors and
kept 1,457 distinct short phases. It exhausted 2,121,392 signed
pair labels from that bank in 5.06 case CPU seconds. The shortest
pair had squared norm 109,094,348. The best single phase remained
82,829,333, and both were above the strict Approx target of 52,831,092.
[Paid-frame phase bank and pair results](../../../evidence/91537f2e295de814f9bb476fda2f54833ba96d8bbf6c8074e7f803261976865a.gz)

### Phase selection during a projected tour

At an odd prime-power conductor $m=p^a$, put $d=p^{a-1}$ and
append $d$ zeros to the physical row. In residue class $r$ modulo
$d$, the cyclotomic relation is the sum of its $p$ entries. Multiplication
by $X$ rotates the $m$-coordinate cycle. Each time the omitted block
moves, subtract its corresponding entry $b$ in every residue class.
The class contributes its original square sum plus $p b^2-2bS_r$,
where $S_r$ is its coefficient sum. The omission prices form a
length-$d$ sliding window on the cycle. Computing all $m$ grades uses
$O(m)$ integer operations per donor. For $2m$, conjugating by
$X\mapsto-X$ gives the same grades, with the signs restored in the
returned word. The centered lower bound $p Q-\sum_r S_r^2$ screens
the donor at $p$ times the squared cutoff, where $Q$ is the total
square sum. Each class contains an omitted zero in its initial cycle.
A coefficient of magnitude $c$ in that class forces squared grade
at least $c^2/2$ in every phase. Literal polynomial reduction checks
the native scores and signed words independently.

The checked controls covered 420 synthetic band decisions and 24 decisions
on rows from the original rank-506, conductor-529 frame. Each decision
matched literal reduction, with exact HNF readback on the organizer rows.
On rank 54, the matched conductor-81 and conductor-162 runs produced
byte-identical terminal frames at widths 30 and 36. The live observer
logged another 21 and 19 phase events, respectively. The two native
stage totals were 0.069 versus 0.082 CPU seconds at conductor 81 and
0.067 versus 0.080 at conductor 162. All four runs missed their
predeclared tighter hall targets.
[Independent phase checks](../../../evidence/dfc70eacee5b8b37ec234825d88446877b043ce1e474a1515fb5ec2208ca03d7.gz) ·
[Matched traces and checkpoints](../../../evidence/3fa0091c47159925107311a8a2b86dce877447c5e7dd55b64cd5adcc1decf6d3.gz)

At conductor $2^k p^a$ with $k\geq1$, the physical relation
alternates signs in blocks of size $d=2^{k-1}p^{a-1}$. Normalize
each block by its alternating sign and use the cycle of length
$pd$. A negacyclic wrap changes the sign uniformly within each
residue class after the shift. It preserves the entire sliding
grade table. Reconstructing a signed physical word restores both
the block sign and the wrap. Literal reduction agreed on all
690 synthetic band decisions and 48 decisions on the verified
rank-444 and rank-506 frames, including signed HNF membership.
[Expanded phase controls](../../../evidence/7b549ff11248684984cca6bfa1479e26a07a17436a625f62b005c5ee60bc1008.gz)

In the prime-power cycle, each original class has at most $p-1$
nonzero entries. Cauchy gives $S_r^2\leq(p-1)Q_r$, so its
centered grade is at least $Q_r/p$. Summing the classes shows
that every phase has squared grade at least $Q/p$ for initial
grade $Q$. At rank 498, index 499, the exact observer minima
across the three widths leave a uniform integer floor of
428,875,317,916 on the phases of all fully scored rows. The
rank's Approx cutoff is 260,043,105,220. Further phase readout
of these rows cannot find a qualifier.
[Stage traces and score check](../../../evidence/782f69529b918c27a86df060dea2504127da6795075b7b42e7039ab4133bed96.gz)

On the frozen rank-280 frame, the live observer screened 10,398
physical rows and priced just one row's phase grades. The qualifying
phase came from the same saved basis row as the independent offline
readout. It appeared at 11.62 native CPU seconds in window 162.
The original unrotated run hit at 13.76 native CPU seconds in
window 210. Both started from the same paid basis with the same
projected schedule. The comparison uses the worker clocks and the
observed stopping windows. The phase observer has a complete exact
decision for each observed row's rotations. The containing lattice
ball remains open.
[Matched input and replay](rank280-281-0-observed/live-phase/replay.py) ·
[Measured phase event](rank280-281-0-observed/live-phase/result.json)

### Choose a search span using exact Gram determinants

Let (G_k) be the Gram matrix of the first (k) rows of a saved
physical basis, and let (C) be the allowable squared norm. For
even (k), Blichfeldt's Hermite bound gives a nonzero vector below
(C) whenever

[
  C^k > (2/pi)^k ((k/2+1)!)^2 det G_k .
]

The checker uses a rational lower bound on (pi) and exact Gram
determinants. If a short vector has squared norm (q) at most the
SVP cutoff (S), multiplication by
(lfloorsqrt{S/q}
floor+1) puts its squared norm in
((S,4S]). This proves existence in the Approx band when (4S)
also fits the target, without changing the integer span.
[Blichfeldt bound in Silverman's lattice notes](https://www.ias.edu/sites/default/files/Silverman_PCMI_Note_DistributionVersion_220705.pdf#page=8)

The literal organizer HNF gives a way to choose coordinates before paying for
a reduction. On any coordinate set of size $k$ that contains coordinate zero,
the restricted HNF keeps its first diagonal entry $P$, with unit diagonal
entries elsewhere. Its Gram determinant is $P^2$ for every such set. The same
inequality therefore gives a support size independent of which coordinates
are retained. The sufficient size can be found by an integer binary search.
Writing $c$ for the ratio of the bound's left side to its right side at even
size $k$, the ratio at $k+2$ is $c,(pi C/(k+4))^2$. For the large
Approx-SVP cutoffs this factor stays above one throughout the search.

For the original rank-456, index-457 input, the first sufficient even
size is 282. For rank 990, index 991, it is 588. In each case four times
the SVP cutoff fits within the Approx-SVP cutoff, so the same calculation
guarantees an Approx-band vector in the selected coordinates. The remote
probes add 16 coordinates before running Hooiwagen. This gives an exact
existence check and a smaller space to condition. Recovering the actual
short vector remains the timed benchmark.

Pricing against one thirty-second of the organizer cutoff raises the first
sufficient even support from 282 to 336 at rank 456 and from 588 to 696 at
rank 990. This choice gives the search more room above the certified bound
at the cost of a larger frame. The support price can be fixed before running
either arm, so the comparison can measure whether the extra conditioning
cost pays for itself in signed output quality.

For the saved rank-396 width-86 frame, the first sufficient even
dimension was 114. The 128-row head selected for search had a
certified squared-norm upper bound of 115,617,294,869. A further
full-rank width-92 attempt stopped at its wall limit after
311.16 CPU seconds with its original incumbent. The 128-row
sequence was a separate continuation from the width-86 frame.
The head-determinant scan took 6.81 CPU seconds. The first
rectangular stage took 53.69 checked CPU seconds.
The next stage observed an eligible raw vector at 0.389 native
CPU seconds and the exact cyclic phase lowered its grade further.
The verifier reconstructs the two retained bases by unimodular
changes of coordinates inside the selected head. The signed
phase lies in the original ideal. [Gram certificates and replay](rank396-397-0-certified-head/replay.py)

On rank 320 at conductor 425, the same determinant test gave
6,835,861,107 as a sufficient squared bound on the selected
128-row head. Its projected width-64 run reached a qualifying
physical row after 18.71 worker CPU seconds. The head scan itself
cost 37.29 CPU seconds. The matched full-width continuation
qualified after 62.16 worker CPU seconds and returned the
shorter word after exact phase readout. The two runs share the
same paid basis. This repeat measures time to a qualifying
word and the eventual squared norm separately.
[Rectangular basis and native event](rank320-425-0-certified-head/independent-signed.json) ·
[Phase and full-frame comparison](rank320-425-0-certified-head/independent-phase.json)

The conductor-425 phase reader uses
(Phi_{425}(X)=Phi_{85}(X^5)). A shift (5j+s) routes
output residue class (u) from input class $((u-s)\bmod 5)$,
and applies the child shift (j+mathbf{1}_{u<s}). This
reconstructs the exact phase Gram matrix from fifteen child
products. On eight measured width-30 donors the implementation
recovered the same signed minima as the full-orbit reader
while using 0.123 versus 0.518 CPU seconds.
[Decimation code](rank320-425-0-certified-head/decimated-phase.py) ·
[Measured phase controls](rank320-425-0-certified-head/b30-decimation-controls.json)

For a sparse cyclotomic polynomial, the phase reader stores coefficients
in a circular buffer. Multiplication by $X$ advances the origin, clears
the old leading coefficient, and changes the sites with nonzero
recurrence coefficients. Updating $x$ to $x+d$ changes the squared norm
by $d(2x+d)$. This preserves the signed physical word and grade
at each phase.

At rank 88, index 184, the circular readout checked all 6,440 grades
in 0.039 CPU seconds against 0.092 for the dense recurrence. At rank
92, index 188, it reduced readout time on both seeds. Dense polynomials
were quicker with the existing recurrence. The runner uses circular
updates when at most half the recurrence coefficients are nonzero.
[Matched phase timings](phase-update-88-96.json)

A second audit priced both organizer bands on eight saved first-pass
fixtures and the rank-456 full control. Four existing Approx-SVP scores
improved by 0.027–1.042%. All four wins came from raw SVP-arm events
previously copied without rotating into the Approx-SVP band. Checking
one raw donor per stage reproduced all four gains in 0.223 CPU seconds
of phase work. Checking every retained event took 3.233 seconds. The
runner now prices both bands on that stage donor, even when it already
holds a qualifying raw row. Replaying the recorded tapes reproduced all
four signed words through each of the two band paths.
[Saved-event audit](../../../evidence/39a2c92f8fd746a1f672f174719cd5225e43106a89cb52eedfb6d444a0cb5be4.gz) ·
[Phase policy comparisons](../../../evidence/fd12aa59638e0a7e31455bd4f87ae7388ec312e7a7a02a2b8a6e9cb4f82d3331.gz) ·
[Signed source tapes](../../../evidence/ca15a7a8550e32129fb66cef271c627e6b85558277924d68a65382bdca8f1e7e.gz)

The rank-990, index-991 carry exposed a genuine storage limit. A recorded
size-reduction product fit in signed 128 bits, and its exact subtraction
required 129. The GMP row variant reached the next checked modulus bit,
9,140, with a peak intermediate magnitude of 171 bits. This isolates a
preparation cost and roundoff-sensitive row order on a 604-site section.
[Exact guard, checked frames and replay](rank990-991-0-precision.md)

## Follow-up tests

The rank-54 input at index 81, seed 65 already had a Hall witness
at 3,380,784. On its saved full-rank width-42 frame, the matched
continuous suffix-volume estimate was 531,197,871 visits. It guided
a single one-billion-visit cursor budget. The original ball closed after
531,207,283 visits and 28.89 native CPU seconds, certifying the same
squared minimum with exactly two opposite signed words. The exact
half-tree bound was 27,175,761,043 visits. The volume estimate guided
the resource decision and the completed exact traversal certified the
minimum. The proof belongs in the minimum database, with the existing
Hall witness retained.
[Exact original-HNF readback](../../../evidence/176cf1e8291e527aaaff6bffab53d73280fb7c0a47e7275d3546118da75d3904.gz)

The same minimum snapshot has 33 certified inputs at dimensions
offered or previously posted by the challenge. Nine of those
inputs have certified minima above their own integer SVP cutoff.
They rule out an SVP entry on the named fixtures. This archive
includes related conductor presentations and was selected for
available proofs.
[Certified original minima](../../../certified-minima.sqlite3)

The matched width-92 trials on rank 166, index 167, seed zero used the same
paid physical basis and changed only the projection metric. Both observed
the same signed word of squared length 58,706,550 at the first insertion.
The physical metric later reached 55,056,977. The centered arm kept its
first word as its best. Both finished four tours above the SVP cutoff
11,648,514. Their actual projected-visit counts were 1,474,245,494 and
1,487,514,308. The native clocks came from different hosts and builds.
This comparison measures signed output quality and visit counts.

At rank 100, index 125, seed zero, the physical and block-centered
arms shared the original preparation and the width-64 and width-72
schedules. Block centering reduced the final donor's centered grade.
Exact scoring over all 125 phases gave 11,394,868 for the physical arm
and 13,423,894 for the centered arm. Both exceed the strict SVP target
6,550,095. Native CPU was 151.41 and 149.72 seconds, respectively.
[Physical arm](../../../evidence/9250232674a217d453ff4e4c452329fdf677cf3feb8dc5a507ba64b9ec93f19b.gz) ·
[Centered arm](../../../evidence/c1e11455564eebcda7487bf8c7a3004cdc51a7107f2311a4c00913830f6dad7e.gz)

At rank 456, index 457, seed zero, the full-frame width-54 control returned
919,274,528,597,621 in 594.32 native CPU seconds. Interleaving its three
contiguous row groups at the same settings gave 2,086,168,529,000,959 in
717.84 seconds. Continuing the original order through completed width 66
and a bounded width-78 stage reduced the best signed grade to
26,741,849,275,647. The full continuation used 2,248.63 process CPU
seconds including its initial-frame readback. The organizer Approx-SVP
cutoff is 218,031,828,501.
[Original order and continuation](../../../evidence/dd7fcc6acd943d2c0c3e3bac63798e7ff237ddd7afea79ad027efa1dcf4f46d1.gz) ·
[Interleaved order](../../../evidence/6d2c8cd6eba55b3e5e224a3f37550e824fa464b656e336ff1c9e8fc260767db3.gz)

The first-pass preparation on 440/759/0 reached its signed-64 guard
before native search. The revised run used a 358-row section and signed
128-bit arithmetic, verified the frame at the original modulus, and
searched both halls. Exact phase scoring gave a best squared grade of
45,013,303,460,514. The strict Approx target was 45,054,519,860.
Both hall searches reached their wall limits during width 66.
[Original-frame and search receipt](../../../evidence/4793a78efe36c23d8ea2f7483c5d8d375c8de15aec073413fba093a645c9385c.gz)

At 504/635/0, widening the preparation arithmetic reached the original
5,040-bit modulus on a verified 370-coordinate section. The earlier
signed-64 run had stopped during preparation. The revised complete
width-54 arms and the wall-limited width-66 arms reached a best phase of
14,852,386,518,701,362 against the Approx cap 265,727,220,489.
Preparation consumed 278.99 CPU seconds and the full two-hall trial
used 1,499.84 process CPU seconds. Both halls remain open on this input.
[Original HNF search receipt](../../../evidence/1462c0623ab3bc81e129987afae9c231207df26f8913514ce674abc870dc84e9.gz)

The two rank-504 width-54 terminal frames were byte-identical. Their
first-112 Gram determinant fell by 1,025.153 bits from the incoming
frame. The corresponding certified Blichfeldt squared ceiling fell
569.34-fold to 6,859,675,189,323,569, still about 25,815 times the
Approx cutoff. The full 370-coordinate section meanwhile has a
certified squared ceiling of 7,193,629,358, within the Approx cutoff.
A 112-row head guarantee by the same determinant criterion would
require a further reduction of roughly 1,641.46 bits in the head Gram
determinant. On the rank-418 terminal 296-row frame, the first-112
ceiling already reached 175,411,195,036, or 95.88% of its cutoff.
[Original frame and determinant checks](../../../evidence/a49e45c69602d7d5157aec7939d6b966f9b7d022053c54014865b2b6f8f21326.gz) ·
[Exact geometry checker](../../../evidence/073dfecadb53b90dc501faf3a74efd5db38a3833508d6efae8e9c8a42b170fb1.gz)

An exact factorization of the rank-504 terminal frame priced all even
ordered prefixes. Rank 318 is the first even prefix whose ceiling is
within the Approx cutoff, at 136,375,911,058. Rank 320 is the first
even prefix with at least a factor-of-two margin, at 119,594,846,848.
The first 317 rows are supported on the literal 317-coordinate prefix
and have Gram determinant $P^2$. Pricing that odd-dimensional head
gives a squared ceiling of 145,722,460,117 using the half-integer gamma
formula. The last 53 rows have an identity block on the last 53
coordinates. The 336-row continuation starts on the unchanged
square determinant-$P$ prefix with certified ceiling 44,311,696,031.
[All-even prices](../../../evidence/f88eb6bf2f4e8870581332ee89a6e1e6905fb442ee80476ee7f28df373548f8d.gz) ·
[Odd head price](../../../evidence/2d2503cebd4c664bd98ad90d8a81bdb7971113a77e836855adedcb6ccf657921.gz) ·
[Literal support audit](../../../evidence/8156afd41460c586acfa8961e0c05910de71fc6210a2cc8565aff86be9cd01fe.gz) ·
[Continuation command](../../../evidence/aa062b832aa95395a7e5244d260436666f40857ccb541fd379095311970cb95f.gz)

The width-96 and width-112 continuation found a signed word at
264,586,735,916,643. That is a 56.13-fold improvement over the
earlier 14,852,386,518,701,362, with 1,200.12 additional process
CPU seconds and the prior preparation already paid. The best
donor came from window 230 of width 112. It uses coordinate 336,
and none of its 635 phases lies in a smaller literal prefix.
The signed grade remains 995.71 times the organizer cutoff even
though the exact 336-row ceiling is inside the cutoff. This run
quantifies the extraction gap on a certified board-bearing head.
[Signed run receipt](../../../evidence/51ce1fef9faffef86cb5dc00fa6484b928a0e187f1e04e6dfd568ecb6a8c26da.gz) ·
[Independent orbit and prefix check](../../../evidence/876e5babc0c1619b91a1ddf4e22f2ada20774575ac7c4d75412ae9a0922e3314.gz)

The rank-504 readout pads a donor to a $5\times127$ residue grid
and removes both sets of class means. The two averaging operators
commute, and their joint complement is the primitive Fourier
projection. Its squared norm is invariant under rotation and
lower-bounds every physical representative. Exact integer cyclic
correlation priced 892,773 nonzero signed relative pairs from the
37 recorded donors, including repeated donors at distinct phases.
Every phase of those pairs has squared norm at least
298,418,351,741,374. The readout took 1.506 CPU seconds.
[Exact pair scan and scope](../../../evidence/a8166f4f4b6a65dedab58eadfb15e7d3dae595857c9645408e7c292d0c164ef9.gz)

The matched rank-508 pilot adds 32 original directions to a paid
304-row frame. Both width-88 arms used exactly 400 million visits
and returned the same best signed squared grade of
38,080,526,707,760. The ascending visits in both arms used the same
167 window starts and reached only row 254 directly. Exact transforms
show that nine terminal rows in this prefix nevertheless use new
directions. The best word still comes from the old span. The
experiment measures indirect exposure under an ascending cap. A
spread-order follow-up makes a full tail window the second visit.
[Matched clock and signed grades](../../../evidence/fbabb25d723976f6448cbcc6d61639034cadab41c98b76aa222f2b2f0cbb4cd0.gz) ·
[Exact exposed-prefix audit](../../../evidence/46306ecab40ee376772cca76f52e8e0e334e75da02fc437f3400951a55644c43.gz)

The spread-order arms also completed 400 million visits each.
Both covered every physical row index in the first five windows.
The extended arm directly exposed 87 rows outside the old span
in its second window. Its best word uses 28 added directions,
and every signed phase is outside the old rank-304 span.
Its squared grade 43,062,424,073,730 is 9.64% above the spread
control's 39,277,934,745,911. The added directions affected the
returned word, and the earlier ascending grade remains the
shortest observed in the comparison.
[Matched signed spread results](../../../evidence/7a466c25f861144bc040473bafa5d6d4972c8c089a87213aa7bb02696d1e6555.gz)

Prime-conductor phase scoring now uses the redundant coefficient cycle
of length $p$. If the omitted coefficient is $x$, the physical squared
norm is $A-2Sx+px^2$, where $A$ and $S$ are the squared norm and sum of
the entire cycle. This prices every phase in $O(p)$ integer operations
before reconstructing signed improving words. At conductor $2p$ the
alternating coefficient signs give the same formula. The second half of
the phases repeats the scores with opposite signs. On 276 recorded
donors from five organizer inputs, both readers returned exactly the
same signed results and phase indices. Pricing used 0.239 CPU seconds
with the cycle formula and 6.031 with the prior reader. The measurements
exclude preparation, native search and tape parsing.
[Matched timing and source digests](../../../evidence/98204a28718669893c2c9bd31818581cfc72eeba8f61975350fff7f8929785ea.gz) ·
[Exact replay](../../../evidence/4068ffd96eb119b024ff524ccf8cdca7ad14ed2043c3d787f08111031d12abb5.gz)

Repricing all 4,022 recorded donors from 67 original inputs improved the
retained score on 30 inputs. The preferred Approx-SVP entries at rank
288 and rank 292 fell to 14,331,397,256 and 18,162,845,882. Repricing only
the best physical row from each of the 356 stages, while still admitting
every unrotated event, reproduced both queue improvements. The full set
improved three additional same-input scores over that cheaper pass.
[Full-tape comparison](../../../evidence/3483dc24621130f481d6ac989ce8927c724b0c03a298e69159eecbe796b4355b.gz) ·
[Per-stage comparison](../../../evidence/580792437eda77ca4302405271b1cdf8ed0ba13cbf0bdb2434ce22224db03223.gz)

On rank 418, index 419, seed zero, the checked extension from 192 to 224
rows gave a Blichfeldt squared bound of 18,854,199,314. The bounded
width-96 Hooiwagen search improved the best verified phase from
267,674,083,827 to 259,124,591,151, above the organizer cutoff
182,949,107,659. The native wall limit stopped tour four after three
closed tours. The Ubuntu arm used 897.57 process CPU seconds, with
1,543.12 CPU seconds of prior conditioning reported separately.
[Timing and scope](../../../evidence/9b16f57494995d5644c7f50492b5648bc84715564e44da24a7cca3838a443f5d.gz) ·
[Independent signed and frame checks](../../../evidence/0a13499211e0b24302cd96d7347006d9d6db8b1e137ee2de87a6638d5eecb5c9.gz)

The same rank-418 frame also permits a complete two-row phase test.
For the prime conductor $p=419$, pad a combined row to length $p$.
If its raw squared norm and coefficient sum are $A$ and $S$, omitting
coordinate $x$ at an arbitrary common phase produces the exact physical
grade $A-2Sx+px^2$. Completing the square bounds every such grade
below by $A-S^2/p$. Exact cyclic convolution prices $A$ for each signed
relative rotation of two distinct rows. On the retained 224-row frame,
all 20,929,888 signed offsets exceeded 259,124,591,150 under this lower
bound. The test cost 8.80 CPU seconds including original-HNF checks.
The single-row phase still attains 259,124,591,151. New basis directions
or combinations of more than two of these rows remain available for search.
[Exact phase-pair receipt](../../../evidence/afb932ab21a023c23ec02ae664b28ce9d0b4fd928e42a34a6145e5ebbf52b35e.gz) ·
[Replay source](../../../evidence/75fce5d860ebf7b3e18486418b0bbfcb19d4e4177884bf8b0054b417f3187a92.gz)

The subsequent rank-418 width-104 run appended 16 original HNF rows.
The exact determinant price of the 240-row head gives a squared bound
of 11,695,673,749. All three scheduled tours completed and found a signed
word of squared length 241,111,230,414. This is a 6.95% reduction from
the earlier 224-row result. The run took 535.75 process CPU seconds,
with 2,440.69 CPU seconds of prior project conditioning paid separately.
The signed result remains above the Approx cutoff of 182,949,107,659.
[Timing and verified source](../../../evidence/2086e1c3a254d201a818a95921602501551b6caeb8242c42a52fc3837aa59549.gz)

The two width-104 snapshots contributed 480 distinct rows up to sign.
The centered lower bound excluded a strict improvement for all
96,336,480 signed two-row relative offsets. Full phase testing of triples
from the 64 lowest centered rows also exhausted its screened list. For
three centered vectors of sum $w$, the three squared pair lengths sum
to $\|w\|^2+\|a\|^2+\|b\|^2+\|c\|^2$. The triple test keeps any
pair under one third of the corresponding radius bound for each set of
row norms. Of 35 retained pair presentations, none had a third offset
that passed the centered cutoff. The test uses three distinct rows of
that 64-row bank.
[Two-row receipt](../../../evidence/e17ce0341b182dcb4dad1f83dd526510c31502d58f9787351f21d134a0a3f9f5.gz) ·
[Three-row receipt](../../../evidence/e7d314a34b700b3f336ddcf6c9b4aee22b110e31b5bed282bdd2757ffa35115d.gz)

Two finite head-correction tests used this rank-418 bank. The first
priced 331,776 rounded pairs and 12,288 integer perturbations. It tied
the incumbent, with four ties obtained by canceling one donor against
the first head row. The second test required positive projected gain
over either individual donor and used 26 matched pairs. Their best
plain grade was 382,628,235,462, and the best corrected grade was
406,916,106,361. The original HNF and exact scores were replayed.

For projected donor tails $a,b$, a signed sum improves on the better
individual tail only if
$2|\langle a,b\rangle|>\max(\|a\|^2,\|b\|^2)$.
Thus the absolute cosine must exceed $1/2$ and the lengths must be within
a factor of two. This condition helps explain the small prescreened set.
[Initial head test](../../../evidence/6da54203609adfa9eda80c9ad02fc2605ae838017b82d433c3fb7d8fb3e23a82.gz) ·
[Matched nontrivial-pair test](../../../evidence/de7b4159753cfdc2a98ffd6e29a436a8a051eb83146c6a3e075774ac90f073e8.gz)

The next rank-418 run appended 32 original HNF directions to the
240-row frame. At width 112, four tours completed 1,084 windows
and 1,946,073,088 visits. The final tour produced a signed vector at
squared length 210,400,580,473, down 12.74% from 241,111,230,414.
The new word is 15.00% above the Approx cutoff. It uses 30 of the 32
appended directions in the exact lift. Each of its 419 phases raises
the rank of the old frame modulo $2^{31}-1$, so the entire orbit lies
outside the earlier rational span. The native worker used 939.81 CPU
seconds, with 945.32 process CPU seconds including this run's wrapper.
The earlier conditioning of the input frame is charged separately.
[Signed grade and replay](../../../evidence/dd92921dca29e3f0144e01b0343baf8325628caef9b0ae46a33bfadbd6b81483.gz) ·
[Phase and span proof](../../../evidence/080095164ad5271c988e286781dfc9ac4ae7d28b3d237e4cafbc06b38ec468dd.gz)

Widening again to 296 rows completed four tours and 2,150,242,325
visits in 1,036.01 native CPU seconds. A signed intermediate word at
198,870,134,614 needed 21 of the 24 added directions. Every phase
of that word lies outside the incoming 272-row span. The best final
signed grade, 186,438,751,206, comes from a native donor in the
incoming span. It is 11.39% below the prior best and 1.91% above the
organizer cutoff. The first 272 rows of the returned frame span a
different section. Their base-two log Gram determinant fell from
7,332.947 to 7,280.794, and the first 112 rows fell from 3,775.051 to
3,747.415. Both the support change and the ordered-frame change matter
when interpreting the shorter signed output.
[Independent signed replay](../../../evidence/c92bfbda04af66ca66a243c7a4bd3a12654183825d8aaafebeb7e2c8ed829fd1.gz) ·
[Exact support and Gram checks](../../../evidence/982e6ded8d2df251fd3a6d7a3493c747513d2539df98735e3eb7adb58b3e679a.gz)

Three new signed donors were also tested against the retained 272-row
bank. For each anchor $a$ and bank row $b$, the search allowed every
relative phase and every nonzero integer multiple of $b$. On the
centered coefficient cycle, $|m|\|b\|-\|a\|>\sqrt{B}$ excludes all
relative phases through the physical cutoff $B$. At most multiples
of magnitude two survived that bound. Exact correlations priced
693,026 signed offsets, leaving 1,257 physical phase grades and no
qualifier. Separately, 33,939 rounded head-correction proposals on the
same three anchors left the best grade unchanged. Those proposals used
heads of 32, 64 and 96 rows and exact integer readout.
[Complete anchored multiple search](../../../evidence/1032721fadbde58c6b45dec01d08ac6ec44af655b4a415c99d366a7d5ee5cbd3.gz) ·
[Head-correction receipt](../../../evidence/018c1debba851174e541f66f5e7fe84c0c616a02af365a141ff7f97f269bf748.gz)

The 312-row continuation stopped at the first qualifying phase of the
same original rank-418 input. The verified squared norm 165,120,493,206
is 9.75% below the organizer Approx cutoff of 182,949,107,659. It
appeared at window 105 of the first tour, at 113.759 native CPU seconds.
The final counter records 106 windows and 233,200,316 visits. The new
preflight took 10.850 CPU seconds, the current worker took 117.595 CPU
seconds including compilation and its own verification, and prior
recorded source work took 4,964.525 CPU seconds. The native donor lies
in the rank-296 source section. At the winning snapshot, the first-296
log Gram determinant fell from 7,630.764 to 7,615.743, and the first-112
value fell from 3,747.415 to 3,742.767. The first-112 certified squared
ceiling fell from 175,411,195,036 to 170,436,663,414. The actual native
donor came from zero-based row 191 and qualified after one phase. The
hall entry is a verified organizer-band acquisition.
[Signed qualification and replay](../../../evidence/1f35f722b59d49b73d9f542769668b7d5acd94ea87f4af914c6c6708346c1ba5.gz) ·
[Support and Gram evidence](../../../evidence/f9666cf4bb98f60cc5176c89b6d3758facfada37eb7064e14d37a4455200fcad.gz) ·
[Exact first-112 ceiling](../../../evidence/b66bcef6751eb289ed3cea744622348c0fdb8fc4f222d8747eddddb076c99e3a.gz)

The 18 December 04:03 UTC registry snapshot separates measured
preparation and search from the earlier input range check. Signed
returns in this table include research words above a leader or
outside its qualifying band.

| Rank range | Stages | Original inputs | Stages with signed returns | Preparation guards | Ready SVP | Ready Approx |
|---|---:|---:|---:|---:|---:|---:|
| 52–83 | 829 | 613 | 748 | 0 | 10 | 12 |
| 84–149 | 161 | 95 | 150 | 0 | 0 | 0 |
| 150–259 | 131 | 58 | 124 | 0 | 0 | 12 |
| 260–399 | 292 | 70 | 292 | 0 | 0 | 33 |
| 400–599 | 108 | 58 | 73 | 25 | 0 | 2 |
| 600–1,024 | 103 | 72 | 5 | 76 | 0 | 0 |

Rank 166 is the smallest listed or offered SVP dimension with a
vacancy and no ready submission. At ranks 600 and above, 76 of the
103 recorded stages reached a preparation limit. At ranks 84–149,
150 stages produced signed returns and the ready count is zero.
The two ranges need different experiments.

Increasing the search limit only affects stages that finish
preparation. A high fixture that hits an arithmetic guard merits
checking the limiting row operation on its saved frame. A completed
full-precision frame deserves a separate test of extraction against
its exact support geometry. For the lower-rank gaps, test the
untried public inputs before extending the budget on fixtures with
completed searches.
[Frozen hall database](https://github.com/sashakolpakov/hooiwagen/blob/ac17f52dcf0ff1763e9ab1a5533652b696b34acd/code/experiments/coefficient-prime-panels/darmstadt/submissions/entries.sqlite3)

The checked wide observer had a narrower physical-norm recorder
than its row coefficients. Its counter advanced before applying the
32-bit magnitude and 64-bit squared-norm limits. On the original
rank-618 and rank-620 starting frames, all 446 rows in each frame
exceeded at least one recording limit. A separate diagnostic stream
used checked unsigned 128-bit arithmetic with a GMP fallback to
record nine and ten exact decreasing grades. Its shortest original
input rows had squared norms 198,518,205,527,386,155,908,491 and
396,272,182,835,987,506,890,402. This audit visited only the frozen
input rows. All original row memberships and the paid basis
determinants were checked. The wider stream is separate from the
existing hall-band qualifiers and search stops.
[Original frame replay and arithmetic controls](../../../evidence/edf3b1b870118f0053676c44ed6ed3e1c8e5a45b3e8357cc43a3cb1fc96f5123.gz)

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
   coefficients and norm against the original HNF. Keep the terminal
   frame and the best intermediate frame as distinct restart inputs.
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

### Full-precision Gaussian preparation

For the dyadic input 256 / 512 / 0, (i=X^{128}) acts on each pair
of coefficient tracks. The Gaussian gcd of (P) and (i-r^{128})
gives a divisor of norm (P), where (r) is the original organizer
root modulo (P). An exact Gaussian triangular basis uses this
divisor and the centered Gaussian representatives of the remaining
syndromes. The two real coordinates of its leading entry need at
most 1,280 bits, compared with the 2,560-bit rational prime.

Hooiwagen carried integral Gaussian row changes as the coefficient
precision increased. Independent integer replay verified the induced
256-row basis in the original HNF, its determinant (P), and the
lifted transform determinant one. Preparation from the Gaussian
triangle took 51.40 CPU seconds on one Ubuntu worker. The shortest
prepared row had squared norm 91,564,974,669, above the organizer
Approx cutoff 68,689,108,089.
[Preparation and verification receipts](../../../evidence/0cf89079a548e62723572cb2cd2aa7bbd4f76cf2077de5099f0804ca7503dd36.gz)

In a separate readout, two projected tours each at widths 56 and 72
completed on this Gaussian-prepared frame. Width 88 reached the wall
guard. The best verified squared norm was 3,963,083,103, an 11.37%
decrease from 4,471,444,883 in the direct cold Hooiwagen run on the
same original input. The respective named CPU costs to those words
were 681.89 and 680.76 seconds. The readouts used the same physical
metric, ascending window order and per-window allowance. Their wall
guards cut off different widths. Both words meet the organizer Approx
bound, and both exceed the smaller rank-256 replacement cutoff
284,512,556. The signed readback covers all 63 callbacks on the
Gaussian-prepared arm.
[Readout comparison and exact signed verification](../../../evidence/4c13a903631d99cf345e5782effb8c2cef720b323bb9c001bd4591660ef4464b.gz)

The paired formulation also gives exact squared existence ceilings
of 66,266,500,325 at 72 real rows and 261,069,493 at 208 real rows.
They fall within the organizer Approx and strict replacement caps,
respectively. A forced Gaussian unit followed by one scalar cost
excludes the strict replacement cap in the smaller head. Finite
tree slices at the two respective caps returned zero signed words.
[Paired head existence and exclusion checks](../../../evidence/5fe6b26dd294d7031b701d6d87f567399cb6eb061dba27eecf7eecfdfb07346e.gz) ·
[Rank-72 head exclusion at the rank-256 replacement cap](../../../evidence/0059a3bc70305f0b3bb2602ae0093e9e24422b5869e043204a21e461513d0f92.gz)

In a separate search, projected windows of Gaussian coefficients
used a unit entry to insert each proposal along with its imaginary
companion. Exact Hermitian pair reductions and further projected
windows continued from those results. Both initial supports acquired
the same signed word, of squared norm 70,617,598,411, in their common
first window by 0.60 CPU seconds after preparation. The six measured
stages took 23.50 CPU seconds in total. Independent replay verified
all 185 row changes and all six original determinants. The retained
word exceeds the organizer Approx cap.
[Six-arm exact replay](../../../evidence/ab20a40f2e0afa29b3764a2dd339b86de0a94b739fc6879b7c704b5e04dbe2d8.gz)

On the original 512 / 1,024 / 0 input, the Gaussian carry reached
all 2,560 coefficient bits in 1,115.43 CPU seconds. Independent
arithmetic verified 512 original HNF rows, 256 literal imaginary
companions and determinant (P). The first 300 and 304 paired
real rows have certified squared existence ceilings 257,461,816,027
and 215,138,135,202. These are below the organizer Approx cutoff
274,772,303,847 and the strict replacement cutoff 227,078,458,256,
respectively. A bounded paired search from the full frame made 71
exactly replayed insertions and lowered the shortest recorded grade
from 4,410,308,328,943,530 to 4,263,698,671,294,758 in a separate
40.77 CPU seconds. The retained word remains above both search targets.
[Cold carry](../../../evidence/04cb938529a89025aaeaa9fb35ac47cc3d22f2521c6a8abd1d12cbf288371d1c.gz) ·
[Exact paired prefix ceilings](../../../evidence/7bbd48fcf2460885cda9e9a3aba40db8d92ac6d921a8f0c574018bbb19dff54b.gz) ·
[Paired search and signed replay](../../../evidence/87199260239cd41d781779940495e638110c427b06e7861874181022167edcb6.gz)

The full rank-512 ordinary physical readout on this Gaussian-prepared
basis reached squared norm 297,309,435,849,517 in a 899.93-CPU-second
search. The earlier cold Hooiwagen run on the same organizer input
at support 380 reached 1,153,852,910,209,875. The total paid times
were 2,016.33 and 1,201.61 CPU seconds. These runs used different
supports and observer revisions. Every signed rotation of the new
word uses a coordinate beyond the earlier support. Independent
verification checked all 80 emitted callbacks across the two runs.
The 74.23% squared reduction leaves both results above the organizer
cutoff and the strict replacement cutoff.
[Signed words, support audit and measured clocks](../../../evidence/790beb3cf1d29b2fd1b524f1affc61e7754663f463a512a07e37d26b29961f1c.gz)

Two width-112 projected tours on the same prepared basis restricted
to its first 152 Gaussian pairs reached 353,973,509,651,507 in a
198.58-CPU-second run. The best word was transient and used all
304 source directions. Exact readback verified all 34 signed
callbacks and the terminal determinant relative to the paired frame.
The worker logged 335,849,267 calls, including 1,392 rejected at
the per-window guard. The attained word is above the cutoff despite
the certified existence bound in the same span.
[Signed transient, determinant and node accounting](../../../evidence/7de2e38932e8a64411459123ca21f2f6cfe6fecad9b480ddbc58e6e229160163.gz)

On the non-dyadic 632 / 1,268 / 0 input, the literal relation
\((1+X^2)\Phi_{1268}=1+X^{634}\) makes \(X^{317}\) an imaginary
unit. The physical coordinates \((j,j+317)\), for \(0\le j<227\),
give an isometric 454-row Gaussian section. Its original-HNF
congruence has a Gaussian divisor of norm \(P\). Exact readback
verified all 454 triangular rows and the 3,160-bit Gaussian
column. Blichfeldt pricing gives a squared existence ceiling of
13,276,355,028 against the organizer Approx cutoff 418,156,529,364.
This uses the same support dimension as the scheduled contiguous
benchmark case, with a different physical support. The ceiling
is a certificate for the section.
[Original archive member, Gaussian chart and exact pricing](../../../evidence/70c66d31a3c0dfb64f42664a29c1839a3a8f202c39dece514ebd5021483ce7b1.gz)

The rank-632 carry exposed all 3,160 bits in 981.72 CPU seconds.
Exact determinant and original membership checks passed on the
454-row carry and on the retained readout basis. The shortest checked
phase went from 346,730,969,449,705,209 after carry to
15,109,294,263,895,279 after a width-112 projected readout. The
readout used 420.27 native CPU seconds before its wall guard in the
first tour. Its best phase has all 632 coefficients nonzero and comes
from a signed donor in the 454-row section. The result remains about
36,100 times the organizer Approx cutoff. The gap between the exact
section ceiling and the observed grade therefore persists at full
carry precision.
[Carry and original HNF receipt](../../../evidence/12b11b376f22d2319a121ebe2dff0300ab328eabb5ec86f02879a6cbd52d8c02.gz) · [All signed readout callbacks and timings](../../../evidence/2592cad6a525d934436da0234b9febfbc566f839d3fd38e5d4d9bea92d2e9863.gz)

### Quartic triangular charts on the dyadic inputs

For \(z=X^{n/4}\), working over \(\mathbf Z[z]/(z^4+1)\) gives
an exact rank-\(n/4\) triangular chart. The four coefficient blocks
are disjoint physical coordinates. The squared magnitudes of a
rounding error at the two complex embeddings are \(S\pm\sqrt2 T\),
where \(S=a^2+b^2+c^2+d^2\) and \(T=ab+bc+cd-ad\). Rounding
each coefficient gives \(S\le1\) and field norm \(S^2-2T^2<1\).
At equality in the first inequality, all sixteen half-tie patterns
give field norm \(1/2\). Euclidean division therefore gives the
residue-kernel generator of norm \(P\), and the triangular expansion
passes exact determinant and original membership checks.

Five checked original charts at ranks 256, 512 and 1,024 have
coefficient widths 640, 1,280 and 2,560 bits, respectively, half the
Gaussian widths on those inputs. The signed raw frames, carry-address
checks and certified support volumes measure the arithmetic setup.
[Determinant and residue audit at rank 256](../../../evidence/caafdc23592c41aa3b004ced6ff4398ff01153dd4dfa095af8ddcc0ebbf6b3e1.gz)

On 256 / 512 / 0 a 24-bit carry reached a full verified basis
in 7.74 CPU seconds at squared norm 4,180,874,804,583. Requiring
complete native reduction between reveals of up to 12 bits reached
922,594,408,599 in 14.15 CPU seconds. Gaussian cleanup took another
6.17 CPU seconds and reached 106,809,325,763. The direct Gaussian
carry used 51.40 CPU seconds and reached 91,564,974,669. Chart
construction is measured separately. The 7.74-second clock is from
the successful replay after two partial serialization failures.
[Quartic and Gaussian preparation receipts](../../../evidence/a0f94fa5d66cf9f106d61000fbfd8a11c0afc1ccaedfcabb8f0b69b021605cb0.gz) · [Gaussian cleanup](../../../evidence/3497f2f9a8867096c4e04e0ea327c51a0194a718d1e16ea1154281b4cad55ab0.gz)

The matched width-56 readouts used 90.37 and 90.38 CPU seconds.
They reached 13,593,836,036 from the quartic-to-Gaussian frame and
9,893,280,501 from the direct Gaussian frame. Letting the quartic
arm finish both tours in 111.80 CPU seconds kept the same grade.
Carry, cleanup and readout cost 132.12 and 141.78 CPU seconds for
these longer-quartic and direct-Gaussian comparisons. Both grades
meet the organizer Approx cutoff and exceed the strict target.
[Matched quartic readout](../../../evidence/d30af34ab1092877cde0b921eb9ca2b29695d54e27f64446519b681d67b5fed1.gz) · [Matched Gaussian readout](../../../evidence/14bcbbbf8e2ca68ea9b215d6c5095d44f80fd186bb8033e51cee59f6a8a044ee.gz) · [Complete two-tour replay](../../../evidence/83ee503ce31de2167d81075bfd37ce9a81d642257613986a44b177d38c3539fa.gz)

On 512 / 1,024 / 0 the full quartic carry took 285.03 CPU seconds
and reached 163,196,179,927,467,247. A further 146.47 CPU seconds
of Gaussian cleanup retained a full verified basis at its wall guard
and reached 12,574,287,018,502,369. The earlier direct Gaussian carry
took 1,115.43 CPU seconds and reached 4,410,308,328,943,530. At
these checkpoints the quartic chain used less CPU and gave a longer
vector.
[Rank-512 full quartic frame](../../../evidence/7230d469f399429ee872a5091dc56c826eac03800edcd03c2e1f00ca1cf4f0da.gz) · [Rank-512 Gaussian cleanup](../../../evidence/7971e130201579032ebed4139dc34c32ed6d0252dcc64210fb08c74687773c63.gz)

The full rank-512 quartic chain then reached 1,192,532,196,947,872
in a width-48 physical search that used 486.38 CPU seconds including
the exact readback. The best signed event arrived at 428.41 native
CPU seconds. The three measured stages total 917.88 CPU seconds.
The longer direct Gaussian chain above attained a shorter vector on
the same original input. Each reported grade still exceeds the hall
cutoff.
[Full-rank projected readout and literal signed witness](../../../evidence/dcdeac1b1a63789ef4846ed80cff28f778dfcf19c6c84f797a37272bf1d33b50.gz)

Exact postpricing by powers of \(1+z-z^3\) shortened five of 64
quartic generator blocks at rank 256 and two of 128 at rank 512.
The inverse unit proves each block substitution preserves its lattice.
All five priced incumbent words and the 46 saved rank-512 callback
words already minimized squared length along their unit powers.
[Unit-power proof and exact block replay](../../../evidence/1de3d687a64f2b2c3f84055586ca75d416c9b453673e35262ccb885021e43cea.gz)

The held-out original 512 / 1,024 / 1 reached a complete quartic
frame in 247.35 CPU seconds. Its shortest observed row was
43,405,716,152,459,668,117. Gaussian cleanup retained the full
organizer determinant and lowered that squared grade to
102,097,808,954,523,356 in 147.71 more CPU seconds. The grade is
still above the Approx cutoff.
[Held-out quartic frame](../../../evidence/f455ad82287ad2504d2aa609ffb0da92e175b4863523b233483a9bebb0ce6d18.gz) · [Held-out Gaussian cleanup](../../../evidence/ded18c9ff2f0bf4fbe22dcf37e6c32775456fcfceea58aabf1e760bc57b41b09.gz)

On 1,024 / 2,048 / 0, a 692-coordinate quartic section has a
determinant-based existence ceiling of 67,513,573,605 for squared
length. The first carry reached its wall guard after 1,221.76
charged CPU seconds. Its 1,761-bit checkpoint was independently
reconstructed and the change of basis has exact determinant one.
The full precision is 2,560 bits. This run produced no signed word.
[Supported-section checkpoint and timing](../../../evidence/834fa3672ce9f713014ae10f3b07a5bcfaf85867d23eabd16d2d9a3151324346.gz)

The continuation accepted 315 further bits in 643.93 CPU seconds.
The exact determinant-one checkpoint is now at 2,076 bits. At
2,077 bits the final three workers rejected a proposed
four-coefficient row change at the signed 58-bit bound. They
preserved the checked checkpoint and returned no signed word.
[Independent continuation replay and timing](../../../evidence/4f735ff7603ad60f0793dbb4521b7cbcf97b61720c71a0c3b64deb7e4779a0b8.gz)

Replacing the four-coefficient integer row storage with GMP
replayed the blocked trial at 2,077 bits. The first recovered
shear had a coefficient of −307,276,630,783,891,068, beyond the
earlier magnitude bound of 288,230,376,151,711,744. Exact replay
checked the literal rows and the determinant-one change. From the
migrated checkpoint a separate 1,244.07 CPU-second continuation
accepted 2,382 bits before the wall guard. Floating-quotient
refreshes occurred within this continuation, which ended at positive shift.
[Exact GMP shear and migration](../../../evidence/bbc559cc4680226ea1529884c9c39cca8ed6efb70bdb42ad540527e88da0a75d.gz) · [Independent 2,382-bit receipt](../../../evidence/ebef890b0303c4bb7e18f7d944f5fa1055e66e5c60be111427a3b10d54ada4b9.gz)

The next carry completed all 2,560 bits in 585.99 CPU seconds.
The independent replay checked all 692 signed original-HNF rows and
the section determinant. The shortest retained squared norm was
3,782,267,576,836,292,604,213,406,047. A width-48 spread trial on this
frame reached its wall limit in 600.04 case CPU seconds and returned
no signed word. The native stage accounted for 573.20 CPU seconds.
[Complete section and exact lift](../../../evidence/297fbc8c43d05008f79f3c8b6e32854b755c13ba6131b8f7a6bfa3ed4c65814a.gz) · [Physical trial](../../../evidence/026f6d2a8781df6875863bfffe0771f69e2e357a38f620875681a43c23eea203.gz)

On the full 1,024-coordinate frame, the exact 1,278-bit checkpoint
cost 1,658.70 CPU seconds. Its first continuation advanced to
1,773 bits in 1,899.77 additional CPU seconds. Independent
verification proved the full transform had determinant one and
checked the lift of all 1,024 organizer rows. Both runs stopped
with positive shift and no signed Hall word.
[First full-frame checkpoint](../../../evidence/5f88f21858e27f00cc45867163975e5a10bcc050053e070eaad1957c4c4719a6.gz) · [Full-frame continuation and exact lift](../../../evidence/f23939ebb662538835dcee1dd8758b72796acee37eb835f3f7139e0fe8c41aa5.gz)

Three further arms began at the same 1,974-bit checkpoint and
exhausted four slices at the 1,975-bit reveal. Their total CPU
clocks were 102.18, 102.86 and 222.01 seconds. The longer
double-precision arm spent 146.34 CPU seconds and retained all 12
exact partial transforms. Independent integral factors verified each
transform. The last accepted checkpoint stayed at 1,974 bits. One
row concentrated the coefficient growth after the fifth slice.
The final two slices stopped at the numerical quotient range guard.
[Double-precision arm](../../../evidence/fd31ce634559b4a1485fccef541fe44ebda3f899537b0bf6e6abf64bd8007007.gz) · [Looser reduction](../../../evidence/270bc8d8a607fbe3144b9e2e60230e1ce8044b4a5d8549b490f88baca9d44a44.gz) · [Arb-initialized comparison](../../../evidence/7f5d112ed88efec3a290dd35f311d90629f3317b56e374faea70a7b5ee213ecc.gz) · [Twelve retained slices](../../../evidence/9f88a647542abeb0b5ebf912b9015d2dceb28bb0e6becaef3d1ea7f5d1c09352.gz)

An isolated two-embedding size reduction of the outlier row used
512-bit Arb projections and an exact integer quotient as wide as
96 bits. It took 4.39 CPU seconds. The independent replay checked
all 88 integral shears and all unchanged rows. Its squared length
on the rounded chart fell by a factor of \(6.835\times10^{38}\).
On the unrounded original input that row still has a 1,248-bit
squared length. The accepted precision remains 1,974 bits.
[Wide quotient and exact row replay](../../../evidence/ffbbd0941e353bab8366264c7c625115339db71aa360e69a3be3409d79d278eb.gz)

The repaired frame passed row 88 in the native rerun. All eight
attempts then hit a finite oversized quotient on row 89, first
against column 67 and then against column 86. The last five
transforms changed only rows 87 through 89. Independent integral
factorizations checked each transition. The run took 235.10 CPU
seconds, including 20.99 CPU seconds in the measured slices that
cover chart formation, native work and exact updates. The accepted
checkpoint did not advance.
[Instrumented rerun and exact transitions](../../../evidence/6459abe23dde78f14e1326c65dfede5c8029f95c5b76fff74b0545b569e9a859.gz)

An interval implementation at producer-declared 1,024-bit
precision could not certify a positive projected pivot. A matched
range of 19 rows then used midpoint projections to propose changes
and exact squared grades to accept them. All 19 rows shortened on
the rounded chart. Exact replay checked 1,859 shears, determinant
one and all 1,024 unrounded original rows. The repair used 11.62
worker CPU seconds. The accepted organizer checkpoint remains at
1,974 bits.
[Positive-pivot guard](../../../evidence/f1135ed3fb8b3c323eabb7ce0b28fb59959aa91df13d47dc561d2b89f266a982.gz) · [Exact midpoint repair](../../../evidence/3e027c8076b49d25c5369b940b00470db0bd9b076a7de8a87e6550aea0dcc195.gz)

The following native run authenticated the two unchanged checkpoint
files against their independent proof. It took 53.39 CPU seconds,
including 48.63 seconds in the eight measured slices and 4.76 seconds
elsewhere in the case. After reaching a prefix of 120 generators, the
native loop hit finite oversized quotients in zero-based rows 119 and
107. The independent adjacent-transform checks passed. No signed
word or further accepted precision was obtained.
[Authenticated restart and exact checks](../../../evidence/4e112113ddf62568346c829061861b426cbd801bb4791d4496dadb1208652a74.gz)

A full-width pass used the same midpoint proposals and exact grade
test. It improved 160 of the 255 examined rounded rows in 107.03
worker CPU seconds. The two new outlier rows both fell to 78-bit
squared lengths on that chart. Exact replay checked all 18,692
retained shears, the full determinant, and the unrounded original
HNF rows. The shortest unrounded row still has a 1,243-bit squared
length. This pass left the accepted checkpoint at 1,974 bits.
[Full-width exact replay](../../../evidence/c775676bc044b0316b9c300ebc2392c8ae9addabb6acc583de9a2b439f4f8599.gz)

With that full-width repair and its pinned proof, the next native
comparison completed the previously blocked 1,975-bit reveal in two
stages and 24.39 case CPU seconds. Exact replay checked the two
adjacent determinant-one factors and all 1,024 unrounded original
HNF rows. The new accepted checkpoint has positive shift. No
physical Hall word was returned.
[Completed reveal and original-basis proof](../../../evidence/7c8b41a350fb0310d9972aaca91fa50c4b942bc53169f9883584cfc6bd506284.gz)

The following carry reached 1,976 accepted bits in one stage of
10,836 steps. The case took 81.19 CPU seconds, including 79.21
seconds for the descriptor, native work and exact update. The
independent check computed the determinant of the full
1,024-dimensional adjacent transform and verified every unrounded
original HNF row. This is a positive-shift checkpoint.
[1,976-bit checkpoint and exact determinant](../../../evidence/bfda2955bea26c9acc5c1257d0367b64c56960193f922b079c3eabd442bc89cf.gz)

At the following 1,977-bit stage, a separate comparison verified
the identical saved change matrix in 5.71 CPU seconds by replaying
committed integer operations. The full determinant calculation on
the same matrix took 75.18 CPU seconds. The checker verified all
262,144 coefficients and determinant one. Two failure controls
rejected an altered coefficient and an incomplete operation log.
[Reproducible comparison and exact checker](quartic-operation-check/README.md)

The adaptive continuation from 1,976 visible bits reached 2,047
in eleven completed slices. The case took 630.76 CPU seconds. An
independent terminal calculation checked determinant one in full
dimension and all 1,024 unrounded original HNF rows. The archived
intermediate diagnostics record completion, and the terminal proof
authenticates the retained transform. The shortest true row still
had a 1,102-bit squared norm.
[Measured continuation](../../../evidence/bd9f78bcc039c25ef7db7ba048277a0719be3385500f738ebe784ada40a260bb.gz) · [Independent terminal check](../../../evidence/d4fa251cd5a6e045e93137b9be19cb6ea52b51bcfc4cc8dcad1e03de83eaaff5.gz)

With operation replay inside the carry, the run from 2,047 visible
bits reached the entire 2,560-bit input in 535.03 case CPU seconds.
It checked 99 stages, including 67 completed stages. The independent
replay rebuilt each input descriptor, applied 7,482,538 exact shears
and 157,578 swaps, and matched 25,952,256 matrix coefficients. A
separate full integer determinant and all 1,024 original row checks
certified the final basis. The shortest recorded signed word has
squared norm 3,014,712,517,046,888,849,921,186,791 against the
organizer Approx cutoff of 1,098,602,858,018.
[Full basis](../../../evidence/681db2344f05550b1aeb863bf4de81a2b261f3f96656dbe23a4589179b04d5f2.gz) · [Timing](../../../evidence/d4e6c4e00152cac1dfb273b351bb5196bc4a96a70e9156a6b41ac0ae751c4674.gz) · [Independent replay](../../../evidence/6d664a3fdd56517cf9fd40ad01aeed6c8ab6d1c989302d69a6d95474a7f78e04.gz)

Width 36 on the first 96 quartic packets produced a 384-row
frame after 388.12 native CPU seconds. An arbitrary-integer
readback checked all rows and found squared norm
6,926,240,622,812,896,231,914,852. This is 435.26 times smaller
than the best carried row. The width-48 attempt reached the case
wall limit. Exact quartic units reduced the sum of squared row
norms by 2.36 percent and left the minimum unchanged. The best of
131,072 exactly graded rotated-pair recipes was longer than the
carried minimum.
[Physical readback](../../../evidence/54685b2deb92ae9fbb69857808f7370917c7742189f33d56f2bd42fb37655125.gz) · [Quartic units](../../../evidence/aacef4cf8f0934a65f6bebc3c4f0c797625195f927a12e84067290e2b17af6f1.gz) · [Rotated pairs](../../../evidence/42cc3826342c33a5e52edc1af2980dae47f02596f5acb4845f945b5a72420774.gz)

Resuming the 384-row frame completed widths 48 and 60 in
468.74 case CPU seconds. Width 60 lowered the squared norm to
543,557,526,051,097,412,468,461. A modular solve proposed each
row-change matrix for widths 36, 48 and 60. Exact multiplication
matched all 1,024 columns and each determinant was one. The
three frames therefore generate the same original packet lattice.
[Timing and signed readback](../../../evidence/7ba43aeec07c93aaee28ede426780a01a362d170748c2dd1e50466556d1337d3.gz) · [Exact row changes](../../../evidence/c89236b34f59e6097909425486d48bf70e4bfb1347f17f15b24618e67dbdc380.gz) · [Width-60 basis](../../../evidence/ee7e9dfd7141aeb6c163a89956a47f2f0d76536c3532eda6bffa0fa932425903.gz)

Widths 66 and 78 completed in 350.19 case CPU seconds. A wider
integer grade observer returned 25 independently checked signed
callbacks. The best squared norm was 183,400,327,650,689,896,464,995.
An exact determinant-one row change reproduced its saved frame.
[Signed readback](../../../evidence/d3b652c8ee6172572e431cf66b1d49b66b9262ac79d55bb3e587c802f94a0400.gz) · [Integral row change](../../../evidence/d5778aa9789257b130c8e0cb924585e44b75c94baef1ae204437ef1d18f2226a.gz)

Exact Gram determinants and rational Blichfeldt bounds give a
squared existence ceiling of 95,320,234,893 for the first 170
quartic packets, a 680-dimensional original section. The
624-dimensional bound is 14,107,856,639,624. The 752-dimensional
bound is 14,252,344,019. The known signed return still exceeds
the Approx cutoff.
[Rank 624](../../../evidence/aba129cfd3624d5e7c06e4803867cb1e5ff1869d56ce8a6bd9bbf73dc8d3e521.gz) · [Rank 680](../../../evidence/53a58baa73f414fc699c5ca0dba84ce4f9b489b6c13801796285835c8485ac71.gz) · [Rank 752](../../../evidence/a4a856994e00f3891e2aced027d9b6f3401e072eca2daa80d179509eab253415.gz)

### Rank-84 seed selection and retained basis

The exact organizer determinants of 32 consecutive seeds on index
129 leave 19 nonempty bands for a strict Approx replacement. A frozen
schedule tested six of the widest and six median bands. Both finished
the same four-width search. The widest group's best squared grade was
6,692,063 and the median group's best was 6,453,892, against the
replacement cutoff 6,049,140. The determinant rules out the 13 empty
bands. Both tested cohorts missed the target.

The original width-78 continuation on seed 133 used a terminal
width-66 frame whose shortest row had squared norm 7,291,246.
The recorded width-66 frame contained the shorter 6,453,892 word.
Starting from that exact frame, two width-84 tours visited 31,846,216
nodes in 22.78 CPU seconds and retained the word through the terminal
basis. The scheduled search returned no qualifier. The two frames
were checked against the original HNF and had determinant (P).
[Selector replay and retained-frame trial](../../../evidence/65b866fcd35828c395d61606cc13696c5785463f4309270c04f548cd085bf825.gz)

On this same retained rank-84 basis, an exact coefficient embedding
into the (3\times43) grid gives a rotation-invariant squared form by
subtracting both marginal means and adding the grand mean. Two
physical readouts used the projected form and a mixture that retained
one quarter of the squared discarded component. Each ran two
width-84 tours with the same node allowance as the ordinary retained
run. They took 26.58 and 22.59 CPU seconds, respectively. Both
retained squared norm 6,453,892 across verified original terminal
bases. The tested forms gave the same hall outcome on this fixture.
[Exact physical replay of both ordering metrics](../../../evidence/249a4288632c51dad9f6e6779cf7e75471c6b422156a3c34117a5b7cfed8b172.gz)

An exact reversed-dual lift on the same 84 / 129 / 133 source
lowered the continuous strict-Approx search proxy from about
4.01×10¹⁸ to 4.99×10¹⁷. The two width-84 tours on the resulting
primal basis took 27.22 CPU seconds and visited 34,260,469
projected nodes. Their best original signed phase had squared norm
7,262,866. The previously retained 6,453,892 word still gives the
better physical grade. Search geometry and attained quality went
in different directions on this replay.
[Exact primal lifts and two measured stages](../../../evidence/e7744109f77b3d4531d93df31c4c357f6cd64560d52ca9528c309e884a9c4f7a.gz)

The seed-133 pair readout checked 303,408 relative labels and
exactly repriced 110 surviving pairs across all 129 phases. The
16- and 32-row integral correction arms also tested screened
pairs from both the retained and reversed-dual frames. The 44.72
worker CPU seconds reproduced the existing 6,453,892 word.
An analogous all-phase correction on rank 88, index 115, seed zero
used 16.10 worker CPU seconds and retained the existing 7,474,554
word. Two distinct verified research words exceed that grade.
[Rank-84 exact pair and head readout](../../../evidence/8a4e03a1fd32f68095c3c12a46ad2617565710660d516d7f251117ed2422198f.gz) · [Rank-88 all-phase continuation](../../../evidence/10d886d8079cf925e82e8f3600ebcd5441b12a034c21a5659be88408bd8eed4e.gz)

The Gaussian chart also transfers to conductors with a literal
imaginary shift in the power basis. On 84 / 172 / 1, the shift is
43. Its 82-row paired section leaves physical coordinates 41 and
42 zero before rotation. The carry reached 420 bits in 0.50 CPU
seconds and gave a signed row of squared norm 32,039,728. The
width-76 real readout lowered this to 12,227,352 in 22.84 CPU
seconds and 33,230,879 visits. It meets the organizer Approx cap
and exceeds the strict replacement target. The independently
acquired full-frame ordinary benchmark on this input gave
6,691,949 in 72.61 CPU seconds with a different width schedule.
[Paired carry and signed width-76 readout](../../../evidence/b119aab5511cf033b2a31984f1f80740e77470f2561400b2ff9d5c5ea09ea646.gz)

Eight fresh 84-dimensional inputs at indices 147, 258 and 294
completed their stock-free schedules. At 84 / 147 / 1 the best
physical phase had squared norm 6,208,800 in 66.84 CPU seconds from
the organizer HNF. It is 2.64% above the strict target. A width-84
continuation from the checked width-78 frame took 37.02 further CPU
seconds and reproduced the same word.
[Cold trial and signed phase checks](../../../evidence/1ec4642c391b69bdc61890dca199c67d998ffe03957310bb68b5d617cd00da7c.gz) · [Warm continuation](../../../evidence/9f39f17feda63e91d19c8af54b01c2ff56fb0731b78d1de91b2fe93ef9a67102.gz)

For a conductor divisible by 7, represent \(\mathbf Z[\zeta_7]\)
as integer seven-tuples modulo the all-ones tuple. Scanning common
rounding shifts gives a centered squared error at most \(3/4\).
The average of the three squared complex magnitudes is then at most
\(7/8\), so Euclidean division strictly decreases the field norm.
At index 147 this gives 14 relative rows and a 156-bit column on the
same original 84-dimensional input. Carry reached a full verified
basis in 8.86 CPU seconds. The subsequent physical scan took
76.33 CPU seconds on the frozen four-width schedule and reached
7,163,269 after exact phase checks. On
the downloaded 672 / 791 / 0 input, the raw chart has 112 relative
rows and a 1,161-bit column. All 672 literal HNF expansions and the
full determinant passed in 42.70 CPU seconds. This last measurement
covers arithmetic setup.
[Rank-84 degree-six carry](../../../evidence/14d58310237d191dcee51e9b9af94892aa59361ad64cb1f174108eec9c93c569.gz) · [Exact physical phases](../../../evidence/9b4fd624732f96da99cbdf2791a5affc329aeccd987adbc3de35c0ce4bbcc88b.gz) · [Rank-672 residue chart](../../../evidence/7d13d86ab2b0aff44adae51bd3bf5d0a124926714ed1e7a239a123dc3da1afdd.gz)

The native degree-six worker produced the same complete rank-84
basis, byte for byte, in 1.01 CPU seconds for the carry. The
Python carry took 8.86 CPU seconds. Chart setup and native
compilation are measured separately. A different pair correction
ran on the stronger 6,208,800 frame for 46.25 CPU seconds. All
17 exact signed recipes it retained belong to the existing orbit.
[Native carry and exact determinant](../../../evidence/4a55a8de5eb28675cb7cd1fabb60247fb402d029f0746ed86b673c56d7f6445f.gz) · [Pair correction](../../../evidence/9a38dabb53fe23d452ffc12d7307434a921a913f120bed8725d10dd8d4d45a3a.gz)

On 84 / 147 / 1 a separate readout fixed the incumbent coefficient
to one, left 56 free integral directions and chose 16 physical phases.
Every 3-million-node start stopped at its guard. Repeating each
specified fiber with a larger allowance closed all 16 through squared
norm 6,049,140. The 333,337,527 charged calls include the initial
guarded prefixes and the restarts. This readout used 19.26 CPU seconds
after paid preparation. The certificates cover the named
coefficient-one fibers.
[Guarded starts](../../../evidence/e458c9c2dbc166e3fe89ba345301892d6f8a632b3eb950d48fb3c16503fb23dd.gz) · [First closure](../../../evidence/f829acdad940a754d93a5695330f4aba18104c4d3a8c09f18c0cb1fe0c37ce09.gz) · [Remaining closures](../../../evidence/6f28e7b2b0af8472aa8ec20ea0ddba9249f6f664d613ce8c5fd0453daebc863c.gz)

With 64 free directions, all 16 of the same phases reached
the 250-million-node allowance in 173.21 case CPU seconds.
A dual Gram permutation increased the last free squared pivot
by 11.55 percent on phase zero and reached the same allowance.
Fixing one of the eight added coefficients to either sign of one
and the other seven to zero gave 32 neighboring fibers on phases
zero and one. Their complete search used 152,759,112 visits and
17.88 CPU seconds. All 32 were empty at the specified cutoff.
[64 free directions](../../../evidence/1e6a573d4a55459d95ea4dbc9e9e83685eaa84c72ff5ac560c47864a5af8cf5e.gz) · [Dual permutation](../../../evidence/8b67db54dbb5cc3dc42dea03570364967e7fc55eb5d333000f3019ab6b99ad27.gz) · [32 closed fibers](../../../evidence/6cbfd4549be243be49515f1c28c9f4d3e118079928ba9174ea89e8dfd14971d6.gz)

Eight fresh index-147 seeds were selected by the fixed
strict-band width rule. Each completed the degree-six carry from
its original HNF and the four-width physical schedule. All 222
signed callbacks were checked and repriced through the full
phase period. The best squared norm was 6,605,522 on seed 72,
above the strict Approx target of 6,049,140. The eight runs
returned no Hall replacement.
[Best seed receipt](../../../evidence/2c04a64391d676a1e3c0d4e241afbc73bb15d01b105494e056aaf9451796be39.gz)

On the original rank-672 input the same native worker reached an
exact 776-bit checkpoint in 1,099.12 CPU seconds, with 97 accepted
precision steps. The independent replay recovered the determinant-one
transform and checked the literal lift of all 672 original rows.
Full precision is 1,161 bits. The clock ends at the preparation
guard with zero signed Hall words.
[Rank-672 stopped carry](../../../evidence/3a181efc7da1775bbb3d48a26d91c0353637d432400d552048bbd4aa793c701d.gz)

Two continuations took 1,093.17 and 353.91 more CPU seconds,
moving the checkpoint to 1,106 bits and then full precision.
An independent determinant calculation and literal HNF read
verified all 672 terminal rows. The shortest basis row in that
frame has squared norm 4,499,475,099,219,028,458. The width-48
physical run and exact phase checks lowered it to
86,275,192,347,290,527 in 559.99 case CPU seconds. The complete
all-callback readback priced 22,148 phases and confirmed that
score. It is above the organizer Approx cutoff of 473,021,280,325.
[Intermediate carry](../../../evidence/4c40e273a265da19e35ec2a718b7321d94bdfca7a64014ec8ecdebf0f1aaacf8.gz) · [Completed determinant and basis row](../../../evidence/4dafc7456865b22ee39923e90d1aa81d72f1f6468d57c6f3d4646660c11a74f6.gz) · [Physical run and exact phase receipts](../../../evidence/9554a66a3f123ea6fff8fb30dd737b04fb0256053ce589fd8d73096ebbeca897.gz)

Restricting the degree-six chart to 80 of its 112 relative
directions gives a 480-dimensional section. If \(E\) is the
original embedding matrix for the chosen directions, its
Euclidean squared covolume is \(P^2\det(EE^{\mathsf T})\).
The triangular ideal chart contributes the factor \(P\) to
covolume and the rectangular embedding contributes the square
root of its Gram determinant. The exact bound for this section
is 16,113,782,580, about 29 times below the organizer cutoff.
The 21 tested Gram determinants took 21.50 CPU seconds.
[Supported-section geometry and fixed choices](../../../evidence/c24850036eb04ca3fefa05abea9cbf953d7cea3c7fc3ef403ce2fed2b8a54e43.gz)

The restricted carry reached full precision in 502.22 CPU seconds.
The narrow rectangular worker stopped at coefficient overflow after
75.15 native CPU seconds. It emitted seven signed callbacks. The
independent check of all 5,537 phases found a shortest squared grade
of 726,110,895,032,302,743, above the organizer cutoff.
[Completed section](../../../evidence/f21c7f94175823bfb957c0bf7bdda321d8eef611fbfa8d7d79889f8fa39800f0.gz) · [Narrow readout](../../../evidence/0c403c174675fbbb1c20da70f01c2eed7c08c960f009c6b4def30df9abbb8e4f.gz)

On this same 480-row frame the 128-bit worker completed width 48
in 354.05 native CPU seconds and reached the wall limit during
width 60. Exact replay checked 60 signed callbacks and 47,460
original phases. The best signed squared norm was 43,103,192,951,092,504,
about half the earlier whole-frame result on the same organizer
input and above the Approx cutoff. The case used 481.15 CPU seconds
and 481.19 elapsed seconds after paid section preparation.
[Wider readout and original phase receipt](../../../evidence/91902d7cf6eeedc515ecebbaa625000d1d1ab19c8520dc583481e1e6d809456d.gz)

On 720 / 1,448 / 0 the Gaussian carry completed a 454-row original
section at all 3,600 bits in 1,336.48 CPU seconds. Exact verification
checked the determinant and every row. The grouped width-112 trial
took 426.06 case CPU seconds. It reached the wall limit during the
first tour and returned squared norm 326,089,647,831,812,640, above
the organizer Approx cutoff of 543,560,117,054. The winning callback
was observed at 407.426 native CPU seconds during local relaxation.
[Section formation](../../../evidence/48da316a2f282510d3a2e099f4d6f4c99e6bf43ec86e3da75779cdfeb0be9851.gz) · [Full carry](../../../evidence/43a241be484f549dc72e6ea5ca66d5598fa2a0c90271210efee3e0828d09f5e9.gz) · [Grouped physical readout](../../../evidence/41fdaa18a4d01e8dcc5e7c0492cac222f62c7950d2360732ddbef25abc0faae0.gz)

The matched trial interleaved each Gaussian row with its image under
multiplication by \(i\). The exact permutation preserved the section
and its absolute determinant. The same 420-second native limit and
width-112 schedule gave squared norm 259,533,530,922,247,098 at
339.904 native CPU seconds, 20.41% below the grouped result. It
completed one 453-window tour with 180,290,813 visits. The full
interleaved case used 425.74 CPU seconds besides the separate
8.35-second exact permutation check. Both signed results exceed the
organizer cutoff.
[Interleaved order and matched timing](../../../evidence/1bf9cc2596b2eb541070dce6e7371691c4b051457b828dd4d1da146f4dd04f3b.gz)

Each interleaved pair has equal real Gram–Schmidt pivots \(s_j\).
The crossing ratio is \(s_{j+1}/s_j+(\operatorname{Im}\mu_{j+1,j})^2\).
A size-reduced complex frame at parameter \(\delta\) therefore
satisfies the real Lovász condition at \(\delta-1/4\). Sequential
Gaussian unit choices can retain the larger quadrature at every
crossing. The original 720 frame had complex size coefficients
larger than \(4.57\times10^{12}\), despite its native completion.

Exact size reduction took 28.59 worker CPU seconds. It shortened
15 rows, lengthened 25 and increased the shortest squared norm
from 7,551,767,910,562,604,241 to 8,597,200,860,539,573,281. A
separate adjacent Gaussian pair swap reduced the intervening prefix
covolume by a factor of 54,614.52 and moved the weakest crossing
one boundary earlier. It used 52.38 worker CPU seconds. Both exact
changes preserved the original section lattice.
[Size reduction](../../../evidence/080f6c31f6792ce023a4bc7dc2a896169984ddbb95b61f0d61a10d7b048dadea.gz) · [Single-pair swap](../../../evidence/e138980b177cc976ddad189cb65bb5443571e61fa62d41c05764266c7581900f.gz)

The same paired ordering transferred on the independent
632 / 1,268 / 0 input with its checked 454-row Gaussian section.
The first initial-relaxation improvement moved from 220.436 to
135.166 native CPU seconds. Under the same 420-second native wall
limit the best phase-checked squared norm decreased from
15,109,294,263,895,279 to 9,846,837,731,112,934, or 34.83%.
The interleaved run completed one spread tour. Both signed results
exceed the organizer cutoff.
[Held-out exact readout and matched clocks](../../../evidence/9e16aa88e1617fc915e6e03ab00c511f8ba5f8a5761d574f88cf885e4230b0a3.gz)

The 800 / 1,604 / 0 repeat reached zero shift on a verified
480-row Gaussian section after 2,021.08 carry CPU seconds. On
the same carried rows and common 420-second wall allowance,
the grouped search entered its first window at 241.24–243.25
native CPU seconds. The interleaved search entered at
154.40–156.40. Their best squared grades were
9,059,718,299,473,845,619 and 5,083,493,136,684,313,718
respectively, a 43.89 percent reduction. Both exceeded the
Approx cutoff of 670,610,770,738.
[Carry clock](../../../evidence/b7a575084fd0bab1e72946c506750bea3d5656252723a0b2dab613b990f50deb.gz) · [Grouped](../../../evidence/49b86c37ca6720d7da071e4ad504ce5aa735992ba11126267ca581a4937c8f2b.gz) · [Interleaved](../../../evidence/51caeb1c36b39615ff16fe89d8be1bedeae92876b261da551dfe168bce34b6ac.gz)

### Fresh rank-82 inputs after a retained-frame stall

On 82 / 83 / 4, the stronger transient frame retained the same
5,775,877 orbit after two width-66 and two width-72 spread tours,
at 45.00 incremental CPU seconds. This left a gap to the strict
SVP cutoff of 5,685,840. A separate cohort of eight fresh seeds at
the same index produced an Approx improvement on seed 9. One
width-66 word gave signed phases with squared lengths 5,860,665
and 5,993,382. The first is in the organizer SVP band and above
the replacement cutoff. The second is in the Approx band and
improves the queued score to 2,448. The seed-9 cold case took 38.23
CPU seconds. The eight cases took 270.75 CPU seconds in total.
[Verified transient restart](../../../evidence/11e5e55a548df6cb950496ca3b7b073a5e874e4acd7d31c958c88dafee051d14.gz) · [Seed-9 source and both phases](../../../evidence/e8140be0d0c4817e5dd331b49a3665fb1b3baad53f7127e11acc9b704c241843.gz)

A matched run on the seed-four checkpoint changed only the metric
to centered. It took 45.82 CPU seconds and reproduced the 5,775,877
orbit. Its shortest verified result from another orbit had squared
norm 6,487,335. Both runs completed their finite schedules.
[Centered continuation and matched clocks](../../../evidence/4c4e07db50a7842fb3ebd6c964cca9bdb7a0e3ab7f665c9424bea7a37da70a91.gz)

An exact readout on the same rank-82 frame closed all 83 phases
with the donor coefficient fixed to one and 56 free rows. It also
closed 24 nearby fibers with one extra signed coefficient.
The 107 searches used 1,709,205,301 visits and 103.96 CPU
seconds. All named fibers were empty at squared norm 5,685,840.
[First 32 fibers](../../../evidence/c5f1386620c34810b27a5812bb5543a08410702f3dea5a33aa54f0f7587f2267.gz) · [Remaining 75 phases](../../../evidence/4b3ddc146d0e2c1f760f567a63a74861ab31d0da8d7b33a2eb051da0a777cdfe.gz)

On 82 / 83 / 9 a warm centered run completed two width-72 tours
and one width-78 tour in 370.28 CPU seconds. The first 56 rows'
centered Gram determinant fell to 2.02% of its prior value,
equivalent to 7.03 times smaller covolume. The best signed orbit
again gave squared norm 5,860,665, above the strict SVP target.
[Warm readback and measured guard](../../../evidence/ea29f6b2ea2052b1670954047e3bba01d4809ee0bf0d6fceab56b6160b9da5c3.gz)

Using the centered norm once covers all physical phases of
a coefficient-one donor fiber. On seed 9 the 48- and 56-free-row
fibers closed in 458,856 and 36,736,905 visits with zero leaves.
The 64-free-row fiber guarded. Reversed-dual reduction preserved
the latter affine lattice and decreased its continuous suffix
proxy by 27.85%. At the same four-billion-visit allowance the
two 64-row searches both guarded with zero leaves, using 159.78
and 159.02 case CPU seconds. This comparison measures the
guarded work and leaves the larger fiber open.
[Exact centered fibers](../../../evidence/bc4a70d4f2c37658f831a8fce6e5526c4292b576383d86e1d55ba58405c2bd72.gz) · [Retained order](../../../evidence/ce1bcd07e6e84ed40d27ffdb83013fc2b797b7043c689d8c1055b1856adf621b.gz) · [Reversed-dual order](../../../evidence/c7a30b653216161d7dfe8f6da7836c47c967e9be688e05e27ff2c63008c829dd.gz)

Six fresh rank-80 inputs at indices 164 and 165 completed the same
bounded preset. The new 164 / 5 word had squared norm 5,823,126 in
28.53 CPU seconds. It is 1.01% above the pending Approx score.
The six cases took 179.87 CPU seconds in total, with no improvement
in either hall.
[Closest fresh rank-80 word and timing](../../../evidence/a038a8797f0a5a4a0a3806e5ccbe0afa62cc801d4c1ac78ca6417ed2008f0da4.gz)

On 768 / 1,792 / 0 the degree-six chart identifies a 480-coordinate
section with squared existence ceiling 250,691,169,001, below the
organizer Approx cutoff of 618,328,398,745. The first carry kept
its 926-bit checkpoint at an arithmetic guard. The extended-precision
descriptor also failed when its interval power returned NaN for an
operand containing zero. Using interval multiplication for the square
recovered the reveal. The resumed carry reached all 1,317 bits in
383.83 CPU seconds. An independent replay verified the determinant
and all 480 unrounded original rows. The best carried grade exceeds
the Approx cutoff.
[Continuation and checked basis](../../../evidence/e6358a08fcd4678a5f6674334fff04fd02b9ebb0151c6e23f3ab1e6a3d0e8ff7.gz)

A completed width-42 physical tour gave a verified squared norm
of 4,544,620,503,339,223,529. The following width-54 invocation
spent 171.90 native CPU seconds in startup before the outer wall
guard. The continuation rebuilt the Gram-Schmidt projection from
the exact width-42 checkpoint, using 0.74 CPU seconds of startup
per stage, then completed widths 54 and 66 in 273.45 case CPU
seconds. Enumeration and local basis updates took most of the
native time. The best original phase weighed
978,167,922,329,589,997, a 78.48% reduction in squared norm.
Both terminal frames preserved the exact original coordinate
section. The observed grade remains above the Approx cutoff.
[Initial physical readout](../../../evidence/74a038f67dde6807197ffec431679feece104c2c70afc2427557cbe5fea115a2.gz) · [Projection-only restart and exact replay](../../../evidence/1fd997a00e1dc2d15a624709a6f93100e9ced8ba066cc4e0c7bd26d2b0463fbf.gz)

### Degree-two preparation on rank 162

For conductor 243, the relation is \(X^{162}+X^{81}+1=0\).
Writing \(z=X^{81}\) groups the organizer coefficients into the
81 Eisenstein directions \(X^j\). The expansion of those directions
and their \(z\)-multiples is a permutation of the 162 original
coordinate axes. The chart generator has exact Eisenstein norm
\(P\). Euclidean division and integral row changes therefore give a
full original determinant-\(P\) basis with separately checked rows.

The cold coordinate run and the Eisenstein run used the same
organizer HNF at index 243 and seed zero and the same physical
widths 42, 54 and 66. The best squared norm fell from 87,767,785
to 74,403,800, a 15.23% reduction. The verified Eisenstein chart,
checked carry and physical stages total 140.73 CPU seconds and
140.60 summed elapsed seconds, against 152.78 CPU and 152.24 elapsed
for the cold coordinate run. The corrected carry produced the
physical input byte for byte after an exploratory pivot-array error
was fixed. Build costs were measured separately. The strict
Approx-SVP target is 26,754,756.
[Cold coordinate trial](../../../evidence/f09eaadbf76e017dce3bec7e9958f153a184ee92dd4480107a92ef0d3ae6e02b.gz) · [Checked carry](../../../evidence/5508645bf79af64f9cc16fb5a840bea39128c911b925e79f568fa3809705eb90.gz) · [Matched physical replay](../../../evidence/168fad873dcafaacd7b3181d4f32e00dbcfe15e122c584cfea6a4adaea180703.gz)

The degree-two method also reached full precision on the original
486 / 729 / 0 input. The two carry attempts used a verified
checkpoint at 1,968 bits and completed all 2,431 bits. Independent
replay verified the determinant and all 486 original rows.
The physical search found squared norm 8,849,460,891,361 in
width 66. That is 94.72 percent below the previous archived grade
on this input and 35.74 times the organizer Approx cutoff.
The complete run used 1,361.52 CPU seconds, including the earlier
guard and resume. The earlier run had a different support and
search schedule.
[Full carry audit](../../../evidence/4cfbb878f545dc3a62094fa450525dfcee53aacb59adaf58fe260c830f2239cf.gz) · [Search timings and signed phases](../../../evidence/0a1899203cae6d4797989097d83729405224c54844c2465fd5adf4ea4da81dac.gz)

Continuing from the saved width-66 frame, width 72 completed
two tours in 331.42 further CPU seconds. An exact check of the
11 original signed callbacks and their phases found squared norm
6,251,012,897,531. This is 29.36 percent below the width-66 grade
and remains above the organizer cutoff.
[Saved frame, timing and signed vector](../../../evidence/d18cb8186b1350c186eca8369d969df967191adb3227b84a9808a15380fdac47.gz)

### Degree-ten subfield preparation

For order 11, the average common-shift rounding error is bounded
using the ordered fractional residues. Each pair at distance
\(d\) contributes \(d(1-d)\) before the centering factor.
Completing the square over the sorted residues gives a centered
squared error at most \(10/11\). Parseval then bounds the mean of
the five squared complex magnitudes by one. Equality would require
both equally spaced fractional residues and equal complex magnitudes.
The cleared error would then have product with its conjugate equal
to 121. Valuation at \(1-\zeta_{11}\) forces divisibility by 11,
which is incompatible with the distinct residues. The rounding
therefore permits strict norm descent.

The original inputs 220 / 363 / 0 and 440 / 759 / 0 give 22 and 44
relative rows, and columns of 242 and 492 bits, respectively. The
exact chart checks took 11.87 and 66.40 CPU seconds. On rank 220,
Python and the native worker gave the same exact transform and
basis. Their carry clocks were 42.22 and 4.79 CPU seconds, with
the common chart and native build measured separately. The shortest
basis row has squared norm 1,397,347,286,999, above the organizer
Approx cap. The first rank-440 native run stopped while attempting
417 bits. Its last checked transform retains 416 bits, with no
signed word from that run.
[Rank-220 exact chart](../../../evidence/b2a53475d92d134494dca8586b4ca172d68bc9a919d5644fc6fd326be9bc6c1f.gz) · [Rank-440 exact chart](../../../evidence/2ceaac79a2da727cae94469229bf92a8ecdd719bd4249b4b99996af1a5d55f2f.gz) · [Rank-220 matched carry](../../../evidence/a2fba2901a4e1d507db445c04eed46b5584b96b22a5344aa43daa2c11c31050c.gz)

A continuation recomputed the five Gram charts from complex
orthogonal residuals at 256-bit working precision. A wider native
worker proposed integer row changes. Every accepted change was
checked for exact unimodularity. This arm passed the arithmetic
limit and completed all 492 bits in 41.92 additional CPU seconds.
The final 440 rows and determinant were verified against the
organizer HNF. Its shortest checked basis row has squared norm
1,708,148,136,901,551,763,442. The paid preparation establishes a
complete frame for a real search and that row is above both cutoffs.
[Resume source, two earlier diagnostics and signed frame](../../../evidence/8521ec46521072fd9e25af6e489153c6d94bfd71c7ad3bd1cfb4dbd63cfdc471.gz)

The width-48 physical search improved the attained squared grade
to 174,436,469,059,445 in 420.00 CPU seconds. The earlier
358-coordinate search reached 45,013,303,460,514 on this same
input. The wider subfield arithmetic resolves the preparation
guard, while the measured physical searches favor the earlier section.
[Rank-440 physical timing and signed vector](../../../evidence/9fcdc3537293f9eb7f0f2709e3d4538a9549e2ca9e44e19598772587a469ac49.gz)

### Choosing the division quotient at order 13

For an odd prime \(p\), sort the coefficient fractional residues
\(y_0,\ldots,y_{p-1}\) and write \(z_i=y_i-\bar y\) and
\(a_i=(i-(p-1)/2)/p\). The normalized expected centered
squared error under a common rounding shift is
\(\sum_i a_i^2-\sum_i(z_i-a_i)^2\). Parseval accordingly bounds
the mean squared embedding error by \((p+1)/12\) for a
minimum-trace quotient. At order 13 this bound exceeds one.

There is an exact order-13 quotient where the unique
minimum-trace choice has residual field norm 2.1586, while
another common shift has norm 0.001727. To find every relevant
nearest-rounding pattern, minimize the squared residual over
the common shift. Between breakpoints the coordinates round
independently. At each breakpoint the derivative of the
minimized cost jumps down, ruling out a local minimum there.
The verifier checks all 13 open intervals, the strict minimum
of the centered trace, and the field norms by integral
multiplication matrices. Testing the residual norm and trying
another shift when it fails gives a checkable division step
for this example and any input that passes the strict norm test.
[Standalone exact obstruction](check_order13_rounding.py)

On the original 156 / 169 / 0 input, all exact norm checks passed
with the first quotient. The degree-twelve chart took 11.79 CPU
seconds, the full carry 2.29, and the complete physical search
87.81. It attained a signed Approx-band word of squared length
87,120,025, above the dimension's strict replacement target.
[Exact chart](../../../evidence/4e6a42027e6be6e7d3851cf8239968eb2fad4d8fb98b0f0f7bc3379989bc489b.gz) · [Full carry](../../../evidence/1e70629df5a868666b4ddd6db95f2eca9551dda44a09e3447e0890039c64ab3a.gz) · [Signed physical readout](../../../evidence/d705aecb03e246957489efec7e996bff3e562c73894bced8a842d30e746e2271.gz)

Transposing the two basis indices on the same rank-156 frame
gave squared norm 91,332,070 in 92.53 CPU seconds under the same
three widths, tour count and per-window allowance.
[Matched row-order comparison](../../../evidence/5be48ef02e7c38551ffa9809d438b3e6c0441ae35da17c7ad78d260b0bcdf689.gz)

The original 480 / 1,144 / 0 chart used the norm fallback at
step 4,407 of its generator walk. The first quotient gave an exact
remainder-to-divisor norm ratio of about 1.013670. Another shift
gave about 0.007114. An exact independent multiplication determinant
verified both ratios. The chart took 192.04 CPU seconds. The
full native carry reached all 498 bits and determinant \(P\) in
93.34 further CPU seconds. A width-48 tour and a guarded width-60
continuation took 419.95 CPU seconds and attained squared norm
136,377,182,662,361,251, above the Approx eligibility cutoff.
[Original-input chart](../../../evidence/8624d58058c414f9603f8e7656b386195740a6a77327b7788e548c049aa32209.gz) · [Exact norm fallback](../../../evidence/99daa0ac67e07a1cfae609543a1b899ef4ba3683d9e260291c90163a6aaf84c3.gz) · [Complete rank-480 basis](../../../evidence/8021abd34055d4325ba04eb0c8df7cb2fbb9018b3695b24b1f1b4b84deae2424.gz) · [Physical readout](../../../evidence/cd4b8308598392b23bb28ca08ae5b651022f404daf50c9ed55c12de7bad0d408.gz)

### Rank-448 support and readout

On index 449, seed zero, 32 added independent rows lowered the
certified squared existence ceiling from 71,161,329,063 to
25,448,785,627. Each arm ran at width 112 with 400 million projected
visits. The 224-row search reached 1,468,240,061,487 in 138.75 CPU
seconds for the run. The 256-row search reached 1,495,337,835,853 in
142.35 CPU seconds for the run. Both winners have exact
representatives in the original 224-row span. A different terminal
word from the extension needs 28 of its added directions and has
squared norm 1,732,851,615,357. These values exceed the vacancy
cutoff of 210,287,901,037. The certified volume and measured search
rank the two supports differently at this allowance.
[224-row clock and replay](../../../evidence/361b6dc94937a08b1824e4e44319950644206067002b0d3132ce310d37825a30.gz) ·
[256-row clock and replay](../../../evidence/2106c1d77111b332e63aa3dc67cee5d3a1f208e551046d8ba8f5b4e8d9f221c1.gz)

Repeating both searches with prime-cycle centering changed only the
descriptor's metric field. Over the same 400 million visits, the
224-row result was 1,661,808,051,214 in 138.43 CPU seconds. The
256-row result was 1,441,084,342,311 in 146.04 CPU seconds, 3.63%
below the ordinary result on that same frame. The donor uses 16 of
the 32 added rows. All 449 phases were outside the old 224-row span
even in the modular check. The improved grade is 6.85 times the
organizer Approx cutoff.
[Centered 224-row companion](../../../evidence/247e04fd4c01df5065e68fae53e951c8eddee70a517e45b6ec735b5d73b62af8.gz) · [Centered 256-row companion](../../../evidence/77a1f74ed5efdf48436154331bb610f47c66ac51d8bdf08b9318534b17964e67.gz)

Width 128 used the saved centered 256-row frame and its full
400-million-visit allowance in 144.41 CPU seconds. The best
signed grade was 1,337,425,995,736, a 7.19 percent improvement.
The donor uses 21 of the added directions. A modular check places
all 449 phases outside the earlier 224-row rational span.
The result remains above the Approx cutoff.
[Width-128 readback](../../../evidence/cf5270b902430f584001f5c5ddf855cdb6442c72101c949362282efcebaf8bea.gz)

Continuing on the verified 256-row frame with width 144 gave
squared norm 1,322,377,133,178 after 400 million projected visits
and 152.97 CPU seconds. The exact readback checked every phase of
all retained rows and every native improving callback. The
improvement over width 128 is 1.13%. The grade is still 6.29
times the organizer cutoff.
[Width-144 readback and exact row-change checks](../../../evidence/c067968208d0d68a4344106a27d174dac6c3138558c2502a023991a23bb3b2a8.gz)

The alternate original rank-448 input, index 928, has a full
112-row chart over the order-eight subfield. The chart took
4.58 CPU seconds. Its carry reached all 1,120 bits and a complete
original determinant-\(P\) basis in a further 150.71 CPU seconds.
Its squared basis-row grade was 113,524,226,951,651,231.
The paid width-48 readout lowered it to 304,474,715,913,902
in 423.30 further CPU seconds before the search guard. It
remains longer than the earlier proper-section result on this
same input and above the Approx cutoff.
[Rank-448 alternate-conductor chart and carry](../../../evidence/1a8890eb695e0f95be1ed169d58ebaee2e706891247adcbe9a8b0d5e87486a34.gz) · [Physical readout](../../../evidence/1814ad3b21d6868deddb2d256a172519128f41ef87990bf8c545c14a7a5d238a.gz)

On 508 / 509 / 0 a separate width-128 search used a fixed 192-row
prefix of the authenticated frame. It improved the signed grade by
1.01% to 37,695,335,693,988 in 141.38 CPU seconds and 400 million
projected visits. The attaining word used 188 nonzero coefficients
through the final row of that prefix. Exactly one of its phases lies
in the fixed rational span. The grade remains above the organizer
cutoff of 270,319,266,314.
[Fixed-prefix readout and exact source replay](../../../evidence/befe38f594ab3b35a06036043dcd2519a4d6000565fbb47a3313e5748ebd1223.gz)

### Six occupied Approx ranks at a fixed allowance

Cold stock-free trials at ranks 264, 270, 276, 336, 360 and 372
all reached their 300-second guards during width 54. Five completed
the first tour. The six tested supports each have a certified
existence ceiling below their strict replacement target. The
attained words at 264, 270 and 276 met the organizer Approx cutoff.
The other three remained above that cutoff. None beat its listed
dimension leader. The independent replay checked 165 callbacks and
17 exact frames and retained 43 signed research observations. The
six case clocks sum to 1,799.64 CPU seconds.
[Rank 264](../../../evidence/f8a22a1bb7d525f95215a0ccd5c090229964ddebf09287a36c04bf6285708727.gz) · [Rank 270](../../../evidence/ae807d618b1da3ffb4896302ca5687db60e3b106e50fb665aaef3c6d89c42904.gz) · [Rank 276](../../../evidence/efb20b5b53ce29c26aa7ccb034eb918a0098a5fec214de7ef26f1e2a7e82095d.gz) · [Rank 336](../../../evidence/f31c6b4795378695427f2352100d7750a65a8540e2c907fa691d079094cd2a19.gz) · [Rank 360](../../../evidence/1cf1865951734155bc1ef1e5fbc44205dcea24a103aed43d181381e571d69d03.gz) · [Rank 372](../../../evidence/4593151929faee7412554173a4e17e43d66c892a0da8d99e54f3c4498e52a8c0.gz)

On 400 / 1,212 / 0 a 276-coordinate section completed widths 48
and 60 and reached width 72 in the same 300-second allowance.
It returned a signed squared norm of 8,655,021,226,612 in
299.32 CPU seconds, above the Approx eligibility cutoff.
[Rank-400 stage and original row checks](../../../evidence/1085a76032a89bd87dd66d61a1cb41fdd024d4fcbf3a84ed30bff89305963306.gz)

### The first open SVP slot and the paid pair bank

For 166 / 167 / 0, exact integer correlation covered 694,720
signed relative labels from the selected 64-orbit bank. The
projection lower bound is 66,954,879. An exact phase replay of
the sole relative label within 66,954,880 certified that value
as the minimum of the uncorrected bank, with four signed
representatives. Four additional 16- and 32-row correction arms
on two paid frames recovered the known 54,858,977 orbit. The
total bounded run took 110.03 CPU seconds. The strict Approx
and SVP targets were 34,768,712 and 11,648,514.
[Paid pair bank and exact proofs](../../../evidence/91c590df3d37331bcadc555c4fc0e6ac1c88fd25d5636359c6d16140d0925bee.gz) · [Terminal 32-row head repair](../../../evidence/1d8ee7fe4aaf789e1a43863e31af0db0125fda748c5023dad68b4c095a22c1e5.gz)

### Complete shortest shells at ranks 66 and 70

On the original rank-66, index-67, seed-75 input, the same centered
two-form method certified squared minimum 4,220,393 and found exactly
two signed shortest vectors, including the existing hall witness.
The paid width-42 frame gave a two-form suffix-volume proxy of
6.32 billion, compared with 1.30 trillion for the ordinary form on
that frame. The two-form tree completed after 5,783,425,262 visits in
185.62 native CPU seconds and 185.69 seconds elapsed. The original
Hooiwagen acquisition took 0.693 CPU seconds on the same input.
[Full signed proof and separated timings](../../../evidence/4224cf45adfcf64e0a610298b8db6c02a9c74a61d7634c9b3bc638ee307c7414.gz)

On the original index-71, seed-66 input, Hooiwagen certified the
squared minimum 4,141,429 and found exactly two shortest vectors,
opposite in sign. The existing hall witness matches one of them byte
for byte. On the paid width-52 basis, the centered two-form search
completed after 5,106,384,607 visits, using 164.54 native CPU seconds
and 164.58 seconds elapsed. Expansion under the order-71 action and
exact physical norm checks recovered the two signs. The separately
measured original acquisition took 20.99 CPU seconds. Form setup,
compilation and independent readback also have separate timings.

The centered suffix-volume proxy predicted about 5.68 billion visits.
The corresponding ordinary-form proxy on the same basis was about
1.56 trillion. Only the centered tree was timed to completion on this
fixture. The same pricing test guides the choice of a paid basis for
the next exact search.
[Complete original-input proof and measured stages](../../../evidence/49198890de503afb54ae6c7c582b9d93ff925acd43a7586a9f18608a106d52c9.gz)

On 64 / 160 / 4, the analogous construction subtracts a mean from
each of 16 pentagons. The full centered ball has 390,625 times the
physical volume, compared with the factor \(\sqrt{71}\) for one mean
at rank 70. Among four original frames, the best two-form proxy was
419.2 billion visits. The ordinary B64 proxy was 95.0 billion and
the earlier ordinary run reached its 20-billion-visit guard. Even
using all 80 phases up to sign, the fitted centered charts priced
worse than the best ordinary chart. A 10-billion-visit proxy on the
fixed ordinary chart would require a squared cap about 15.75% below
the present witness. These prices favor a different frame for a
new rank-64 exact attempt.
[Exact rank-64 residuals and fitted-chart prices](../../../evidence/0af11a479b5c7662f6686d28bda19ba85733227ab2e42e7e7d8c342c5707bde0.gz)

### Exact-search geometry at rank 72

For index 182, seed 96, the inclusive squared cap 4,425,024
already has a signed SVP-band witness. On four retained full bases,
each of the 90 rotation directions has a negative derivative of
the log suffix determinant at the physical metric for one selected
suffix. Concavity then bounds that determinant above for all
positive forms obtained by adding nonnegative multiples of the
current squared norm minus the rotated squared norm. At a shortest
phase of any orbit, these additions are nonpositive. Enumerating
the resulting ellipsoids, expanding the physical phases and checking
their exact squared lengths recovers the entire original capped ball.

The resulting four certified floors for the continuous suffix-volume
proxy range from 489,675,365,585 to 2,630,536,491,742. The same
argument covers convex mixtures of separately projected forms.
This arithmetic prices the retained charts without measuring their
integer search visits. The double-centered order-91 form also has
relative Gram determinant (7^{-12}13^{-6}), which makes its
unweighted full continuous ball about 258 million times as large as
the physical ball. These are reasons to look for a different paid
frame before assigning an exact-search allowance to this fixture.
[Exact traces, determinant checks and replay](../../../evidence/1c98ed57013eb68c60c172e951bf1399cc4d126a4a4934d61ee823004564edc9.gz)

A reversed-dual Hooiwagen reduction changed the ordered primal
basis. The rounded dual was used for the row-change proposal.
The exact integral unimodular transform was then applied by inverse
transpose to the original primal, whose HNF membership and full
determinant were checked again. On the winning source basis the
continuous proxy fell from about 155.60 trillion to 5.72 trillion,
compared with 11.83 trillion on the best earlier basis. The verified
SVP-band word kept squared norm 4,425,024. Further width-24 and
width-32 dual projection slightly raised the continuous proxy and
lowered the certified visit upper bound from 438,097,792,242,594 to
437,940,749,917,004. Exact shell search on this fixture remains open.
[Paid frames, exact lift and six trial receipts](../../../evidence/db8cfd75fc7edd330ffb44a94994f8e32368ce337a5266f4f0cfc00e0f6db39e.gz)

### Exact section selection and warm readouts

On 1,024 / 2,048 / 0 the first 163 quartic packets form a
652-dimensional section with an exact squared existence ceiling of
224,232,150,362, below the Approx cutoff of 1,098,602,858,018.
The 680-row section gives a lower ceiling of 95,320,234,893.
Physical widths 48 and 60 on those 680 directions gave signed
grades of 134,855,452,471,286,778,688,807 and
90,947,154,979,159,844,344,081. Each recovered exact row change
has determinant one. Width 60 used 483.52 native CPU seconds
and 642.60 case CPU seconds including frame checks. Both observed
grades exceed the organizer cutoff.
[Rank-652 price](../../../evidence/a16155dc77693e6bb5bdfa51da4e1c1ebd8ecd0cdf376e3ddd9eb7f13ce541d3.gz) · [Width 48](../../../evidence/c555fb111ae3ae4be47bb7de0c798b29052f60e99f812693a4525278993bd11e.gz) · [Width 60](../../../evidence/5efc3e88e62d26d7620959210f8ac3c3bfd5d28c3cc95ac3b62cd2ccfc7044de.gz)

The width-60 terminal frame's first 652 rows span a different
section. Its exact ceiling is 76,817,123,449,690, over 342 times
higher than the corresponding earlier packet prefix's ceiling.
The tested 612-, 636- and 668-row prefixes also gave existence
ceilings above Approx. The determinant check rejected the floating
proposal for the crossing.
[Four determinant prices](../../../evidence/58982e729df45e228d86ead23ef4636ad78d9613ad31203216374090d9cdfa39.gz)

On 442 / 443 / 0 a verified 256-row section completed two
physical width-104 tours in 289.38 case CPU seconds. The best
signed grade was 6,371,963,182,858, a 56.70% decrease from the
earlier attained grade. Its raw donor lies in the first 224
rows of the transient frame. Those rows have an exact existence
ceiling of 152,300,427,363 against the Approx cutoff of
204,790,902,469. The attained vector remains above the cutoff.
[Original HNF and exact readout](../../../evidence/9ff1930769e7d20cceddea743d0529749e93d8f70b91dea0d4ea24f49491bac5.gz)

On 960 / 1,067 / 0 the full degree-ten chart passed independent
replay. A 570-coordinate section has an exact existence ceiling
of 951,878,422,660 against the Approx cutoff of 966,191,805,801.
The double carry reached 507 of 1,046 bits. The interval rebuild
gave a valid numerical descriptor at the next bit, at which the
bounded row update guarded. The two measurements isolate
numerical precision from exact row-update range.
[Original chart](../../../evidence/6e4fb905c5a6c0df5bb70b6f81767f006e2cdf04c688e4e9a87978927380b82c.gz) · [Volume bound](../../../evidence/53f5bd7d3401e17ca7eb94afaaace108363222c4b5680ce1b10000178b061431.gz) · [Interval restart](../../../evidence/dc0965538455698c5169be87274d1dd7c230cdfe0f9b3ff7d28cee2aa1910fb0.gz)

### Exact sparse-tail coverage at rank 166

On 166 / 167 / 0 the verified width-92 frame permits exact
search with the first 56 coefficients free and at most three
nonzero tail coefficients. At the SVP cutoff of 11,648,514,
centered projection excluded 191,754 of the 215,820
three-coordinate supports. The remaining 89,664 signed labels
closed in 561,459 head visits and 47.48 CPU seconds, with zero
nonzero centered leaves. The earlier zero-, one- and
two-coordinate cases also completed. This rules out the named
family in every phase. The unrestricted minimum remains open.
[Three-coordinate proof and timing](../../../evidence/c8c5ebbf21f2433d5d2452a5cc6fba1a335dab30baf649bd5008b9ecde7cc861.gz)

### Measured transfers to additional original inputs

The exact coordinate-section existence ceilings are
100,615,015,506 on rank 500, 141,844,215,040 on rank 520, and
267,316,693,981 on rank 560. Each is below the strict
dimension-score cutoff on its respective original input.
Rank 500 completed its 1,251-bit carry and three physical
widths. The observed squared grade was 136,139,604,671,646
after 130.72 case CPU seconds in physical search, above the
Approx cutoff. Rank 560 completed its 1,413-bit carry in
317.93 CPU seconds. Both dimension comparisons use distinct
original fixtures from the public leaders.
[Rank 500](../../../evidence/8194d8c5f94a9e49a123f14cafff49b23f5045b668bbdf669fdb9dc5f07e7dc8.gz) · [Rank 520 price](../../../evidence/7a59c07bd54efc69b7ddebf4068e60a3b952202c89acc35352a5fae3d092d288.gz) · [Rank 560 price](../../../evidence/dca7834eda5e5320f50b65d4f716039027debb8023405d1ea926ce37272a1a03.gz)

On rank 520, wider numerical quotient arithmetic and exact GMP
row operations crossed the 396-bit guard to reach 1,219 bits
in 179.92 CPU seconds. The last 81 bits took 50.83 CPU seconds,
and all 328 original HNF rows were verified. The rank-960 GMP
carry crossed its bounded row-update limit and completed all
1,046 bits in 339.51 CPU seconds. Its first physical tour
completed 14,118,719 projected visits and gave the above-cutoff
squared grade 10,795,951,770,094,056,329,154,482,263.
[Rank 520 completed carry](../../../evidence/2d1efaa212d50fdc96930406172d3941f9410c1ba7106c070cf02a6b15ce8b67.gz) · [Rank 960 carry and physical search](../../../evidence/99a919b911d05c7f60ae0bf36965ae252b15d30efa674800dee96365330bce3e.gz)

On rank 442, an exact restart on the 224-row prefix rebuilt
the projection in 0.117 native CPU seconds. Its width-128
grade of 4,853,018,950,823 improved the prior squared grade
by 23.84%. On rank 1,024, the confirmed rank-652 section
completed 102,882,597 width-54 visits and gave
127,201,714,601,869,568,792,379. Both observed grades remain
above their organizer cutoffs.
[Rank 442](../../../evidence/629c27990ab46c8e224527b4c8040dd3de0c4838f2c11ba0ec16d0a5c8f63a46.gz) · [Rank 1,024](../../../evidence/1aaee747ecfc9ed63d44c2dd28cec6cd79546d5af926fc888f4560f164c57dfb.gz)

On rank 520, interleaving the four rows of each order-eight
packet preserved the same verified rank-328 section. In
matched width-42 and width-54 tours the final squared grades
were 1,089,190,085,102,308 in grouped order and
522,676,664,333,213 in interleaved order, a 52.01% reduction.
The grouped and interleaved initial passes both used about
90.4 native CPU seconds, and completed worker times were
204.75 and 191.67 CPU seconds. Both grades exceed the strict
dimension cutoff.
[Grouped order](../../../evidence/6351f4fa9840a50ee7a2727db44314e8c78b9874fd5de716589f132d13a4a714.gz) · [Interleaved order](../../../evidence/7c7fd933f2166ae1ea32143e2dfc9a1dc6c4a4b0b6c8c7abb572e8f4e2e6be7e.gz)

A matched width-54 restart on the original rank-960 width-42
terminal frame rebuilt the projection in 1.24 native CPU
seconds. The prior invocation spent 188.55 CPU seconds before
opening any projected window. The restart passed 28,544,326
projected visits and hit a checked size-reduction range guard.
Its signed grade of 7,994,003,378,885,243,406,264,227,361
improves the earlier word by 25.95% and remains above Approx.
[Same-frame startup proof and signed readback](../../../evidence/8d60568be3a21f3413fd50104aa3012d11e4f752f568735699b82835eb862970.gz)

On rank 560 the exact d344 frame completed three physical
widths in 154.97 case CPU seconds. The measured original
squared grade was 883,204,117,286,963, above Approx.
On rank 1,024 a fresh width-48 comparison on the paid
692-coordinate section limited startup to 16,384 swaps
and completed a full tour with 122,459,706 projected visits.
It attained squared norm 440,982,145,179,597,983,181,208,595.
The original-HNF check confirmed determinant P on the terminal
and best signed frames, and the grade remains above Approx.
[Rank 560 physical search](../../../evidence/03dcd63f62476762bd7c251a8b450c0111375cc8ee1ea387fd5da6183636796f.gz) · [Rank 1,024 capped startup](../../../evidence/cd4b7aa41e2e9a6c42cf99c0b9a0ecb426e38db81fbb89d4dcc5d664b9de3c1a.gz)

### Matched row order and retained-frame comparisons

The rank-500 order-five control rearranged the same 320-row
input into four phase groups. The interleaved and grouped
orders completed the same three widths. Interleaving gave
136,139,604,671,646 in 130.72 case CPU seconds. Grouping gave
154,085,262,367,013 in 147.32 case CPU seconds. Interleaving
reduced squared norm by 11.65% in this test, compared with
52.01% in the separate rank-520 comparison. Both rank-500
grades exceed the organizer Approx cutoff.
[Interleaved order](../../../evidence/8194d8c5f94a9e49a123f14cafff49b23f5045b668bbdf669fdb9dc5f07e7dc8.gz) · [Phase-grouped order](../../../evidence/c928e3fea4fc860d28241628ef3d3fc581e149ba275161d0ea750739241e8cc3.gz)

On the vacant rank-592 input, a rank-372 section of determinant P
certifies the existence of a nonzero
vector with squared norm at most 173,927,442,904. This is
below half the Approx cutoff of 367,295,728,366. All 1,481
carry bits completed in 443.71 CPU seconds. The three
physical widths used 222.64 further case CPU seconds and
returned a best squared norm of 1,431,025,209,881,677.
The independent replay checked all 52 callbacks and
1,147,300 phase grades. The retained transient beat the
shortest row in the final frame, and the observed vector
remains above both hall cutoffs.
[Section price](../../../evidence/531c70863549ef7cba10429033e9a9c053bdf75d8a7130b86c3127e3248c9399.gz) · [Physical replay](../../../evidence/4cbea97b7069a95eeaf781098ef390756d4e0816a5b3befb3bae3b1ec9794cf7.gz)

On 598 / 599 / 0, two ascending width-60 tours restarted
from the exact 432-row terminal frame. At the earlier
30.45 native CPU-second allowance, restart reduced the
all-callback squared grade by 27.06%. The complete restart
used 377.45 native CPU seconds and reached
910,557,350,529,789,698, 52.78% below the historical best.
The terminal-frame squared norm was higher. The retained
transient verifies in the original HNF and remains above
the organizer cutoff.
[Two-tour replay and original-HNF check](../../../evidence/4d7a6cced364ce0eddd5074b3538620b527c67e1484dcab71b8624e0254a80e1.gz)

On rank 960, the third width-54 arm used the same paid
width-42 frame and capped startup at 16,384 swaps. It
opened projected windows after 13.38 native CPU seconds
and processed at least 201 windows before a checked
size-reduction guard. Its attained squared grade was
6,914,286,543,755,175,011,184,108,865, 13.51% below the
projection-only arm and above the organizer cutoff.
The two bounded restart arms expose how startup policy
changes which windows the worker can reach within budget.
[Same-frame capped-startup comparison](../../../evidence/60d9a22e2f5977882aee15a24da7ad44d7c479a80d23f255877532f0b6434041.gz)

### Prefix geometry and new native transfers

At rank 500 the rank-192 squared existence ceilings were
12,176,403,380,531 and 29,083,285,563,101 for interleaving
and grouping respectively. The full 320-row lattice has
ceiling 100,615,015,506 in both orders.
[Exact Gram determinants](../../../evidence/3bc26ce351bea340d1916732b82dff9c35b4745d52ff08625b7af57d610011bb.gz)

The rank-372 sections of 600 / 775 / 0 and 612 / 921 / 0
have squared existence ceilings 234,445,653,394 and
365,579,801,318. Both carries finished, and all three
physical widths completed on each. The signed results
2,105,149,051,769,007 and 1,908,986,596,395,748 are above
their respective organizer Approx cutoffs.
[Rank-600 carry](../../../evidence/a6140821288bdfd2b73f3ec0d92cb2d7df853e2e0c2c468a9fd1c1011dc96b96.gz) · [Rank-600 physical result](../../../evidence/98b050df0fb8f913926cf101a5dc68c230ef919a71962fd01c7c1e1b999ed5e4.gz) · [Rank-612 full acquisition](../../../evidence/c06e83c4e0f6d814065a383628d2e9e373eb61bbe93674413a3cf192485f1a3a.gz)

On 84 / 147 / 1 the matched ordinary and primitive rotation
metrics completed three width-84 tours in 17.39 and 20.04
native CPU seconds. Both retained the input's squared norm
of 6,208,800. The best grades from newly generated orbits
were 7,970,185 and 7,258,242, above the displayed-score
target of 6,049,140. The independent check decoded the
projection, verified the original HNF, and repriced all
147 phases of every returned row.
[Physical metric](../../../evidence/3e001fe9c346cf114150aebb1fe2f2e8c00697bcc4950889dfc991f34aefbc2a.gz) · [Primitive metric and proof](../../../evidence/38378cb10728b5a4d4fcd603d505eec5868803cec8a2ec620436792854d80fb8.gz)

The eight further original 84 / 147 fixtures at seeds
2–9 used 564.93 CPU seconds for chart, carry and physical
readout. The closest Approx witness had squared norm
6,965,217 on seed 5. Two seeds had empty strict-display
Approx bands because their own SVP cutoffs exceeded
the dimension comparison target. No fixture improved
either dimension leader in this cohort.
[Closest examined original input](../../../evidence/50b567630ad9eeb792475330675b31e89c25cdc446d478ae42237260e1a014c8.gz)

On 80 / 165 / 0 the exact projected lower screen and
literal phase replay exclude the tested 36-orbit raw
pair bank through the organizer SVP cutoff of 5,755,513.
The head-correction run reproduced the earlier signed
orbit of squared norm 5,764,687. Through the stated
trials, all 24 width-36 affine fibers and 13 of the 24
width-48 fibers closed without a qualifying leaf. Eleven
width-48 fibers reached their node allowance.
[Raw-pair proof and bounded head results](../../../evidence/d03006d5e6bf4681e1f79b270519dd22718b989a292424d69f098837bfa7555a.gz)

### A primitive lower bound for the rank-96 donor bank

On 96 / 288 / 160, the order-three primitive projection
removes the line spanned by (1, −1, 1) in each coefficient
packet of the length-144 negacyclic array. On a physical
packet (a, b, 0), three times the squared projected norm
is 2(a² + ab + b²). Its squared norm is invariant under
phase and lower-bounds the physical squared norm at
every orientation.

The exact filter checked 7,128,642 nonzero signed
relative labels from 222 authenticated donor orbits.
Two labels passed the SVP lower gate and four passed
the Approx gate. All 576 physical phases of the four
were reconstructed. None met the relevant cutoff.
The uncorrected conclusion covers this bank. The two
integer head arms covered 192 named finite proposals
and reproduced the existing best squared norm of
8,515,007. The covered search used 4.97 CPU seconds,
with prior basis acquisition measured separately.
[Rank-96 primitive filter and exact readback](../../../evidence/07d2db179a3f496d3486007ea7b1e723d7732b8478eb3626c516a2ccd5755521.gz)

On 100 / 125 / 2, a four-dimensional relative carry and
the four subsequent physical widths gave a signed
live-phase squared norm of 10,913,032. It improves
the earlier run on that original input by 1.21%.
The phased transient appeared in width 96. The
physical case used 397.17 CPU seconds and remained
above the public dimension target of 8,835,756.
[Rank-100 live signed phase and timings](../../../evidence/6aab820347c2582e2c0424ed84d107b4681a00691fc3c9775c614b4223841c72.gz)

### Smaller exact section on the original rank 486

The 304-coordinate Eisenstein section of 486 / 729 / 0
has a squared existence ceiling of 158,631,912,096 and
an exact determinant of P. It completed all 2,431 carry
bits in 272.04 CPU seconds. Paired width-54 and width-72
tours used 129.25 further native CPU seconds and gave
106,010,779,480,054, about 17 times the best squared
norm from the wider paid frame. The older winner uses
233 Eisenstein coordinate packets. Every phase from the
304-coordinate section uses at most 152. The searches
used different supports and work allowances. The exact
existence ceiling applies to the section as a whole,
and the observed vector exceeds its organizer cutoff.
[Section chart](../../../evidence/b28ecf5fe15b96298182976ff8d09dba27b0c6a3574c0554644c52261ec6f439.gz) · [Signed width-72 result](../../../evidence/7ebf97ad15d8a59a386d27cb5f5ba098e484e3244bda4a2d5e0862c86ef60a0a.gz)

### Gaussian support and saved precision on rank 640

On 640 / 1496 / 0, the 396-coordinate Gaussian section has
an exact squared existence ceiling of 259,822,583,908
through the organizer Approx cutoff of 428,724,590,230.
The first carry used 430.91 CPU seconds and saved an
accepted frame at 2,754 of 3,200 source bits. Restarting
from that same exact checkpoint finished all remaining
bits in 153.97 CPU seconds. All 396 physical rows and
determinant P verified in the original lattice.

The width-48 and width-60 tours completed 270,300,966
projected visits in total. Full startup at width 48 took
95.51 native CPU seconds. Reusing the verified frame at
width 60 rebuilt projections in 0.415 native CPU seconds.
The physical case used 343.44 CPU seconds and gave a
signed squared norm of 13,169,073,383,873,087.
Independent replay checked 118 signed observations and
all 57 callbacks through the literal phase recurrence.
The observed witness remains above the Approx cutoff.
[First carry and accepted checkpoint](../../../evidence/a976ed0a64dc2d444a003c06a1f4169b625b0e4dbaaf536b4635351f827d9a97.gz) · [Completed carry](../../../evidence/cd242053e461150d28b0ba74a7713607af229f8e80d26ddb4d2d90bf4303d5a3.gz) · [Physical run and exact replay](../../../evidence/cafd89ceae45c74fb580e796e59d61800d39143524582b30eebdb0410dfbd62c.gz)

### Determinant-selected fresh rank-82 inputs

Twelve of 64 predeclared original seeds were selected by
their smallest exact HNF moduli. Seed 139 returned squared
norm 5,852,844 and displayed length 2,419. The phase-11
readout of a width-72 callback carries HNF coefficient
+635. Its own SVP cutoff is 5,840,660, so the signed
result belongs in Approx-SVP. The cold case used 52.41
CPU seconds and 52.22 seconds elapsed, with input
selection and independent replay recorded separately.
The displayed public leader is 2,460 on a different
original input. This result improves the earlier pending
squared norm of 5,914,819 for this dimension.
[Seed-139 signed return and exact phase replay](../../../evidence/8cb1203f7233ed6cee51d254fae78745178e4705fd8f08f8e2b1401168024c07.gz)

### Affine depth and centered carry controls

On 82 / 83 / 108 the 24 tested 56-row fibers completed in
24,861,625 visits, with one lower-form leaf rejected by
the physical test. All eight tested 64-row fibers hit
their 75-million-node allowances. The separate 60-row
test closed all 12 named fibers in 153,548,506 visits
against a forecast of 152,444,334. The sole lower-form
leaf was an existing original phase at squared norm
5,713,075. These results describe the named affine
cosets at the strict SVP target of 5,685,840.
[56- and 64-row runs](../../../evidence/616d1889c214a6ed046d20154644d6743cc6bb5beee89e0897c4934bb0b568ee.gz) · [60-row forecast and proof](../../../evidence/bb5dd4152da56b28a0831b33fd0d8337fcf2720c682a65437d5a162339873535.gz)

On 82 / 83 / 139 eight proper sections closed at the
same 5,685,840 target in 138,431,221 visits and 9.04
CPU seconds. The phase-52 rank-57 section then grew to
rank 65. Each extension reused the known zero-coefficient
section, covered negative coefficients by negation, and
exhausted every feasible positive coefficient. The 21
new strata took 923,325,392 visits and 39.74 CPU seconds.
The rank-65 section contained no nonzero vector through
the target.
[Eight initial sections](../../../evidence/f7b654d552dfa451fea23e2d96e8dbde58cebc4a36526ff712b87611182371ef.gz) · [Rank-65 exact extension and timings](../../../evidence/f48695a6b5bacbf3691bd60a45009467fa46b73a2e3fe07f6f02c2df2306430a.gz)

Pricing those strata in the certified lower triangular form
used by the worker predicted 921,703,608 visits, within
0.18% of the measured count. The continuous model in the
physical Gram predicted approximately 722 million. The same
lower-form model was within 0.30% of the measured aggregate
in each of the three earlier completed cohorts and predicted
that all eight guarded 64-row fibers would exceed their
allowance. The estimate guides which coefficient strata to
schedule. Exact visits and terminal status establish coverage.
[Recorded counts and estimates](rank82-native-form-cost/summary.json) · [Standalone replay](rank82-native-form-cost/replay.py)

The subsequent rank-66 extension had three new positive
strata. The native-form estimate was 827,374,530 visits
and the worker completed all three in 827,932,220 visits
and 33.59 CPU seconds. The rank-65 certificate covered
the zero stratum. The exact rank-66 section had no
nonzero vector through 5,685,840.
[Rank-66 extension and independent replay](../../../evidence/b91a0a77023d748528a2917ded20d597acc37a60023bdeab33b0d81dad4dd421.gz)

On 104 / 212 / 1 an exact centered rank-one Gaussian
carry changed the first-16 relative prefix volume by
a factor of 5.34 and reduced the first-40 volume by a
factor of 19.9. Both full frames have the same physical
covolume. The matching two width-48 tours gave squared
norms 17,548,203 for the identity carry and 17,622,941
for the centered carry. Their native times were 27.82
and 27.04 CPU seconds. The independently verified
signed centered word has original HNF coefficient
+6,529 and remains above the strict dimension target.
[Centered carry and exact determinant](../../../evidence/dfbd6448e43d4040adc29e1d4d5aea3d7d8233f539cc17355f8d61fe4a331bef.gz) · [Matched width-48 result](../../../evidence/a72ec253bafa7a788f6a5cd2ae6c3f5bb2d4a2842e812d7a0f8fabb027937a1e.gz)

The six new low-modulus 84 / 258 inputs completed 60
projected tours in 521.91 CPU seconds. On seed 29, the
literal phase-128 readback of the width-84 callback
gave squared norm 6,136,174, compared with 6,253,289
before phase selection. The signed vector has first
HNF coefficient −2,275 and remains 1.44% above the
strict displayed-score target of 6,049,140. The original
audit covers all 199 signed callbacks and all retained
determinant-P frames.
[Rank-84 signed phase and measured case](../../../evidence/792003857507fb4c2fe5fe1874650a2602d683863dac6a6abb6f9258e7953288.gz)

On 84 / 258 / 29, the primitive projection screened
4,632,201 relative labels in the fixed 189-orbit donor
bank. Six labels survived the strict SVP lower test and
34 survived the strict Approx test. Exhausting the 4,386
physical phases of those 34 labels reproduced the
existing 6,136,174 squared norm, with zero strict hits.
The exact screen and original phase reads took 3.02 CPU
seconds on the paid bank.
[Original HNF, exact pair screen and scope](../../../evidence/85d450829c27b17cdc260bb8ea19553d7a014cd10e1254b1593def8c2842cca9.gz)

Three further width-84 tours on the same paid original
frame retained 6,136,174 in both the ordinary and primitive
metrics. The primitive metric applies the integral order-129
projector after the alternating-sign change of coordinates.
The ordinary arm used 28.73 CPU seconds and checked 71,982
physical phases. The primitive arm used 29.99 CPU seconds
and checked 72,498. The best newly observed orbits had
squared norms 7,834,361 and 7,138,219, respectively. This
comparison isolates the change of metric after basis
acquisition. It measures the retained outputs of both finite
tours.
[Ordinary replay](../../../evidence/7f075b5c8d901b182aa7590fcd9593dd32991dced0387a02475327f372ba1f24.gz) · [Primitive replay and exact lift](../../../evidence/56e8aefe21f59523f7e762740fae9d7252a9cd18bc7eab1d3dbd9e5a8fd4084f.gz)

On those three full frames, a shortest phase of every orbit
satisfies the ordinary squared-norm bound after adding any
nonnegative combination of its differences from shifted
squared norms. The adjusted form must be positive definite.
The log determinant of each suffix Schur complement is
concave on this domain. Exact rational directional derivatives
are negative for all 128 nontrivial phases at suffix
dimensions 39, 37 and 40 on the input, ordinary terminal,
and primitive terminal frames, respectively. A single term
thus floors the continuous search-volume proxy at about
\(4.05\times 10^{17}\), \(8.69\times10^{16}\), and
\(1.22\times10^{18}\) on those frames. The bounds apply to
the specified forms and row orders. Pricing used 8.55 CPU
seconds.
[Exact derivatives, frames and pricing](../../../evidence/46fe1bb1b09a51bc77bb5a00c87f1b15f0e140f01a1548667aba21d8b8e7b7f8.gz)

The rank-82 pricing transferred to the same rank-84
fixture. Using the worker's certified integer weights,
the rank-84 preflight selected one rank-61 section
with a forecast of 1,211,730,989 visits. All 16 feasible
nonnegative coefficient strata closed through
6,049,140 in 1,211,753,659 visits and 46.13 elapsed
seconds. The only leaf was zero. The measured visit
count was within 0.002% of the forecast.
[Frozen selection, signed readback and measured work](../../../evidence/1151ad99c920de3b882cc9aa9022967ffbbb4e198bc026bba3040c8efba912cc.gz)

The rank-62 and rank-63 extensions each inherited
the previous section at coefficient zero and closed
three new positive strata. Their measured costs were
709,381,978 and 1,241,731,729 visits in 26.83 and
48.10 CPU seconds. The forecasts were 709,383,719
and 1,241,640,222 visits. Both named sections are
empty through the strict target.
[Rank-62 receipt](../../../evidence/0c41fb9529025f24f56d92fdc10dd3c7cf7cb38024300ccb7a9bff1c97b6e1f7.gz) · [Rank-63 receipt](../../../evidence/05f2de5e8ad843cc4e174e86264ea1485373d4f120ca04a3cb416f49988c3d0c.gz)

A separate relative-pair search fixed 26,140 exact
suffix signatures in the paid ordinary terminal
frame and allowed all integral combinations of
32 free head rows. The order-129 primitive form
closed the family in 4,069,594 visits and 95.98
CPU seconds. Exact readback of 402,222 physical
phases reproduced the existing 6,136,174 grade.
Every returned vector was above both strict targets.
[Exact suffix catalog, phase verification and clocks](../../../evidence/61563372b68160914438a3e57e20e4d111d37dd97d3f4885425c024b21f27d24.gz)

The native version realized the wider 40-row head
on the same basis and donor bank. Independent
reconstruction of all 97,552 formal proposals gave
47,057 admissible tail signatures. Every signature
closed in 567,435,975 visits and 39.69 native CPU
seconds. The 493,038 exact physical phase grades
again gave 6,136,174. The rounded integer form's
volume proxy was 574.16 million visits, 1.17%
above observed. The exact Schur-projection proxy
was 150.17 million. Pricing future runs on the form
actually enumerated reflects the extra volume from
integer rounding of the lower form.
[Native lower-form replay, exact readback and times](../../../evidence/59d17bae34dc08af53656e4ad313b20c79d30137250f2d14bc27022945412223.gz)

The 42-row extension projected the same donor
recipes and recovered each feasible pair of newly
free coefficients by exact two-dimensional
enumeration. Independent scope regeneration
matched 326,927 new 40-row suffixes and 47,057
inherited ones. The native search visited only
the new suffixes. It completed in 1,415,958,408
visits, 0.273% above forecast, and 103.59 CPU
seconds. The shortest new phase had squared norm
9,826,569. The 6,136,174 incumbent lies in the
previously searched family.
[Exact scope expansion, closure and measured clocks](../../../evidence/bd229af7e7f0ae5c4b7988059059e8d56bfd5f3bee2425a1a2fe17d97f4c22a0.gz)

The next 84 / 258 roster selected eight distinct
moduli from 48 fresh seed labels and completed all
80 scheduled tours in 707.71 summed CPU seconds.
All 1,455,765 physical phases were checked. Seed 90
gave the best eligible Approx-band observation,
6,823,273. The strict dimension target was 6,049,140.
[Frozen roster, signed readback and checks](../../../evidence/ba3434a55ef11605e82cb765c447bfdef47c6fc84e9b5f50c7a00a217bdcabc5.gz)

### Rank 88 Approx-SVP replacement

Eight originals were selected by exact HNF modulus from
48 predeclared seeds of conductor 89. The Hooiwagen
cold run on seed 28 produced squared norm 6,396,779
and displayed score 2,529, improving the listed
rank-88 result of 6,400,753 and display 2,530 on
184 / 0. The signed width-88 phase, with first HNF
coefficient +450, verifies on the distinct original
89 / 28 input. The full cold case used 100.54 CPU
seconds and 100.30 seconds elapsed. Independent replay
checked 63 signed callbacks and 91,759 phases.
[Signed rank-88 result and timing](../../../evidence/0d83a93fa650ad1717e690118a56c71e67d1d9e66d2ece86323de399e19e7145.gz)

The other seven original inputs completed their scheduled
cases in 703.92 summed CPU seconds. Independent replay
checked 518 signed callbacks and 696,158 physical phases.
Seed 19 returned the next shortest Approx-band observation,
with squared norm 6,956,974. Seed 28 was the sole replacement
in this modulus-selected roster of eight inputs.
[Completed roster and independent replay](../../../evidence/5931391316f93e78df8a9b9193bfe2b48ca967388208d9f8157630b0fa22794f.gz)

The completed 42-row centered search on that paid
seed-28 frame covered 3,994 exact affine tail
signatures through the strict SVP target 5,849,142.
The prescribed family came from the retained
donors and the sparse tail screen. It used
2,266,375 native visits in 38.69 CPU seconds and
returned no nonzero leaf.
[Exact finite region and timing](../../../evidence/6c0d40063267900994558b8d89317e0c6f01fb321cea31ca92b04371da72c217.gz)

The first 50-row continuation closed 34 selected
affine signatures at the same target. It skipped
683 already-closed 42-row subtrees by exact tail
equality. The new work comprised 7,538,071 visits
in 136.42 CPU seconds and returned no nonzero leaf.
[Disjoint continuation and timing](../../../evidence/2f32b15f9377375ceea79f4a73705f2dd69810b60c2576791443a5d3cedb2658.gz)

The second continuation closed the remaining 3,408
affine signatures. It used 4,751,129 new visits in
114.09 CPU seconds after skipping 1,621 further
42-row subtrees. The two continuations exhausted
the 3,442 affine signatures at the strict SVP target
using 12,289,200 new visits. The 50-row sparse-only
labels are outside this closure.
[Remainder and partition verification](../../../evidence/a04c10ae479a2f60e9f246a3befb6bb7031c86fa54ab7b30dd387a980ad0cd92.gz)

### Rank 80 Approx-SVP queue improvement

On fresh 80 / 164 / 26 the full Gaussian carry and
four projected widths produced squared norm
5,735,283 and displayed length 2,395. This improves
our pending 2,401 and the listed 2,404. The listed
word uses a different original input. The winning phase
appeared 6.94 native CPU seconds into width 80.
The physical run used 119.28 CPU seconds, with
the original chart, carry and compilation recorded
separately. A different phase of the same signed
orbit has squared norm 5,659,146, within the original
SVP cutoff of 5,704,711 and above the strict SVP
replacement target of 4,961,756.
[Both signed phases, original input and timings](../../../evidence/5b2f5f1888788951945890e267b8a051312f57d2e465f029e0122e2931fc9e44.gz)

The strict SVP follow-up used 28 donor orbits
and 62,020 signed single- and pair-proposals.
They reduced to 12,124 signless affine suffixes
passing the exact projected gate with 48 free head
coordinates. The worker closed every named suffix
through squared norm 4,961,756 in 2,792,933 native
visits and 70.47 CPU seconds. No nonzero centered
leaf was emitted.
[Exact identification of the finite family and timing](../../../evidence/8fe5fd595335aea2f05267f2f76c115caee6b4d5b934c0aa188dc2874648e117.gz)

The separate degree-ten CRT trial on 80 / 165 / 0
reached squared norm 6,486,143 after 1.68 CPU seconds
of preparation and 60.04 CPU seconds of physical
search. The two conductors give distinct original
instances.
[Degree-ten chart, signed readback and clocks](../../../evidence/68c3d4b7a7bd586bf706b175d603c27f91b840381dca4f360ffa3bf8e5e50a14.gz)

### Limits of the subfield transfers

The rank-112 and rank-126 comparator receipts used
the downloaded input digest in the SVP table digest
field. The two captures have the same corrected table
digest. The independently verified leader grades are
7,140,685 and 8,007,012, respectively.
[Rank-112 correction](../../../evidence/5e1b045e98d301bdb934302a05c9c2d98d1cee54051a738d580ac312be17c23e.gz) · [Rank-126 correction](../../../evidence/ba80840317203f1b2f611bdd550e8a6e58af5a9b6f90216f62cd90d308bf730d.gz) · [Captured SVP table](../../../evidence/450b882265db9db0f5468e7437701048b3ad56b0b99238a177f3e219547f51a1.gz)

The fresh 120 / 244 / 1 run used a Gaussian coordinate
chart and four scheduled physical widths. Width 84
returned squared norm 19,719,041, above the strict
Approx target of 11,052,300. Width 100 preserved its
first completed tour when it reached the wall limit.
The physical run used 700.28 CPU seconds. An exact
centered lower bound ruled out a gain from all 72,360
tested single-unit moves on the retained bank.
[Original membership, measured stages and unit screen](../../../evidence/d77464779aaf762d58aad16d537b3c178a5ff6afe21c22f65989be82e7590197.gz)

On the vacant Approx input 444 / 669 / 0, a
274-coordinate Eisenstein section has exact covolume
\(P\) and squared existence bound 193,952,290,491
at organizer cutoff 206,432,426,716. The carry
completed all 2,220 bits and preserved the entire
section. Three physical widths lowered the best
retained squared norm from 117,102,582,341,492 to
33,293,762,375,055. The full acquisition used 303.76
CPU seconds. The signed return remains 161.28 times
the cutoff, despite the existence guarantee in the
same section.
[Section certificate, exact lift and signed return](../../../evidence/7f85a05e3df95029d9b4c7fd61587258e2b19d7873b09900c43edb93db67da4f.gz)

On 448 / 565 / 0 a rank-320 quartic section has
an exact existence bound of 10,598,476,658 through
the organizer Approx cutoff 210,287,901,037. The
exact carry used 201.75 CPU seconds and preserved
all 320 directions. The completed physical widths
used 148.80 CPU seconds and returned a signed
squared norm of 13,503,788,909,563, 64.22 times
the cutoff. The carried order also had larger exact
tail Gram products than sorting by shortest literal
length or best phase at every tested depth from
16 through 128. The timed search used the carried order.
[Exact covolume, pivot comparison and signed readback](../../../evidence/c3b92675447a372c3138534aad713f60b4d0c3e5daae696bb9d6b6d37bd421.gz)

On 92 / 188 / 0, a verified width-66 frame
supplied the exact full basis for three
further parity-centered widths. The run completed
148,020,870 projected visits in 129.58 CPU seconds
and retained the existing squared norm 8,077,049.
The exact parity projection puts every phase of
every retained donor at squared norm at least
7,868,786, above the strict Approx target 6,747,006.
[Phase-invariant price and native readback](../../../evidence/a8b0156b945a9798aa01db5afd6b195c441e7ac708aae4a9eed5c022d9e05fb5.gz)

The next eight original 92 / 188 inputs were
selected by determinant from 48 new seeds. They
used 1,060.28 CPU seconds in total. The best cold
signed return was 8,433,668 on seed 41, above
the strict target. A separate finite pair screen on
seed zero tested 4,096 proposed pair corrections in
each of a 36-row original and a 48-row rotated head.
The best explicitly corrected grade was 8,136,961.
Rephasing recovered the earlier 8,077,049.
[Frozen fresh roster and signed readback](../../../evidence/d612f131ba62f3dd6ef3dcff9b4bd4d7200ad41333621f98ce0776f4cb86449c.gz) · [Integral corrections and measured clock](../../../evidence/92139451a233ca5a3a06950ccd78e04666420e5552e6e572debd3f04742167d3.gz)

On eight fresh rank-88, index-89 inputs selected by
determinant from the fixed seed roster, the centered
cold trials used 804.94 CPU seconds. Exact readback
checked 506 signed callbacks and 765,578 phase
grades from those callbacks and saved bases. The
best squared norm, 7,449,430 on seed 99, meets that
input's Approx cutoff and misses the stricter
dimension target of 6,396,778.
[Closest original result and checked phase search](../../../evidence/d788d9ba1a0ef602ff889d5220ebe897b39cecacd43b1e28284cb42aa3758960.gz)

On a separate original 92 / 141 / 207 input, the
full Eisenstein CRT carry took 6.59 CPU seconds.
Eight physical tours and their exact readback
took 132.09 CPU seconds and attained 8,387,539.
This is shorter than the best of the eight new
index-188 trials and above the common dimension
target of 6,747,006.
[Original carry](../../../evidence/1b92ba861dfbd45a06780e23bae3646ccd0c9fd3d7fb1ae497a5b604f4c622b7.gz) ·
[Signed physical return and timing](../../../evidence/1769faf2a8d5ce77d601bce7e00e0e181ab253c8f70482340f504008740764ad.gz)

On 82 / 83 / 108, the phase-46 affine correction
fixes the coefficient of row 63 to minus one. Its
64 free directions include four new tail directions
beyond the previously tested head. Exact Schur
pricing leaves 731 nonzero integer strata. The
native tree exhausted all of them with zero
lower-form leaves in 11.08 CPU seconds and
287,213,629 visits. A separate exact coordinate
box reproduces the stratum list, and the earlier
rank-60 result closes the zero stratum. Together
they exclude a hit through 5,685,840 in this
prescribed affine lattice.
[Exact rank-60 fiber](../../../evidence/76126ca46071a5f9132c91e1a1fd69f0498054f17b68bd0b52cd8a1a79135719.gz) ·
[Exact rank-64 finite closure](../../../evidence/2079fa83ab3eb002d1260239880368937a508e0c33aca5f8010418e7b1af3de3.gz)

On 80 / 164 / 26, the 52-coordinate centered head
closed the selected 23,129 signed-pair suffixes
through the strict SVP target 4,961,756. The run
used 759.56 CPU seconds and 30,156,639 fresh
visits. Exact inheritance skipped 12,124 subtrees
and 2,780,809 previously paid interior visits.
The selected family contains zero qualifying words.
[Independent membership, suffix coverage and measured clock](../../../evidence/03aeb409877f2c528dd015813c888e73796891f2f2e7874cc6ce127d3254eb29.gz)

On 96 / 288 / 160, the degree-two Eisenstein
projection measures half the mean physical squared
norm over the 144 phases. Each packet contributes one
of \(a^2+b^2\), \(b^2+(a+b)^2\), and \((a+b)^2+a^2\)
in equal proportions. The hall score uses the shortest
phase. The projected search completed eight tours with
221,340,201 visits. Its best signed squared norm was
9,532,617, compared with 8,515,007 from the earlier
physical search on the same input. The earlier
vector also had a smaller projected norm.
[Exact packet map, measured search and signed replay](../../../evidence/be3ec819ee5700bf4e865812b8951ac2e859b718f73ad7dcd378e963e880cda2.gz)

A fresh 96 / 312 / 217 input completed its
determinant-P Eisenstein carry and eight physical
tours. Exact readback checked 47 callbacks and
216,996 phase grades. The squared norm 9,521,036
is 0.20% below the earlier index-312 seed-zero
result. The strict dimension target is 7,025,150.
[Exact carry and signed readback](../../../evidence/d23d065e0d0b9f50c0f747883bd1afd7edc0c2e6af8b18f121778da0362e3113.gz)

On 100 / 101 / 78, a single integer exchange
retained the earlier transient vector in a full
determinant-P basis. All four width-96 and
width-100 tours used 203.21 CPU seconds including
the wrapper. The exact replay of 131,805 phase
grades attained the existing 10,439,282. The
strict Approx target is 8,835,756.
[Integer exchange, signed replay and timing](../../../evidence/d6ca493e29d3051ae48538902fde526649726b9f182beab800515420dcb06207.gz)

On fresh 104 / 318 / 34, the Eisenstein CRT carry
reached a full determinant-\(P\) basis in 9.10 CPU
seconds. The physical search used 217.34 CPU seconds
and reached squared norm 11,850,403. The earlier
seed-zero search on the same conductor reached
13,597,254. The strict dimension target is 7,820,412.
[Original lattice checks and signed readback](../../../evidence/975df373764c551e547cbecd15a82fc456e6737064f03c5e7aa496bc5cdea378.gz)

On 110 / 121 / 1, an exact relative-phase screen
covered 170,089 nonzero signed uncorrected pair
labels. Subtracting the 11 residue-class means in
the padded coefficient frame gives a shift-invariant
squared lower bound of 16,349,396 on every label's
physical phase. The earlier single-word grade was
13,385,517. The screen used 1.31 CPU seconds on
the already acquired donor bank.
[Exact correlations, signed checks and scope](../../../evidence/32c19d0c2b886bdd54ca40e7c65a8ab19844fa6509b760fb06207af1a9e08ec3.gz)

On 204 / 618 / 0, exact phase scoring of the paid
width-78 frames found a shorter representative with
a coefficient of minus one on an existing row. Its
replacement and reorder preserved determinant
\(P\) and all original membership checks. The signed
grade improved from 232,180,997 to 231,454,037 in
8.84 preparation CPU seconds. The subsequent
175.70-CPU-second warm run retained that word.
The strict Approx target is 129,834,630.
[Verified phase exchange, signed vector and timing](../../../evidence/718da2d585f1a2f8a6bf8c75022229a5a1305f7f137e125d8f0a350923c35da4.gz)

On fresh 184 / 470 / 24, the exact degree-four
chart and precision carry verified all 184
organizer rows in 11.57 CPU seconds. The physical
run used 410.24 CPU seconds and reached the
wall limit during width 86, after two tours
each at widths 54 and 70 and one at width 86.
The signed squared norm 154,990,006 arose in
the second width-86 tour. Exact readback checked
60 callbacks and 1,065,960 phase grades. The
strict replacement target is 52,831,092.
[Original basis, signed result and timings](../../../evidence/48241a36eb9e5473516df44721fa5c189a7499f72f6afb653885988a7c772bdc.gz)

On 624 / 785 / 0, the quartic construction
preserved a 384-coordinate section with an
existence ceiling of 284,946,123,949. The
organizer Approx cutoff is 407,406,938,305.
The three physical widths used 224.42 CPU
seconds and attained 3,550,283,091,685,218.
[Section certificate, signed phase and measured search](../../../evidence/155668fc5a6ce4f01496f08a13b6b4c95eabe623aaf748a4a83e0112ea71f42e.gz)

On 648 / 981 / 0, an exact Eisenstein carry
preserved a 396-coordinate section with an
existence ceiling of 344,734,283,841 through
the organizer Approx cutoff 440,249,414,764.
After 750.83 CPU seconds of carry, the
three physical widths used 203.56 CPU
seconds and attained 4,204,651,328,176,692.
[Section certificate, signed phase and measured search](../../../evidence/ddfbaf0aa86640dbb0c4564fb0e71fbc17f5703736f119adf4e920b9386c30bf.gz)

On 204 / 618 / 47, the authenticated fresh
Eisenstein chart and full carry took 44.23 CPU
seconds. The physical wrapper used 453.68 CPU
seconds for two completed widths and the guarded
width-76 stage, with 88 signed callbacks and
846,660 exact phase grades. The squared norm
325,655,469 clears the organizer Approx cutoff.
The strict dimension target is 129,834,630.
[Exact full-frame carry and signed search](../../../evidence/033e0f0adff48c6583f4d423ece689ef318036297a645e972905cbee01daf4b9.gz)

On the paid 448 / 449 / 0 width-144 frame,
32 independent rotated directions extend the
rank-256 section to a primitive rank-288 section.
The corresponding squared existence ceiling
changes from 25,448,785,627 to 56,085,486,981.
Both values are below the organizer cutoff
210,287,901,037. The smallest exact floor of
the 32 new centered projected pivots is
266,175,898,149. For any tuple using a new
direction, the last such coefficient is a
nonzero integer and its pivot alone exceeds the
cutoff. The centered lower bound holds in every
phase. Saturation contributes zero additional
classes. Thus a search at the cutoff can stay in
the earlier section on this enlargement.
[Exact pivot and primitivity checks](../../../evidence/556a33dfb6acdc5935d993b6f12ca214d672553be34f341fc1b5b6908c98f55f.gz)

A separate rank-448 test combined the paid width-112
and width-128 bank with disjoint width-144 words in
the same rank-256 section. An exact parity check
produced 5,050 signed half-pairs in 1,311 tail classes.
Integral head refinement evaluated 128 named classes
and verified the resulting words in the original HNF.
The best halved and unscaled results had squared norms
1,492,651,228,948 and 1,390,362,779,410. Both missed
the original organizer cutoff 210,287,901,037. The
comparison used 23.36 CPU seconds on the paid bases.
The integral head contributed over 99.95% of the
centered squared cost of each winner.
[Exact parity, matched controls and original readback](../../../evidence/d47a8fcdd0c47bd53c23c091715eea463cda3619aa2f975c5a031d12172e1d2c.gz)

### Rank 82 SVP result by early quality screening

Eight fresh conductor-83 inputs received the same
centered widths 42 and 54. The exact readback then
selected two original full bases by squared score
relative to the strict target. Seed 313 placed first
by observed quality and third by determinant.
Seed 309 had the smallest determinant.

On 82 / 83 / 313, the second-stage width-76
callback reached squared norm 5,643,104, displayed
2,376. The earlier listed result had squared norm
5,689,547 and display 2,385 on a different seed. The new
input's organizer SVP cutoff is 5,882,283. Exact
reconstruction from the native checkpoint confirms
phase 14 and first HNF coefficient minus 231.
The callback arrived 6.49 native CPU seconds into
width 76, after 27.16 native CPU seconds at width
66 and an eight-case screen with 91.61 CPU seconds
including its exact selection.

The whole stock-free study used 294.03 CPU seconds
and 293.12 seconds elapsed, including both retained
continuations. Verification checked 467 signed
callbacks, 139 complete basis occurrences, and
984,795 exact phase grades. Seed 313 was the only
input to clear that SVP target. The 18 December 11:04 UTC
capture lists a new leader on conductor 83, seed 17,
at squared norm 5,438,040 and display 2,332. The seed-313
result remains archived. Its squared minimum is open.
[Original input, signed acquisition and measured clocks](../../../evidence/27b804295424bef47325cc6400d709674a10d847353b49a53fe3d2384368df6d.gz)
· [Organizer SVP hall](https://www.latticechallenge.org/ideallattice-challenge/svphalloffame.php)

A complete cursor traversal on 52 / 53 / 138
certified squared minimum 3,441,717 with exactly
two opposite shortest words. The earlier Hooiwagen
witness on the same input had squared norm
3,519,997. The kernel used 388,679,867 visits
in 20.53 CPU seconds. The proof and all signed
leaves refer to the original full determinant-P
basis.
[Full original search timing](../../../evidence/d01d9d0825b460277377ea787e3cb709e2f74aaffad103992f68beb1d11e7cf5.gz)

On 52 / 53 / 59, the earlier signed squared norm
3,799,177 was 3,385 above the organizer SVP
cutoff. A complete Hooiwagen traversal found six
opposite pairs inside that cutoff and certified
the full original minimum of 3,776,240. The two
shortest signs have first HNF coefficient plus or
minus 642. The full native run took 61.32 CPU
seconds and visited 1,153,021,011 nodes.
[Original closed-ball timing](../../../evidence/3a736cdcf54e4767a46032736df27b8d6beef647325ff8c5ed657a69c95428b3.gz)

On 88 / 89 / 28, a fixed-support search closed the
centered ball at the earlier strict target 5,849,142
for exactly three nonzero coefficients after row 42.
Two exact enumerations agreed on 55,231 antipodal
tail labels. The search reused 4,534 labels covered by
the prior row-50 search and closed the new 50,697 in
23,000,656 native visits and 2.88 CPU seconds. There
were zero leaves. With the earlier support-zero,
one and two checks, any word through that target
needs at least four such coefficients in every phase
on the same full basis. The current stricter target is
5,786,430. The full shortest-vector problem remains open.
[Original frame, tail certificate and exact readback](../../../evidence/c809f2a093ea59684afea73d62846ea72b30cdf659c4690fb7ea9d7c36b45760.gz)

The same rank-88 frame then closed exactly four
nonzero tail coefficients through 5,849,142. Independent
ellipsoid and coordinate-box counts agreed on 592,466
opposite-pair labels. The earlier row-50 search covered
12,058 labels. The native run exhausted the remaining
580,408 in 115,721,324 visits and 22.55 CPU seconds,
with zero leaves. Exact look-ahead pricing took 162.39
CPU seconds before the native run. Every original word
that could replace the current leader therefore uses
at least five tail coefficients in every signed phase
on this basis.
[Four-coordinate certificate and measured costs](../../../evidence/26e3dd1cc6e2f5e3b30b32c7824bb0ad84c3eac9ed896e982a9446b7ea897805.gz)

At the current squared target 5,786,430, fraction-free
elimination on five-coordinate minors of a certified
Schur lower form priced all 1,370,754 coordinate sets.
It found 3,653,203 sign-canonical candidate tails and
completed pricing in 18.52 CPU seconds. For comparison,
a direct support-constrained triangle price reached
800 million nodes before finishing. The combined new
price and exact 42-head search closed in 45.13 CPU seconds,
including 423,742,870 head visits, with zero leaves.
An independent rational Schur check verified both lower
forms in the same original frame. Every vector through
the current target uses at least six tail coefficients
in each signed phase. The ambient minimum remains open.
[Verified five-coordinate exclusion and benchmark timings](../../../evidence/227ef3d2b485a3242c753a071f5f72e58be36cecd37b66ecbe16922cc01c29b2.gz)

On 80 / 164 / 39, the signed SVP result reached
5,082,523 against the strict dimension target
4,961,756. The rotation-invariant lower bound excludes
all phases of that word at the target. The follow-up
kept 50 head rows free and completely priced 3,146
repair cosets with at most two changed exterior
coefficients. It visited 9,714,354 native nodes in
231.91 CPU seconds and returned no new leaf.
[Exact repair and phase scope](../../../evidence/a1cbebb747baca11bb4d7d6f264462a4b8c825e1f3aa4dc4c794381329cd903c.gz)

Widening that repair to 54 head rows reused all 3,146
previous empty cosets and removed the known donor class.
The certified integer lower form retained 99.5% of the
exact Gram–Schmidt weights. The native worker closed all
194,963 new tails in 113,681,006 visits and 10.31 CPU
seconds with zero leaves. Completed pricing and independent
replay are charged separately. The exclusion covers the
prescribed repair family on seed 39.
[Verified widening, budget and previous closure](../../../evidence/8b922e11ba22d8796267db9a1d8aab672cd01b5f1d6551e52e993bd888f38242.gz)

The 56-head extension removed those 198,109 covered
labels and closed all 1,054,048 new repair cosets. A
forecasting error in the residual-radius exponent caused
the first node guard. After correcting the forecast,
the search resumed at the first unfinished tail. It
repeated 6,128 visits on that one tail and completed
332,273,361 distinct visits with zero leaves. Pricing,
preparation, both native calls, streaming and independent
replay used 229.31 tracked CPU seconds. The exclusion
still concerns the prescribed two-exterior-correction family.
[Verified continuation, exact remainder tape and clocks](../../../evidence/065656003885e75a0a777e391c6ffa369f86f9beb1eed63a5519e002c2753235.gz)

On vacant rank 820, conductor 913, seed zero, six
exact descending size-reduction blocks resolved the
bit-499 arithmetic guard. The worker accepted a new
shift-421 checkpoint in 47.29 CPU seconds. A single
unchanged native pass then accepted bit 500, with exact
replay included in 21.76 CPU seconds. Eight further
standard passes reached shift 412 in 72.61 CPU seconds.
Each checkpoint passed the 500-row original HNF check.
The smallest squared basis row fell from 907 to 898 bits
over the eight-pass run. This is verified preparation,
with no physical search or qualifying word.
[Guard closure](../../../evidence/4ca4b4c5cd9bfad98db74f8bfb8f8990d97630d4971c8e6799a43d0a504e9210.gz)
· [One standard pass](../../../evidence/6792091a866816cf793674e8129c7e3c8ab3895faf603b2b3eeb0dec1babc170.gz)
· [Eight standard passes](../../../evidence/40aa4cf2de58c7c84a6b32f2ca96b9ef701c37b50155d28584df5ab62833e9a0.gz)

Grouped exact checkpointing then took the same rank-820
section to shift 388 in 24 stages and 118.30 CPU seconds,
and to shift 340 in 48 more stages and 106.65 CPU seconds.
The smallest squared basis row fell to 851 and then 756
bits. The next continuation accepted 42 stages through
shift 298 and stopped at the mantissa guard at 297. A
checked intermediate at shift 304 has the shorter row,
at 686 squared bits against 740 at the terminal checkpoint.
Both full frames have the original section determinant.
Row norm and completed carry depth are distinct measures.
[Shift 388](../../../evidence/0fd7ad308f9c74267af04d187dfd03246e1e7a9edfffb818415aad7446481353.gz)
· [Shift 340](../../../evidence/d4668bee0fca602d7f08b260853a10f3fcb54a9ffcd28e159866c613a8e64956.gz)
· [Guard and two original checkpoints](../../../evidence/5bba51ea7b3094b2e10feeca7940356d9b611d55e3dc5c8b01a75b66b29f18a2.gz)

A direct seven-shift look-ahead from the better rank-820
checkpoint accepted shift 297, with all 500 original rows
and the section determinant checked. Its shortest squared
row was 749 bits. A separate exact row repair on the guarded
path gave a 703-bit squared row and left 40 wide initial
quotients, down from 42. The two arms cost 113.73 CPU seconds.
The 686-bit row at shift 304 remains the best verified
prepared grade, and shift 297 remains the furthest completed
carry in this comparison.
[Two exact branches and measured native and replay costs](../../../evidence/46f141d131ef410baa3424f01c38615cbad147305b05dba89df1afe71e203faa.gz)

An exact relative Bézout certificate lets the shift-304
packet enter the completed shift-297 basis by a determinant-one
row change. All 500 original rows verify and the inserted row
restores the 686-bit squared grade. On the unchanged shift-297
truncation, the untouched, inserted in place, and front-inserted
bases require 47, 48 and 69 wide initial quotient pairs,
respectively. Their widest pairs need 65, 69 and 97 bits.
Preserving the best physical row is compatible with the exact
section. Both insertion orders exceed the native mantissa
limit, and keeping the packet in place incurs fewer wide
quotients.
[Original packet transport and ordering charges](../../../evidence/6ea1ecbf9b9745e35d336450a303458fd911978d5f576c4633740f4548dba95d.gz)

On 84 / 258 / 29, two successive one-row extensions
of the closed rank-63 section reuse the corresponding zero
stratum. Each includes all three positive coefficients of
the newly added row. The rank-64 section closed in
2,091,458,423 visits and 81.75 CPU seconds. Rank 65 closed
in 3,479,668,667 visits and 136.02 CPU seconds. Neither
contained a nonzero vector through 6,049,140. The price
predictions differ from the measured counts by less than
0.03% on both searches. These are exact proper-section
exclusions on the named original basis.
[Rank 64](../../../evidence/18d32824a0498bae827c55ede688ffc85ef1892054a92f4a5c9afd84828541f4.gz)
· [Rank 65](../../../evidence/b9882b502c89b3d4fb0e7257fdfd6c8e828a235bf1289e72f82f32b88b2fa5e6.gz)

The rank-66 extension closed another 5,766,412,596
visits in 228.37 CPU seconds, with no nonzero word
through the same target. Its section price was within
0.05% of the measured visits. The incremental experiment
checked only the three new positive strata, reusing the
complete rank-65 proof when the added coefficient is zero.
[Rank 66 extension](../../../evidence/b5cdb7f71fb19caa1b4121b55ab1ecae44187b4b7cea91f2441ba5eca7280ec0.gz)

The same selection rule extended the original rank-84
section to rank 67. The forecast was 9,526,399,420 visits.
The three new strata closed in 9,531,122,165 visits and
377.56 CPU seconds, with no nonzero word through 6,049,140.
[Rank 67 extension](../../../evidence/490c96eeb544086c46955d6215f60b9105fa39bbce77982f45692b976c4625a0.gz)

The separate original 64 / 160 / 4 proof closed the entire
organizer lattice through squared norm 3,899,973. It
reconstructed exactly the two signs of the Hall witness.
Four disjoint resumable antipodal cursor intervals
exhausted 94,717,277,735 nodes. An independent verifier
checked all 54 cursor receipts, the determinant-P basis,
positive lower form, and both shortest signs against the
original HNF. The four workers used 5,332.73 summed native
CPU seconds in 1,446.80 supervisor wall seconds across two
windows. The prior 20-billion-node guard contributes zero
coverage to the completed proof.
[Full original certificate](../../../certified-minima/assets/4a4dc8467a80f8c76c17db412155b36f47ffcc720328995ebdf74e1db6e4c3e0.json)

At rank 78, eight fresh conductor-79 inputs received the
same stock-free width-40 and width-52 screen. Within this
screened group, the determinant scale `P^(2/78)` varied by
0.305%, while the best squared readbacks varied by 17.97%.
The two highest determinants in the group gave the two
best early words. Widening those two frames produced an
Approx score of 2,377 on seed 431 against the public 2,378.
The queued 2,375 remains shorter. The same orbit gave an
SVP score of 2,326 against the public 2,206. The whole
cohort used 213.84 CPU seconds, and all 79 phases of the
reported word were verified.
[Seed 431 readback](../../../evidence/143f0926ff5f4eed720a8c38cc4031a6e4a220314568fae78b6d87a669e6bdb1.gz)

At rank 100 the eight new conductor-101 inputs had
21.27% spread in early squared scores for 0.40% spread
in determinant scale. The two continuations tested the
prospective lowest determinant and the best measured
early score at equal wall allowances. The lowest-
determinant seed ended with squared norm 11,450,475,
ahead of 11,891,977 for the early-score pick. It reached
a later tour. Both missed the Approx replacement target
8,835,756. Independent replay through two width-64 tours and
one width-76 tour on each seed gives the same two grades.
Both appeared by width 64. The matched prefixes used
56,228,336 and 55,271,065 visits. The ranking therefore also
reverses at an equal completed schedule on these two inputs.
[Lowest determinant](../../../evidence/2a61acb3c595918d95876346b3bc9b68eb8ba060955be2f5c8100f9f9c5fc80c.gz)
· [Early-score selection](../../../evidence/b061e20fa1d94f09540fc5ffbc0cbe144b0ecca233b499b2662bc843af1d4dcb.gz)
· [Matched completed tours](../../../evidence/4ebf839ab57e182a6a87ea7171537fd887aa20b56a3f66fcaa97978fd722cbac.gz)

On 110 / 121 / 1, subtracting the eleven
residue-class means gives an integral embedding
scaled by 11 and preserves the rotation-invariant
primitive norm. The independent decoder recovers
each original coefficient from its difference
with the omitted coordinate in that class.
Both metrics began with the same verified paid
width-94 frame. Their matched width-104 tours
used 29.34 and 29.27 native CPU seconds. The
ordinary and primitive metrics' best new orbits
had squared norms 15,981,665 and 14,928,524.
Both retained the prior squared norm 13,385,517.
[Ordinary metric](../../../evidence/def34ab93d447f05ca255439e0323cb3977806ee7f1b7419510ec163489cb492.gz) ·
[Primitive metric and inverse](../../../evidence/f9d11500994eee143fd08cf6b16e08fbc71e23405678abc86d5f1f963119b9ed.gz)

## When to change the search

On rank 656, index 1660, seed 0, the Gaussian carry
returned a verified 406-row original section at shift 109.
The 319.41-second continuation made 1,007 range refreshes
at shift 84 and retained the identical checkpoint. Exact
descending size reduction without swaps stayed within range
even at shift 84. A single deliberate reveal at shift 108
completed all 203 relative rows in 596 updates and 198 swaps.
The integer determinant and all 406 original lifted rows
checked independently. This gives a schedule control at an
arithmetic obstruction. The new checkpoint's shortest row
was 1.511 times longer in squared norm. Precision accepted
and best original squared norm therefore need independent
tracking on this input.
[Guarded continuation](../../../evidence/6b2f2464690b131afe9db8a47a034227d27074c8ab031e92f15b44995922844f.gz)
· [One-bit reveal](../../../evidence/6fadc828a8e218332749702dfa96155c95dfddf233ade978b2f33ee9a73a5e1e.gz).

The next 13 one-bit reveals reached shift 95. At shift 94 the
worker used all 16,000 allowed steps, with no arithmetic range
failure. Replaying the identical descriptor with 48,000 allowed
steps completed in 16,539 steps with the same first swap. A
further one-bit sequence reached shift 74 before the next
16,000-step guard at shift 73. The 37.32-CPU-second replay and
continuation retained two independently lifted checkpoints. The
best checked signed row from the guarded branch fell from a
237-bit to a 193-bit squared norm. The guard still leaves the
prescribed computation open.
[One-bit continuation](../../../evidence/9d798793d6832c21c958cc10b106be885b97c3eb2e778676a5c033ec2bd1e0f6.gz)
· [Identical-descriptor step-budget test](../../../evidence/07719f27240fc3d1dd7d403b1d406ce0a62d9347f73c91c846412c328a5cff82.gz).

An automatic continuation then used one-bit steps and permitted
one unchanged 48,000-step replay after a measured 16,000-step
exhaustion. It travelled from shift 74 to full precision
in 128.09 CPU seconds. All 406 lifted original rows, the
basis determinant, and signed readback passed independent
checks. The completed frame reached the projected width-48
search and returned squared norm 82,386,147,567,874,718.
The tour reached its wall limit after more than 28 million
projected visits. Its best signed word stays above the
organizer cutoff. The experiment isolates the carry recovery
from the cost and quality of the physical search.
[Adaptive carry and timings](../../../evidence/39c265b5c708cb60b936444e7dadbec7c0e986f74bde153fc13e377852a62176.gz)
· [Physical readout](../../../evidence/02b469c1111a6136f391871a4a7908dd894389f8c1acd832ea6eb77591fd0da1.gz)
· [Independent callback audit](../../../evidence/20739f7e69cd79663e67cf68362a36050041e66e9bec02fd61810dad872e9430.gz).

On rank 688, index 865, seed 0, the resumed order-five
carry advanced from 1,578 to 1,654 accepted bits in
118.37 additional CPU seconds before its fixed-precision
guard. The verified shortest tested phase dropped from
a 347-bit to a 199-bit squared norm and remained above
the Approx cutoff of 496,170,307,048. Each checkpoint
retained all 424 original rows and determinant equal
to the organizer modulus on that coordinate section.
[Cold phase readback](../../../evidence/1f095790b818a92482913a9501166382c078c4d34bd5abbb6c359818e0e95b12.gz)
· [Resumed phase readback](../../../evidence/a3e47164ae42824905f05acb12e88e70b1eb81eb412e24f17b689fd78d7bc90d.gz).

On rank 684, index 1083, seed 0, the full precision
Eisenstein carry produced an exact 420-coordinate section
with a proved nonzero squared-length ceiling of
326,997,859,495. The three subsequent physical tours
completed in 334.57 CPU seconds and lowered the best
verified squared norm from 30,294,263,530,901,434 to
9,284,116,609,317,398. That is still about 18,944 times
the organizer Approx cutoff. The determinant certifies
occupancy. The physical returns measure whether the
current search can find it.
[Original carry and three physical tours](../../../evidence/0c1792dbf1164e2b721c8cff534b3427cf13d34e294cdac62fb03e1790a10c2e.gz).

On rank 72, index 182, seed 96, the complete homogeneous
60-row section contains exactly the two opposite signs
of the queued squared norm 4,425,024 through that cap.
Seven disjoint cursor intervals used 676,883,321 visits
and 43.60 native CPU seconds. The separate outer
coefficient pair ±3 closed empty in 377,119 visits
with the intervening eleven tail coordinates fixed to
zero. Both scopes lie inside the original lattice.
A separate exact test closed the entire ambient stratum with the last basis coefficient equal to ±4 in 3,501,731 visits and 0.223 native CPU seconds. The remaining strata include the central region. On this frame, every admissible nonnegative mixture of phase forms retains a depth-31 continuous-volume contribution of at least 458.4 billion. Full coverage calls for geometry beyond that phase family.
[Ambient extreme-stratum proof](../../../evidence/12dae779d8cd5774bc252ab265794bd0fbf8a33ca18f0975fc5825c53da31cdb.gz).
[Exact section and affine fiber evidence](../../../evidence/f31370db4c4d6ff2a8d764fbeacf15b0f09309ca0d069991b1ee752596170bfa.gz).

The smaller composite inputs at rank 460, index 517, seed 0
and rank 468, index 553, seed 0 both reached full-precision
carry and completed three physical tours. Rank 460's
310-coordinate order-eleven section has an occupancy ceiling
of 32,844,453,551 and a measured return of 42,555,320,001,413
after 362.95 acquisition CPU seconds. Rank 468's 336-coordinate
order-seven section has an occupancy ceiling of 10,029,151,590
and a measured return of 29,460,881,837,855 after 330.81
acquisition CPU seconds. Their best returns were about 192 and
129 times their respective numerical Approx cutoffs. These
runs retain every measured stage and the literal originals.
[Rank 460 original and signed returns](../../../evidence/6bba177816c365f461c74afd872e593af3f16f9654e854afbb504ab4685b6ca6.gz)
· [Rank 468 original and signed returns](../../../evidence/d0e2177b03a4106de5a8ad9394b1067de044857fea5179ceb3427169f6711d9e.gz).

The rank-460 support comparison retained the same original HNF
and the same complete width-42 schedule. Adding the remaining
60 literal coordinates improved the best callback phase by
28.00% in squared norm and the best terminal-row phase by
9.98%. Native CPU rose from 109.95 to 177.40 seconds, and
projected visits rose from 24,030,361 to 43,238,908. The
wider section later returned 37,746,720,219,711 before its
width-54 wall limit.
[Matched width-42 callback and terminal grades](../../../evidence/365c597a7eee115cb406f3ab486d1dc9414075c473caee0ee96d36e45c146f11.gz)
· [Wider section timing](../../../evidence/e3cdc698292f865976ad6e4dc9a0df32f7cf38433c63318d6d23aac53710029e.gz).

For rank 468, both width-54 arms used the same paid
336-row start and a complete native schedule. The best
starting phase was 164,160,598,218,008. The ordinary and
centered metrics returned 58,859,940,843,950 and
73,350,810,357,317 in original squared norm, respectively.
The centered arm used 64.56 native CPU seconds and
4.57 CPU seconds for its exact embedding. The ordinary
arm used 75.65 native CPU seconds. The centered metric
cut native time while its shortest callback was 24.62%
longer in squared norm.
[Matched original phases and metric timing](../../../evidence/137269a881258ce7a44684efcc17fe5a50b14f5324ab839745b164abe8466ca0.gz).

The same replay rule transferred from the Gaussian chart
to the order-five section at rank 688. Exact static pricing
verified that three saved starting descriptors fit the
arithmetic. The first request at shift 72 had exhausted
16,000 steps, and subsequent arithmetic guards used
different descriptors. Replaying the byte-identical
first request completed after 29,206 steps, with all
424 original rows and the section determinant independently
verified. Its best tested signed phase was 30.75 times
shorter in squared norm than the earlier shift-73 word
and remained above the organizer cutoff.
[Static pricing](../../../evidence/b1625005233b7d6c41b5819469afcdb5b56db7d3640c80b5cb3767435d4917af.gz)
· [Identical order-five descriptor and signed readback](../../../evidence/3796854e95eb81396dc63fbe7e44bc7b58ed8a7c7c9e2ae01fef5fda19fc20e2.gz).

## Completing a tour by reducing exact readback time

On rank 688, index 865, seed 0, the one-bit carry completed
the original 424-row section. The bounded scalar W48 route
spent 133.50 CPU seconds on input and exact phase setup.
That left 11.56 native CPU seconds before the stage wall
limit. The same signed starting minimum was reproduced by
the [batch phase scorer](batch_phase_readback.py), which
priced all 366,760 starting phases in 0.913 CPU seconds.
Its separate verification against five full FLINT reference
rows also passed.

The batch update keeps each coefficient below the proved
signed square bound and adds the two 32-bit words of each
square separately. Their row sums fit in signed 64 bits,
including the carry into the high word. Integer comparisons
then use the two words in order. When a coefficient exceeds
the bound, the first excluded phase and all remaining phases
are scored with exact arithmetic on the original polynomial.
Both paths retain the original coefficient vector for the
winning phase and check its grade and HNF membership.

The full batch arm used the identical native descriptor and
completed W48 and all 757,740 input, callback, and terminal
phases in 105.37 CPU seconds and 105.34 seconds elapsed on
the paid frame. The scalar arm used 149.20 CPU seconds and
149.21 seconds elapsed before its native stage limit. The
full tour made 98,445,473 projected visits and 393 insertions.
The first 13 signed callbacks agreed exactly. The batched
arm reached original squared norm 76,710,448,505,407,340
compared with 196,513,541,121,718,167 from the scalar arm.
The initial batch-only repeat completed the native tour
and hit its outer limit during scalar terminal readback.
Batching that terminal stage reproduced the same 28 native
callbacks and terminal frame and finished the readout. All
three routes are measured separately. The best signed word
remains above the organizer cutoff.
[Matched descriptor, signed results and measured clocks](../../../evidence/5a99b3de6a8fe140cc07a3c4b0a946109a9fc7754d6bf5880b4eb0d27151c920.gz).

At rank 460, the full 460-row tensor chart used 451 literal
coordinate axes and nine cyclotomic reductions. Its omitted
coordinate minor has determinant minus one. The independently
verified chart spans the full original organizer lattice.
The full section's Blichfeldt ceiling falls to 58,662,329 in
squared norm. The same complete W42 tour took 267.64 native
CPU seconds and gave squared norm 141,534,558,192,827. The
370-row comparison gave 121,427,313,714,075 in 177.40 native
CPU seconds. The wider and full-rank wrapper originally
read the 310-row frame for its input range check. Checking
the actual frames independently found 30-bit coordinates
for both runs. The original HNF and all signed grades were
verified on their actual frames.
[Full-rank carry and readout](../../../evidence/77fd64e938370e50f8ec3ba87a96017a57affda2b37063e56ff9895472051c87.gz)
· [Three complete matched tours and input range readback](../../../evidence/30a7661666a521a0a5db9067a035ff216fc0c78dee16219dba698b87075a0dd7.gz).

## Fixed suffixes, finite phase screens, and basis completion

The rank-78 search at index 79, seed 20, closed 55
sign-canonical suffix classes. It allowed the first 52
basis coefficients to vary freely and at most one nonzero
suffix coefficient of arbitrary magnitude. The only nonzero
leaf yielded the posted Pieske orbit at squared norm
4,865,024 after phase readback. The exact target
4,865,023 included potential same-display improvements.
The 32,944,186 visits took 1.86 native CPU seconds after
7.04 CPU seconds of exact preflight.
[Closed suffix classes and original signed readback](../../../evidence/f174b01251604b9cb95828f4c5ea062253a89b68a1960eba5261d1d0b589d41b.gz).

At rank 80, index 164, seed 39, a 50-row free head
closed 81 new donor-tail classes through the strict
display cap 4,961,756 in 4,460,636 visits and 0.34
native CPU seconds. At rank 84, index 258, seed 29,
sixteen selected affine fibers outside the previously
checked rank-67 section closed through the Approx
replacement band of 5,982,077–6,049,140. The latter
readout took 7.70 CPU seconds, including 1.25 CPU
seconds for 20,173,824 native visits, after 58.35 CPU
seconds of successful preflight. Both original lattices
still have unsearched suffixes.
[Rank-80 donor tails](../../../evidence/0b653de83af3c4b9bc4547bb219160d90ccb1e2086bfc31b370b784e684b28fb.gz)
· [Rank-84 affine readout](../../../evidence/02fd2bd8021ee3a07a5883fef8bd72270b1db35b8933dc03e7f1f6b57e84aeb9.gz).

Four finite cyclotomic multiplication and exact-division
screens checked 2,303,112 physical phase grades on the
rank-80, 84, 460 and 476 originals. We tested differences
and geometric sums of powers of the cyclotomic generator,
as well as sums of two powers on the odd conductors.
The prior signed grade remained best on each fixture.
[Rank 80](../../../evidence/75e7a50259a8ba54ca6033bbd3b9a3af1ed0ddf5b4bed7baa9aa031296c82847.gz)
· [Rank 84](../../../evidence/59c2c227f507f4db203b0588731ec23c350c5eddccc17c2dc0ad9625e4c0e7f2.gz)
· [Rank 460](../../../evidence/b704eeba5474c0c18f7bb9f6a5aa3188d12e1dc1273ed8e19aa5c8c0c37a60c2.gz)
· [Rank 476](../../../evidence/e8df7c0ea2fb9fee72de10927de0658554c622936a9fe59f7f711dc66bd15dd8.gz).

At rank 480, index 723, seed 0, the complete 348-row
Eisenstein coordinate section has a certified nonzero
occupancy ceiling of 8,601,442,287 in squared norm.
The completed widths 46, 60 and 74 produced
18,878,851,019,133 in 569.89 cumulative acquisition
CPU seconds, above the Approx cutoff of 241,002,370,089.
The transient improved the best starting row by 8.12%.
The single pivots and tested paid-row pairs yielded no
unit minor. The subsequent exact search of 38,632
coprime coefficient pairs gave determinant-preserving
Bézout completions. With the transient first and
companion last, the best increased the normalized
leading-78 squared scale by 2.75%, above the 1% limit
set for launching width 86.
[Complete physical trial](../../../evidence/332a5e1bcd82f0193277ac49dd3d013f97fa43021ffffb2ace429fad4c4b123f.gz)
· [Unit-pivot gate](../../../evidence/12e7758f0a8fecead95fa1afd84c08d3ca60bbd48f0df0b88be63e17df948d8c.gz)
· [Exact Bézout completion gate](../../../evidence/4465dfe9cf89df0d3e0a930b5215e186bd209e825ffe2ddde18a916b08747b0f.gz).

The best of 20,713 exact single exchanges in the
minimum-norm rank-480 completion reduced the leading
scale increase from 2.99% to 2.03%. The determinant
and starting-row improvement both survived. Pricing
and independent replay used 17.02 CPU seconds. The
1% limit still ruled out the proposed W86 run.
[Exact single-exchange replay](../../../evidence/316c2f3abde0299cf2a3dd9072e4c59f46e0438ed4c1d6a1ac5e774fe2491674.gz).

On rank 82, index 83, seed 313, 15 archived frames
supplied 320 distinct signed phase orbits for the
finite relative-pair search. The centered Gram lower
bound admitted 41,551,612 of 102,096,640 labels below
the previous squared norm. Grouping by exact residues
before division left four integral labels. Reading back
every phase of those four left the prior signed grade
5,643,104 in place. The direct per-label divider hit
its 150-second wall guard. Exact residue grouping
finished the same search in 1.45 CPU seconds. A separate
integer Gram and residue replay took 3.44 CPU seconds.
[Relative-pair scope, clocks and counts](../../../evidence/1c78b9ebc306f5281ff48daaaf9a3c438052f8298bfdbf6fe83b71cd38e8c119.gz).

At rank 448, index 449, seed zero, 32 literal coordinate
directions enlarged the prepared rank-256 section to a
primitive rank-288 section. Exact pricing gives a
nonzero Blichfeldt ceiling of 9,556,323,538. The W144
arm used 400 million visits and 163.81 native CPU
seconds after 15.39 CPU seconds of extension preparation.
The winning squared norm fell from 1,322,377,133,178 to
1,259,779,007,838, above the Approx cutoff of 210,287,901,037.
The achieving raw donor used only old rows. Exactly one
physical phase of the winner lies in the old section.
[Enlargement, phase checks and physical readout](../../../evidence/a01d38011871e2eb8109c8124032f7fbf206679604bf60163fb2cd9a2783555e.gz).

Four fresh rank-78 conductor-79 originals, selected by
determinant from a frozen seed range, completed the same
centered schedule. Seed 718 returned squared norm
5,595,915, displayed 2,366, improving the queued
Approx-SVP score of 2,375 for the rank. The winning
callback arrived after 30.72 cumulative native CPU
seconds from the cold start. Seed 714 returned a second
eligible Approx word at 5,604,771. The best SVP grade
was 5,026,327 on seed 743, above the exact replacement
cap of 4,865,023. The four complete worker clocks
totaled 549.84 CPU seconds, with the longest taking
141.08 seconds elapsed.
[Seed 718 signed callback and measured clocks](../../../evidence/fbf5b347c51917b70f2288350288414cbbb99cb0db153689f60950c1c99910b0.gz)
· [Seed 714](../../../evidence/a61b3a4433ac5eddec63d565ad6f5bf8a2c39a7086af9c3f2e921a18e4fc4013.gz)
· [Seed 743 SVP](../../../evidence/cccee44190b62e192de50cd7e8f3038527e8a5215e2ea1e5bdf99297bbeadc38.gz).

The rank-80 conductor-164 batch screened twelve fresh
originals and continued four based on their early SVP
grades. Seed 820's W80 callback gave squared norm
5,728,701 in the Approx-SVP band, displayed 2,393
versus the queued 2,395 and public 2,404. The best
SVP grade was 5,155,948 on seed 859, above the exact
SVP replacement cap of 4,964,700. The sixteen stages
used 550.79 CPU seconds over 152.06 seconds elapsed.
[Seed 820 signed callback](../../../evidence/32de052f2708fe22eec89cc08ce28886b8fdf34cf3be0eb04a41b18cdd0425cd.gz)
· [Seed 859 SVP readback](../../../evidence/eb41700de2f7a46888e8258ac61f9943285da463ebc3ff9e3d92ab47d6dfd341.gz).

On three fresh rank-82 conductor-166 originals the
alternating centered metric returned best squared norm
5,587,436 on seed 934 after 107.57 cumulative native
CPU seconds. The exact SVP target is 5,438,039. The
centered orbit lower bound exceeds that target, so
choosing a different phase cannot qualify this word.
Independent readback corrected the phase period from the
conductor to the length of the centered cycle and
replayed the saved native output.
[Rank-82 signed readback and timing](../../../evidence/19ba4fda160da727d12f0a7f9a5b93f0a4782c3c09012e4cce5aaae7a2c9afa1.gz).

Sixteen untested organizer ZIP members at vacant Approx
dimensions ran concurrently on Ubuntu. Eleven reached
the carry wall limit and preserved verified precision
checkpoints. Five entered physical search on completed
sections and reached the search wall limit. Three emitted
signed vectors above their organizer limits. The workers
used 5,718.08 total CPU seconds and the longest case took
362.90 seconds elapsed.
[Rank 448 cold search](../../../evidence/42ae761c6589385127f4da9b97f9e67617111c8b8b63fbdcf89451e023a47b35.gz)
· [Rank 528 carry checkpoint](../../../evidence/e003d1e1d1e7cbe9e7723a0fc3ff3b7c5c966c0086a6a958db0b916e9b3e6e0d.gz).

Six fresh rank-84 conductor-258 originals with a viable
Approx replacement band completed the same cold
Hooiwagen schedule. Seed 1135 returned a verified
squared norm of 6,021,069, displayed 2,454 versus
the public dimension leader's 2,460. Its exact
phase 5 came from a width-80 callback. The producing
cold input used 121.04 process CPU seconds and
120.75 seconds elapsed. The six cases took 733.55
total CPU seconds, with sixty native tours and
972,695,109 projected visits. Their best SVP-band grade
was 5,870,876, above the exact SVP replacement cap
5,123,296.
[Winning phase on the original organizer input](../../../evidence/ef884fa43e45cbd9f943ff6be8713ba16d0d9ec628441c3f6b8b11701b860038.gz).

On the previous rank-78 seed-20 frame, two disjoint
extensions closed the class with exactly two nonzero
suffix coefficients beyond row 52. The case
with both intervening coefficients zero took 64,026,983
visits in 3.57 native CPU seconds. The remaining
20,648 fixed suffixes took 179,632,975 visits in 9.94
native CPU seconds, below the certified 306,686,230
visit limit. Both returned zero leaves through the
exact target 4,865,023. The earlier zero- and one-sparse
closure then implies that every signed phase of any
qualifying vector requires at least three nonzero
suffix coefficients on this basis.
[Zero-middle fibers](../../../evidence/d5094b93f8fb0aa9c22d1b40908dad149062ab979c16f5c8c1bb8d30233ddc7f.gz)
· [Disjoint remainder and certified visit bound](../../../evidence/de9070f7754114a646ed701d77588152f21655f4ca3c220ba8065c6d7578c9fc.gz).

## Integral combinations and packet rotations

On the paid rank-82 conductor-83 seed-313 bank, exact
modulo-two and modulo-three joins checked 12,629,529
projected pair keys for sums of three distinct phase
orbits. The six nonzero integral returns all lay in
known orbits. The four-orbit half-sum test priced
4,236,320 pair keys. Fifteen disjoint matches produced
105 nonzero signed readings. The best squared norm
remained 5,643,104. A different minimum-rotation
routine reproduced the match file byte for byte.
[Three-orbit search](../../../evidence/8e02cfe7108f08f7dc82ef1458f5e211d0b36906f5bed3d9e619d7be0a068124.gz)
· [Four-orbit search](../../../evidence/65682a4b5289781fede0d8ed926fbcf1da63593fc96f63243a9376518766869a.gz).

For 80 / 164 / 39, adding each 41-coordinate parity
track to its shift removes its constant part and
commutes with cyclotomic phase. The verified 152-orbit
bank had 941,032 distinct relative pair keys in this
quotient. The four-distinct-orbit half-sum family
contains no integral word, regardless of norm. An
independent literal parity replay reproduced the count.
The extension used 17.65 CPU seconds.
[Exact parity coverage and clocks](../../../evidence/c97cb86cecc432ddf2eb55935381a59515a6751c6ad27ad3432d7db85ddcb6a7.gz).

On 100 / 125 / 2, the warm centered W96 search used
65.15 native CPU seconds for two tours. Its best
literal return was 11,072,998, above the prior signed
grade of 10,913,032. For one low-centered callback,
independent packet omissions offered squared grade
7,937,662. The shortest genuine phase had grade
11,303,487. An exact organizer-residue join covered
52,861,586,610 independent assignments at squared grade
at most 8,835,756 and found zero matches in 2.38 native
CPU seconds. An independent recurrence checked both
half counts and the full count.
[Warm centered search](../../../evidence/81d575ef8df8137390af47a7c3d05f4041fe4d40d58976ebeffa78e1e4211317.gz)
· [Organizer-residue join](../../../evidence/b81444ddf3a5023f2b1a04e19de030d38dd2ded8023fdd1119fb1855448f7845.gz).

At rank 92, the Gaussian chart gave full determinant-P
bases at conductor 188, seeds 0 and 55, using 1.20 and
1.36 carry CPU seconds. Six physical tours per input
gave squared norms 9,510,453 and 8,744,494, above the
Approx replacement cap of 6,748,813. The earlier rank-92
seed-zero physical word remains shorter.
[Seed zero](../../../evidence/2ff9de421beb99177e295d022644ad757d545e29d07927b9b6151bbd27d0f253.gz)
· [Seed 55](../../../evidence/058346618bef61d45871466a4ee868f072e8e2c02f0c69c4011a67802fdfa3de.gz).

## Original inputs from the organizer’s online generator

The 18 December checkpoint has 101 signed end-to-end Hooiwagen
entries ready for manual review against the 11:04 UTC standings capture.
Of these, 70 are in advertised ZIP or previously posted dimensions
(9 SVP, 61 Approx-SVP). The other 31 use 29 byte-verified inputs
from the organizer’s online generator across 19 previously unposted
and unadvertised dimensions (12 SVP, 19 Approx-SVP). Every selected
signed vector was checked in the complete original HNF and against
the exact cutoff for its own input. These 31 entries have no
precedent in the captured halls. The organizer decides admission.
[Participation rules](https://www.latticechallenge.org/ideallattice-challenge/#participation)
· [Original generator replies and roster](../../../evidence/6570ded7970d2358e319fea5d4301cbc52bfc4fb722080691b5d743b881e4e60.gz)
· [Review queue](../../../STRICT-CAMPAIGN.csv).

The first run covered one original seed-zero fixture per dimension.
A second run evaluated eight distinct determinant-selected seeds in
each of seven fixed dimensions. Five supplied an additional SVP-band
entry, at ranks 22, 28, 30, 36 and 44. The generator’s exact original
files were fetched for each selected seed. The complete searches on
the seed-zero originals at these same five ranks prove that their
SVP cutoffs lie below their minima. The separate exact certificates
therefore explain those seed-zero misses while the verified alternate
seeds show those dimensions can qualify.
[Per-input certified cutoff gaps](../../../CERTIFIED-CUTOFF-COMMENTS.csv).

The full shortest shell was certified on each alternate seed. Each
contains exactly the queued word and its negative. Including the
earlier proofs, all 12 direct-generator SVP selections are exact
minima on their submitted inputs.
[Independent exact-minima archive](../../../certified-minima.sqlite3).

## Measured advantage in the 11:04 UTC standings capture

The 101-slot queue has 31 lower leader scores (9 SVP, 22 Approx-SVP)
and 70 vacant hall slots. On identical original HNFs, end-to-end
Hooiwagen returns improve 60 of 278 captured Approx-SVP postings,
including 10 dimension leaders. The corresponding 111 SVP postings
give 12 exact ties and zero strict gains on the same HNF. The nine
SVP leader replacements use different seeds or indices at the same
dimension. Ranking uses the organizer’s per-dimension rules.
[All postings and original vectors](../../../ALL-POSTINGS.csv)
· [Organizer rules](https://www.latticechallenge.org/ideallattice-challenge/#participation).

| Original input | Public squared norm | Hooiwagen squared norm | Shorter squared norm | Shorter Euclidean norm |
|---|---:|---:|---:|---:|
| 320 / 425 / 0 | 11,113,224,920 | 10,013,650,501 | 9.89% | 5.08% |
| 272 / 289 / 0 | 2,792,830,493 | 2,552,463,683 | 8.61% | 4.40% |
| 268 / 269 / 0 | 1,981,299,589 | 1,849,135,512 | 6.67% | 3.39% |

These are comparisons of the signed vectors on the same inputs.
For each run the registry stores the measured elapsed time, CPU
time and stage scope. A speedup against an organizer entrant
requires comparable hardware, target and preparation accounting.
[Signed results and timing receipts](../../../STRICT-CAMPAIGN.csv).

## Follow-up with 105 review entries and a 20 percent norm gain

Four further direct-generator fixtures fill vacant SVP slots at ranks
8, 12, 16 and 32. The signed minima are 661,540, 979,585, 1,029,619
and 1,913,725 squared. The complete shell consists of the returned
word and its negative on each input. Independent exact rational Gram
enumeration reproduced all four. The queue now has **25 SVP and 80
Approx-SVP entries** across 105 slots. Seventy are in dimensions
advertised or previously posted. Thirty-five come from exact
organizer-generator inputs for dimensions absent from that archive
menu and the captured halls. These are verified review candidates.
[Hall database](../../../entries.sqlite3) · [Certified minima](../../../certified-minima.sqlite3)
· [Manual review package](../../../Darmstadt-Review.zip).

On the same original rank-320 input (index 425, seed 0), the later
full-width Hooiwagen search reduced the best signed squared norm to
**6,768,711,536**, from the organizer leader's 11,113,224,920.
This is **39.09% lower squared norm and 21.96% shorter Euclidean
length**. The width-72 and width-88 continuation took 484.36 CPU
seconds and 484.34 seconds elapsed on Ubuntu. The next width-96 stage
took 222.39 CPU seconds and 222.37 seconds elapsed. The new word
appeared 201.59 CPU seconds into that stage. The separately paid
original basis and its earlier search are recorded in the archived
input chain. Exact replay checked 13 native callbacks, every row of
three full-rank bases and the signed organizer expansion.
[Rank-320 receipt, full input frame and replay references](../../../evidence/8986cb16966133b9d2577eeede6e9d0511561073e5a2b73c30e0e54811399bab.gz).

The independent reread against the **best Approx-SVP posting on each
exact original** found three other large gains. Those dimensions
have shorter Approx-SVP leaders on different inputs. Ranks 172 and
180 also have shorter SVP postings on their same inputs.

| Original rank / index / seed | Best posted squared norm on this Approx input | Hooiwagen squared norm | Shorter Euclidean norm |
|---|---:|---:|---:|
| 178 / 358 / 0 | 659,238,853 | 99,494,841 | 61.15% |
| 172 / 173 / 0 | 499,196,544 | 119,835,743 | 51.00% |
| 180 / 181 / 0 | 568,474,409 | 142,961,415 | 49.85% |

The independent checker fetched the four original ZIP members and
15 public vectors and verified their exact organizer coordinates.
[Historical same-input audit](../../../evidence/cceb5bdfb33c102ce1d3fe840e6f60c52c408b993bee48ca1a18220203690afb.gz).

The smallest 60%-target literal coordinate prefix at rank 320 has
dimension 250 by the integral Blichfeldt test in the runner. On the
recorded paid basis, the genuine 184-row section already has a
certified squared existence bound of 1,601,670,891, below the
60% target of 1,778,115,987. Its measured width-100 search reached
9,928,533,828. The full-rank result above is an attained word.
Its 30% target is 5,445,480,210.
[Exact prefix pricing and replay](benchmark.py)
· [Certified-head verification](rank320-425-0-certified-head/replay.py).

## Repeat on the original rank-272 leader

Hooiwagen’s original rank-272 result (index 289, seed zero) has
squared norm **2,057,700,165**, against the published leader’s
2,792,830,493. This reduces Euclidean length by **14.16%**.
The 160-row restriction and the 272-row ambient run used the same
paid width-84 terminal, one width-96 tour, 1.5 million visits per
window, and the same spread order rule and phase readout. Their
window endpoints and total numbers of windows differ.

| Search | Squared norm | Native visits | Native CPU seconds | Native elapsed seconds |
|---|---:|---:|---:|---:|
| Full 272 rows | 2,279,992,613 | 324,013,062 | 340.61 | 340.63 |
| First 160 rows | 2,057,700,165 | 158,934,683 | 155.99 | 155.99 |

The 160-row run used 46% of the full run’s CPU time and produced a
word with 5.00% lower Euclidean length. It emitted that word at
135.156 native CPU seconds. Exact reconstruction uses 105 original
frame coefficients through row 131. The stronger word was present
in a saved intermediate basis, while the terminal readout retained
2,293,621,573. The two runs share 424.02 prior solver CPU seconds.
Their elapsed clocks measure only the stated continuation.
[Signed candidate and exact row-span verification](../../../evidence/d388a6d4a3e0f6503590b1cf5113bd662b854280172ec92494b7730771116deb.gz).

## Completed width-106 improvement at rank 320

On the same original rank-320 input, an exact rotation of a physical
width-106 callback gives squared norm **6,451,244,911**. That reduces
the public leader’s squared norm by **41.95%** and its Euclidean
length by **23.81%**. The physical row appeared at 33.07 native CPU
seconds into the warm stage; the completed two-tour stage ran in
252.45 CPU seconds and 252.45 seconds elapsed. Earlier Hooiwagen
basis conditioning is measured in the linked width-96 and paid
frame records. Exact replay checks three full-rank determinant-P
bases, all eight signed callbacks, the resulting signed rotation and
the archived public comparator. The archived form records the
ordinary coefficient norm and organizer cutoff.
[Signed receipt and the archived frames](../../../evidence/188e6268ec90f0d11f1fc997fa32be68fa98cb0c3818859046b99fd7e44af6f8.gz)
· [Portable reconstruction](rank320-425-0-certified-head/replay-wide-receipt.py).

Run the reconstruction from this directory with Python and python-flint.

```sh
python3 rank320-425-0-certified-head/replay-wide-receipt.py
```

## Exact cutoff audit on 288 rank-ten inputs

The predeclared rank-ten sample uses conductors 11 and 22. All 288
original-input searches proved a complete shortest shell with
Hooiwagen’s exact closed-ball worker. An independent rational Gram
readback reproduced all the signed shortest vectors. Each certified
minimum exceeded the corresponding input’s SVP cutoff. The organizer
directly served the winning file and the seed-zero anchors for both
conductors. The other 287 sampled files were reproduced with the
pinned organizer generator. The conclusion covers the recorded sample.

On the direct input 10 / 22 / 3625, the exact squared minimum is
894,481 with two signed minimizers, above the SVP cutoff of 870,650.
The signed word improves the rank-ten Approx-SVP review score from
967 to 946. Cold preparation and vector search took 0.183 CPU seconds.
The complete proof wrapper added 0.009 CPU seconds, and the independent
readback has a separate clock. These are original-input results.
[Signed acquisition and direct-input receipt](../../../evidence/9eb42b54bd7e255acd9e2a71b926ff2d571000e5d4bbbeeedfe802bd61c79ca6.gz)
· [Cohort and authentication](../../../evidence/b23fdbdc777618e279fab58b12ba14377c33489d6d14ce037fdb09db548cad35.gz)
· [Exact cutoff comments](../../../CERTIFIED-CUTOFF-COMMENTS.csv).

## Benchmark, observation, theory, repeat

Freeze the original organizer HNF, comparator, paid input frame and
budget before each comparison. Keep the signed intermediate return
and the final frame. The first arrival, the complete schedule and
any independent reconstruction have separate clocks. An observation
drives the next test when it gives a mathematical prediction on a
fixed family or a specified independent input.

**Window geometry.** The 160-row rank-272 run beat the same-input
leader by 14.16%. An instrumented replay reproduced the qualifying
snapshot byte for byte and found the winning row during local
relaxation in window `[89,160)`. Earlier windows had already altered
159 of the 160 rows. With the incoming prefix fixed, a window's exact
projected Gram is the Schur complement
$G_{WW}-G_{WH}G_{HH}^{-1}G_{HW}$, where $H$ precedes the window $W$.
The prefix and the window determine this formula. Integral
unimodular operations on the head extend to the full lattice by
the identity on the exterior. This makes an isolated endpoint test
possible on the original input.

On a separate retained rank-268 frame we held the six window starts
and per-window visit allowance fixed. We put window 89 first or
last, and set its endpoint to 160 or 185, in a crossed four-arm
comparison. All four arms returned the same best squared grade,
1,896,948,404, above the signed incumbent of 1,848,366,744. Running
the target window last increased its exact projected determinant by
15.05% at both endpoints and yielded a shorter changed row. The
endpoint and order affected the returned rows. The rank-272 gain occurred during late local relaxation after
substantial earlier conditioning.

An exact follow-up priced all signed unit singles and distinct
two-term unit addresses before the target window. Putting that
window last raised both minima, although the physical changed-row
grade improved. Widening it first lowered the physical changed-row
grade while leaving both minima unchanged. Independent integer
replay recovered insertions supported on 25 to 43 old window rows.
The two last-position arms used the same 26-term insertion, with
projected squared norm 11,021,478, below the native radius
12,985,007. Every tested one- and two-term unit address fell
above that radius.
[Exact addresses and insertion replay](../../../evidence/8b9d0200d8206ccbed73cd64c7ec02054255b75d9d816c77d6be3b4da1a73536.gz).

We also enumerated the complete projected balls in rows
`[89,105)` of the two retained rank-268 before-states. The
first-position and last-position states contain 26 and 22 signed
nonzero points at projected squared radius $2^{24}$, and 7,238
and 6,686 at $2^{25}$. A determinant-minus-one change of coordinates
preserved each signed vector set, while the unit-address grade multisets
changed. At the larger radius the best uncorrected physical lifts
were about 2.422 and 2.824 billion squared. These lifts and the
physical outputs of the full window rank the two states differently.
This retest covers the specified rank-16 projected balls.
[Exact enumeration summary](../../../evidence/e391d2d25c0f0512b02e04c43c76077b5f79278f313195da0b789e92092bccf8.gz)
· [Signed projected-ball audit](../../../evidence/bd235ad3955c4d8af35eae7e1d872076ca1a4c688cac1400aa4d3be9747012df.gz)
· [Replay source](../../../evidence/9eef267833c837c36e0a339ceb8e6a3ebf14f310d63abe86ad7516e1438a10bc.gz).

[Rank-272 exact event replay](../../../evidence/1df46f6650d9c18d1cbcf04cc947a403aec5236135177d422b76d0b96df69b39.gz)
· [Four-arm rank-268 intake](../../../evidence/9ced9da3fbd6fa321da589d9254d9dacd265f9133478fa00481d298fa0d1433f.gz).

**Projected donor quality.** At rank 320 the shortest physical donor
had a larger orthogonal residual against the paid head than the row
it would replace. With the preceding rows $H$ fixed, the ratio of
new to old leading Gram determinant is
$\|P_{H^\perp}v\|^2/g_k$, where $g_k$ is the old squared pivot.
On the four best distinct attained orbits, exact original-coordinate
checks rejected 1,699 of 1,700 rotations from both tested heads.
Only one had integral coordinates in the smaller head. At slots
32, 64 and 96 its residual-to-pivot ratios were 2.527, 8.188 and
20.592. All 31 exact unimodular unit completions failed the
contraction test. A separate test applied the same rule to a
held-out W120 donor and its actual predecessor head. The only
contained phase had ratios 4.858, 10.275 and 13.894. All 46 tested
integer completions failed the gate. The smaller physical norm
is insufficient as a selection rule.
[Complete donor screen](../../../evidence/b924abfb184087123316b6bd9ea65be7e75e9f9150fd60eb98de52fd0ce39a87.gz)
· [Held-out donor replay](../../../evidence/59b03fcf31536d81772d8262089dc5877ea283b837dce3033169cf10d7b7ebbd.gz).

**Exact phase pricing before repair.** For the rank-82, index-166,
seed-934 input, the paid centered search retained 5,587,436 squared.
Use the alternating-sign prime-conductor coordinates of length
$p=83$ and include their omitted zero coefficient. Write
$E_i=p y_i-\sum_j y_j$. If coefficient $j$ is omitted after a phase,
the exact original squared norm is
$(\sum_i E_i^2+p E_j^2)/p^2$. In particular the centered sum is a
necessary lower bound, and minimizing over all phases requires just
the smallest squared $E_j$. Signed pairs of rows from two fixed
full frames gave 2,218,756 relative phase and sign labels. Five
passed the centered lower bound at the strict public replacement
cap of 5,435,892. Each was the zero word. Independent signed integer convolution
agreed. This excluded the prescribed uncorrected family at that cap without a wider
lattice search.

We then allowed integral corrections in the first 16 or 32 paid
rows. A fixed floating projected shortlist was followed by an
expanded rounded repair test with 14,722 and 99,401 integral
prescriptions. Exact signed reconstruction confirmed the prior
grade in both. The projection ranking was a proposal rule. The
exact exclusion applies to the uncorrected pair family only.
[Exact pair proof, repair trials and scripts](../../../evidence/0f902e4db8ea62c20c93b8ce380015c22bd2fd468a27b65ab185b20487dc152a.gz).


**Gaussian-stable coordinate pairs.** On the cold rank-448,
index-1160, seed-zero input, we compared the ordinary rank-298
support chart with the 149 paired coordinates in the same support.
Both charts have index $P$ in the support lattice. The paired
chart improved the best original squared norm from 24,088,129,424,312
to 23,564,010,945,619, a 1.09% decrease in Euclidean norm. The
whole cold processes used 523.86 and 522.56 CPU seconds, respectively.
The paired return remains above the organizer's squared cutoff of
210,287,901,037. The result measures a chart effect on one fixed
organizer input.
[Matched original-coordinate readback and timing](../../../evidence/e131b1457d63a6e16ee4049a2c6ea3f875700ce6b2195fa36293ccbcd7d22289.gz).

## Benchmark contract for tensor and torsor methods

The original organizer HNF, seed, coefficient Euclidean norm and
admission cutoff define the comparison. A returned word is expanded
in the original coordinates and its signed membership and exact
squared norm are verified there. A timing comparison uses the same
fixture and output contract. It records basis preparation, chart
construction, search and original-coordinate readback, with any
shared paid state identified. Across different organizer fixtures,
a Hall replacement establishes a dimension-level score comparison.

| Method | Role in the original task |
|---|---|
| Tensor products | Represent the lattice in packets. A permutation preserves the norm directly, and a general integral chart uses its induced Euclidean Gram matrix. |
| Algebraic tensors | Use rank, minors and divisibility to exclude parts of the original norm ball. State the precise family and radius for each exclusion. |
| Torsors | Fix a residue or another invariant and minimize the norm on its affine fiber. Record how the label was supplied and verify each returned lift against the organizer HNF. |

A section can produce a valid original-input candidate. A full
shortest-vector claim requires a proof that covers the whole original
lattice through the candidate radius. A uniqueness theorem for a
supplied residue leaves the acquisition cost open. Any claim of a
faster solver requires the complete measured costs for the same
output contract. [Darmstadt participation rules](https://www.latticechallenge.org/ideallattice-challenge/#participation).

## Tensor coordinates under the original Euclidean norm

**Reading the evidence.** In the [submissions directory](../../../README.md),
run `python3 registry.py summary --gains --theory`. The report separates
the measured length gains from the later arithmetic checks. The rank-320
timing summary cites the public squared length of 11,113,224,920. The
linked proof records cover the larger Approx-SVP cutoff of 107,013,889,345.
The report compares the archived metadata with the registry without
rerunning either the search or the proofs.

The cost of a candidate is its original coefficient Euclidean norm.
Write $q(w)=\sum_iw_i^2$ for its square so all grade comparisons
are exact integer comparisons. At rank 320, index 425, seed zero,
$\Phi_{425}(X)=\Phi_{85}(X^5)$. Reshaping coefficients as
$C_{u,k}=w_{u+5k}$ gives five packets of 64 coefficients and
$\|C\|_F^2=q(w)$. This is a permutation of entries. Rank strata
and modular divisibility give necessary conditions at a proposed norm.
The comparison of size and local divisibility is motivated by
[OpenAI, *Arithmetic tensor geometry*](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/README.md).
The benchmark-specific bounds below follow from the checked organizer
congruence and the original Euclidean norm.

**Tensor rank one.** A nonzero integral rank-one matrix factors
as $C=st^\top$ for integral $s,t$, with $s$ chosen primitive.
Its evaluation at the organizer root is the product of the evaluations
of the two factors. At least one factor evaluation vanishes modulo
the certified prime $P$. The two literal-support kernel lattices each
have index $P$ in their coordinate lattice. Their lower bounds exclude a nonzero
rank-one candidate throughout the organizer Approx ball. The public
comparator and the three signed returns at widths 88, 96 and 106
each have rank five. Ranks two through four remain open in this ball.
[Verified support-ideal bounds and replay](../../../evidence/7d09e2c83d43f905ebb5c06fd4b8e12b83ae09f4819cf6a6fe52b95145f6f68c.gz)
· [Self-contained replay archive](../../../evidence/c5d43e31fadcfcdac7b44be1c1f4c84642dcd94525867e15471a96db819b428a.gz)
· [Archive unpacker](../../../evidence/929c589860898b30b913f4aaee77105a95f14afad5a897482c2e40a18ca7a115.gz).

**Residue rigidity.** For a coefficient polynomial of degree less than
$n=\varphi(m)$, Parseval on all $m$-th roots gives a mean squared
evaluation on primitive roots at most $(m/n)q(w)$. AM–GM yields
$\lvert N(w)\rvert^2\leq((m/n)q(w))^n$. At rank 320 the exact bound
forces $P^2\nmid N(w)$ for nonzero words through squared radius
822,321,096,105. The organizer root already accounts for one factor
of $P$. An additional vanishing modular evaluation at any of the
other 319 roots would contribute another. The squared distance
between two words in the Approx ball is at most 428,055,557,380,
so any one additional residue uniquely identifies a word in that ball.
This is a uniqueness statement for a supplied residue. In the split
residue ring, the points with zero at the organizer slot and nonzero
entries at the other slots form a torsor under the units normalized
to one at the organizer slot. Multiplication acts freely and
transitively by coordinatewise division. In the original integer
lattice, fixing a residue instead gives an affine translate of a
kernel. Its least-norm representative is defined using $q(w)$.
[Rank-320 root, resultant and differences certificate](../../../evidence/22ebe93ff58ec90cb92e1c245131147c01576b31fed523ff9732da2d46ebecf4.gz).

For the rank-512 index-1024 seeds zero and one, Parseval is exact on
the primitive roots. All pairwise root differences are units modulo
the original modulus. Distinct vanishing slots give the corresponding
powers of $P$ in $N(w)$, using lifting of the simple roots. On
both inputs $3U<C_2<4U<C_3$, where $U$ is the squared Approx
cutoff and $C_j$ is the greatest integral squared cap at which the
norm bound proves $P^j\nmid N(w)$ for nonzero $w$. Three words in one residue fiber
would give a difference of squared length at most $3U$. Hence any
one additional root has at most two preimages in the entire ball.
A signed index of the first largest-magnitude coefficient adds
ten bits and makes the address injective. With the same tag, two
vectors have squared distance at most $4U(1-1/512)<C_2$.
The zero word can reuse a tag since its extra residue is distinct
from every nonzero word in the ball. This argument establishes
uniqueness from the address. Useful address generation is a separate
search problem.
[Rank-512 exact cap checks](../../../evidence/16f320205b62ad888e4e56c84fde078458756e2b2fbd39566aa8dfefa7e113f4.gz)
· [One-slot and ten-bit tag proof](../../../evidence/56f0cd49fc55f48a65775c631f30fd20ffd8343fe59133afcfbfcbd6151a9723.gz)
· [Exact rank-512 tag arithmetic](../../../evidence/bbd40b3956ae36043ab263c7dab8901fcf2062740e2833c5c8f19d296f46073a.gz).

**Least norm in a fixed fiber.** Fixing $s^\top C=c$ and an admissible
anchor gives a translate of an integral kernel. The orthogonal part of
every candidate accounts for $\|c\|_2^2/\|s\|_2^2$ of its squared cost.
If a compact basis maps to physical coordinates by $A$, the remaining
optimization minimizes the exact shifted form from $A^\top A$.
On the original rank-20, index-25 input, a weighted rank-eight
section admits a free residue and a dependent residue. We fixed two
nonzero values taken from authenticated rows on that input and closed
both shifted searches, using nine tree visits each. Their unique physical squared minima
are 2,449,645,850,214,954 and 1,588,270,737,557,668. Both are above
the organizer cutoff. The minima hold on the two specified fibers.
[Literal HNF, exact shifted replay and clocks](../../../evidence/722f8be017030997990f571a19c6503732120b847e76a2639851ab3dfe43c8ee.gz).

We also fixed two packet normals on rank 320 using the best signed
word with $q=6{,}451{,}244{,}911$. The affine floors are 1,191,543,094
and 944,570,978. Exact determinant checks give homogeneous
rank-256 squared existence caps of 1,067,975,330 and 1,270,043,861.
These caps concern the linear kernels. The experiments on the
translated fibers preserved all fixed packet coordinates. Two
width-48/64 schedules followed the separately measured 51.49 and
51.47 CPU seconds of compact basis preparation. The resumed runs
used 100.10 and 102.86 CPU seconds. Exact physical one-row descent
and reduction-guided integer proposals both kept the anchor grade.
The initial floating proposals exceeded the configured coefficient
range and were skipped on the saved paid bases. All later proposals
were accepted or rejected by exact original squared norm. Every
homogeneous callback and all six paid frames passed independent
original-coordinate checks. The measurement is a bounded affine
search, with no new Hall candidate.
[Independent original-coordinate readback](../../../evidence/c62bbc4f8783e9b0b3600dba1204554210bd646767129a19f4a55f443c779c02.gz)
· [Paid bases and traces](../../../evidence/eb8741d1497aa5389e4a05c30d835044be087f9712f7018d0b1aea2f1a589ddd.gz)
· [Exact readback source](../../../evidence/731f11bd205bdece86bb70915bb9fb3812f2a6ea4349913ddc8f7b4a0e944306.gz).

An exact follow-up closed the affine balls formed by the first
16 and 32 homogeneous rows of each width-64 terminal. Even with
real coefficients the four exact rational squared floors exceed
5,445,480,210, the squared target for a 30% improvement in norm
over the original public comparator. The four exact integer
balls at the anchor radius contain only the anchor, with 17 visits
for each 16-row search and 33 for each 32-row search. The verifier
used 1.197 CPU seconds. These conclusions cover the four literal
affine prefixes.
[Exact prefix closure](../../../evidence/f80f067327e37ff870c0a11738c3144a75fa24fd75822384d01915e6c38659b4.gz)
· [Prefix proof and execution directions](../../../evidence/f96ba3e7383088d0c6e5800066ee9056eadb3a78848a655d33e130d9a61ea91f.gz)
· [Shifted-tree source](../../../evidence/da78545beedf8f2587e748b284ca115a9448f3116c4a31f44f5c11f8b6c8f525.gz).

**Selection retest.** On the same two authenticated rank-320 frames,
orthogonal matching pursuit picked rows by their incremental reduction
in the continuous squared floor for the fixed anchor. The floating
selection used a deterministic tie rule. Every span was then
repriced with exact rational arithmetic and searched with the
original integer coefficient norm. All four floors fell below the
30% target. Their ceilings were 5,349,150,730 and 5,005,290,874 in
one arm and 5,379,740,861 and 4,875,672,869 in the other. The exact
integer trees again visited 17 and 33 nodes in each arm and each
returned just the anchor. The test reduced the continuous floor by
selecting rows, while finding no integral improvement in those
spans. It took 1.247 internal CPU seconds on the paid frames.
[Selected rows and exact integer closure](../../../evidence/aa13789ff77223da9265b26656ad523ec2e06289361bcd23cbbfebb2e366cc6b.gz).

**Orbit labels at rank 512.** A signed negacyclic rotation preserves
physical norm. Orient the vector with a positive coefficient of
largest magnitude at coordinate zero and choose the lexicographically
largest such orientation. Every orbit representative has the same
maximal-coordinate tag, so one additional residue uniquely labels
these orbits through the full Approx cutoff. The replay covers
200,704 signed phases of 196 archived words, 188 distinct orbits,
and four separate original-input controls with tied maxima. It checks
the canonical representative and the exact residue under every
tested phase. Recovering an unknown word from a label remains open.
[Proof of orbit-label injectivity](../../../evidence/05772695938f8540d9cfc29ab8dd0b5be81a0e4a7582e2cd59d421fd028e7988.gz)
· [Signed-phase replay summary](../../../evidence/4fa9a7678af3959c4effdb81126026a57032bb8a0c78440fa7b22c8fd84daf57.gz)
· [Frozen replay archive](../../../evidence/41598a53242779962e040d4ed4d3702399b3aecb3cf5662fb024b251e5ca9b21.gz).

**Joint conditioning retest.** On the original rank-320 input, we
added the incumbent to one paid 256-row homogeneous frame. The
resulting rank-257 chart uses the original norm on 320 coordinates.
The packet projection of each row is an integer multiple of the
incumbent's projection. A hit in the named affine fiber must have
multiplier +1 or -1, with its sign chosen accordingly. The two arms
put the incumbent first or last in the same chart. Every signed
callback and terminal row was checked in the original HNF and
classified by that multiplier. Both arms kept the incumbent at
squared norm 6,451,244,911 when intermediate outputs were retained.
Anchor-last found a shorter homogeneous row, 135,416,290,519
squared against 195,086,740,562, but ended with only one target-fiber
row up to sign, compared with 124 rows for anchor-first. The paid
search stages used 42.59 and 42.69 native CPU seconds, respectively,
with shared prior acquisition and zero new Hall candidates.
[Anchor-first exact readback and clock](../../../evidence/7ffa5e102340159a41a95c7d0184952b145b43405073c1f52e6bdd97b1a90cfe.gz)
· [Anchor-last exact readback and clock](../../../evidence/093799ff3a75d93de6131df4b05cc7751fb2c4cc0a91e8fc72cd48dba2b540df.gz).

**Residues at the organizer root.** Lift the original organizer
root to a simple root modulo the kth power of the modulus. The
evaluation of an original ideal member is divisible by the modulus.
Dividing it by the modulus gives a label with k−1 digits in that
base. Equal labels force the kth power of the modulus to divide
the integer resultant norm of the difference. The kernel has
determinant equal to that kth power in the literal coefficient
coordinates. A supplied label gives an explicit affine translate
of the kernel.

We checked the adjacent powers and literal row congruences of five
original inputs. One digit is injective on the whole rank-320
Approx ball and on the canonical signed orbits of both rank-512
balls. Two digits are injective on both whole rank-1,024 balls. The
ten replay words were supplied to check arithmetic. The four
rank-1,024 examples are above cutoff. This experiment establishes
uniqueness and an explicit chart for a supplied label. Acquisition
of an unknown qualifying vector remains open.
[Hensel-fiber proof and checks](../../../evidence/17030391dbc749f28c25f3d39ac1566f19453697dd795a43924db2f15b576d39.gz)
· [Timing summary](../../../evidence/f3baa89f40055d464771b0f4a25ed0f0f9f61e4590e3efa347ff41af70e87fbc.gz)
· [Replay](../../../evidence/097139310f6e931a68f05b8998fef3ea84f9bb609660eb5487e78c7a2b9e645e.gz).

### Original SVP leaderboard continuation

On the original rank-80, index-220, seed-1277 input, the Hooiwagen
width-72 spread schedule reused its verified complete width-80
frame. Two tours completed 23,296,066 visits in 15.89 CPU seconds
and 15.90 elapsed. Independent readback priced 45,540 original
phase scores from the signed callback and saved frames. The best
squared norm remained 5,049,121. It is inside that original
input's SVP cutoff of 5,713,863 and above the public replacement
cap of 4,964,700 and lower-display cap of 4,961,756. This is a
paid-state continuation with its own clock and zero new Hall
candidates.
[Native search and timing](../../../evidence/3f8ee9d4273b0b504848156ce06959b6e41c617c7b04ca241b98fd28ca9c6cd2.gz)
· [Exact original-input readback](../../../evidence/e2288dd43292373684c3c808cb665c3ff7e386af1b04a2b567a972adff272b16.gz).

The next test joined the paid width-80 and width-72 row banks on
that same input. It checked all 154,880,000 signed absolute-phase
pair labels up to overall sign, pricing both phases in the original
norm. There were 880 zero labels and no nonzero pair in the original
SVP ball. The shortest nonzero pair had squared norm 8,088,823 and
passed independent original-HNF reconstruction. A checked bound on
each operation made the binary64 matrix products exact on these
integer inputs. The whole paired scan took 2.69 CPU seconds and
2.70 elapsed after the two bases were paid. The exclusion covers
the complete prescribed pair family.
[Scan clocks](../../../evidence/6a57c83e4d993018643863e82ffda31f9152954d6c71d3d3a31cb187c725b9ba.gz)
· [Complete search receipt](../../../evidence/8c4a40d0f0a52499a3d9e8561865b528544a4b77dbc313b03834cf88574aa9fb.gz)
· [Independent exact readback](../../../evidence/ac60ca8c0e64ce814503a857607a9d1cb57c0642d48f2e2737e6faed24a1a8f4.gz).
