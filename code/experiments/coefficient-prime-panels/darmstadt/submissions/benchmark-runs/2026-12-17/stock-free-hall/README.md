# Stock-free Hooiwagen hall runs

[Results and theoretical consequences](ANALYSIS.md) · [Runs without a recorded return](NO-RETURN.md)

The exact Gram preparation starts with the literal organizer HNF. The C++ implementation evaluates the size reductions and swaps from [the project’s rational Gram-LLL implementation](../../../../../../deterministic_gram_lll.py) using fraction-free integer recurrences. This is ordinary LLL, implemented in the project. GMP performs integer arithmetic. FLINT computes the determinant for verification. NumPy prices coefficient rotations and signed sums of two rotations of a single basis row. No external basis reducer or vector search tool takes part in the run.

| Dimension / index / seed | Hall | Squared length | Display score | Pruned search CPU seconds |
|---|---|---:|---:|---:|
| 52 / 53 / 5 | SVP | 3,205,022 | 1,790 | 0.345 |
| 54 / 81 / 14 | Approx-SVP | 4,785,856 | 2,188 | 0.380 |
| 56 / 87 / 12 | Approx-SVP | 4,882,372 | 2,210 | 0.445 |
| 56 / 87 / 1 | SVP | 3,671,748 | 1,916 | 2.760 |
| 58 / 118 / 3 | SVP | 3,986,716 | 1,997 | 1.198 |
| 58 / 118 / 1 | Approx-SVP | 4,239,607 | 2,059 | 8.631 |
| 60 / 93 / 1 | SVP | 3,826,224 | 1,956 | 4.200 |
| 64 / 160 / 4 | SVP | 3,970,733 | 1,993 | 3.754 |

The rank-52 and rank-58 SVP slots and the two Approx-SVP slots at 54 and 56 were vacant in the pinned comparison. At SVP ranks 56, 60 and 64 the previous leaders had squared lengths 3,767,794, 4,060,916 and 4,154,875. At Approx-SVP rank 58 the previous leader had squared length 4,335,848. The published organizer generator reproduced the eligible HNF files byte for byte using historical NTL. [Generator replay](generated-input-check.json) The quoted search costs follow the separately measured Gram preparation. The stronger bases used δ=99/100. The initial phase pass alone qualified at Approx-SVP rank 54 with q=6,079,370 (from 6,544,059) and at rank 56 with its unchanged basis row at q=5,999,887. The original δ=3/4 runs also remain with their receipts and complete bases. At 54/81/14, the rational project implementation produced the same δ=3/4 basis row for row in 72.030 CPU seconds. An independent reader checked literal membership for every returned basis row, its determinant, exact signed expansions, lengths and both hall thresholds.

The stronger witnesses use a search-only variant of the project's integer closed-ball tree. It restricts suffix costs using a recorded radius profile and stops after an original-coordinate result in the requested norm band. The worker uses the checked lower form and multiplication by the physical basis. The word is independently reconstructed from the returned integral coefficients and verified against the original HNF. Failure to find a vector under these pruned profiles supplies no lower bound.

The other phase receipts cover fixed inputs at ranks 52, 58 and 70, including runs that did not beat their Approx-SVP leaders. None of these receipts claims an exact minimum.

## Replay

Build from this directory with a C++17 compiler and GMP development headers and libraries. The Python reader uses NumPy and python-flint.

```sh
c++ -O3 -std=c++17 gram_hnf.cpp -lgmpxx -lgmp -o /tmp/hooiwagen-gram-hnf
python3 run.py /path/to/organizer.hnf.gz --reducer /tmp/hooiwagen-gram-hnf --output /tmp/hooiwagen-run.json
```

The fixture hashes are in the receipts and map to the `inputs/` archive. The phase recipe records a zero-based basis row and its polynomial rotation, or two rotations and their connecting sign. The build and elapsed times depend on the host. Replay recomputes the vectors and exact grades using the same recurrences. It does not attempt to reproduce the measured run duration.

To reproduce the pruned search on the saved rank-52 basis:

```sh
c++ -O3 -std=c++17 proposal_ball.cpp -o /tmp/hooiwagen-proposal
python3 propose.py /path/to/rank-52-index-53-seed-5.hnf.gz \
  53-5-99-100.json 53-5-99-100.basis.gz 1 3822399 \
  --worker /tmp/hooiwagen-proposal --nodes 75000000 --output /tmp/svp52-replay.json
```

## Centered cyclotomic search

The rank-58 SVP candidate comes from Hooiwagen’s centered cyclic quotient. The reducer minimizes the centered Gram form, and the pruned worker tests each cyclic representative of a returned coefficient leaf in the organizer’s physical coordinates. The seed-three word has squared length 3,986,716 at the SVP cutoff 4,241,374. Seed six gives 4,094,092 and provides a separate input repeat. Both outputs match the signs of earlier independently archived words up to negation. The acquisition chain here starts with the original organizer formula and does not use those words or their prepared bases.

```sh
c++ -O3 -std=c++17 gram_centered.cpp -lgmpxx -lgmp -o /tmp/hooiwagen-gram-centered
c++ -O3 -std=c++17 proposal_centered.cpp -o /tmp/hooiwagen-proposal-centered
python3 run.py /path/to/rank-58-index-118-seed-3.hnf.gz \
  --centered --reducer /tmp/hooiwagen-gram-centered --output /tmp/centered-58.json
python3 propose.py /path/to/rank-58-index-118-seed-3.hnf.gz \
  118-3-99-100-centered.json 118-3-99-100-centered.basis.gz 1 4241374 \
  --centered --worker /tmp/hooiwagen-proposal-centered --nodes 90000000 \
  --power 1.7 1.4 1.2 1.0 0.85 0.7 --output /tmp/cyclic-58-replay.json
```

## Larger inputs

Deferred Gram columns gave the same reduced bases as eager Gram maintenance at ranks 54 and 128. On rank 128, the recorded preparation and phase times were 66.263 and 15.722 CPU seconds for the two versions. The 128 basis hash and signed phase outputs matched exactly. The deferred reducer completed original full bases at ranks 196 and 198 and rank-160 prefix bases on ranks 220 and 222. These four searches returned checked original members above the Approx-SVP cutoffs. Their signed results and frame receipts are included.

| Rank | Frame rank | Preparation + phase CPU seconds | Best squared length | Approx-SVP cutoff |
|---|---:|---:|---:|---:|
| 196 | 196 | 63.881 | 3,429,499,224,337 | 40,171,614,575 |
| 198 | 198 | 70.521 | 3,862,426,805,530 | 40,878,499,038 |
| 220 | 160 | 76.002 | 52,329,717,935,649 | 50,436,164,803 |
| 222 | 160 | 76.304 | 42,080,137,752,477 | 51,589,654,529 |

The other JSON files under `attempts/` record bounded searches whether they returned a qualifying witness, a longer word, or no output.

## Projected tours

The tour worker uses floating projected coordinates to suggest a short
combination of basis rows in a moving window. It inserts a combination
when a coefficient has absolute value one. Row replacement and
permutation preserve the exact determinant. The final check reconstructs
each signed word in the full organizer HNF. These runs return verified
witnesses under the entry cutoffs.

### Portable benchmark runner

From this directory, use Python with `python-flint` and a C++17 compiler.
`benchmark.py` accepts a literal organizer HNF or its gzip file. Supply the
SHA-256 of the uncompressed HNF to pin the input.

```sh
python3 benchmark.py /path/to/organizer.hnf.gz /tmp/hooiwagen-one \
  --expect-sha256 ORGANIZER_HNF_SHA256 --hall both --seconds 720
```

The runner reveals organizer coefficient bits in steps, retaining the exact
integer HNF addresses between preparation stages. It checks the determinant
and the membership of every row before using the resulting frame. The projected
tours use that same Hooiwagen frame for both hall searches. The SVP search receives
half the remaining wall budget after preparation. The Approx-SVP search receives
what remains. The budget controls subprocess execution. Exact verification and
writing the receipt can add elapsed time. With `--basis`, report the separately
paid source of the supplied frame.
`--progress` prints completed preparation steps and search stages as they finish.
The per-stage `trace.log` is written live and retains completed native events
at a wall limit.

For a full frame at prime or twice-prime conductor, `--metric centered`
conditions the search in the redundant cyclic representation. Every returned
word still passes the original coefficient-norm and membership checks.
For a verified coefficient prefix, combine `--metric centered` with
`--wide-search` and `--basis`. The projection still uses the ambient cyclic
form. [Matched rank-456 check](rank456-457-0-precision/README.md#matched-ambient-centering-check)

`--prefix-margin 16` prices the literal even-coordinate prefixes with the
exact Blichfeldt test and adds 16 coordinates to the first sufficient rank.
In a two-hall run the price uses the Approx-SVP cutoff. The receipt separates
existence in that prefix from the outcome of the finite search.
`--prefix-headroom 32` prices against one thirty-second of the hall cutoff.
This can select a larger support with a smaller certified bound.

The output records the input and source hashes, budgets, setup, each hall's
status, worker CPU and elapsed seconds, and any signed vector that passes the
integer cutoff. A vector observed during the other hall's search keeps that
search's provenance. The `--svp-q-max` and `--approx-q-max` options let you
target a pinned leader directly. Compare verified words with the current
standings in the registry. A finite miss, arithmetic guard or wall limit gives no minimum
certificate. The rank-180 public report lists 4.3 days of reduction and 20.1 days
of sieving on its own hardware. A speed comparison requires the same input,
grade target and accounting for preparation. [SVP hall](https://www.latticechallenge.org/ideallattice-challenge/svphalloffame.php)

If cold preparation stops partway, the runner saves its last checked auxiliary
basis when available. Its modulus precision and digest are in the receipt. It
belongs to the truncated HNF at that precision.
Use `--resume-precision /path/to/result.json` with the same organizer HNF and
metric to continue the carry without repeating the paid steps. The new receipt
links to the earlier run and reports only the additional time.
For a coefficient overflow during preparation, add `--wide-rows` to rebuild
the preparation worker with checked 128-bit row arithmetic. The ordinary
physical observer still applies its own integer range checks.
`--wide-search` uses the checked 128-bit projected-tour worker on the
chosen coefficient frame and pads returned words for the exact original-HNF
checks. Its phase readout uses the recorded donor after each stage.
With `--hall both --wide-search --shared-search`, one native search
records both hall bands on the same ordered frame. Its CPU and elapsed
seconds appear once under `shared_search`. In a matched 156/237/0
trial with strict targets, the shared and separate runs returned identical
bases at widths 30 and 42. Process CPU fell from 10.659 to 5.377 seconds.
[Matched run and frame hashes](../../../evidence/df97d3fabcc2ebe02811f34e3d955d58c35d737dfa5a4051d3e145d786078759.gz)

The rank-178 pilot uses the two advertised seed-zero inputs,
conductors 179 and 358. The SVP slot was vacant in the pinned hall
capture. The matched physical and centered schedules use the full
original support, widths 56, 72, 88 and 100, and a 660-second wall
budget per fixture and metric. Both also price an Approx replacement
through squared norm 47,589,302.
[Physical manifest](../../../evidence/d80df8bfd4c7bd9c144a3f349d418564a63c52871c86e306c37d759f0134ac1f.gz) ·
[Centered manifest](../../../evidence/915147a760d281c8c7c8bdae02de9d3676500b0192d06cba98f9dcf924eb854d.gz)

`--live-prime-phase` adds exact scoring of each observed row's phases to
the wide worker at conductors with exactly one odd prime factor. The
runner enables it after checking the organizer cyclotomic coefficients.
A phase can return a full original coordinate word even when the native
row belongs to a prefix. The wide
worker also saves the ordered basis at each completed tour. On a timed
or arithmetic guard, the receipt records the latest complete tour whose
frame passes the original determinant and membership checks. Pass that
file with `--basis` to reuse the paid frame in a later run. A rank-156
timeout in a 100-tour schedule retained the first 15 tours. Its saved
frame was byte-identical to a run limited to 15 tours. On the paid
rank-166 frame, the live observer independently reproduced the recorded
phase at squared norm 54,858,977.
[Reproduction commands](../../../evidence/2c82535faee06fe9f96f4ff337d1131ab2bc6c18eaeb523386f35d32c0aa9799.gz) ·
[Independent replay](../../../evidence/7f4b9f699f2837d64cbebb6fd0011ee3a4053af12208ddd987914a87455ca90f.gz)

`--window-order spread` starts each wide tour with the first and
last full-width windows. It then bisects the intervening gaps in
breadth-first order before visiting the shortened tail windows.
This gives a guarded tour a chance to use later rows early. At
width 88, the first five windows cover every row index on both
304- and 336-row controls. The default order is ascending.
[Native schedule checks](../../../evidence/fd745cd8e7adff70e62117d7861c551c9dfd7f93e3a37d6b836062adb8d427e3.gz)

The [December 17 manifest](downloaded-30-manifest.json) pins the 161 previously
unseen members of the 30 supplied archives. The other 20 of 181 members matched
the registry by uncompressed HNF SHA-256. Use the organizer ZIPs directly for
the sweep.

```sh
python3 sweep.py downloaded-30-manifest.json /tmp/hooiwagen-sweep \
  --archive-dir /path/to/organizer-zips --jobs 4 --seconds 720
```

The sweep builds each worker once and checks the ZIP and HNF hashes before
searching. Its first pass uses the full frame through rank 320 and a fixed
initial coordinate prefix above rank 320. The reported support makes that
restriction explicit. Reuse the same output directory and parameters to resume
from saved receipts. `summary.json` updates after each fixture. The [Linux run
configuration](downloaded-30-run.json) pins the deployed wrappers, sources and
worker build separately from the case receipts.

Set `support` on a manifest row to price a different initial coordinate
prefix. Use `--wide-rows` for the signed 128-bit preparer and `--wide-search`
for the signed 128-bit observer. A run using either option builds the
corresponding native worker once for the sweep and checks the saved worker
hash on a resume. Keep the wider run in its own output directory so its
receipts retain the correct worker configuration.

A [two-hall checked run](../../../evidence/738640d5e60f6f5c96984702b4b7ea30734dc48ad42c2ace31bb2a339ce7e7d8.gz)
matched the pinned [wide worker build](../../../evidence/4b6f38432bb8a1b7ddab96f9f355d8996f7439833d7c734e88578acd4b98e923.gz).
For the [higher-rank trial manifest](../../../evidence/c21ef33217a4e80ab2f727e87d3156be76584a6e5cc156007c0e4715c88b032e.gz),
`--archive-dir` materializes the original inputs from the same ZIPs.
The run uses one worker and tests both halls on each selected input.

The [rank 492–564 vacancy manifest](../../../evidence/1d34bff95852c5f9da7e1f8f75e6941a55abf85a3a1c50fbc2f1b98b13a5b3f4.gz)
pins one previously untried original seed-zero input at each of twelve
advertised ranks. All twelve Approx slots were vacant in the
[recorded standings snapshot](../../../evidence/38a0756a46489229a6512b02e02cdbb45043e9b8d759180efcf77d2892dc7595.gz).
The serial schedule starts with the six prime conductors and uses
`--wide-rows --wide-search --shared-search --live-prime-phase`, widths
48, 60 and 72, two tours and 600,000 visits per window. Archive files can
be read directly with `--archive-dir`.

The [next twelve vacancy fixtures](../../../evidence/f871f2db8c6a2bf9cbf7e2a3da65b7ccbc0a9ecca1e3fe086c60ccd0a6fc650a.gz)
cover advertised dimensions 568–630. On each dimension the selector
favored support for the exact live phase observer, then a sparse
cyclotomic polynomial. The original seed-zero HNFs are hash-pinned.
That serial schedule follows the 492–564 worker with the same widths,
650,000 visits per window and 1,000 seconds per fixture.

The [previously untested rank 102–200 manifest](../../../evidence/1da2b590b8190a476943c7fd08bf5842e9e503f5fc7e6c4487e49af437ecc57a.gz)
pins 33 original fixtures covering 19 ranks. It includes public leaders
from both halls and an advertised seed-zero input for the vacant SVP
slot at rank 200. The serial cold run uses widths 42, 54 and 66, two
tours, 350,000 visits per window and 150 seconds per fixture. It follows
the rank-178 matched runs on the same background worker allocation.

A second cold portfolio uses both original seeds at the dyadic
dimensions 256, 512 and 1,024. Rank 256 uses its full support with
720 seconds per fixture, and ranks 512 and 1,024 use determinant-priced
supports 380 and 708 with 1,200 seconds per fixture. Each fixture has
independent organizer SVP and Approx targets. For occupied Approx
slots the targets also enforce the displayed-score replacement rule.
[Rank 256](../../../evidence/9460e869aeaad46a18502d93bc30d21c770a63089c5469b638941ea575d2895b.gz) ·
[Rank 512](../../../evidence/c1633526ded84da25436800b5b1973dce9a16bf7ae4b20c2500d44314f894054.gz) ·
[Rank 1,024](../../../evidence/77c4cd78e947e901060ec2736f94c3c9f40e4c9cf570ad436bede633eca7794d.gz)

The [four occupied high-rank targets](../../../evidence/812dd0e7e78aeb0308d338012fa13275372f26bb5fd30857e3914cd4f51ed6fe.gz)
use the posted leader's actual HNF at ranks 452, 424, 478 and 392.
These were the four least restrictive squared ratios of public grade
to organizer cutoff among untested occupied ranks 300–509. Each cold
case has 1,500 seconds and a determinant-priced support. The live
phase observer applies at the first three conductors.

The [rank-84 seed selection](../../../evidence/91b50eeb22b0ec96b3bf076660eef94fa66206d4eb6cf891d0649bf9817864ac.gz)
prices both hall thresholds on 32 newly generated original seeds
at conductor 129 before calling the solver. Nineteen have a nonempty
Approx replacement band. The [trial manifest](../../../evidence/678b7eb9e283d96269d716c4389aa16b4e24714ca1eee67f316ed5429a986a2b.gz)
alternates six seeds with the widest eligible bands and six near
the median, using the same 100-second bounded schedule for each.

The [rank 88–96 leader targets](leader-targets-88-96.json) use the original
HNF hashes and integer targets from the saved standings. Both halls are
occupied at these three dimensions. The batch runs the twelve inputs without
a previous stock-free trial in the pinned intake. One prime-conductor case
uses the centered metric. Each fixture has the same bounded search schedule.

```sh
python3 sweep.py leader-targets-88-96.json /tmp/hooiwagen-88-96 \
  --jobs 1 --seconds 270 --widths 34 46 58 66 --tours 3 --nodes 1400000 --progress
```

On the three rank-88 terminal frames, a Hooiwagen readout priced 19,872
signed cross-row phase pairs per input. The 16- and 32-row head
corrections returned the same respective minima. It improved the saved
best squared norms from 8,378,165 to 8,375,260 at index 89, seed one,
and from 8,767,719 to 8,212,384 at index 184, seed zero. The native
7,474,554 return remained the shortest observed at index 115, seed zero.
All three grades were above the 6,398,370 Approx leader target. Readout
took 0.33–0.41 CPU seconds per paid frame.
[Index 89](../../../evidence/e3f3d0f01b421f570b92db61c0cef83380bb5511fd793a9d2fc0b0d71f3abfa2.gz) ·
[Index 115](../../../evidence/cd42d2f50841a25b8eb88875b94261e0cb5ef58e3408a78f89bc989f58b496af.gz) ·
[Index 184](../../../evidence/fb3d986745e16475b89b270e43d66513395b85714a97c17e2db6f28908bc3d3c.gz)

| Rank / index / seed | Hall | Squared length | Reference squared length | Result |
|---|---|---:|---:|---|
| 52 / 53 / 5 | SVP | 3,154,590 | cutoff 3,822,399 | Vacancy fill |
| 52 / 53 / 5 | Approx-SVP | 3,847,578 | public leader 3,899,875 | Leader replacement |
| 64 / 160 / 24 | Approx-SVP | 4,716,917 | public leader 4,788,776 | Leader replacement |
| 66 / 67 / 2 | SVP | 4,579,457 | public leader 4,801,639 | Leader replacement |
| 66 / 67 / 24 | Approx-SVP | 4,821,396 | public leader 4,831,396 | Leader replacement |
| 70 / 71 / 2 | SVP | 5,029,780 | cutoff 5,038,280 | Vacancy fill |
| 78 / 79 / 21 | SVP | 5,174,482 | public leader 5,386,912 | Leader replacement |
| 190 / 191 / 0 | Approx-SVP | 114,566,261 | public leader 118,302,679 | Leader replacement |
| 196 / 394 / 0 | Approx-SVP | 1,558,486,234 | cutoff 40,171,614,575 | Vacancy fill |
| 198 / 398 / 0 | Approx-SVP | 1,928,781,085 | cutoff 40,878,499,038 | Vacancy fill |
| 220 / 363 / 0 | Approx-SVP | 2,146,854,187 | cutoff 50,436,164,803 | Vacancy fill |
| 222 / 223 / 0 | Approx-SVP | 31,501,142,169 | cutoff 51,589,654,529 | Vacancy fill |
| 224 / 339 / 0 | Approx-SVP | 35,912,669,261 | cutoff 52,333,685,688 | Vacancy fill |
| 226 / 227 / 0 | Approx-SVP | 33,659,219,141 | cutoff 53,332,566,099 | Vacancy fill |
| 228 / 229 / 0 | Approx-SVP | 49,801,007,907 | cutoff 54,222,364,292 | Vacancy fill |
| 232 / 233 / 0 | Approx-SVP | 502,569,917 | public leader 519,396,032 | Leader replacement |
| 238 / 239 / 0 | Approx-SVP | 52,127,962,567 | cutoff 59,331,734,725 | Vacancy fill |
| 240 / 241 / 0 | Approx-SVP | 454,240,029 | public leader 454,668,939 | Leader replacement |
| 252 / 301 / 0 | Approx-SVP | 1,257,993,347 | public leader 1,318,848,554 | Leader replacement |
| 260 / 393 / 0 | Approx-SVP | 1,572,579,571 | public leader 1,614,467,727 | Leader replacement |
| 262 / 263 / 0 | Approx-SVP | 2,228,433,126 | public leader 2,357,348,308 | Leader replacement |
| 268 / 269 / 0 | Approx-SVP | 1,849,135,512 | public leader 1,981,299,589 | Leader replacement |
| 272 / 289 / 0 | Approx-SVP | 2,552,463,683 | public leader 2,792,830,493 | Leader replacement |
| 280 / 281 / 0 | Approx-SVP | 3,625,029,663 | public leader 3,679,498,288 | Leader replacement |
| 282 / 283 / 0 | Approx-SVP | 41,727,061,423 | cutoff 83,357,596,414 | Vacancy fill |
| 288 / 323 / 0 | Approx-SVP | 43,063,206,018 | cutoff 86,682,102,051 | Vacancy fill |
| 292 / 293 / 0 | Approx-SVP | 56,769,079,872 | cutoff 89,337,420,263 | Vacancy fill |
| 294 / 343 / 0 | Approx-SVP | 53,141,989,085 | cutoff 90,415,920,619 | Vacancy fill |
| 296 / 447 / 0 | Approx-SVP | 66,628,498,659 | cutoff 91,860,274,411 | Vacancy fill |
| 306 / 307 / 0 | Approx-SVP | 62,914,520,276 | cutoff 97,847,551,284 | Vacancy fill |
| 310 / 311 / 0 | Approx-SVP | 86,560,791,624 | cutoff 100,680,870,148 | Vacancy fill |
| 312 / 313 / 0 | Approx-SVP | 88,900,120,303 | cutoff 101,984,363,473 | Vacancy fill |
| 316 / 317 / 0 | Approx-SVP | 80,107,060,301 | cutoff 104,630,305,405 | Vacancy fill |
| 320 / 425 / 0 | Approx-SVP | 10,013,650,501 | public leader 11,113,224,920 | Leader replacement |
| 324 / 489 / 0 | Approx-SVP | 105,361,105,377 | cutoff 109,905,486,275 | Vacancy fill |
| 328 / 664 / 0 | Approx-SVP | 77,240,909,209 | cutoff 112,771,586,355 | Vacancy fill |
| 330 / 331 / 0 | Approx-SVP | 47,586,912,942 | cutoff 114,013,652,071 | Vacancy fill |
| 332 / 501 / 0 | Approx-SVP | 84,959,992,689 | cutoff 115,561,447,123 | Vacancy fill |
| 342 / 361 / 0 | Approx-SVP | 76,324,354,398 | cutoff 122,570,902,094 | Vacancy fill |
| 344 / 519 / 0 | Approx-SVP | 73,738,582,107 | cutoff 123,866,644,974 | Vacancy fill |
| 346 / 347 / 0 | Approx-SVP | 118,148,795,770 | cutoff 125,321,425,997 | Vacancy fill |
| 348 / 349 / 0 | Approx-SVP | 94,082,007,191 | cutoff 126,563,606,025 | Vacancy fill |
| 352 / 353 / 0 | Approx-SVP | 91,162,723,313 | cutoff 129,796,705,046 | Vacancy fill |
| 356 / 537 / 0 | Approx-SVP | 127,983,758,168 | cutoff 132,708,302,918 | Vacancy fill |
| 358 / 359 / 0 | Approx-SVP | 90,734,089,261 | cutoff 134,261,002,445 | Vacancy fill |
| 366 / 367 / 0 | Approx-SVP | 131,094,452,048 | cutoff 140,460,566,361 | Vacancy fill |
| 368 / 705 / 0 | Approx-SVP | 130,014,504,433 | cutoff 141,981,101,313 | Vacancy fill |
| 378 / 379 / 0 | Approx-SVP | 147,877,203,918 | cutoff 149,510,185,068 | Vacancy fill |
| 380 / 573 / 0 | Approx-SVP | 141,492,654,430 | cutoff 151,242,873,387 | Vacancy fill |
| 382 / 383 / 0 | Approx-SVP | 152,539,995,473 | cutoff 152,919,286,782 | Vacancy fill |
| 384 / 485 / 0 | Approx-SVP | 148,223,604,100 | cutoff 154,172,951,052 | Vacancy fill |
| 396 / 397 / 0 | Approx-SVP | 158,255,672,928 | cutoff 163,991,127,822 | Vacancy fill |
| 408 / 409 / 0 | Approx-SVP | 165,826,467,447 | cutoff 174,252,958,096 | Vacancy fill |

Rank 346 qualified on the original 282-coordinate frame during the
first width-56 tour, 135.83 CPU seconds into the selected acquisition
chain. The observed worker recorded the qualifier 3.18 CPU seconds
into that tour schedule. [Rank-346 replay](rank346-347-0-observed/verified.json)

The rank-368, rank-380 and rank-382 runs retained a qualifying physical
snapshot and stopped their workers after checking the complete snapshot
bases against the original HNF. On rank 368, exact preconditioning
recovered a usable 294-row frame after a numerical failure. The
successful chain later extended it to 328 coordinates. On ranks 380
and 382, the runs extended 282-row frames to 318 and 302 rows. Both
width-76 continuations started from the basis that produced the best
above-cutoff word in their selected width-68 run. The qualifiers
appeared at 519.10, 476.90 and 518.28 CPU seconds on their respective acquisition
chains, excluding unsuccessful alternative branches and independent
replay.
[Rank-368 replay](rank368-705-0-observed/verified.json) ·
[Rank-380 replay](rank380-573-0-observed/verified.json) ·
[Rank-382 replay](rank382-383-0-observed/verified.json)

Rank 378 retained a verified intermediate basis when its width-72
run reached the elapsed-time guard. A width-80 restart on the same
350 coordinates qualified during tour three. The selected chain took
905.16 CPU seconds through that event, including the guarded run and
its checkpoint handoff. [Rank-378 replay](rank378-379-0-observed/verified.json)

On rank 384, exact preconditioning recovered a usable 286-row
prefix after the original width-30 failure. Exact extensions to 324
and 350 coordinates supported the later tours. A width-78 restart
from a retained intermediate frame qualified at the start of its
fourth tour, 932.23 CPU seconds into the recorded acquisition chain.
[Rank-384 replay](rank384-485-0-observed/verified.json)

Rank 396 used the exact leading Gram determinants of a retained
width-86 basis to select a shorter search. The first 128 rows already
span a lattice guaranteed to contain an eligible word. Four width-64
tours on that span completed above the cutoff. The width-80 restart
qualified in its first window with raw squared norm 158,532,793,185.
Rotating the raw row lowered it to 158,255,672,928. The checked
128-row stages took 54.65 CPU seconds. The selected original-input
chain took 1,440.23 CPU seconds, plus 6.81 CPU seconds for the
exact determinant scan that selected the head.
[Exact replay](rank396-397-0-certified-head/replay.py) ·
[Signed verification](rank396-397-0-certified-head/independent-signed.json)

Rank 408 extended the original-HNF prefix to all 408 physical
coordinates. Width 80 finished above the organizer cutoff. A width-88
continuation from that exact terminal basis qualified during tour
three at 166,077,318,759. An exact cyclic phase scan lowered it to
165,826,467,447, 4.84% below the cutoff. The original projected
run returned a word using all 408 coordinates. The signed
original-input acquisition took 1,663.98 CPU seconds through the
qualifying event, including the preceding preparation and searches.
[Rank-408 replay](rank408-409-0-observed/verified.json) ·
[Exact cyclic phase](rank408-409-0-observed/phase-signed.json)

The best returns at ranks 196, 198 and 220 use complete bases. An earlier
rank-220 qualifier and the rank-222 qualifier came from the first 160
physical coordinates. The rank-224, 226, 228 and 238 searches used
prefixes of lengths 168, 170, 171 and 179. Each signed vector is checked
against the full original HNF. The stored hashes link each refinement to
its input basis. The rank-70 and rank-78 reports include the final cyclic
reconstruction.

The rank-190 acquisition started from the original organizer HNF
and a full exact Gram basis. Five successive projected stages
increased the width from 34 to 90. Width 78 returned 122,275,000,
above the replacement target. The width-90 endpoint gave 114,756,530
in the ordinary coordinates, and rotating by \(X^{10}\) gave
114,566,261. The signed result improves the published squared
length by 3.16%, with displayed scores 10,704 and 10,877. The
selected chain took 353.29 CPU seconds including preparation and
phase readout.
[Independent signed replay](rank190-191-0-leader/independent-signed.json)

The rank-232 and rank-252 runs started from their full original organizer
HNF and crossed the respective same-input leader during width 56. At
rank 232, the first qualifying checkpoint contained 509,281,066.
The worker saved a stronger word at 502,569,917 before it stopped.
The best verified words appeared after 89.25 and 88.17 selected CPU
seconds. Their displayed scores are 22,418 and 35,468 against 22,790
and 36,316. The independent replay verified every distinct saved basis
and excluded the signed rotation orbits of both public words on each
fixture. [Rank-232 replay](rank232-233-0-observed/independent-signed.json) ·
[Rank-252 replay](rank252-301-0-observed/independent-signed.json)

Rank 240 completed widths 56 and 64 above its replacement target.
Width 72 returned a qualifying row at 454,468,964 after 262.05
selected CPU seconds. The exact phase readout lowered it to
454,240,029, displaying 21,313 against the same-input leader's
21,323. [Observed return](rank240-241-0-observed/verified.json) ·
[Exact phase readout](rank240-241-0-observed/phase-signed.json)

Rank 260 used the same full-frame sequence and crossed its same-input
leader on the first width-56 tour. The verified word appeared at
86.07 selected CPU seconds from the original HNF. It improves the
listed squared length by 2.59%, with display 39,656 against 40,180.
Its signed rotation orbit differs from all four posted words on this
fixture. [Rank-260 replay](rank260-393-0-observed/independent-signed.json)

The original rank-262 and rank-268 HNFs each returned a
same-input leader improvement during width 56. At rank 262
the first checked checkpoint was 2,304,561,594. The worker
saved a second, stronger checkpoint at 2,228,433,126 before
it stopped. Both signed words and both exact bases replay.
The best checkpoints appeared after 82.96 and 105.76 CPU
seconds along the respective cold acquisition chains. Their
displayed scores are 47,206 and 43,002, compared with the
posted 48,553 and 44,512.
[Rank-262 replay](rank262-263-0-observed/verified.json) ·
[Rank-268 replay](rank268-269-0-observed/verified.json)

Rank 272 crossed its same-input target at width 56, window 59.
The winning basis row appeared at 109.82 selected CPU seconds from
the original organizer HNF. Its displayed score is 50,522 against
52,847. Both the winning row and the previously observed physical
row are present in the same exact full basis.
[Rank-272 replay](rank272-289-0-observed/verified.json)

At rank 280, an earlier width-56 basis row at 3,694,923,162
already had a qualifying cyclic phase at 3,625,029,663.
The live phase-aware replay returned this word in window 162.
The original observer reached an unrotated qualifier in window
210. The shortest phase displays 60,208 against 60,659 on the
same organizer input. [Live phase verification](rank280-281-0-observed/live-phase/replay.py) ·
[Independent signed phase](rank280-281-0-observed/phase-independent.json)

Rank 320 repeated the retained-head search at composite conductor 425.
The 128-row width-64 run qualified at 10,371,018,379 after 18.71
worker CPU seconds, and exact phase selection lowered it to
10,097,902,303. The full width-68 continuation from the same paid
basis qualified at 10,055,902,165 after 62.16 worker CPU seconds.
Its exact phase at 10,013,650,501 is the preferred signed entry,
9.89% below the posted squared norm on the same organizer input.
The selected full acquisition and phase scan took 376.46 CPU
seconds from the original organizer HNF.
[Full-frame replay](rank320-425-0-observed/verified.json) ·
[Rectangular replay](rank320-425-0-certified-head/replay.py) ·
[Both signed phases and original HNF](rank320-425-0-certified-head/independent-phase.json)

```sh
c++ -O3 -std=c++17 gram_fast.cpp -o /tmp/hooiwagen-gram-fast
c++ -O3 -std=c++17 gram_tours.cpp -o /tmp/hooiwagen-gram-tours
python3 refine.py /path/to/rank-196-index-394-seed-0.hnf.gz \
  394-0-3-4-lazy-refined-999-1000-0-fast1.json \
  394-0-3-4-lazy-refined-999-1000-0-fast1.basis.gz \
  --worker /tmp/hooiwagen-gram-tours --block 28 --tours 4 --nodes 140000 \
  --output /tmp/hooiwagen-196-replay.json
```

## Production ladder (`benchmark.py`) and `auto_hunt.py`

The replay recipes above are the frozen single-run pipeline. Current campaign
runs use `benchmark.py`: exact Hooiwagen carry preparation (`--gmp-rows`),
projected tours (`observed_tours_wide_rows.cpp`) with dyadic bit-reversal
window order, optional centered metric + live prime phase, prep-only tower
order, and tightened caps (`--approx-q-max`/`--svp-q-max`). The BKZ-40 frame
step in `progressive_bkz.py` is external fplll surgery between Hooiwagen
searches, not a Hooiwagen method — see MANUAL §8.8 for the full map of
which steps are Hooiwagen-native.

`auto_hunt.py` automates that ladder for one lattice: it ingests an HNF,
resolves the hall cap (registry cutoffs, `--leader-q` record mode, or
`--cap`), tries the arms in order (cold physical bitrev → centered+live
where eligible → tower-order → spread → BKZ-40 frame → escalated
tightened round), verifies every qualifier with `Basis.verify`, and
writes `auto_hunt_summary.json`. It never submits results itself.

```sh
python3 auto_hunt.py /path/to/input.hnf.gz --hall approx --leader-q 5096281 --dry-run
python3 auto_hunt.py /path/to/input.hnf.gz --hall svp --out /tmp/hunt-svp
```
