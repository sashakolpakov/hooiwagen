# Stock-free Hooiwagen hall runs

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
