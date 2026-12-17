# Stock-free Hooiwagen hall runs

The exact Gram preparation starts with the literal organizer HNF. The C++ implementation evaluates the size reductions and swaps from [the project’s rational Gram-LLL implementation](../../../../../../deterministic_gram_lll.py) using fraction-free integer recurrences. This is ordinary LLL, implemented in the project. GMP performs integer arithmetic. FLINT computes the determinant for verification. NumPy prices coefficient rotations and signed sums of two rotations of a single basis row. No external basis reducer or vector search tool takes part in the run.

| Dimension / index / seed | Hall | Squared length | Display score | Pruned search CPU seconds |
|---|---|---:|---:|---:|
| 52 / 53 / 5 | SVP | 3,205,022 | 1,790 | 0.345 |
| 54 / 81 / 14 | Approx-SVP | 4,785,856 | 2,188 | 0.380 |
| 56 / 87 / 12 | Approx-SVP | 4,882,372 | 2,210 | 0.445 |
| 56 / 87 / 1 | SVP | 3,671,748 | 1,916 | 2.760 |
| 58 / 118 / 1 | Approx-SVP | 4,239,607 | 2,059 | 8.631 |
| 60 / 93 / 1 | SVP | 3,826,224 | 1,956 | 4.200 |

The rank-52 SVP slot and the two Approx-SVP slots at 54 and 56 were vacant in the pinned comparison. At SVP ranks 56 and 60 the previous leaders had squared lengths 3,767,794 and 4,060,916. At Approx-SVP rank 58 the previous leader had squared length 4,335,848. The published organizer generator reproduced all six HNF files byte for byte using historical NTL. [Generator replay](generated-input-check.json) The quoted search costs follow the separately measured Gram preparation. The stronger bases used δ=99/100. The initial phase pass alone qualified at Approx-SVP rank 54 with q=6,079,370 (from 6,544,059) and at rank 56 with its unchanged basis row at q=5,999,887. The original δ=3/4 runs also remain with their receipts and complete bases. At 54/81/14, the rational project implementation produced the same δ=3/4 basis row for row in 72.030 CPU seconds. An independent reader checked literal membership for every returned basis row, its determinant, exact signed expansions, lengths and both hall thresholds.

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
