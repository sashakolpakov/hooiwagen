# Stock-free Hooiwagen hall runs

The exact Gram preparation starts with the literal organizer HNF. The C++ implementation evaluates the size reductions and swaps from [the project’s rational Gram-LLL implementation](../../../../../../deterministic_gram_lll.py) using fraction-free integer recurrences. This is ordinary LLL, implemented in the project. GMP performs integer arithmetic. FLINT computes the determinant for verification. NumPy prices coefficient rotations and signed sums of two rotations of a single basis row. No external basis reducer or vector search tool takes part in the run.

| Dimension / index / seed | Hall | Squared length | Display score | CPU seconds from organizer HNF | Phase gain |
|---|---|---:|---:|---:|---|
| 54 / 81 / 14 | Approx-SVP | 6,079,370 | 2,466 | 3.373 | Yes, from 6,544,059 to 6,079,370 |
| 56 / 87 / 12 | Approx-SVP | 5,999,887 | 2,449 | 4.031 | No, the vector is an unchanged basis row |

Both slots were vacant in the pinned comparison. The stronger runs used δ=99/100. The original δ=3/4 runs are retained with their receipts and the complete bases. On rank 54, index 81, seed 14, the original rational project implementation produced exactly the same δ=3/4 basis row for row in 72.030 CPU seconds. An independent reader checked the literal membership of every returned basis row, its determinant, the selected signed word, the exact length and both hall thresholds.

The other receipts cover fixed inputs at ranks 52, 58 and 70. Those runs did not beat their Approx-SVP leaders. None of these receipts claims an exact minimum.

## Replay

Build from this directory with a C++17 compiler and GMP development headers and libraries. The Python reader uses NumPy and python-flint.

```sh
c++ -O3 -std=c++17 gram_hnf.cpp -lgmpxx -lgmp -o /tmp/hooiwagen-gram-hnf
python3 run.py /path/to/organizer.hnf.gz --reducer /tmp/hooiwagen-gram-hnf --output /tmp/hooiwagen-run.json
```

The fixture hashes are in the receipts and map to the `inputs/` archive. The phase recipe records a zero-based basis row and its polynomial rotation, or two rotations and their connecting sign. The build and elapsed times depend on the host. Replay recomputes the vectors and exact grades using the same recurrences. It does not attempt to reproduce the measured run duration.
