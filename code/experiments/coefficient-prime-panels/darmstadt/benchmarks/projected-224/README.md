# Projected BKZ on two rank-1024 sections

On both official rank-1,024, conductor-2,048 inputs, overlapping 128-row BKZ windows produced shorter signed words than BKZ on the entire 224-row section at the same working reduction and readout budgets. In squared Euclidean norm the gains were **12.55% and 7.49%**. Both projected winners have 223 nonzero coefficients in the supplied 224-row section, including the last row. The previously attained whole-input words were shorter than either result.

| Seed | Shortest incoming row | Ordinary 224-row BKZ + stock read | Projected 128-row BKZ + stock read | Previously attained whole-input word |
|---:|---:|---:|---:|---:|
| 0 | 9,187,538,056,369,808,334,020 | 5,485,998,868,008,400,082,834 | **4,797,478,836,503,266,154,833** | 3,128,618,261,026,091,563,594 |
| 1 | 7,466,216,435,025,368,345,675 | 3,849,048,820,609,032,953,830 | **3,560,609,266,987,020,300,138** | 2,659,746,700,777,566,434,905 |

The starting sections comprise the first 224 rows of two already prepared bases on 624 and 608 original coordinate sites. Both arms use the identical starting section on each seed. The projected winners improve on its incoming row minimum by 47.78% and 52.31%. The organizer Approx cutoffs are 1,098,602,858,018 and 1,098,518,724,127. All four returned grades exceed those cutoffs. The signed words and their integral coefficients in the supplied frames are public-review assets. [Four signed outputs](signed.json)

The 160-row continuation reached **2,409,862,333,312,803,108,757** and **2,233,569,536,686,907,384,536** by 49.55 and 19.95 sieve CPU seconds, after 119.22 and 118.78 CPU seconds of conditioning. A later control gave unchanged stock the full post-checkpoint budget. The continuation used 177.68 and 178.23 CPU seconds for conditioning and readout. Stock used 180.95 and 180.58 kernel CPU seconds and returned 4,127,572,070,332,380,250,076 and 3,121,350,306,399,350,134,083. The continuation reduced squared length by **41.62% and 28.44%**. Both arms used previously acquired checkpoints. [Signed continuation outputs and native logs](wide-returns.json.xz) · [Original-coordinate replay](replay-wide.json)

Subsequent experiments on different prepared frames reached **33,715,925,071,433,049,071** and **33,272,215,304,152,020,619**. On these frames, 60 CPU seconds of unchanged stock reached 42,197,683,520,270,002,962 and 37,707,765,675,713,578,590. The attained squared lengths improved by **20.10% and 11.76%**. The shorter words required 19.56 and 19.64 CPU seconds of preparation after acquisition of the 224-row frames, about 24.06 native sieve CPU seconds per seed, then 32.18 and 33.32 GPU seconds of postprocessing. Both words exceed the Approx-SVP cutoffs. The bundled signed replay below covers the earlier 224-row experiments.

## Working costs and failures

| Seed | Arm | Stock BKZ CPU s | Completed local BKZ positions | Stock sieve CPU s | Total measured CPU s | Elapsed wall s |
|---:|---|---:|---:|---:|---:|---:|
| 0 | Projected | 36.05 | 415 | 12.02 | 55.20 | 205.00 |
| 0 | Ordinary | 36.23 | 28 | 12.02 | 54.63 | 224.85 |
| 1 | Projected | 36.03 | 418 | 12.02 | 55.27 | 204.86 |
| 1 | Ordinary | 36.06 | 30 | 12.03 | 54.43 | 225.42 |

The projected arm used stock fplll 5.5.0 in binary64 on a 29-bit integer approximation to each projected triangular metric. It completed block-48 windows starting at zero-based positions 96, 48 and 0, then returned a partial block-50 window at position 64. Each integral change of rows was transported to the physical frame using the earlier rows for nearest-plane lifting. The whole-section control used stock fplll on the actual rectangular matrix in MPFR-192 precision and returned the completed part of its first block-48 tour. Local BKZ positions in sections of different sizes have different costs.

Each working arm then ran the same single-thread stock BGJ1 schedule on the first 112 **transformed** rows, with the same generator seed and a 12-CPU-second guard. All four calls hit that guard, emitted 14 signed lifts over 15 checkpoints, and produced no terminal database. Each reported winner came from a logged lift. The acquisition also scored all rows and all distinct signed two-row sums in the returned 224-row frame. [Full timing components, signed emission grades and transcripts](runs.json)

Initial ordinary LLL attempts in binary64 failed on both literal rectangular frames before returning any transform. Their native CPU was not separately recorded. After the input checks, those failed intervals lasted at most 31.685 and 17.262 wall seconds. They are additional to the working MPFR costs in the table. Working totals include source authentication, BKZ setup, reduction, physical transport, BGJ1 and signed readback; acquisition of the original warm sections is upstream. Wall time reflects concurrent local work. These two cases compare attained quality under the stated budgets; they do not establish a runtime improvement or an exact minimum.

## Offline signed replay

Install this directory next to the published `cumulative-packing` directory under the manuscript's Darmstadt benchmarks, or pass the certificate explicitly. Python 3 with its standard library suffices.

```sh
python3 -B verify.py --certificate ../cumulative-packing/certificate-1024.json
```

The verifier pins the published rank-1024 certificate from manuscript commit `2b5e27d3ebf321dac7090329a1e250a82375568c`. From the two supplied moduli and evaluation roots it reconstructs the literal organizer HNF bytes, checks their SHA-256 digests and recomputes the strict squared cutoffs. It validates all 448 original source rows for ideal membership, uses an explicit nonzero minor modulo 65,537 to prove independence on each section, and independently recomputes each starting row minimum.

For every native stock emission it multiplies the 112 signed coefficients by the saved integral head map, then multiplies the resulting 224 coefficients by the original section. It checks the exact squared norm and organizer evaluation. For the four winners it additionally checks the full 1,024 signed coefficients, integral HNF coordinates and acquisition-time file hashes. Independence makes the last source row reported for each winner a well-defined property of this section. The replay covers the retained signed output and comparisons among the emitted lifts. Native transform acquisition, the timing observations, final full-frame pair scans and existing whole-ideal records are supplied benchmark evidence. [Offline checker](verify.py) · [Compressed frames and head maps](frames.json.xz) · [Archived replay](replay.json)

The archived cold offline replay verified all 56 emissions and the four winners in **3.919 CPU seconds / 19.748 wall seconds** with Python 3.14.6. Timing begins before opening the certificate and decompressing the frames. This is checking time, separate from the search costs.
