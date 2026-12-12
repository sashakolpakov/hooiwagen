# Fixed affine-orbit selector on the remaining historical panel

The unchanged selector found an archived shortest vector on **24 of 25 supported inputs**, compared with **15 of 25** for the raw Gram-LLL columns and pair targets. On **fresh-nonfree-6** the raw minimum was 99. Correcting \(b_4+b_{18}\) against the orbit of column 31 improved it to 92. The archived 64-word shell has squared minimum 90. This is a counterexample to a guarantee for the fixed selector. [Raw blind ledger](../../../../code/research-audits/dyadic-single-row/affine-orbit-holdout/results.json) · [Grade and witness checks](../../../../code/research-audits/dyadic-single-row/affine-orbit-holdout/grade_comparison.json) · [Original five cases](../affine-orbit-pilot/RESULTS.md)

Columns alone hit 14 cases, pairs alone hit four and corrected nonzero residuals alone hit 20. Correction rescued nine raw misses. On the four fresh-free cases, the single anchor had index one and all 1,024 residuals were zero. Each raw menu already included a shortest word there.

The two delayed-grade inputs have ring rank two. Their respective ambient and marked degrees are 16 and 8, and 32 and 16. A single orbit cannot span either ambient lattice. Their public preflights and archived reference values are included below.

| Historical input | Columns | Pairs alone | Corrected | Reference | Case seconds |
|---|---:|---:|---:|---:|---:|
| order17-base | 3 | 3 | 3 | 3 | 3.09 |
| order17-failed-sampler | 19 | 23 | 19 | 19 | 4.22 |
| fresh-nonfree-0 | 88 | 88 | 88 | 88 | 5.13 |
| fresh-free-0 | 38 | 60 | all zero | 38 | 0.98 |
| fresh-nonfree-1 | 87 | 106 | 87 | 87 | 5.01 |
| fresh-free-1 | 45 | 68 | all zero | 45 | 0.81 |
| fresh-free-2 | 43 | 68 | all zero | 43 | 0.77 |
| fresh-nonfree-3 | 88 | 96 | 88 | 88 | 4.68 |
| fresh-free-3 | 42 | 54 | all zero | 42 | 0.91 |
| fresh-nonfree-4 | 115 | 115 | 115 | 115 | 4.59 |
| fresh-nonfree-5 | 109 | 114 | 93 | 93 | 4.56 |
| fresh-nonfree-6 | 99 | 99 | **92** | **90** | 4.60 |
| fresh-nonfree-7 | 94 | 88 | 88 | 88 | 4.54 |
| fresh-nonfree-8 | 84 | 94 | 79 | 79 | 4.48 |
| fresh-nonfree-9 | 69 | 81 | 69 | 69 | 4.55 |
| fresh-nonfree-10 | 98 | 91 | 85 | 85 | 4.45 |
| fresh-nonfree-11 | 87 | 97 | 87 | 87 | 4.70 |
| delayed-grade-2 | — | — | rank two | 68 | 0.15 |
| delayed-grade-4 | — | — | rank two | 264 | 0.16 |
| pullback-nonfree-0 | 102 | 118 | 102 | 102 | 4.84 |
| pullback-nonfree-1 | 96 | 99 | 96 | 96 | 4.56 |
| pullback-nonfree-2 | 89 | 95 | 77 | 77 | 4.73 |
| pullback-nonfree-3 | 113 | 133 | 105 | 105 | 4.97 |
| pullback-nonfree-4 | 74 | 91 | 66 | 66 | 4.58 |
| pullback-nonfree-5 | 118 | 136 | 110 | 110 | 4.77 |
| pullback-nonfree-6 | 118 | 144 | 116 | 116 | 4.61 |
| pullback-nonfree-7 | 126 | 128 | 114 | 114 | 4.30 |

The 27 one-shot processes ran in 51.45 seconds with two worker slots. Their elapsed times sum to 99.75 seconds, and their recorded CPU times sum to 86.92 seconds. There were no timeouts or execution failures. The 25 supported cases priced 25,600 raw proposals and 176,128 corrections across 172 anchors. Of the corrected proposals, 5,216 were zero and 142,659 were nonzero and shorter than their own targets. Each attempted correction was checked in its written Gram and against exact nearest-plane inequalities. [Frozen protocol](protocol.md) · [Selector wrapper](../../../../code/research-audits/dyadic-single-row/affine-orbit-holdout/run.py) · [Per-case records](cases)

The freeze SHA-256 is 0fa872045a5d9f615bde67d377f8170b3d83b3ce47c5433411781f46f902e56c. The blind ledger SHA-256 is c9b24f31b1a3731e67b0edcb7e66b6b71b2c85693c8786a5f8e7924aafff828f. After all 27 records were saved, a separate integer dot-product comparison checked every archived shell word and every saved baseline, selected and per-anchor witness. The grade checks took 0.21 seconds across all cases. The planned coset diagnosis was reassigned to the external collaborator after the freeze and is recorded separately from these selector results. [Freeze manifest](../../../../code/research-audits/dyadic-single-row/affine-orbit-holdout/frozen.json) · [Grade-only comparison program](../../../../code/research-audits/dyadic-single-row/affine-orbit-holdout/verify_grades.py) · [Archived exact shells](../../../../code/experiments/ramified_pullback_truth.json)

Together with the initial pilot, the fixed selector hit 29 of the 30 supported unary inputs from this previously studied panel. Its unconditioned output remains a verified upper bound.
