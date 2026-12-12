# Full-rank affine correction on five historical marked ideals

The written-Gram selector found a shortest vector on all five degree-32 inputs. The raw menu of Gram-LLL columns and pair sums found one. Each of the four additional hits came from applying nearest-plane correction to a pair sum or difference. Each corrected winner's signed rotation orbit equals the entire independently archived 64-vector shell. [Frozen rules](protocol.md) · [Selector](../../../../code/research-audits/dyadic-single-row/affine-orbit-pilot/run.py) · [Raw outputs and witnesses](../../../../code/research-audits/dyadic-single-row/affine-orbit-pilot/results.json) · [Comparison](../../../../code/research-audits/dyadic-single-row/affine-orbit-pilot/comparison.json)

All entries under the three menus are squared lengths. The anchor and target columns are numbered in the order returned by ordinary Gram-LLL. “Hit anchors” counts how many of the eight anchors returned at least one exact winner.

| Historical case | Columns | Pairs alone | Corrected | Reference | Anchor and winning target | Hit anchors | Seconds |
|---|---:|---:|---:|---:|---|---:|---:|
| fresh-nonfree-2 | 109 | 115 | 100 | 100 | 4, \(b_1-b_{31}\) | 2 | 4.30 |
| hermitian-nonfree-12 | 126 | 138 | 122 | 122 | 13, \(b_3+b_{12}\) | 6 | 4.32 |
| hermitian-nonfree-13 | 128 | 146 | 114 | 114 | 19, \(b_{14}+b_{30}\) | 4 | 4.32 |
| hermitian-nonfree-14 | 94 | 118 | 94 | 94 | 6, \(b_{27}\) | 6 | 7.88 |
| hermitian-nonfree-15 | 109 | 123 | 105 | 105 | 26, \(b_7-b_9\) | 1 | 6.38 |

Each case received 1,024 raw proposals and 8,192 corrections. Of the 40,960 corrections, 262 returned zero and 34,209 returned a nonzero vector shorter than its own target. All five processes finished on the first attempt within their individual 60-second wall limits. Their combined elapsed time was 27.19 seconds. Every residual was priced in the input Gram and checked against its exact nearest-plane inequalities.

The freeze manifest SHA-256 is 3ec8f983f49be85f27a7bd5d4cd202769b98c0b3c73204d0619027da9f5e6655. The selector output SHA-256 is e699207577e6b05aa5b2672bcf98829bc14e45e508761f0b5fed5fc5010e3920. The five selector records were saved before opening the reference minima for comparison. A separate integer dot-product check repriced all 13 saved witness records per case and compared the complete signed orbit of the selected word with the archived shell vector by vector. [Freeze manifest](../../../../code/research-audits/dyadic-single-row/affine-orbit-pilot/frozen.json) · [First case's archived reference](../../../../code/experiments/ramified_pullback_truth.json) · [Four archived references](../../original-target-2026-12-05/hermitian-projection/truth)

These five nonfree ideals were already used in the Hermitian-projection study. Their archived exhaustive enumerations establish optimality here. Applied to an unrestricted input, the selector alone gives a verified upper bound.
