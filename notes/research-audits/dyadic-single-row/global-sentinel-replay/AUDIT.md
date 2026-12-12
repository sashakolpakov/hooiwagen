# Exact replay of the global sentinel bit

The same two-track graph over the Gaussian integers gave all three decision comparisons. Its squared minimum is four. At cutoffs 3, 4 and 5, the respective compiled graphs have winning physical bits **1, 0 and 0**. The equality case follows the same branch as a strictly larger cutoff. Each winning physical shell contains four words.

| Cutoff | Augmented source minimum | Source box candidates | Rejected by energy | Rejected by graph membership | Retained, including zero | Compiled winning bit |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 7 | 5,625 | 5,500 | 116 | 9 | 1 |
| 4 | 8 | 5,625 | 5,452 | 164 | 9 | 0 |
| 5 | 8 | 5,625 | 5,356 | 244 | 25 | 0 |

The input uses modulus 4 and slope 1+2i. A physical coefficient box of 625 candidates contained zero and four nonzero words through squared grade four. For example x=1+i and its output −1−i each cost two. The independent source and augmented boxes are fully counted in the [exact ledger](../../../../code/research-audits/dyadic-single-row/global-sentinel-replay/results.json).

Each actual output has degree two, three tracks and modulus 2^600. The program verified the six-dimensional determinant, recovered the two coefficient multipliers by Newton inversion, and checked their graph equation and their all-ones reduction over R/2R. Each output passed all 64 full coefficient residue checks. In particular, the class 1+i survives when the scalar bit at i=1 is zero. All 30 cleared factors also passed the prescribed full-ring parity tests.

A 90-digit approximation proposed the shear numerators. Independent rational comparisons certified the Gram matrices of the rounded graphs. For each output, all six leading principal minors of each of the two relevant forms were positive using an 80-bit dyadic bracket for the cube root. These inequalities bound every omitted vector and prove that the listed first physical grade of each bit is global. The exact squared grades are 400 or 401 bits long and appear in the ledger.

The same inequalities verify the hypotheses of the source theorem's infinite Gaussian tail bound. The weight of all wrong-bit words, divided by the weight of a single correct minimizer, is at most 1/255 on each case. The program evaluated no Gaussian sums and used no conditional sampler. It supplied the Gram and arithmetic ingredients of that analytic certificate.

The protocol and program were hashed before the sole execution. It completed in 3.391 seconds locally, with no failed assertions or timeouts. From this directory the replay command is `/Users/sasha/.venvs/global/bin/python -B check.py`. [Protocol](PROTOCOL.md) · [Freeze hashes](../../../../code/research-audits/dyadic-single-row/global-sentinel-replay/freeze.sha256) · [Replay source](../../../../code/research-audits/dyadic-single-row/global-sentinel-replay/check.py) · [Execution log](run.log) · [General theorem](../GLOBAL_THETA_PARITY_BIT.md)
