# Extracting homogeneous words from a four-bit affine cube

The predeclared graphs use \(R=\mathbb Z[X]/(X^8+1)\), \(Q=16\), and \(y=Hx\bmod Q\). The second slope is \(H=1+8(X-X^{-1})=1+8X+8X^7\). The bit positions, both centers, zero offset, two squared cutoffs and exact slopes are frozen in [fixture.json](../../../../code/research-audits/lee-local-density/rectangle-extraction-replay/fixture.json).

For each graph enumerate all 16 masks on the four specified monomials. With \(x\) fixed, price all coordinates of \(y\) against the specified target. Choose the lexicographically smallest optimum and record the full coordinatewise tie information. Record all 24 face differences and all 32 directed edges of these chosen lifts, including whether all their endpoints are affordable. If all 16 labels are affordable and all faces close, return the four edges at the zero mask as homogeneous witnesses. This extraction reads only the fixed-label pricing results and the affine cutoff.

After extraction, independently enumerate every nonzero integral two-track word through the predeclared homogeneous cutoff. Use direct powers of the signed shift to evaluate its congruence. This tests fixed-label completion and extraction on these two graphs.

Run `python3 check.py` in this directory. The full transcript is stored in `results.json`. Costs in the label and face/edge transcripts are exact; label energies are recorded in quarters.

## Recorded output

| Slope | Affordable labels out of 16 | Closed affordable faces out of 24 | Affordable edges out of 32 | Extracted edges | Nonzero homogeneous words through squared norm 2 |
|---|---:|---:|---:|---:|---:|
| Identity | 16 | 24 | 32 | 4 | 16 |
| Perturbed | 1 | 0 | 0 | 0 | 0 |

The identity graph returned the four positive words \\((X^i,X^i)\\) for \\(0\\le i<4\\), each of squared norm two. For the perturbed graph only mask 0000 was affordable. Its other fixed-label optimum energies were 114, 122, 226, 234 and 242. Independent direct enumeration checked all 512 nonzero integral two-track words through squared norm two on each graph. It proves the strict lower bound on the perturbed minimum through that cutoff. The [complete machine-readable output](../../../../code/research-audits/lee-local-density/rectangle-extraction-replay/results.json) includes fixed-label ties and the differences on every face and edge.
