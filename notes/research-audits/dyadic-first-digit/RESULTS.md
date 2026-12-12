# First uncertain dyadic digit on the frozen marked inputs

When the selected LLL column was above the true minimum, its unit-residue bit matched a minimum on **9 of 15** inputs. Always choosing zero matched **10 of 15**. All 15 cases had a single signed rotation orbit of minimizers. The LLL bit was the only successful prediction on three cases, zero was the only successful prediction on four, both succeeded on six and both missed on two.

The full historical panel supplied 30 eligible rank-one inputs and two higher-rank controls. The predictor and input selection were frozen before computing the residue bits. Its local generator is the first least-valuation column of the HNF in the marked chart that sends the first written basis vector to 1. Its prediction uses the least-energy column of the ordinary exact Gram-LLL basis, with first-column tie breaking. No reference shell is read during prediction. The fixed-zero baseline uses the identical chart, generator and normalization. [Frozen protocol](PROTOCOL.md) · [All input-only predictions](../../../code/research-audits/dyadic-first-digit/predictions.json) · [Original panel](../../../code/research-audits/original-target-2026-12-05/hermitian-projection/inputs.json)

| Cases | Number | LLL bit, any minimum | Zero, any minimum | LLL bit, whole shell | Zero, whole shell | LLL bit, retained orbits | Zero, retained orbits |
|---|---:|---:|---:|---:|---:|---:|---:|
| All eligible | 30 | 24 | 21 | 22 | 19 | 27/46 | 32/46 |
| Nonprincipal order-17 ideal | 26 | 20 | 17 | 18 | 15 | 23/42 | 28/42 |
| Free controls | 4 | 4 | 4 | 4 | 4 | 4/4 | 4/4 |
| LLL column attained minimum | 15 | 15 | 11 | 13 | 9 | 18/31 | 22/31 |
| LLL column missed minimum | 15 | 9 | 10 | 9 | 10 | 9/15 | 10/15 |

All 2,944 signed minimum vectors were included. In the unweighted order-17 case, 12 of 16 orbits have bit zero and four have bit one. The LLL column is itself a shortest vector of bit one. This accounts for eight more retained orbits under the zero baseline on that input. In every case with an exact LLL column, matching at least one orbit follows from the definition. The two omitted controls, delayed-grade-2 and delayed-grade-4, fail the public rank-one action test. The evaluation checked the squared norm and bit invariance of every member of every complete orbit; there were no missing shells or failed computations. This experiment estimates retention by one prescribed digit on this historical family. It does not recover a word given the digit. [Per-case results, including exclusions](../../../code/research-audits/dyadic-first-digit/results.json) · [Independent reference construction](../original-target-2026-12-05/hermitian-projection/RESULTS.md)

For the local computation, write \(P=1-\zeta\). For a nonzero integral coefficient vector \(c\), divide by \(P\) while its coefficient sum is even. In \(c=(1-X)h\), the unique quotient is \(h_0=(c_0-\sum_{i>0}c_i)/2\), \(h_i=h_{i-1}+c_i\). After stripping, reduce the unit polynomial at \(X=1-P\) in \(\mathbb F_2[P]/P^4\). Divide by the stripped HNF-column unit in the same ring. The eight units split into two cosets of \(\langle1+P\rangle=\{1,3,5,15\}\) in low-to-high coefficient bitmask notation. The canonical representatives are 1 and 7, corresponding to the reported bits zero and one. Common chart denominators cancel in the ratio.

Reproduce with the following commands from the repository root. The script checks the frozen input and protocol hashes. The input-only predictions have SHA-256 f7b648bd98cdc5f7d9c454a4113119a2b5d53ab928a63fd9e224d1f3a7cb77dd. [Replay source](../../../code/research-audits/dyadic-first-digit/run.py)

~~~sh
python3 -B research-audits/dyadic-first-digit/run.py select
python3 -B research-audits/dyadic-first-digit/run.py evaluate
~~~
