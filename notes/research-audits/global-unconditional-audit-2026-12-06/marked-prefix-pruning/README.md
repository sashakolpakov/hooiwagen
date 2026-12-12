# Exact prefix pruning: certification gains and overhead

The single frozen run passed its independent checks in **39.64 seconds**.
The global energy grid reduced search nodes on the norm-97 inputs. The more
expensive prefix and Fischer tests generally increased running time; they did
not finish the difficult even minimum-six case, and they made the I193 case
time out when the baseline completed.

**This main panel measured certification.** Every cheapest public LLL column
already attained the archived minimum; the explicit ordinary control used its
written identity basis. No shortest vector was supplied to initialization,
but no main search needed to improve its incumbent. The separate budget tests
did exercise actual incumbent improvements. An incomplete search remains
incomplete even when its incumbent happens to equal the reference minimum.

## What was implemented

All four modes perform exact strict-improvement enumeration in a common
verified basis, with the same ascending integer visit order:

| Mode | Additional rule |
|---|---|
| 0, baseline | Exact LDL lower bounds and cutoff `best-1` |
| 1, global grid | Round the cutoff to the energy grid; use the Smith divisor lower certificate |
| 2, prefix grid | Also round to the exact affine energy progression of each fixed suffix |
| 3, Fischer | Also test the exact lag-`n/4` correlation bound |

The baseline is an isolated adaptation of
[gp_exact_search.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/public-line-cone/gp_exact_search.py), with checkpoints
and counters added equally to all modes. The affine progression is inherited
from [odd_dual_certificate.py](../../../../code/experiments/odd_dual_certificate.py).
The exact rules and their scope are proved in
[INCREMENTAL_ENERGY_AND_ORBIT_CERTIFICATES.md](../INCREMENTAL_ENERGY_AND_ORBIT_CERTIFICATES.md).

For a marked input of ring degree `n`, the lower invariant is the product of
the `n` smallest Smith invariants of the integral Gram. Using the full Gram
determinant at higher ring rank would be wrong. The preparation verifies
integer unimodular Smith equivalence matrices, the LLL basis change, the
rational square completion, the transported marking, and the Fischer form.
The independent artifact checker additionally recomputes Smith form with
FLINT. No coefficient chart, ideal factorization or native short word is used.

## Frozen results

Cells below give **node-entry attempts / GP search seconds**. Times have
millisecond resolution and exclude separately recorded process startup and
shared preparation. These are single observations, not timing distributions.
`N` means the node limit was reached; `T` means the soft deadline was reached.
Every cell without `N` or `T` is a complete search with the stated minimum.

| Fixture; known minimum | Baseline | Global grid | Prefix grid | Fischer |
|---|---:|---:|---:|---:|
| Ordinary control; 5 | 6 / .001 | 6 / .000 | 4 / .000 | 4 / .001 |
| Even degree 32, dimension 64; 6 | 100001 / 1.940 **N** | 100001 / 2.266 **N** | 17886 / 2.454 **T** | 5254 / 2.513 **T** |
| Primitive norm-97 metric; 10 | 1071 / .013 | 637 / .008 | 636 / .021 | 636 / .044 |
| Norm-97, large shear; 10 | 1119 / .012 | 667 / .008 | 666 / .021 | 666 / .043 |
| Norm-97, large scale; `10s` | 1867 / .022 | 637 / .008 | 636 / .024 | 636 / .049 |
| Unimodular nonprincipal I193; 3 | 63289 / .884 | 63289 / .958 | 44879 / 2.522 **T** | 16725 / 2.504 **T** |
| Archived dense degree-8 Q16 graph; 27 | 657 / .007 | 657 / .008 | 656 / .020 | 656 / .043 |
| Degree-four `(A,t)=(11,4)`; 11 | 15 / .001 | 15 / .001 | 14 / .001 | 14 / .001 |
| Degree-four `(101,11)`; 101 | 15 / .001 | 15 / .001 | 14 / .000 | 14 / .001 |

Here `s=2^128+51`. The sheared fixture has 260-bit Gram entries and 1089-bit
marking entries; the scaled fixture has 132-bit Gram entries. Both arise by
the fixed public transformations in [PROTOCOL.md](PROTOCOL.md). They test
written height, not a new hardness distribution. The archived dense graph was
already solvable by ordinary exact Gram enumeration; this ablation did not
newly close its earlier failures under other search methods.

The ordinary control deliberately bypasses LLL in **every** mode, so its
modulus-two suffix remains in the designated position. Its comparison tests
the rule and is not an unchanged-LLL benchmark. Its pivots are `6,6,11/3`.
With the third coordinate fixed to either sign of one, the prefix cap drops
from four to three and rejects the branch. Independent enumeration also
checks the nonempty suffix ball through eleven, containing exactly four
vectors with energies `5,7,7,9`.

The global grid reduced norm-97 nodes by about 40%, and scaled norm-97 nodes
by about 66%. Whole worker times on these tiny searches were roughly
0.24–0.34 seconds and were dominated by startup; the recorded data do not
establish an end-to-end speedup. The stronger cuts saved at most one additional
node on those cases. Fischer made two rejections on each of the primitive and
scaled norm-97 cases but saved **no node entries** relative to prefix-only
search: with unchanged incumbents and visit order, those rejected branches
would already have had empty next integer intervals.

The smaller node counts in the timed-out I193 and even cases are **not**
pruning gains; those traversals stopped earlier. The even case is the genuine
minimum-six fixture from [the earlier LLL control](../../odd-graph-lll-control.md).
There is no finite minimum-22 negative fixture or claim in this experiment.

## Work, limits and independent checks

[run/results.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/marked-prefix-pruning/run/results.json) retains every case, mode and limit.
[process.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/marked-prefix-pruning/process.json) records the complete 39.642-second process run.
The nine shared preparations cost 4.834 seconds, the 36 main mode processes
25.273 seconds, and the 36 budget-check processes 8.924 seconds. Independent
check processes cost 0.263 seconds. Remaining time was orchestration. Matrix
fixture construction, before review and timing, cost a separately recorded
0.093 seconds and invoked no LLL or SVP routine.

The degree-64 shared setup cost 2.542 seconds. Its GP components were 45 ms
for marking checks, 445 ms for LLL and transport, 246 ms for rational square
completion, 41 ms for Smith data, 2 ms for grid preparation, and **1200 ms for
the Fischer form**. Independent preparation verification cost another 0.322
seconds. Optional preparation was computed once for the ablation and recorded
separately; omitting it in a future lighter solver was not timed here.

The main panel charged 423,960 node-entry attempts and 423,924 candidate
attempts, including rejected work. It made 89,992 prefix-grid tests and
24,591 Fischer tests, with eight prefix-grid rejections and four Fischer
rejections. There were 4,590,180 affine-tail updates and 1,201,664 Fischer-tail
updates. All main counters are complete: the observed stops were node limits
or soft deadlines, and there were no hard process kills. At a node cap, the
reported `100001` includes the terminal attempted entry; at most 100000 nodes
were processed.

The limits were 10 seconds per shared preparation, 3 seconds per mode,
100000 processed-node allowance, and 150 seconds for the full panel and its
checks. The 2.70-second absolute soft deadline includes worker startup and
leaves time to return counters. Process-group hard caps include GP descendants
and checkpoint publication. A hard kill would return the last atomically
published attaining witness and label checkpoint counters as lower bounds;
that recovery path was reviewed but was not exercised by a hard kill here.

Every completed improvement atomically publishes energy and witness together
before the next budget test. The 36 frozen small-budget runs initialized with
the largest verified basis column solely to test this path. Twenty runs
improved it; twelve stopped after an improvement and retained that valid
witness. There were 28 incomplete and eight complete budget runs.

[artifact_verification.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/marked-prefix-pruning/artifact_verification.json) independently checks
all **72 returned witnesses** in the original Grams, all **30 completed main
minima**, every Smith list, and counter identities. It also checks two rank-two
controls where using the full determinant would falsely exclude a real short
vector. [independent_tiny.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/marked-prefix-pruning/independent_tiny.py) imports no pruning backend:
it uses inverse-Gram coordinate bounds to enumerate the three tiny balls and
the nonempty ordinary suffix ball. Its complete records are in
[independent_tiny_results.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/marked-prefix-pruning/independent_tiny_results.json).

All 21 final hashes were reviewed before the first optimizer execution.
[REVIEW_LEDGER.md](REVIEW_LEDGER.md) preserves one pre-execution reporting fix;
no case, arithmetic rule or limit was tuned after results. No benchmark was
rerun and no prior experiment was modified.

The exact certificates are useful additions, but this panel supports only the
cheap global grid as a practical improvement in node count. It gives no
quasipolynomial bound on the surviving tree, and the stronger tested cuts do
not resolve arbitrary marked-input SVP.
