# Ramified pullback lines for exact shortest-vector acquisition

Pricing all physical ramified-flag columns on their saturated quartic lines found a shortest vector on **7 of 8 freshly generated nonprincipal metrics**. Ordinary LLL found one on 2 of 8. Pulling the columns back to the ambient lattice also found one on 2 of 8. Adding those pullback lines to the physical lines introduced no further shortest vectors on any of the 28 tested inputs. One fresh input has certified minimum 66 and every one of its 1,922 proposed lines has minimum at least 74.

## Coverage and the failed input

Each entry counts inputs on which the method attained the independently certified ambient minimum. “Prior one line” takes the single least-energy physical LLL column across all flag levels, then solves its saturated quartic line. “All physical” uses every column and level. Each LLL baseline uses the same fixed exact reduction on the same input basis.

| Cohort | Ordinary LLL | Prior one line | All physical | All pullbacks | Union |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original ten, retrospective | 9/10 | 10/10 | 10/10 | 9/10 | 10/10 |
| Previous eight holdouts, retrospective here | 3/8 | 3/8 | 6/8 | 3/8 | 6/8 |
| Delayed-shell controls | 2/2 | 2/2 | 2/2 | 2/2 | 2/2 |
| Fresh nonprincipal metrics | 2/8 | 2/8 | **7/8** | 2/8 | **7/8** |

For the eight fresh inputs, saturating all ordinary LLL columns at level zero also gave exactly the ordinary LLL energies. The five additional successes required positive flag levels. The table gives squared energies. Column and level indices start at zero. The shell column counts signed reference words lying directly in the selected union.

| Fresh seed | True minimum | Ordinary LLL / all pullbacks | All physical | First best physical level, column | Column energy | Direct shell coverage |
| ---: | ---: | ---: | ---: | --- | ---: | ---: |
| 0 | 102 | 102 | 102 | 0, 24 | 102 | 16/128 |
| 1 | 96 | 96 | 96 | 0, 13 | 96 | 56/64 |
| 2 | 77 | 89 | 77 | 13, 19 | 154 | 8/64 |
| 3 | 105 | 113 | 105 | 28, 19 | 420 | 16/64 |
| 4 | **66** | 74 | **74** | 0, 11 | 74 | **0/64** |
| 5 | 110 | 118 | 110 | 15, 16 | 220 | 24/64 |
| 6 | 116 | 118 | 116 | 29, 13 | 464 | 16/64 |
| 7 | 114 | 126 | 114 | 30, 17 | 456 | 8/64 |

Multiplication by the known isometry \(J\) gives all signed rotations of any recovered word. Closing the recorded optimal witnesses under this action recovers the **entire fresh shell in all seven successful cases**, including both 64-word orbits for seed zero. This coverage statement uses the independent enumeration to establish that the list is complete.

On seed four, all 64 ambient shortest vectors lie in \(P^2L\setminus P^3L\), and none lies in any selected line. All child searches finished. Changing the exact four-dimensional solver or searching further inside these same rational spaces cannot attain 66. On the earlier eight holdouts, the physical lines repair seeds five, seven and ten. Seeds six and eight still have global minima 90 and 79 and best line energies 92 and 84, respectively.

The delayed controls have squared minima 68 and 264. Full-dimensional enumeration agreed with the independent interval construction on the complete shells of 32 and 64 words. Ordinary LLL already found an optimum at level zero for both. These controls establish that the selector handles these two higher-projected-grade examples, while its measured improvement comes from other inputs.

## A cheaper explanation discovered after the run

Let \(i=J^{n/2}\) and \(\eta=J^{n/4}\). For a physical flag column \(b\), divide repeatedly by \(1-i\) as long as \((1+i)b/2\) has integral coordinates. Every successful division halves its squared norm because \(i\) is an isometry and \(i^2=-1\). These divisions recover all five fresh improvements, including the level-28 column of squared norm 420 that yields a shortest vector of squared norm 105 after two divisions. They match the optimal physical-line energy on 27 of the 28 inputs.

The remaining case is earlier seed seven. Its level-four, column-26 word has energy 126 and equals \((1-\eta^3)w\), with \(w\) integral of energy 88. The following post-hoc rule matches all 28 optimal physical-line energies. Keep the maximal integral Gaussian quotient and also try dividing it once by \(1-\eta^k\) for each \(k=1,3,5,7\). Integrality can be checked by applying \((I+\eta^k+\eta^{2k}+\eta^{3k})/2\). Score each integral quotient in the original Gram matrix. Every quotient belongs to the saturated physical line. The replay tested all 27,264 physical columns and used no child SVP calls. It uses the frozen flag bases as input to isolate the scalar test. [Divisibility replay](../code/experiments/ramified_pullback_divisibility.py) · [Per-case witnesses and work](../code/experiments/ramified_pullback_divisibility.json)

This simplification was found using the completed experiment. Its matched costs are retrospective, including the eight metrics that were prospective for the original rule. An untouched panel can now test the scalar rule directly. Reaching the three failures of the full rule requires proposing a space outside the existing union. Further quartic scalar divisions of the same columns stay inside that union.

## Cost

All 28 selectors and references finished within the declared budgets. The selector verified 856 ambient LLL bases, recorded 54,528 proposals and priced 44,826 distinct saturated quartic lines. The child solves used 1,200,940 exact enumeration nodes and 44,826 additional four-dimensional LLL calls. A separate audit reconstructed each physical and pulled-back column from the recorded level bases and confirmed the original energy and normalized rational span for all 54,528 assignments.

Of these children, **44,696 contain no global minimum**. They consumed **1,197,670 nodes**, about 99.7% of all charged child-enumeration work. Only 130 children meet a certified ambient first shell. These counts include all three completely failed inputs, not just the successful cases.

On the eight fresh degree-32 inputs the selectors took a median 49.1 seconds per case, and the independent full-dimensional references took a median 22.3 seconds. Both ran on the same machine under a mixed four-process workload. The selectors used 400,766 child enumeration nodes in total, and the ambient verifiers used 8,281,518 certification nodes. The node counts refer to different dimensions and exclude PARI's upper-bound proposal work. These timings support using the full-dimensional reference at degree 32. The scale and sample do not establish growing-dimension coverage or an exact algorithm for arbitrary invariant metrics.

## What the selector receives

Write \(L=\mathbb Z^d\) in its input basis, with squared norm \(x^T Gx\). The integral isometry \(J\) represents the dyadic root of unity and satisfies \(J^n=-I\), with ring rank \(r=d/n\). The selector receives only the two integer matrices. Its output is an upper bound on the squared shortest-vector length. A separate full-dimensional calculation determines which selections contain a true minimum.

Let \(P=I-J\). At every level \(0\le j<n\), take the column Hermite normal form \(H_j\) for \(P^jL\) and run deterministic exact Gram-LLL on \(H_j^TG H_j\). For each column \(u\) of its unimodular transform, use both \(b=H_j u\) and \(v=P^{-j}b\). The \(b\)'s form a basis of \(P^jL\), so the \(v\)'s form a basis of \(L\). The implementation verifies the integral pullback, its determinant, the original product identity, every layer index \(2^{rj}\), and \(H_n=2I\). At level zero the two bases coincide.

For either column \(w\), take the rational span of \(w,J^{n/4}w,J^{n/2}w,J^{3n/4}w\). Intersect this four-dimensional space with the original integer lattice and find its shortest nonzero word in the original Gram metric. Each distinct rational line is priced once. There are at most \(2nd\) proposals. The exact solve on a selected line certifies its local optimum. Global coverage depends on whether any selected line meets the first shell.

## Frozen study and reference

The retrospective sample contains ten earlier inputs and eight earlier held-out invariant metrics. The eight prospective inputs all use the same order-17 nonprincipal ideal in degree 32. For each new seed \(s=0,\ldots,7\), two negacyclic matrices \(F_0,F_1\) have ternary coefficients determined by the first byte of SHA-256 on the ASCII strings `ramified-pullback-acquisition-v1-2026-12-05|s|row|site`, reduced modulo three and shifted by minus one. The physical metric is \(I+F_0^TF_0+F_1^TF_1\), expressed in the ideal's integral basis. The free controls occur only in the retrospective set. The prospective seeds test new invariant metrics on one fixed ideal class.

Two further retrospective controls have ring rank two, respective field degrees eight and sixteen, and winning projected child grades two and four. Both full shells have separate analytic classifications verified by a finite residue join. The selector receives their integer Gram matrices and scalar actions through the same interface. [Control construction](CONDUCTOR_SQUARE_ROOT_LIFTS.md) · [Control and reference generator](../code/experiments/ramified_pullback_controls.py)

The source, public inputs, two existing reference files, budgets and their dependencies were fixed before running the selector or generating new reference shells. The manifest SHA-256 is `05e09ed581d2b9bb4052198de90c5573eebaeaaafd8554331753206359567848`. The per-case LLL budget is 180 cumulative wall seconds. Child enumeration allows at most 100,000 nodes per line and two million nodes per case. Independent ambient verification allows five million enumeration nodes and 150 seconds per fresh input or control. PARI proposes an upper-bound witness. Rational LDL reconstruction, integer interval enumeration and original-metric evaluation certify the full ambient shell. [Protocol](../code/experiments/ramified_pullback_protocol.json) · [Frozen inputs](../code/experiments/ramified_pullback_inputs.json) · [Manifest](../code/experiments/ramified_pullback_manifest.json)

The membership audit takes each ambient minimum and each line representative separately. It forms the four orbit columns, selects their first independent coordinate rows, and normalizes the resulting rational matrix to the identity on those rows. This uniquely identifies the subspace. The audit compares whole normalized matrices and independently verifies each reported child witness and its ambient energy. Coverage counts signed ambient shell words in the union of the qualifying spaces.

A second audit uses complete integer nullspaces instead of normalized pivot coordinates. It certifies all 64 reference minima outside each of the 1,881, 1,891 and 1,922 proposed lines on the three failed inputs. A separately implemented exact PARI/GP enumeration checks every saturated child on the fresh failure through squared energy 73. All 1,922 balls contain only zero; the check visits 9,672 nodes. Together with the recorded energy-74 witness, this independently proves that the minimum on the full proposed union is 74. The frozen source hashes still match. [Independent checker](../code/experiments/ramified_pullback_independent_audit.py) · [Audit results](../code/experiments/ramified_pullback_independent_audit.json)

The [algebra and cost note](RAMIFIED_PULLBACK_GEOMETRY.md) proves integrality and the polynomial cost of the uncapped fixed-degree menu, and explains why the one-period pullback cutoff does not exhaust the associated unit orbit.

## Reproduction

Use Python, python-flint, SymPy and PARI/GP. The frozen records include each proposal's level, column, branch, raw energy and rational-line index. The line records contain the saturated child optimum and witness, number of shortest words, node counts and completion status.

```sh
python3 -B experiments/ramified_pullback_acquisition.py verify
python3 -B experiments/ramified_pullback_acquisition.py run --jobs 4 --output-dir /tmp/ramified-pullback-replay
```

The replay writes into a fresh output directory. [Selector and evaluator](../code/experiments/ramified_pullback_acquisition.py) · [Selection ledger](../code/experiments/ramified_pullback_selector.json) · [Independent reference shells](../code/experiments/ramified_pullback_truth.json) · [Coverage and first winning source by branch](../code/experiments/ramified_pullback_evaluation.json)
