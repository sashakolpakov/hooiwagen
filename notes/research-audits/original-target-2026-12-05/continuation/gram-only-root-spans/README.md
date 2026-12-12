# Shortest and successive minima from two verified root spans

All four public Gram/action fixtures yielded their complete shortest shell and all eight successive squared minima without recovering an orthogonal frame. Each shortest shell contained eight signed words. On three fixtures the independently selected primal and dual bases shared **zero underlying root lines**. Their measured squared-cap products ranged from 3.744 to 4.213, below the certificate threshold of 7.

The four inputs came from the earlier Gram-acquisition panel. This follow-up froze a new selection rule before computing any roots or original minima. It reconstructed the coefficient Grams $G_0$ from the earlier public pair lists. Neither stage of this replay read the hidden bases or their held-out Grams. The computations below used classical exact enumeration in ordinary dimension eight. [Frozen protocol](../../../../../code/research-audits/original-target-2026-12-05/continuation/gram-only-root-spans/protocol.json) · [Public matrices and recovered Grams](../../../../../code/research-audits/original-target-2026-12-05/continuation/gram-only-root-spans/inputs.json) · [Underlying theorem](../BINARY_GRAPH_ROOT_SPANS.md)

## Complete root lists

The table uses $a\times4$ for four consecutive squared successive minima equal to $a$. Candidates are all signed words including zero in the selected dual superlattice through $T$. Membership rejects are candidates outside the original physical lattice.

| Input | Hull roots | Primal cap $T$ | $TS$ | Candidates | Membership rejects | Physical ball | Successive squared minima |
|---|---:|---:|---:|---:|---:|---:|---|
| Graph, odd-weight slope | 240 | 230 | 3.74436 | 25 | 0 | 25 | $227\times4,230\times4$ |
| Graph, even-weight slope | 16 | 248 | 4.21275 | 1,529 | 1,464 | 65 | $124\times4,176\times4$ |
| Direct sum of chain ideals | 48 | 232 | 3.75132 | 169 | 96 | 73 | $116\times4,120\times4$ |
| Coupled chain generators | 112 | 232 | 3.76194 | 81 | 48 | 33 | $220\times4,232\times4$ |

Case 2 shows why final membership matters: 1,464 of 1,529 superlattice points were excluded. Case 3 gives a separate distinction. Its hull ball through squared norm two contained 57 points, including zero and eight nonzero points strictly below two; the selector retained precisely its 48 norm-two roots.

## Incomplete lists and failed attempts

Two additional list rules were fixed for every input. The first chose one sign per root line, then omitted every third line in lexicographic order. Cases 1, 3 and 4 still produced independently certified complete physical balls. Their measured products were 3.76166, 4.14831 and 3.89289, respectively. In case 3 thinning raised $T$ from 232 to 240 and increased the superlattice candidate count from 169 to 385. Case 2 retained only six lines and both spans had rank six. A second control restricted each list to its first seven root lines; its two span ranks were respectively 4, 7, 5 and 4 on the four cases.

Of 12 attempts, seven passed the rank and product checks and five stopped at verified rank deficiency. There were no timeouts or cap rejections. The four hull enumerations visited 1,392 nodes and found 428 points through norm two, of which 416 were roots. The seven accepted superlattice searches visited 6,503 nodes and returned 2,343 candidates, rejecting 1,904 by membership and retaining 439 physical words across attempts. These aggregate counts include repeated words across variants.

For verification an independent routine enumerated each original closed ball directly from $G$ by solving exact quadratic inequalities on coordinate prefixes using Schur complements. It computed successive minima by the rank of the entire sublevel set at each distinct price. The six distinct case/cap calls visited 1,820 nodes and returned 414 words. Every accepted search matched the direct reference as a full signed set and on every successive minimum. The separate calls shared no selected dual basis, affine filter or recursion code. [Full counts, rational caps, bases and witnesses](../../../../../code/research-audits/original-target-2026-12-05/continuation/gram-only-root-spans/results.json) · [All roots and physical words](../../../../../code/research-audits/original-target-2026-12-05/continuation/gram-only-root-spans/words.jsonl)

## Construction and reproduction

In written coordinates the hull consists of the integer vectors $w$ for which $G_0w$ is even. Kernel reduction mod 2 and integer HNF compute its basis; the determinant gives an independent index check. Every returned root is checked in the hull at $w^TG_0w/2=2$. It supplies a primal physical word $w$ and an integral dual covector $z=G_0w/2$, with physical dual vector $G^{-1}z$. The two greedy selections sort by $w^TGw$ and $z^TG^{-1}z$ independently. The largest selected prices are $T$ and $S$.

For the selected covector matrix $Z$ in reverse order, the superlattice has basis $Y=Z^{-T}$. The selector checked the Gram–Schmidt lower bound $1/S$ on all squared lengths of this basis, enumerated the closed cap in $Y^TGY$, and kept exactly the points with integral original coordinates. The independent primal span within $T$ certifies that this ball contains all eight successive minima. Matrix, membership and energy computations are rational throughout. [Selector](../../../../../code/research-audits/original-target-2026-12-05/continuation/gram-only-root-spans/selector.gp) · [Reference](../../../../../code/research-audits/original-target-2026-12-05/continuation/gram-only-root-spans/reference.gp)

The manifest SHA-256 is `64f3d5ef21fb31fd698512299353368db2e63eb7680300b6509a95b0d85477d7`. To repeat with the recorded GP binary, copy this directory and the preceding public Gram-acquisition manifest, public input and pair ledger at their relative paths. Omit `results.json` and `words.jsonl` from the copied root-span directory. Run `python3 -B run.py run` there. Each GP call had a hard 30-second wall budget. Public calls took 0.048–0.060 local wall seconds per case including all three list variants, and each reference call took under 0.037 seconds. [Manifest](../../../../../code/research-audits/original-target-2026-12-05/continuation/gram-only-root-spans/manifest.json) · [Reproduction driver](../../../../../code/research-audits/original-target-2026-12-05/continuation/gram-only-root-spans/run.py)
