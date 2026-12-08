# Exact coset exclusion for all 64 column anchors

**Every one of the 256 certified shortest vectors lies outside every tested coset, even when all 64 Gram-LLL columns may serve as anchors.** This includes the 56 columns omitted by the earlier eight-anchor rule. Each anchor was tested against the same 4,096 single and signed-pair targets and, separately, against zero. The comparison used the original written degree-64 Gram and mark and the complete archived shell of squared minimum four. [Public input](../../no-descent-64/input.json) · [Shell certificate](../../no-descent-64/README.md) · [Earlier eight-anchor comparison](../degree64/RESULTS.md)

| Anchor set | Raw target–minimum pairs | Matches | Zero target–minimum pairs | Matches |
|---|---:|---:|---:|---:|
| Original eight columns | 8,388,608 | 0 | 2,048 | 0 |
| Remaining 56 columns | 58,720,256 | 0 | 14,336 | 0 |
| All 64 columns | 67,108,864 | **0** | 16,384 | **0** |

For each orbit matrix \(C=[y,Jy,\ldots,J^{63}y]\), the record gives integers \(u,d\) satisfying \(uC=d e_1^{\mathsf T}\), with \(d>0\). If \(v-x\in C\mathbb Z^{64}\), then \(uv=ux\bmod d\). All 256 minimum residues were distinct for each anchor. The targets, including zero, gave between 3,970 and 4,033 distinct residues per anchor. In every case the two residue sets were disjoint, so the first inverse row settled every pair. The code also verified every raw energy against the prior frozen records and repriced the 256 reference words in the public Gram. [First-row certificates and all 64 basis columns](results.json) · [Incremental records](progress.jsonl)

The protocol and inputs were pinned before the 56 additional columns were tested. The single run finished in 8.24 seconds of wall time and 7.33 seconds of CPU time under its 120-second limit. An additional 1.65-second check used only Python integer dot products to verify every equation \(uC=d e_1^{\mathsf T}\) and all 64 disjoint residue sets from the saved rows. The freeze manifest SHA-256 is e309761d7b0354618d53bbfc2479fb6e4278bb0065d6be4006168af9f098df66. The result SHA-256 is 3efe298b017aa57beeefd13619e2117d38f8db37c75f86565ac0f53e3d05d526. [Protocol](PROTOCOL.md) · [Freeze](frozen.json) · [Exact computation](check.py)

This settles reachability even if correction inside each coset is exact. Applying a signed power of \(J\) to a whole target or to an anchor preserves the conclusion by invariance of both the shell and the principal orbit lattice. The block-extension argument now applies to every anchor among the copied columns at every dyadic degree \(N\ge64\). Its scope is the fixed \(3/4\)-LLL basis and specified targets. On this same fixture an independent \(99/100\)-LLL calculation already found a shortest column. [Extension argument](../../AFFINE_ORBIT_EXTENSION.md) · [Higher-parameter ordinary LLL](../../no-descent-64/lll99-baseline/evaluation.json)
