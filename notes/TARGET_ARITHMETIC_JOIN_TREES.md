# Select an arithmetic join tree from complementary grade cells

A product of written local physical choice lists can be associated in different binary trees. A target-dependent score cover can be priced for every contiguous interval before selecting the tree. Exact execution can join by a proposed parent score and an attainable child key. This lets a thin parent cell avoid an expensive Cartesian join even when both child key tables are wide. The construction applies to an independent physical digit product or to compiled local factors with additive global requirements. [Exact score covers on a written path graph](RAW_INTERVAL_WINDOW_TRANSFER.md)

## Complement domains independent of the tree

Fix a written order of the local factors, an exact total energy \(B\), an integer target \(T\), and a numerical auxiliary modulus \(q\). Every local choice supplies its physical record, nonnegative energy and integer score. For each interval \(I=[i,j)\), price the marginal cells \((e,r)\) of exact energy \(e\le B\) and score \(r\bmod q\). Store the actual minimum and maximum scores in the cell, the gcd of their differences, and the number of local physical choices. This requires no raw-score table. Adding one local factor shifts the existing arithmetic hulls and unions the summaries. The counts add independently. Do the same for the complement \(\bar I\).

One forward family builds all interval tables by adjoining their right endpoints. A second family starts at each suffix \([j,n)\) and adjoins a growing prefix \([0,i)\), giving every complementary table. With at most \(A\) choices per factor the two marginal families use \(O(n^2(B+1)qA)\) hull and count updates. Scores and arithmetic counts use their ordinary bit lengths. The tables can be reused for all named carries and lower grades through the capacity already used for the marginals.

Write \(H_I(e,r)\) for an attained arithmetic hull and \(N_I(e,r)\) for its path count. Form the containing domain
\[
 D_I(e,r)=H_I(e,r)\ \cap\
         \left(T-H_{\bar I}(B-e,T-r\bmod q)\right).
\]
Generalized CRT and the interval endpoints give its cardinality \(d_I(e,r)\). A full word hitting \((B,T)\) has a raw score in this domain at every interval. This observation holds before choosing any parenthesization. A table built at node \(I\) has at most
\[
                         \min(d_I(e,r),N_I(e,r))
\]
distinct keys in that cell. The path count is useful when physical scores are sparse inside a long progression. When enumerating candidate parent positions use the raw domain cardinality, because it still contains the unoccupied positions.

## Price and execute a join

For a split into \(L,R\) let \(a,b\) be upper bounds on the child key counts and \(d\) the number of all parent-domain positions. Either scan all child pairs or scan parent positions and keys of the smaller child, looking up the unique complementary key in the other child. This bounds raw probes by \(\min(ab,d\min(a,b))\). Substituting the measured child upper bounds gives one additive split quote. An interval dynamic program over every split point selects the least sum of these quotes among contiguous binary trees in the given order. A different written coordinate permutation can be tested by rebuilding its marginals.

A sharper execution separates the actual child tables into their energy and auxiliary-residue cells. Their parent cell must have the sum of those two keys. For each compatible child cell pair choose between its Cartesian scan and a complementary lookup at each parent score \(z\). For the latter, intersect the actual arithmetic hull of the first cell with \(z\) minus the actual hull of the second cell. Enumerate the smallest of this reflected intersection and the two actual child key sets. Hash membership of the exact two scores determines the matches. In this version one pays the cell-pair headers and each CRT intersection as well as the raw probes.

If the local child size bounds are \(a,b\) and the raw parent cell has \(d\) positions, the two options give the aggregate bound
\[
                              \min\{ab,d(1+\min(a,b))\}
\]
on raw probes plus CRT tests for that cell pair. For a fixed parent cell, each left cell has at most one matching right cell. Without the CRT charge the summed complement bound is no greater than the corresponding unrestricted parent lookup bound. Unsuccessful headers are separate, explicitly charged work. This more detailed bound can score all compared split points or a predetermined small menu of trees. Since hull bounds can differ greatly from actual score occupancy, the selected quote supplies an upper budget and can be a poor predictor of relative running work. Capping the child sizes by exact marginal path counts can improve it.

Propagate actual counts and backpointers only on attained keys. A false hull position cannot generate a fictitious child record. Every true word survives in every tree, including a tree that removes some additional locally admissible but globally impossible records. The exact root count is independent of the association. At a fixed accepted key, order its child key pairs and use the product of child counts to recurse on a rank. This unranking retains the original physical digits. A deterministic local grammar gives one parse per physical word. Weighted or ambiguous local grammars require their actual multiplicity convention.

A cap can reject a chosen tree before building an oversized join. A failed quote is paid through the prefix already attempted. Quasipolynomial preflight and a quasipolynomial sum of the paid join and header costs give a quasipolynomial exact source on that chart, independent of the numerical raw score range. There is no assertion that the quote must fit on arbitrary native inputs.

## Scope for same-parent allocation differences

A compiled local block may emit two allocations of the same physical parent block, keeping each allocation's fixed additive grade and any written local filters. Project the emitted tuple to its physical difference score and the small additive grades required by the global verifier. The tree method works directly on those grades, without constructing separate tables of entire parent words or the two original half syndromes. It prices histories unless an existing normalization provides a physical multiplicity correction. In the native whole-site regime a nonzero difference passing the original prime test is an original lattice word. Its original energy is another additive grade.

For a written path grammar with state-dependent choices, the product formulation needs endpoints. A contiguous segment has an arithmetic hull per start and end state. Its exterior is the sum of the prefix hull at the segment start and suffix hull at the segment end. The same reflection gives a tree-independent score guard. Concatenation must match the common intermediate state. The corresponding endpoint and split tables can be more expensive than the independent-product case. Reordering a state-dependent physical grammar requires a separate preservation proof. The finite replay here uses the ordinary independent physical digit product, without reordering a previously rounded guarded graph.

## Native finite measurements

For an ordinary centered native row, all terminal multiples of \(p\) in the attained total score range are generated before the original checks. A root at one of those integers is equivalent to the original native congruence. The replay takes a trial grade and an auxiliary modulus. It compares a fixed midpoint tree and an input-selected tree on the same score covers. All complete words are unranked for the independent audit. Below are raw join probes. Cell headers, CRT operations and planning comparisons are reported separately.

| Native fixture | Exact grade | Words | Flat midpoint probes | Flat selected probes |
|---|---:|---:|---:|---:|
| \(n=16,p=47809,\omega=21588\) | 8 | 32 | 167,139 | 127,885 |
| \(n=32,p=5953,\omega=2840\) | 4 | 64 | 120,341 | 44,035 |
| \(n=64,p=67073,\omega=1266\) | 4 | 128 | Central carry refused at the stated cap | 606,656 |

The degree-64 run uses auxiliary modulus 31 and a two-million probe cap per carry. The fixed midpoint control finishes the two outer carries at 483,301 probes each and spends 131,974 before refusing the central carry's next join. The selected flat tree finishes all three. Its preflight pays 1,152,629 marginal updates and 459,737 domain intersections, shared with the midpoint control. An independent original-prime signed support join finds all 128 grade-four words and no positive lower grade. The original LLL incumbent has grade five.

The by-cell executor also closes the midpoint control. With cell-aware planning capped by the exact marginal path counts, the degree-64 run chooses ratio \(2/5\) for all three carries. Compare the complete price vectors below. The selected certified join quote is 249,399, and the menu calibration costs 841,935 separate planning comparisons.

| Degree-64 by-cell engine | Raw probes | Cell headers | CRT tests |
|---|---:|---:|---:|
| Midpoint | 95,470 | 95,522 | 6,104 |
| Selected \(2/5\) tree | 74,770 | 91,155 | 9,481 |

Without the path-count cap, the same calibrated menu chooses the flat tree and pays more probes than the midpoint by-cell engine. Plain hull widths and a better individual join rule do not automatically give a good tree. The analogous path-capped cell quote selects a smaller complete price on the degree-32 and degree-16 replays. All lower-grade statements for these trials come from independent physical audits. These are measured score readouts and upper quotes. In these small runs the extra selection work can exceed the merge saving, so they do not establish an elapsed-time advantage.

Run the degree-64 controls with

~~~text
python3 -u experiments/target_arithmetic_join_trees.py --fixture 67073 --grade 4 --modulus 31
python3 -u experiments/target_arithmetic_join_trees.py --fixture 67073 --grade 4 --modulus 31 --by-cell --cell-plan --path-price
~~~

Additional checks use fixture 5953 at grade four and 47809 at grade eight, with auxiliary modulus 17. [Exact replay](../code/experiments/target_arithmetic_join_trees.py)
