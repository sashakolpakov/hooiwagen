# Locating the possible placeholders before selecting a tower label

Use the [padded tower construction](FILTERED_TOWER_STATE.md) on a finite additive group \(A\), with nonnegative integer grades. A record either stops in a local deficit slot or expands into two child records. A stopped node has no visited descendants, so the stopped nodes form an antichain. The calculations below use a chart fixed by the node and grade, including charts chosen by a grade split. They can certify a frontier bound without enumerating the group.

## An exact test across all labels

Write \(m_v(e)=\sum_{s\in A}h_v(e,s)\) for the total written upper count over all labels. The total deficit at an internal node is exactly
\[
 D_v(e)=m_v(e)-\sum_{a+b=e}m_l(a)m_r(b).
\]
The product appears because summing over all parent labels accepts every pair. All local deficits are nonnegative, so \(D_v(e)>0\) is equivalent to the existence of a possible stop at this node and grade. At a physical leaf use the ordinary total number of digit choices in place of the product sum. On interval tables \(m_v\) is the sum of the cell length times the written value; on a constant-plus-sparse table it is equally inexpensive.

Let \(w_v(e)\) be the maximum number of simultaneous stops over every padded realization at every label of grade \(e\). Set it to \(-\infty\) on an empty grade. At an internal node take the maximum of:

* one, if \(D_v(e)>0\);
* \(w_l(a)+w_r(b)\) over occupied child grade pairs \(a+b=e\).

This is an equality. Independently take maximizing child records and add their labels. The parent has a slot for that particular pair. Leaf widths are obtained directly. Thus \(O(n(B+1)^2)\) scalar split tests give the exact bound for every grade through \(B\). The entire distribution over widths can be obtained by the same scalar tree with generating polynomial \(zD_v(e)+\sum_{a+b=e}P_l(a,z)P_r(b,z)\). For a prescribed label the attainable width may be smaller.

There is also a sharp converse about a filter required to work on **every** label at a grade. Suppose every occupied padded grade in each subtree has a genuine physical word at that grade somewhere in \(A\). This is directly checkable from the scalar ordinary grade sums and holds for coarsenings that introduce no new grades. If stop set \(S\) is attained, then every \(T\subseteq S\) is attained at the same grade. Replace each stop in \(S\setminus T\) with one genuine subtree word of the same grade. Recombining its ancestors changes their labels, and all recombined child pairs have padded slots at their resulting labels. For an attained set of largest size \(w\), a polynomial in the stop indicators equal to one at the empty set and zero at every nonempty stop set restricts to the point indicator on a full Boolean \(w\)-cube. Its multilinear degree is at least \(w\), by the alternating sum over the cube. The degree-\(w\) polynomial \(\prod_{j=1}^w(1-G/j)\), where \(G\) is the number of stops, attains this bound. Large values of the scalar diagnostic therefore identify precisely where a smaller-degree stop filter needs to use the actual target label, a richer feature set, or a different chart.

For a menu of precomputed charts the width can itself select the charts. Give parent chart \(c\) fixed allocations \(U^c_{a,b}(s)\) for each grade split, summing pointwise to \(h_v^c(e,s)\). For each split give a tested list of child-chart pairs whose actual convolution \(U^c_{a,b}\) dominates pointwise. Their verification cost must be included. For each pair compute the sum of the attainable child widths on occupied child factors and the possible singleton stop given by
\[
  \sum_s U^c_{a,b}(s)>m_l^{c_l}(a)m_r^{c_r}(b).
\]
Take the maximum of the available alternatives within a pair, then the minimum over pairs for that split. Take the maximum over splits for the parent width. Empty allocations are omitted. Choices and their witnesses are independent per split, and the maximizing witnesses combine across unrestricted labels. Induction gives the optimal width in this model for all charts and grades in \(O(n(B+1)^2 M^3)\) scalar tests for up to \(M\) charts per node. Parent choices must be shared across every label on this calculation. Label-dependent choices require their own joint pricing.

## An input threshold that forces one path

Keep exact counts at every grade \(e\le t\), and optionally in any affordable exact bottom block at all grades. At remaining grades use a single upper count constant across the entire group. For example the contribution to this constant at split \((a,b)\) may be computed as
\[
 \min\{\|h_l(a)\|_\infty m_r(b),\ m_l(a)\|h_r(b)\|_\infty\}.
\]
Sum these bounds over the grade splits. All stops have grade at least \(t+1\). Their grades add to no more than the root grade, so \(w_v(e)\le\lfloor e/(t+1)\rfloor\) for every target, independent of the numerical conductor. Through grade \(2t+1\) each ordinary expansion has at most one child above the exact threshold. The sequence of such children is one path selected by the actual grade splits, with no prior choice of a winning site.

There is an exact target operation in this range. At each split, take one exact child's occupied label \(u\) and multiplicity. The required other label is \(s-u\). If both tables are exact, iterate the smaller dictionary and look up the complementary label. If the other table is a high constant, query its one possible heavy child recursively. The local deficit is \(h_v\) minus the sum of the *upper* products on the specified parent label. The total first marked moment is that local deficit plus the sum of each heavy child's marked moment times its exact sibling multiplicity. These contributions are disjoint by the grade bound. Hence \(h_v\) minus this moment gives the exact physical count even when the raw success probability is small. The algebraically canceled evaluation simply sums products of exact multiplicities after the recursive calls.

Store the positive split multiplicities. A uniform rank below the exact root count selects a split and the two child ranks by integer division. The physical word fixes its split, labels and both ranks, so the inverse erases the source register. Checking increasing grades through the first nonzero count yields the full minimum state without a lower-shell assumption.

For the original integral coefficient energy \(q(x)=\sum x_i^2\), exact low tables may store only occupied residues and their counts. In a query at a heavy node all previously chosen siblings have combined energy at most \(t\). Each distinct tuple of their grades and occupied labels has a physical exterior representative of that total energy. For each possible heavy node the number of such tuples is bounded by the number of ordinary words on its complement through \(t\), at most \((1+2n\lfloor\sqrt{t+1}\rfloor)^{O(t+1)}\). The number of label reads at the node, local table construction and any fixed-size exact bottom blocks have the same form of bound. This gives total \(n^{O(t+1)}\operatorname{poly}(\log p)\) for the usual native \(t\le n\) range, including failed queries and all grades through \(2t+1\). The actual number of stored nonzero entries and label reads can be measured separately. A small number of distinct count values does not alone make their level sets inexpensive.

## Original finite-prime preparation without a prime table

The replay tries \(t=0,1,2\) in order, checking previously untested grades through \(2t+1\). It uses four-coordinate exact bottom blocks and one full-circle cell for each high grade elsewhere. The low count functions are explicit sparse maps. It queries complementary labels from those maps and never allocates or scans \(p\) residues. On the ordinary native input \(n=128,\ p=6394600193,\ \omega=2277866849\), its width test returned one at all tested grades.

| Energy | Root upper | Exact first marked moment | Physical count |
|---:|---:|---:|---:|
| 1 | 32 | 32 | 0 |
| 2 | 672 | 672 | 0 |
| 3 | 108320 | 108320 | 0 |
| 4 | 223904 | 223904 | 0 |
| 5 | 22563872 | 22563616 | 256 |

All 256 physical words rank and unrank at energy five. The previously known orbit is used only in an independent audit after those operations. Including all three thresholds and rank checks, the replay built 71,613 sparse residue entries and 186 constant high tables, took 64,861 small-grade table products and read 23,694,134 exact-side labels over 765,083 heavy target contractions. Every exact table on this fixture had values in \(\{0,1\}\). The actual residue dictionaries are charged in those counts. A separate \(n=8,p=17\) run selects all 32 minima at three. [Executable replay](../code/experiments/grade_frontier_state.py)

This same rule applies uniformly through polylogarithmic minimum energy. On native inputs whose minimum is proportional to the degree, the one-path threshold is large and the sparse tables can be expensive. The scalar width test or the chart-menu optimization can certify other inputs once their upper counts are constructed. They do not guarantee an affordable chart on every dense native input.

## Joining the low-grade boundary without listing its labels

The count at a high node need not iterate over individual complement labels when the exact low-grade tables have short descriptions. For each low node and grade suppose its histogram is a signed sum of at most K terms. Each term counts integer points in a bounded rational polytope in at most d variables with an affine output label and a written polynomial weight. An arithmetic progression with polynomial counts takes one variable. Charge construction and certification of these descriptions. A pointwise lookup routine for the histogram alone does not provide this operation.

Call a node high when its grade exceeds t. In any physical decomposition at root grade B its minimal high nodes are disjoint and number at most k=floor(B/(t+1)). Every high vertex lies on a path to one of them. Thus the high part has O(1+kH) vertices for depth H. Enumerate every grade split of each high node until the children reach their low descriptions or a physical leaf. A physical word determines its own high part uniquely. Enumeration has at most (2+B) raised to O(1+kH) calls. High leaves use their actual digit choices, charging their alphabet.

Choose one term from each of the O(1+kH) low tables on the boundary. Put their parameter vectors in a single product polytope and impose the original root label equality on the sum of their affine outputs, including fixed digit contributions. For a vector congruence take its integer inverse image by normal forms in the original parameter space. Price the joint lattice sum with the product of the polynomial weights. This can sum over exponentially many distinct child labels at a named root. Its dimension is O(d(1+kH)). Its cost includes K raised to O(1+kH), the inequality counts and the weighted counting cost at that dimension and total degree. With H logarithmic, k and d polylogarithmic, quasipolynomial K, polynomially many grades, and polynomially many quasipolynomially bounded-degree monomials per original term, the prices are quasipolynomial under the bounded-dimensional generating-function bounds, for polynomial-bit input coefficients and an affordable number of inequalities. [Dimension and weight accounting](CARRY_EULER_CALIBRATION.md)

For a physical depth-first digit prefix collapse its fully pinned subtrees to their actual grades and labels. Its O(H+1) maximal free subtrees have at most k minimal high nodes among them. Enumerate their grades and expand only their high parts. The number of exposed pieces is O((1+k)(1+H)). The same unconditional low descriptions now give every physical prefix count. Uniform ranking and unranking use these counts directly. A separate low-child state preparer or calibration at each exterior label is unnecessary. At a large native minimum the remaining question is whether the required low-grade histograms, or their joint boundary contraction, have affordable input descriptions.

The [joint parity state preparation](INJECTIVE_SHELL_WINDOWS.md) uses pieces of energy strictly below one quarter of the trial grade. At the first shell their residues give an injective physical key. Counting the parity of one affine interval on that key, with single-bit readouts, suffices to prepare the whole shell even when its total count vanishes modulo two. The required joint query can be cheaper than exact counting, and its running time on dense inputs remains open.
