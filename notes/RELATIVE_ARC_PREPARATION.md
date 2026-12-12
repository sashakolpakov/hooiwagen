# Preparing a physical residue with relative count estimates

Suppose that, in one cyclic order, each superlevel set of every exact subtree count in a balanced additive tree has at most \(K\) intervals. The algorithm below discovers an eligible order from written leaves, preserves every attainable residue, and prepares a nearly uniform physical record conditional on a specified root residue. Its cost is polynomial in \(K\), the tree and grade tables, the bit lengths of the modulus and record counts, and reciprocal distribution accuracy. An exponentially rare target has the same relative guarantee as a common target. A count can change at every point of a long interval.

## The tree and its unknown order

Labels lie in \(\mathbb F_p\) for prime \(p\). Each node has a finite grade set. At a parent grade the physical records are the disjoint union, over written child-grade pairs, of Cartesian products of child records. Parent labels add, with an optional known offset for each pair. Leaf records list their grades and labels. Grades may carry energy and a nonzero flag. Use a balanced tree padded to \(N=2^h\) leaves by fixed zero choices. Let \(W\ge1\) be an integer bound on every table's total count. The product of the catalog sizes suffices for an ordinary physical coordinate tree.

Write \(F_v(t)\) for the integer count at one node and grade. Suppose some \(g\ne0\) makes every \(\{t:F_v(t)\ge T\}\), \(T>0\), a union of at most \(K\) intervals in the order of \([gt]_p\). Start with exact support dictionaries up to the first table with more than \(K\) entries. Compute its entire support \(S\). Its children have at most \(K\) entries per grade, so at most \(K^2\) sums per grade pair are needed. A first overflow at a leaf uses the written list. In any eligible order two points of \(S\) are consecutive, since the support itself has at most \(K\) intervals. Test all \(g=\pm(u-v)^{-1}\) from distinct \(u,v\in S\). If no table overflows, keep the exact sparse counts directly. This acquisition uses actual support points at one grade before any target is selected.

## Relative compression

Fix a rational \(\eta=1+\epsilon\), \(0<\epsilon\le1\). Store the exact leaf counts. The stored function \(L_v\) at height \(\ell\) will satisfy

\[
    L_v\le F_v\le\eta^{d_\ell}L_v,\qquad
    d_0=0,\qquad d_{\ell+1}=1+4d_\ell .
\]

Every positive stored value is at least one. At an internal node form \(C\) by convolving its two stored child functions for each grade pair and adding the results with their offsets. Then \(C\le F\le\Gamma C\), with \(\Gamma=\eta^{2d_\ell}\). A positive \(C\) is at least one.

The stored functions are constant on disjoint cyclic intervals. The convolution of two interval indicators is piecewise affine in the integer index around the circle. Its second finite difference is the convolution of their first differences, each supported on at most two endpoints. Accumulate signed events at the four endpoint sums per interval pair. Compute one value and one first difference by interval intersections, then integrate the events around the circle. All crossings of a rational threshold within an affine piece follow by exact division. These operations use no pass through \(p\) residues.

For every \(T=\eta^j\le W,\ j\ge0\), find a cyclic union \(D_T\) of at most \(K\) intervals containing \(\{C\ge T\}\) and avoiding \(\{C<T/\Gamma\}\). The exact superlevel \(\{F\ge T\}\) proves feasibility under the hypothesis. Remove the forbidden points, then take the hull of the mandatory points in each occupied component. Each such component needs its own interval. With no forbidden points use the entire circle if there are any mandatory points. With no mandatory points use the empty cover. A candidate order can be discarded immediately if the computed minimum number of intervals exceeds \(K\).

On \(D_T\) assign the height \(\max(1,T/\Gamma)\). Take the maximum of all assignments at each point, with zero for an uncovered point. The assigned value is at most \(C\), since positive \(C\) is at least one. At \(C(t)>0\), the largest tested \(T\le C(t)\) is greater than \(C(t)/\eta\), and \(t\) is mandatory at that level. Consequently \(L(t)\ge F(t)/(\eta\Gamma^2)\), proving the induction. Computing the maximum needs at most twice \(K\) times the number of thresholds in endpoints. The covers at different levels need no nesting. Even if the actual superlevels of a candidate order are more complex, every completed table has these certified bounds.

There are \(O((1+\log W)/\epsilon)\) thresholds. Store rational powers of \(\eta\) with exponents bounded by this number plus \(O(N^2)\). Their bit lengths, including common denominators for convolution and endpoint integration, are polynomial in these bounds and the bit length of \(\eta\).

## Sampling an attained target

At a node with prescribed \(t\), choose a grade pair and a left label \(u\) with weight \(L_L(u)L_R(t-c-u)\), where \(c\) is the pair's offset. The normalization is exactly \(C(t)\). Intersect the left intervals with the translated, reflected right intervals. Each resulting segment has constant rational weight per label. Its mass and all binary prefix masses therefore follow from endpoint counts. Recurse at the two chosen child labels. A positive parent weight guarantees a valid split. At a leaf choose uniformly among its actual records with the chosen grade and label.

Relative to uniform physical records at this root, each conditional probability differs by a factor between \(\Gamma^{-1}\) and \(\Gamma\), since its numerator and normalization each approximate the corresponding exact quantity from below. Summing \(2d_\ell\) over all decisions gives less than \(N^2\) by \(d_\ell=(4^\ell-1)/3\) and summation by level. Thus every record probability is within a factor \(\eta^{N^2}\) of its uniform probability. Choosing \(\epsilon\le\delta/(2N^2)\) gives a factor at most \(e^{\delta/2}\). Reversible binary conditional rotations prepare positive square-root amplitudes to any additional prescribed trace error, with logarithmic precision overhead in the number of binary decisions divided by that error. A unique physical decomposition permits reversible recomputation and erasure of all intermediate labels and grades. Otherwise this statement samples records with their representation multiplicities.

In disjoint physical coordinate blocks carry all positive energies through an input incumbent, or run those grades separately. A zero count at the original prime excludes the corresponding grade. A positive count prepares an original nonzero word of that energy with ideal probability one. The least positive count certifies the minimum when all lower grades have completed. If some trials exceed their cap, the least verified energy is an upper bound, and equals the minimum whenever the first shell is covered.

## A whole class with one interval per superlevel

Centered uniform intervals of odd length in a common order have \(K=1\) at every node. More generally this holds for nonnegative symmetric decreasing leaf counts if all summands at a grade have the same center after translation. Decompose a symmetric decreasing function into nonnegative multiples of centered interval indicators. For the convolution of radii \(a,b\) at centered distance \(j\), the decrease from \(j\) to \(j+1\) is \({\bf1}_{[-a,a]}(j-b)-{\bf1}_{[-a,a]}(j+b+1)\). This is nonnegative for \(0\le j<(p-1)/2\), since the first argument is at least as close to zero on the circle as the second. Sums about a common center preserve this property. Exponentially long leaf intervals can be supplied by their endpoints and a known common order if their physical records have an affordable conditional readout. Even the two-interval example can have exponentially many nonzero first differences.

This criterion has no universal coverage proof for the native prime family. A separate exact selector uses sparse mixed differences of child histograms, which can also be queried in different orders. [Exact mixed differences at the native pivot](MIXED_JUMP_PIVOT_STATE.md)
