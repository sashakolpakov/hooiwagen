# Learning windows for exact state preparation on a padded tower

At a fixed root energy and native target, let the input tower have \(h\) padded records ordered by integer rank \(0\le r<h\). A placeholder at vertex \(v\) has indicator \(g_v(r)\). Write \(G(r)=\sum_v g_v(r)\). Genuine records have \(G=0\), and the physical encoding gives each original word exactly one genuine rank. All the tests below precede the choice of a physical word. Their inputs are the padded tables, the physical encoding, and a dictionary of polynomials in the indicators. [Marked tower counts and the upper-rank ordering](FILTERED_TOWER_STATE.md)

## Rounding a conditional count

Include the constant in the dictionary, let \(k\) be its maximum degree and write \(q(0)=1\) for normalization at the zero indicator vector. For any set \(I\) on which marked moments can be computed, fit the exact rational least squares problem

\[
 V(I)=\min_{q(0)=1}\ \sum_{r\in I}G(r)\,q(g(r))^2 .
\]

With \(D\) dictionary columns the matrix is \(D\)-dimensional. Its entries use marks of degree at most \(2k+1\), with repeated indicators replaced by the same indicator. The objective is a squared norm on a finite-dimensional affine space, so a minimizer exists. A rational parameterization of the normalization followed by elimination in the normal equations returns a rational minimizer even when the matrix is singular. For \(L\)-bit rational entries, clearing denominators followed by the determinant bound gives polynomial bit lengths in \(D,L\). The value is hereditary under subsets and superadditive over disjoint sets.

If \(V(I)<1\), fix one minimizing \(q_I\). For **every** \(J\subseteq I\),

\[
 \#\{r\in J:G(r)=0\}
   =\left\lfloor\sum_{r\in J}q_I(g(r))^2\right\rfloor .
\]

Each genuine summand is one. The other summands are nonnegative and their sum is at most \(V(I)\), since \(G\ge1\) at every such rank. The strict threshold handles arbitrarily small rational slack by exact arithmetic. It suffices to price \(J=I\cap[0,R)\) at requested integer cutoffs \(R\). For a disjoint passing partition, sum the separately rounded prefix counts. Binary search then unranks genuine records, and the physical word gives the inverse by its upper rank. A uniform counted index, reversible unranking, and erasure by inverse ranking prepare the uniform physical state at the grade. On grades with count zero the algorithm reports emptiness. Uniform-index synthesis has its usual separate precision cost. Try grades \(1,2,\ldots\) up to an input cap if necessary, charging every attempted grade.

## Optimal intervals in the existing root order

Assume that every singleton passes. A degree-one dictionary containing \(G\) suffices, since a bad singleton of weight \(a>0\) admits \(q=1-G/a\). Start at the leftmost uncovered rank and binary-search the largest endpoint of a passing half-open interval. Repeat until the end. For \(h>0\) the resulting number \(K_*\) is the **least possible number** of contiguous passing intervals. Indeed, the first endpoint of any passing partition is at most the greedy endpoint. After each greedy step the as-yet-uncovered portion of the comparison partition can be trimmed by heredity. Induction shows that the greedy algorithm reaches the end at least as soon as that partition. For \(h=0\), use zero pieces.

There are \(O(K_*\log(2+h))\) conditional fits, including failed tests. Every other one-rank extension of a nonfinal greedy interval is a disjoint failing set. Pairing pieces \(1,2\), then \(3,4\), and so on shows

\[
 \lfloor K_*/2\rfloor\le V([0,h)).
\]

More generally, for **any** comparison partition into \(K\) contiguous intervals \(I\), greedy splitting inside each gives a candidate passing cover. Consequently

\[
 K_*\le K+2\sum_I\lfloor V(I)\rfloor .
\]

This bound charges the total local squared residual. Neither the comparison endpoints nor the corresponding filters are inputs. The fit on a rank interval uses differences of ordinary marked rank prefixes.

## Several integer readings and unknown thresholds

Let \(d\) input readings take integer values in \([0,R_i)\), with \(R_i\ge1\). Require exact marked moments on the **joint** box formed by all their coordinate intervals and, for physical preparation, on its intersection with an upper-rank prefix. Let \(s_i=\lceil\log_2 R_i\rceil\) and \(D_*=\sum_i s_i\). Assume every full tuple of singleton readings is passing. One way to enforce this assumption is to include ordinary rank among the readings. All claims about these boxes refer to attainable records.

Start with one interval per axis. Select any failing cell of the product grid. Bisect **every nonsingleton side of that cell** at its integer midpoint, inserting each new cut globally on its axis. Continue until all cells pass. This learns thresholds using the squared-residual oracle, without searching for an optimal decision tree.

For a comparison tree whose branches compare one input reading with an integer threshold, let \(\mathcal L\) be its leaves and put

\[
 T_*=\sum_{\text{internal tests on axis }i}s_i,\qquad
 \Lambda=\sum_{I\in\mathcal L} V(I).
\]

The number \(F\) of failing cells selected for refinement satisfies

\[
                         F\le T_*+(1+D_*)\Lambda .
\]

To prove this, a selected cell crossing a threshold in the comparison tree can charge the split to that threshold. Its containing interval on that axis is unique. Every charge halves that interval up to integer rounding, so after at most \(s_i\) charges the threshold is installed. A cell without such a crossing lies in one comparison leaf \(I\), as follows by running its intervals through the comparisons. Fix a minimizing polynomial for that leaf. The nonnegative measure \(\nu_I(r)=G(r)q_I(g(r))^2\) on the leaf has mass at least one on every selected failing cell inside it. Each actual rank belongs to at most \(1+D_*\) selected failing cells over the run, since the selected intervals containing its tuple are nested and at each selection at least one nonsingleton side is bisected. Even an unbalanced sequence of selections in other cells cannot increase its remaining bisection depths. Summing the measure charges over all the leaves proves the inequality. Empty cells have zero residual.

Each axis gains at most one threshold per selection. There are at most \((1+F)^d\) final cells and a complete rescan after every refinement uses \(O((1+F)^{d+1})\) box queries. Thus any comparison tree with affordable \(T_*\) and \(\Lambda\) proves a cost bound even when a cheap separator fails globally. A budgeted search through subsets of at most \(d\) of \(M\) named readings adds at most \((1+M)^{O(d)}\) trials. Use explicit doubling caps when only a bound on the best subset is known, including failures and the cost of the preparation prefixes. With polylogarithmic \(d,k\), polylogarithmic \(\log(2+F)\), and quasipolynomial joint pricing these are quasipolynomial costs.

The crossing proof uses all nonsingleton sides. A few linearly independent bad feature rows can certify that a zero residual is impossible. Such a rank witness alone gives no unit lower bound on the optimum weighted residual and cannot substitute for a failing cell in this accounting.

## Which readings admit joint counts?

Rank alone uses the marked rank-prefix calculation in the tower. Joint readouts require an additional price. For example, choose \(d\) named vertices and read their reached keys, assigning one distinct sentinel to each unread key when an ancestor stops at a placeholder. A placeholder vertex itself has a reached key. To intersect their intervals with a monomial on up to \(2k+1\) marks, expose the paths from those vertices and marks to the root. For each targeted unread key specify the first stopping strict ancestor. For each reached key specify ordinary traversal of its strict ancestors. Count only consistent assignments. There are at most \((2+H)^d\) stop choices at depth \(H\), and \(O(1+(d+k)H)\) exposed vertices. For an exposed terminal which allows both kinds of reached record, sum the allowed ordinary and placeholder cases. Untouched subtrees retain their upper multiplicities.

Under the piecewise-affine rank formula of the common modular order, give untouched subtrees integer rank variables and impose the root prefix as one extra inequality on each piece. A residue of that rank modulo a specified integer uses one extra wrap variable. Ordinary joint interval tests on reached additive keys similarly cost a bounded number of wraps. Each expansion term is an exact bounded integer count in dimension \(O(1+(d+k)H)\) when the test count per exposed vertex is bounded. Enumerate the grades, endpoint cells, stop choices and signed expansions, including infeasible terms. With at most \(P\) written local choices per vertex including rank-formula pieces, total tree input bit length \(S\), and bounded-dimensional counting charged as in the marked tower construction, the per-monomial price is bounded by \((2+P+H)^{O(1+(d+k)H)} S^{\mathrm{poly}(1+(d+k)H)}\). Polynomial dictionary expansion adds its own number of monomials. Widths and counts enter through bit length within this model. Unrelated modular orders, or features whose joint tests lack the stated representation, require their own intersection algorithm. [Piecewise-affine rank formula](FILTERED_TOWER_STATE.md)

## A reading can outperform every partition on ordinary rank

Take \(S_0\) consecutive copies of the \(m\)-bit cube of placeholder indicators, one rank for each pattern in each copy. An abstract padded product tree realizes this by a prefix with \(S_0\) ordinary records and \(m\) two-slot components in its suffix, each component containing one ordinary and one placeholder record. The joins have one compatible key. Use the whole multilinear dictionary of degree at most \(k\), where \(1\le k\) and \(m\ge 2k+2\). On one copy, orthogonality of the Boolean characters of degrees through \(k\) and Cauchy–Schwarz at the all-zero vector give

\[
 \sum_{g\in\{0,1\}^m}q(g)^2
                 \ge \frac{2^m}{\sum_{j=0}^k{m\choose j}} .
\]

Indeed the character evaluation vector has squared length \(\sum_{j\le k}{m\choose j}\), and the coefficient vector has squared length \(2^{-m}\sum_g q(g)^2\). Dropping the one genuine summand and weighting the rest by \(G\ge1\) yields \(V>1\) on a complete copy. A passing contiguous partition must therefore cut inside each of the \(S_0\) copies, requiring at least \(S_0+1\) pieces.

The single reading \(r\bmod 2^m\) exposes the suffix bits together across all copies. With placeholder-first slots these are the complements of the indicator bits, so intervals determined by the most significant one of the indicator vector, plus its all-zero case, still form \(m+1\) contiguous residue intervals. Each nonzero class with indicated position \(i\) admits the degree-one filter \(1-g_i\), and the remaining class is entirely genuine. The comparator has \(\Lambda=0\). This example proves a separation between two input readings for an abstract padded tower. The native timing below uses only ordinary root rank.

## Native initial state without a supplied shell or endpoints

The replay starts from \(n=8,\ p=17,\ \omega=3\). Its pigeonhole upper energy is eight. The leaf and root tables distinguish every residue. Each interior table groups the first \(\lfloor\sqrt p\rfloor=4\) residues into adjacent pairs and uses singleton cells thereafter. It uses only \(q(G)=1+cG\). For conditional moments \(m_j=\sum_{r\in I}G(r)^j\), the fit is \(c=-m_2/m_3,\ V=m_1-m_2^2/m_3\) if \(m_3>0\), with \(c=V=0\) otherwise. The exact prefix count inside a passing cell is the floor of \(m_0+2cm_1+c^2m_2\) evaluated on the prefix. [Executable replay](../code/experiments/adaptive_tower_filter.py)

| Energy | Padded records | Whole-grade residual | Learned intervals | Intervals with positive residual | Interval fits | Genuine physical words |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 14 | \(198/89\) | 2 | 2 | 8 | 0 |
| 2 | 48 | \(1308/139\) | 9 | 9 | 39 | 0 |
| 3 | 161 | \(13320/679\) | 17 | 16 | 102 | 32 |

The ordinary upper-table construction uses 2,023 residue-pair tests and 17,712 convolution products. Validation and indexing test 20,396 child pairs. Learning, ranking and unranking through the first positive grade use 4,649 distinct marked prefix contractions, 1,722 marked full-split products, and 511 distinct marked full contractions. The 32 genuine ranks biject onto distinct original energy-three words. Subsequent independent physical enumeration and a check of all 223 padded ranks agree. These are exact classical arithmetic checks of the maps defining the initial state. A previously verified degree-three polynomial handles the same fixture globally. The learned intervals allow a degree-one filter here. The quantitative open condition is an affordable comparison tree or another joint-readout pricing bound on the growing native family.
