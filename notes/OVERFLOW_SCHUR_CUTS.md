# Integer cuts from a polynomial upper Gram at a rounded overflow

Work in one actually reached bridge, terminal and carry chart. The two disjoint physical children supply independent records with raw integer keys \(s,t\). Put \(z=(x+y,1)\) and \(\Delta=s-t\). An original native match in this chart is exactly \(\Delta=0\). The measured block Gram of \((z,\Delta z,\ldots,\Delta^d z)\) is available from separate mixed moments on the children. The constant part of a Gram null vector gives an affine cut. An integer gap lets a positive residual give more cuts. [Exact difference jets and their input price](OVERFLOW_DIFFERENCE_JETS.md)

## Upper bound the entire true Gram in one elimination

For a candidate row \(a\), set
\[
 U_d[a]=\min_{v_1,\ldots,v_d}\sum_{x,y}
     \left(\left(a+\sum_{j=1}^d \Delta^j v_j\right)\cdot z\right)^2.
\]
This is a rational positive semidefinite quadratic form. Use any independent principal block of the positive-degree coordinates in the measured Gram, and take its ordinary Schur complement on the constant coordinates. Since the Gram is positive semidefinite, a maximal independent principal block spans all nuisance features. This construction also works when many positive-degree columns vanish or are dependent. The same computation gives a minimizing extension for every written \(a\).

On true pairs all the higher-degree terms vanish. Thus \(U_d\) dominates the exact Gram of \(z\) over the genuine pairs, in positive semidefinite order. For any integral row \(a\), an actual nonzero value of \(a\cdot z\) at a true pair would contribute at least one. Consequently \(U_d[a]<1\) gives the exact cut \(a\cdot z=0\), including when \(U_d[a]>0\). A constant-only nonzero certified row excludes the whole chart. Neither a rounded approximate coefficient nor a key sampling probability enters this conclusion.

One can learn rows without supplying their coefficients. Apply exact Gram LLL on the ordinary integer lattice of coefficient rows with the positive metric \(U_d+\lambda I\), for a written rational \(\lambda>0\). Keep every returned basis row with \(U_d[a]<1\) and check the inequality exactly. Keep the rational kernel cuts separately. To search for a further independent cut on an already reduced section, use coordinates in a computed integral basis of that affine section, together with the constant. A rational left inverse of the homogeneous affine basis extends these coordinate readings to the entire paired source. They are integral on the true records of the section. The change of feature basis is a congruence on every measured block. All nonzero rows on the new variables are informative for that section, with a constant row allowed to prove it empty. After a successful cut, repeat using the same raw moments. This takes at most the original dimension plus one strict reductions before a section is empty or zero-dimensional. A failed LLL call gives no general emptiness assertion. The remaining original-metric affine search is charged.

## A gap in the violating differences suffices even at high support

Suppose an unknown useful integral affine row has \(|a\cdot z|\le A\) on the Cartesian chart of at most \(N\) records. Bound all discrepancies by \(H\ge1\). Every violating record is either at one of \(k\) exceptional nonzero integer differences, or has \(\gamma H\le |\Delta|\le H\), where \(0<\gamma<1\). This is a condition on differences of violating records only. The true rows, the exceptional values, and the matching keys need not be supplied.

The polynomial \(P_0(T)=\prod_e(1-T/e)\) kills the exceptional values, is one at zero, and has magnitude at most \((1+H)^k\) on the entire interval. Map \([\gamma^2,1]\) affinely to \([-1,1]\) and compose with \(T^2/H^2\). Divide the resulting degree-\(2j\) Chebyshev polynomial by its value at zero. This normalized polynomial is bounded by
\[
                   2\left(\frac{1-\gamma}{1+\gamma}\right)^j
                       \le 2e^{-2\gamma j}
\]
on the far interval. This follows from the explicit outside-interval value of the Chebyshev polynomial at \(-(1+\gamma^2)/(1-\gamma^2)\). The product with \(P_0\), times the row \(a\), is an admissible vector polynomial for the minimum. Therefore
\[
     U_{2j+k}[a]\le 4NA^2(1+H)^{2k}e^{-4\gamma j}.
\]
The bound is independent of the number of distinct far violations. If the current row rank is \(r\), choose \(j=O(\gamma^{-1}(r+\log(2+NA^2)+k\log(1+H)))\) with sufficiently large absolute constant. Take \(\lambda\) small enough that \(\lambda\|a\|^2<2^{-r-2}\) for the written height budget on the hidden row. The standard LLL approximation factor on squared length is at most \(2^{r-1}\). Thus the first returned row has measured upper value less than one. This gives an input-computable preserving cut on the current affine section, without finding the hidden row or the Chebyshev factor. The cost is polynomial in the paid graph sizes, the degree, and the written bit lengths. In particular a polynomial degree is allowed because mixed moments have bounded physical order and just one scalar-power axis. Testing increasing degree budgets uses the same certificate even when a gap bound is unknown. An all-input claim still requires that affordable gaps or another preserving mechanism arise at the successive hard charts.

There is a positive companion test using two further mixed-moment orders. Price the signed form with guard \(1-\Delta^2\) on the same features. A positive direction is supported somewhere on an exact match, since all nonzero integer mismatches give nonpositive weight. Fix the direction and repeatedly retain a prefix of positive signed sum. Separate shifted child moments price the sum at every pin, and the final decoded pair is checked in the original metric. Failure of this signed test and of the short-row test can coexist.

## Exact controls

A wide control uses \(N_0=2^{24}\) integer keys on the right in \([0,N_0)\). The left uses the same keys with physical mark zero and all keys in \([3N_0,4N_0)\) with both signed marks \(+1,-1\). The mark must vanish at an exact match. There are 33,554,431 distinct violating differences. A degree-36 exact polynomial identity for that row is unavailable, since it would have to vanish at every one of them and be nonzero at zero. The opposite marks make the marked feature and the constant orthogonal at every scalar degree, so this also excludes a vector identity giving the row in the two-feature model. Exact power sums of the intervals price the scalar upper Gram at degree 36. Its strictly positive value is below \(1.89\cdot10^{-41}\), giving the missing cut. The intervals are synthesized for this algebraic control.

The native replay tests all actual first-overflow charts at degree two. At \((8,337,191)\) it adds two independent certified equations on each of two charts beyond the exact jet, increasing empty affine charts from 84 to 86. At \((16,641,160)\) it adds one independent equation on each of two charts, increasing empty affine charts from 169 to 170 and reducing physical visits from 146 to 145. Independent native matching verifies all 16 and 96 minimum words. The added Schur and LLL computations are separate costs. These finite gains and the wide control establish the certificates at the tested charts. [Exact replay](../code/experiments/overflow_schur_cuts.py)
