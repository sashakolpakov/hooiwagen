# Grouping graph-price intervals by lattice translations

Alexander Kolpakov

Let \(L\) have ordinary dimension \(D\) and positive rational Gram \(G\). Suppose \(Q=G+v^{\mathsf T}v\) has a supplied obtuse superbase for \(L\), where \(v\ne0\) is a rational row. This chart can be constructed on any lattice in deterministic polynomial bit time. A group of translated price intervals can share one graph-lattice search per center and one ordinary one-dimensional minimization per returned word. At the true-minimum scale there is a bound on the possible saving from a single period. [Same-lattice chart construction](UNIVERSAL_RANK_ONE_GRAPH_MAJORANT.md) · [Exact scalar-price oracle](ONE_PRICE_GRAPH_CUT_SELECTION.md) · [Individual price classes modulo lattice periods](../../METRIC_PRICE_CLASSES.md)

Put \(\mu=\mu(L,G)\) and
\[
 \tau^2=vG^{-1}v^{\mathsf T},\qquad
 u=Q^{-1}v^{\mathsf T},\qquad
 \beta=vu=\frac{\tau^2}{1+\tau^2}.
\]
At squared budget \(b>0\), fix a nonnegative price range \([0,R]\). Taking \(R=\tau\sqrt b\) covers one sign of every word through the budget. A smaller range can be used when a separate argument covers a winning rotation. Endpoints involving square roots are compared by squaring nonnegative rationals.

## One representative of a group of intervals

For a rational price \(t\), compute a \(Q\)-closest lattice point \(z_t\) to \(tu\) using the graph oracle, with zero allowed. Every \(x\in L\) with \(G[x]\le b\) and \(|vx-t|\le\sqrt b\) satisfies
\[
              Q[x-tu]=G[x]+(vx-t)^2-\frac{t^2}{1+\tau^2}\le2b.
\]
Therefore \(Q[x-z_t]\le8b\), by the triangle inequality and nearestness. Listing the ball of \(Q\)-energy \(8b\) around zero and translating it by \(z_t\) retrieves the whole requested band after the two original checks. One can choose the mesh spacing to be a power of two between \(\sqrt b/2\) and \(\sqrt b\). Thus all price queries are rational, independent of the additive spacing of \(vL\).

More generally take a rational \(\Delta>0\) and a nonzero \(w\in L\), and compute \(\epsilon^2=Q[w-\Delta u]\). Let \(K\ge1\) satisfy \((K-1)\epsilon\le c\sqrt b\), for a chosen \(c\ge0\). Group \(K\) consecutive cells of width \(\Delta\). Use the above mesh in just the first cell of each group, including its left endpoint. If a target price is in the \(k\)-th cell, \(0\le k<K\), some queried center \(t\) has \(|vx-(t+k\Delta)|\le\sqrt b\). It follows that
\[
                   \|x-kw-tu\|_Q\le(\sqrt2+c)\sqrt b .
\]
The nearest-point argument puts \(x\) on one of the lines
\[
             z_t+y+\mathbb Z w,\qquad y\in L,\quad Q[y]\le 4(\sqrt2+c)^2 b .
\]
A larger rational bound such as \(4(2+c)^2b\) is equally usable. For \(c=0\) the bound is \(8b\). For each line \(z+\mathbb Zw\), round \(-z^{\mathsf T}Gw/G[w]\) to the nearest integer. Retain both on a tie. If this gives the zero word, test its adjacent integers as well. This prices the exact nonzero source minimum on that line; searching the entire line is sound even when its best word came from a different cell. A complete list through \(b\), if requested, follows instead by solving the univariate quadratic inequality and charging every output.

The number of graph centers, rounded up to at least one, is
\[
 O\!\left(\min\left\{1+\frac{R}{\sqrt b},
       \left(1+\frac{R}{K\Delta}\right)
       \left(1+\frac{\min(\Delta,R)}{\sqrt b}\right)\right\}\right).
\]
For rational \(c\), the largest useful \(K\) is computed with integer comparisons, truncated once the cells cover the supplied range. At \(b\le2\mu\) the centered list costs \(D^{O((1+c)^2)}\operatorname{poly}(S)\), including rejected points, by obtuse-superbase ball growth from \(Q\)-energy \(\mu/2\), where only zero occurs. Here \(S\) includes the bit lengths of chart, periods and cap. The list is shared across all centers. Exact graph CVP and the arithmetic on the lines have polynomial bit cost per record. At a general cap the same estimate has exponent \(O((1+c)^2\max(1,b/\mu))\). With \(R=\tau\sqrt b\), starting from a positive lower bound for the squared minimum and doubling until a successful completed search gives \(b\le2\mu\). For instance, the reciprocal of a common Gram denominator in an integral basis is a lower bound. The number of budgets through a supplied incumbent is polynomial in its bit length and the input size. [Graph ball counting, listing and CVP](../../MIDPOINT_FACET_SEARCH.md)

## Acquiring candidate periods and checking their ranges

Compute the primitive integral direction \(w_0\) on the ray \(\mathbb R_{>0}u\) in a basis of \(L\) by clearing the denominators of \(u\) and dividing the resulting integer column by its coordinate gcd. Write \(w_0=\eta u\). Then \(\eta>0\) is the least exact period and \(\epsilon=0\), allowing arbitrarily many cells per group. By symmetry a signed fundamental interval of width \(\eta\) can also be reduced to \([0,\eta/2]\). The resulting bound is \(O(1+\min(R,\eta/2)/\sqrt b)\) centers. In particular a supplied scan over many repeated periods pays once for the interval and optimizes all period copies along the actual lattice direction.

For any proposed \(w\) with \(vw\ne0\), choose its sign and minimize \(Q[w-\Delta u]\) over \(\Delta\). The exact values are
\[
        \Delta=\frac{vw}{\beta},\qquad
        \epsilon^2=G[w]-\frac{(vw)^2}{\tau^2}.
\]
The second expression is the squared distance in \(G\) to the real line \(G^{-1}v^{\mathsf T}\mathbb R\). Known short words and their marked rotations can therefore be tested without a new closest-vector oracle.

A further deterministic candidate method uses Gram-LLL on
\[
             G_\theta=G-(1-\theta)v^{\mathsf T}v/\tau^2,
             \qquad 0<\theta\le1 .
\]
Its score is \(\epsilon^2+\theta (vw)^2/\tau^2\). Each positive rational \(\theta\) gives a positive definite form; an ordinary \(3/4\)-LLL basis is computed in polynomial bit time. The first reduced vector has squared \(G_\theta\)-cost at most \(2^{D-1}\) times that of any nonzero lattice word. Test all reduced basis columns with \(vw\ne0\) by the exact residual and center-count formula. For example try \(\theta=2^{-j}\) for \(0\le j\le S_0\), with \(S_0\) the original written bit length. This costs polynomial bit time including unsuccessful scales. The algorithm may choose the certified lowest center count among these candidates, the exact period and the direct band scan before it enumerates any lists. The LLL estimate supplies candidates; the exact comparisons price their usefulness. [Related lattice-period search for spectral rounding](PERIODIC_SPECTRAL_ROUNDING.md)

## What the true minimum forces

The exact period and the optimized approximate returns satisfy the identity
\[
                      G[w]=\epsilon^2+\beta^2\Delta^2/\tau^2 .
\]
In particular \(\eta\ge\tau\sqrt\mu/\beta\). If \(b\le2\mu\) and \(R\le\tau\sqrt b\), then \(\eta\ge R/\sqrt2\). Thus periodizing this whole physical price range can save at most a constant factor when the cap is at the true minimum.

There is a similar restriction on every approximate period, even when \(\Delta\) was chosen by a different rule. Since \(Q\ge G\) and \(\|u\|_G=\beta/\tau\),
\[
              \sqrt\mu\le\|w\|_G\le\epsilon+\beta|\Delta|/\tau.
\]
If \(\Delta\le R/3\), the residual is at least \((1/\sqrt2-1/3)\sqrt b\), so \(K\le1+c/(1/\sqrt2-1/3)\). If \(\Delta>R/3\), the range already has at most three full cells. Hence bounded \(c\) cannot provide an asymptotically smaller complete scan of this range by repeating one lattice translation. Enlarging \(c\) raises the charged graph-ball radius. This restriction holds even if the period is chosen using the full input and all rotations of a supplied short word. Selecting a winning price without covering the whole interval remains a different operation.

## A center using several lattice directions

There is also a lower bound allowing arbitrarily many returns from different directions at a center. Take a typical canonical unitary unary lattice from the single-price interval bound. Use the false decision cap \(b=3\mu/4\). For **every** same-lattice rank-one graph majorant, there are \(\exp(\Omega(D))\) actual words \(x\) of energy at most \(b_0=7\mu/4\) whose prices \(t=vx\) lie in \([0,\tau\sqrt b]\). Indeed the strengthened counting metric \(G+8v^{\mathsf T}v/\tau^2\) has covolume three; its ball through \(b_0\) contains exponentially many words by the periodic packing bound. These have \(|vx|\le\tau\sqrt{b_0/9}\), and sign symmetry suffices to retain at least half with nonnegative price. [Packing and decision-range calculation](ONE_PRICE_GRAPH_CUT_SELECTION.md#exponential-interval-count-for-an-empty-decision-at-the-true-scale)

For each center \(r\), allow a separately chosen sublattice \(S_r\subseteq L\) of rank at most \(k\). Count \(t\) as covered if
\[
                  \|(t-r)u-s\|_Q\le C\sqrt\mu
                 \qquad\text{for some }s\in S_r .
\]
All the sublattices, centers and chosen returns may depend on the input. For a counted word at such a price, \(\|x-tu\|_Q\le\sqrt{b_0}\), so \(x-s\) lies within \(\sqrt{b_0}+C\sqrt\mu\) of \(ru\). Subtract a closest \(z_r\in L\). Every such \(x\) then belongs to
\[
        \bigcup_{Q[y]\le 4(\sqrt{b_0}+C\sqrt\mu)^2,\ y\in L}
                       (z_r+y+S_r).
\]
There are \(D^{O((1+C)^2)}\) translated sublattices in this union. On each affine span the ambient \(G\)-ball of radius \(\sqrt{b_0}\) cuts out a ball of at most the same radius. Its lattice points are separated by \(\sqrt\mu\), so disjoint balls in that span give at most \((1+2\sqrt{b_0/\mu})^k=(1+\sqrt7)^k\) counted words. Consequently covering the whole decision interval in this model requires at least
\[
              \frac{\exp(\Omega(D))}{D^{O((1+C)^2)}(1+\sqrt7)^k}
\]
centers. This counts every allowed lattice translation even if deciding coverage or optimizing within the translated sublattice is free. It is exponential when \(k=o(D)\) and \((1+C)^2\log D=o(D)\). An argument restricting the search to a specially chosen winning price, or using a different simultaneous original-metric certificate, need not cover this interval.
