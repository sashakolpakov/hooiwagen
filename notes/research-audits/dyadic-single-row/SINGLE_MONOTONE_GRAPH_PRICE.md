# Exact SVP with a single monotone graph-price oracle

Alexander Kolpakov

Let \(G\) be a rational positive definite Gram matrix of a lattice \(L\) in an ordinary integral basis. Let \(B>0\) be a rational squared cap. Deterministic polynomial bit time gives a unimodular basis, a strictly positive rational row \(v\) in that basis, and an obtuse superbase for \(Q=G+v^{\mathsf T}v\). In these coordinates define
\[
 P(t)=\min_{x\in\mathbb Z^D,\ x_D\ge1}\{G[x]+(vx-t)^2\}.
\]
For each rational \(t\) an exact answer takes at most two polynomial-time graph-CVP calls. For \(t<t'\), **every** optimal response at \(t\) is coordinatewise at most **every** optimal response at \(t'\). If \(B\ge\mu(G)\), the minimum of \(P\) over nonnegative prices is \(\mu(G)\). These statements apply to arbitrary field rank and arbitrary ordinary presentations. Transport a supplied marking by the same unimodular change.

The basis also puts the *entire* ball \(G[x]\le B\) in strict coordinatewise order. Write coefficients of any two of its distinct words in the new basis. One is strictly larger in every coordinate. Each positively oriented nonzero word in the ball is the unique response at its own price, even for the graph oracle with the pin removed. Thus a monotone response function can retain all the original candidates.

Gupta, Kumar and Raddum construct ordinary obtuse bases and establish the sign property of shortest vectors. The periodic path construction applies a sign test simultaneously to all marked rotations. Here the ordered comparisons include differences of arbitrary capped words, and a strict positive rank-one correction gives a graph superbase and one fixed pin. The previously constructed majorant can instead retain exact contact at a prescribed incumbent. [Obtuse Lattice Bases](https://arxiv.org/abs/2009.00384) · [Periodic path sign test](PERIODIC_PATH_SEPARATOR_SEARCH.md) · [Majorant through a prescribed word](UNIVERSAL_RANK_ONE_GRAPH_MAJORANT.md)

## Constructing the chart

Write \(D=m+1\ge2\). Start from any supplied ordered integral basis \(e_1,\ldots,e_D\). Set \(K=(m+2)I-\mathbf1\mathbf1^{\mathsf T}\), and let \(G_0\) be the leading \(m\)-by-\(m\) block of \(G\). Take lower triangular \(C\) with positive diagonal and \(C G_0 C^{\mathsf T}=K\) using the two lower Cholesky factors. For an integer \(T\), form \(m\) rows \(Z\) by rounding \(T[C,0]\) on and below its diagonal with error at most one, putting 1 on the first superdiagonal and 0 further to the right. Form the lattice basis
\[
                 Z_1,\ldots,Z_m,\quad e'=e_1-\sum_{i=1}^m Z_i.
\]
The last \(m\) columns of \(Z\) form a unit lower triangular matrix, so the change is unimodular. Put \(S=ZGZ^{\mathsf T}\) and \(d_i=G(Z_i,e')\). For all sufficiently large \(T\),
\[
     S_{ij}\le-2\ (i\ne j),\qquad (S\mathbf1)_i\ge 7T^2/4,
     \qquad d_i=G(Z_i,e_1)-(S\mathbf1)_i<-1 .
\]
Indeed \(S=T^2K+O(T)\) with operator error at most \(4DT\|G\|\|C\|+4D^2\|G\|\), and \(|G(Z_i,e_1)|\le\|G\|(T\|C\|+2D)\). The sign condition on \(S_{ij}\) is empty for \(m=1\).

To ensure cap-wide ordering, compute an integer \(W\ge\max_j 2\sqrt{B(G^{-1})_{jj}}\) in the starting chart. Choose rational bounds \(0<a\le\min_i C_{ii}\), \(b\ge\max(1,\max_{ij}|C_{ij}|)\). Put \(k=\lceil 8(b+1)/a+4\rceil\) and enlarge \(T\) until
\[
               Ta-1-W-(Tb+1)/k\ \ge\ 2k .
\]
These bounds have polynomial bit length. Rational \(LDL^{\mathsf T}\) and bounds for square roots of its positive pivots give \(a,b,\|C\|\), with diagonal entries of \(C\) equal to positive square roots of ratios of pivots. Rounding \(T[C,0]\) needs entrywise accuracy \(1/(4T)\) in \(C\). Doubling \(T\) until the displayed scalar and exact Gram tests pass takes polynomially many trials. The operator bound proves termination at polynomial bit length. [Cholesky precision and norm estimates](UNIVERSAL_RANK_ONE_GRAPH_MAJORANT.md#a-unimodular-change-on-the-complement)

For any nonzero integral \(x\) with \(|x_i|\le W\) in the starting chart, solve \(x=u e_1+\sum_i\beta_i Z_i\) backwards. If \(x_s\) is the rightmost nonzero coordinate and \(s>1\), then \(\beta_{s-1}=x_s\) and the later coefficients vanish. For each remaining row, with \(\beta_0=u\), the recurrence is
\[
 \beta_j=x_{j+1}-Z_{j+1,j+1}\beta_{j+1}
                  -\sum_{i>j+1}Z_{i,j+1}\beta_i.
\]
Starting from the nonzero integer \(\beta_{s-1}\), suppose \(|\beta_{j+1}|\ge k\sum_{i>j+1}|\beta_i|\). The displayed choice of \(T\) shows that \(\beta_j\) has opposite sign to \(\beta_{j+1}\) and \(|\beta_j|\ge 2k|\beta_{j+1}|\ge k\sum_{i>j}|\beta_i|\). Thus \(|u|>\sum_i|\beta_i|\). For \(s=1\) one simply has \(u=x_1\), \(\beta=0\). Every coefficient of \(x\) in the new basis, namely \((u+\beta_1,\ldots,u+\beta_m,u)\), has the strict sign of \(u\). Differences of capped words belong to this box, proving the ordering. In particular, when the last starting coordinate is a chosen primitive covector \(\nu\) and \(\nu(x)\ne0\), the common sign is \((-1)^{D-1}\operatorname{sign}\nu(x)\).

Take an integer \(L_0>\max(\sqrt B,4D(1+\max_i|d_i|),\sqrt{m+1})\) and set \(v_D=L_0\), \(v_i=(-1-d_i)/L_0\) for \(i\le m\). Every entry is positive. In \(Q\) each \(Z_i,e'\) pairing becomes \(-1\), the change to any entry of \(S\) is at most \(1/(16D^2)\), and the last row sum is \(G[e']+L_0^2-m>0\). All off-diagonals are nonpositive and every row sum is nonnegative; adjoining minus the basis sum gives the graph superbase. For \(D=1\) use the given basis and any rational \(v>\sqrt B\). The interval of prices may have large numerical length throughout.

## Pricing the pinned response

For fixed \(t\) write \(q_t(x)=Q[x]-2t\,vx\). Compute an ordinary minimizer by graph CVP at \(t Q^{-1}v^{\mathsf T}\). If its last coordinate is at least one, return it. Otherwise a pinned optimum is attained on \(x_D=1\). To see this, \(g(j)=\min_{x_D=j}q_t(x)\) is a discrete convex sequence. For integral \(x,y\), componentwise floor and ceiling of \((x+y)/2\) give
\[
 q_t(x)+q_t(y)\ \ge\
 q_t(\lfloor(x+y)/2\rfloor)+q_t(\lceil(x+y)/2\rceil).
\]
On each graph edge the two rounded differences are the two nearest integer halves of the sum of the original differences. Their sum of squares is minimal at that sum. Ground edges use vertex value zero and the linear terms add exactly. Apply the inequality to minimizers on the slices \(j-1,j+1\). Since a minimum occurs at \(j\le0\), a minimum over \(j\ge1\) occurs at 1. On that slice the remaining principal Gram stays diagonally dominant with nonpositive off-diagonals, and its linear term includes the known pairing with the last coordinate. A second ordinary graph-CVP call suffices. Both centers have polynomial bit length in the written data and \(t\). The one-dimensional slice is immediate. [Graph-CVP algorithm](https://arxiv.org/abs/1405.7014)

The pinned domain is closed under coordinatewise meet and join. If \(x,y\) are responses at \(t<t'\), compare them respectively with \(x\wedge y,x\vee y\). Submodularity of \(Q[\cdot]\) gives
\[
 0\le Q[x]+Q[y]-Q[x\wedge y]-Q[x\vee y]
       \le -2(t'-t)\sum_i v_i(x_i-y_i)_+ .
\]
Strict positivity of \(v\) forces \(x\le y\), including ties within either individual query. This is the lattice monotonicity argument applied on a single feasible domain. [Topkis, minimizing a submodular function on a lattice](https://doi.org/10.1287/opre.26.2.305)

Orient any nonzero word \(w\) through \(B\) to have positive coordinates and put \(t=vw>0\). Any competitor at least as good at this price satisfies \(G[x]\le G[w]\le B\). If \(x\ne w\), strict ordering of the ball and integrality of the last coordinate give \(|v(x-w)|\ge L_0>\sqrt B\), a contradiction. Thus \(w\) is the unique response at \(vw\), for the pinned and unrestricted graph queries alike. It remains the unique response in some open neighborhood by positive definiteness and local finiteness of the competing parabolas. The price objective has a strict local minimum of value \(G[w]\) there. For a signed original minimum such an orientation exists. The global minimum of \(P\) is therefore \(\mu(G)\) and one may restrict to \(0\le t\le\sqrt{B\,vG^{-1}v^{\mathsf T}}\) and the rational lattice \(vL\).

For a dyadic mark every rotation of a capped word lies in the same strictly ordered ball. Checking each rotation at its own price consequently accepts each signed orbit represented there, including higher grades. The number of such exposed responses can be exponential already on marked unary inputs through \(7\mu/4\), by the actual ball counts for high-minimum unitary ideals. A global price search still has to select a minimum among them. [High-minimum ball and scalar contact counts](ONE_PRICE_GRAPH_CUT_SELECTION.md#exponential-interval-count-for-an-empty-decision-at-the-true-scale)

## Counting price intervals

Choose \(L_0>2\sqrt B\) in the same construction. For any \(0\le u\le B\), the nonnegative sublevel set \(P(t)\le u\) has precisely one connected component per signed pair of nonzero words through \(u\). Its components are the disjoint closed intervals
\[
          [vw-\sqrt{u-G[w]},\ vw+\sqrt{u-G[w]}],
          \qquad G[w]\le u,\quad w_D\ge1 .
\]
This follows directly by taking the union of the sublevel sets of the individual parabolas: the centers are positive, at least \(L_0\) from zero and pairwise at least \(L_0\) apart. A word exactly at \(u\) contributes a singleton. If a marked fundamental sector selects exactly one of the \(2n\) rotations of every nonzero word through \(B\), keeping its intervals divides the unsigned lattice count by \(2n\). The action on nonzero words is free because multiplication by a nontrivial \(2n\)th root fixes only zero.

Consequently exact component counting for arbitrary supplied caps in these explicit monotone-price inputs decides the known NP-complete annulus problem on physical rank-two graphs. Take its two integer cutoff counts, in the same chart built at the larger cap, and subtract. The same implication holds with a single representative per marked orbit whenever the counted sector is supplied or computed in polynomial time. The reduction already knows the first shell; it establishes the complexity of counting at general caps. [Fixed-rank hard annulus with known first shell](HOMOGENEOUS_ANNULUS_THETA_HARDNESS.md)
