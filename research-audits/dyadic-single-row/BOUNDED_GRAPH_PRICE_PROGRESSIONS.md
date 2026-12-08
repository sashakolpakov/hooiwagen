# Exact searches on bounded graph price progressions

Alexander Kolpakov

An entire finite arithmetic progression of prices can be optimized in polynomial bit time when its integer index is a difference of two potentials in a supplied graph superbase. The endpoints can be arbitrary rationals, and the number of prices between them does not enter the running time. Several simultaneous bounds on potential differences are also allowed. A separate integral identity shows what could be recovered from constant absolute accuracy on the total length or area of the low-price intervals of an arbitrary monotone graph-price input. [Unbounded graph-price progressions](GRAPH_PRICE_PROGRESSION_LIFT.md) · [Several simultaneous periods](GRAPH_QUOTIENT_MULTIPLE_PERIODS.md) · [Separated monotone prices](SINGLE_MONOTONE_GRAPH_PRICE.md)

## A bounded graph optimization

Use integer potentials \(z\in\mathbb Z^V/\mathbb Z\mathbf1\), with one vertex grounded, a connected graph with nonnegative rational capacities, and a rational target \(t\). Write its squared objective as
\[
            F(z)=\sum_{uv} w_{uv}\big((z_u-z_v)-(t_u-t_v)\big)^2 .
\]
Impose any supplied list of intervals \(A_i\le z_{u_i}-z_{v_i}\le B_i\). The pairs may be unrelated to the positive edges of the objective. One can also exclude one coset of an additive subgroup using an efficient membership test, in particular all \(z\) projecting to the physically zero word. The algorithm finds a minimum and a witness or certifies infeasibility, in deterministic polynomial bit time in the graph, constraints, target and membership-test cost.

Round each lower endpoint upward and each upper endpoint downward. A strict rational endpoint gives the corresponding strict integer rounding instead. Empty intervals are immediately infeasible. Integer difference constraints are feasible exactly when their directed constraint graph has no negative cycle. Shortest-path potentials from a new source give an integral feasible assignment of polynomial bit length. Ground it by subtracting its value at the root.

First ignore the coset exclusion. Minimize the separable convex quadratic costs on the integer edge differences, with the given bounds on those differences. Include edges of cost zero for additional constrained pairs. This is the convex cost integer dual network flow problem of Ahuja, Hochbaum and Orlin, with zero vertex costs and fixed ground. Its oracle algorithm runs in time polynomial in the graph size and the logarithm of the numerical bounds. To supply finite bounds, evaluate \(F\) at the feasible potential found above. Every better potential satisfies \(|z_j-t_j|^2\le F(z_{\rm feas})(Q^{-1})_{jj}\) in the rooted Gram \(Q\). Rounding these bounds outward gives finite boxes for vertices and edges of polynomial written size. Rational objectives can be scaled to integers, and slopes and values at integers have polynomial bit length in those boxes. The finite boxes serve only to find an optimal potential \(z_0\) under the original interval constraints. [Ahuja, Hochbaum and Orlin, *Solving the Convex Cost Integer Dual Network Flow Problem*, §§1–4](https://hochbaum.ieor.berkeley.edu/html/pub/AHO-MS2003.pdf)

For a **single interval**, two ordinary graph closest-point calls suffice to find \(z_0\). Take an unrestricted closest point \(z_*\). Suppose its distinguished difference \(j(z_*)\) is below the integer lower endpoint \(a\). For any feasible \(z\), write \(z-z_*\) as nested indicators, normalizing its smallest potential to zero. Each level changes \(j\) by zero or one, since its positive endpoint in \(z-z_*\) has the larger potential. Select exactly \(a-j(z_*)\) crossing levels. The retained sum, added to \(z_*\), lies on the boundary \(j=a\). Each individual level has nonnegative increment in \(F\) at \(z_*\) by closestness, and the inner product of any two nested indicators is nonnegative on every edge. Thus deleting the other levels cannot increase the objective. The upper-bound case reverses the distinguished difference. Constrain \(j\) to the relevant integer boundary by identifying its two vertices with that fixed potential offset. The compressed graph objective is a connected graph quadratic plus a rational linear term and a constant. Completing the square gives one more graph closest-point problem. A graph with a single remaining vertex has just one rooted potential. [Graph closest points](https://arxiv.org/abs/1405.7014) · [The earlier one-sided pin](SINGLE_MONOTONE_GRAPH_PRICE.md#pricing-the-pinned-response)

## Excluding the zero physical word

If \(z_0\) lies in the forbidden coset, take any feasible \(z\) outside it. Write \(z-z_0\) in nested indicator levels. For each constrained difference, every one of these levels changes that difference by either zero or a single unit toward its value at \(z\). Each level added alone to \(z_0\) therefore satisfies **all** original intervals. Its objective increment is nonnegative at the constrained minimizer \(z_0\). Some level leaves the forbidden coset, since otherwise their sum would be in the subgroup. Retaining just this level gives objective no higher than \(F(z)\) by the same nonnegative cross terms. Consequently an optimum is within one unit in every rooted coordinate of \(z_0\) and is attained by a single signed rooted indicator. The assertion also proves emptiness if no such indicator is permitted.

Try both rooted signs. Write the bits of the indicator as \(b_v\), with the root bit zero. At a binding lower endpoint impose \(b_u\ge b_v\) for the positive sign, with the reverse implication at an upper endpoint. Reverse both implications for the negative sign. An interval fixed to one value imposes both. All newly attained bounds are allowed because the differences move by at most one. The permitted subsets form a lattice closed under intersection and union. On it the translated quadratic is a cut plus linear vertex terms, minimized by a graph cut with these implications.

For each sign exclude the subsets in the forbidden additive coset. If an intersection-closed collection of subsets all has the same forbidden label, inclusion–exclusion of their label sums shows that its union also has that label. The same argument works for complemented subsets with the correspondingly shifted forbidden label. Thus neither forbidden system in Theorem 2.2 of Nägele, Sudakov and Zenklusen exists at depth one. Try its \(O((1+|V|)^2)\) choices of at most one pin of each type, taking an inclusion-minimal optimizing cut and testing its label. Hard implication capacities may exceed the sum of all finite capacities. This charges failed candidates as well as a returned word. The single-level argument permits using the original intervals at this step, independent of any bounding box used in the first optimization. [Nägele, Sudakov and Zenklusen, Theorem 2.2](https://arxiv.org/pdf/1707.06212#page=7) · [Graph CVP with one forbidden coset](GRAPH_CVP_WITH_SYNDROMES.md)

## Which prices the progression covers

In the rank-one application let \(G\) be the physical Gram, \(v\) a rational row, and \(\Delta>0\) a rational spacing. Suppose
\[
                H[x,j]=G[x]+(vx-\Delta j)^2,\qquad j\in\mathbb Z ,
\]
has a supplied graph superbase in which \(j\) is a signed difference of vertex potentials. This applies, for example, in the accepted rooted shear construction, where \(j\) is the last vertex potential relative to ground. For a rational offset \(r\) and a closed interval \([A,B]\), impose
\[
          \left\lceil\frac{A-r}{\Delta}\right\rceil
             \le j \le
          \left\lfloor\frac{B-r}{\Delta}\right\rfloor .
\]
The target \((0,-r/\Delta)\) and exclusion of \(x=0\) give the exact minimum of \(G[x]+(vx-r-\Delta j)^2\) over the entire finite progression. If the index is given in a different integral basis, its equality to a signed potential difference in the supplied chart is a direct row comparison. A general linear row is a different constraint. For several indices the same theorem applies when the supplied bounded rows have the specified difference form in one joint graph chart.

For the continuous interval the best phase for each fixed \(x\) is \(vx\) clipped to \([A,B]\). Thus the two endpoint responses and the progression responses suffice if their union covers the interior prices \(vL\cap(A,B)\). For \(vL=\delta\mathbb Z\) and \(\Delta=m\delta\), the \(m\) residue progressions supply such a cover at the cost of \(m\) calls, or one when \(m=1\). The finite-progression cost prices arbitrarily long intervals inside one residue progression. Coverage of a winning interior price, or the work for the other progressions, still has to be established. [Finite attained price groups and their sizes](GRAPH_QUOTIENT_MULTIPLE_PERIODS.md#which-residual-prices-have-to-be-considered)

## One arbitrary integer index on a cube

Allowing an arbitrary primitive integral row for the bounded index makes even a singleton interval NP-complete. Both the physical lattice and the supplied lifted graph lattice can have their ordinary cubic metrics. The physical lattice can be the canonical rank-one dyadic coefficient lattice with its usual mark, so its entire first shell is known.

Use the \(0\)-\(1\) subset-sum problem on \(s\ge1\) binary-encoded integers \(a_i\) and target \(T\). Take a power-of-two physical degree \(n\ge2s\) with \(n<4s\). Write \(x_i,y_i\) for the first \(2s\) coefficient coordinates in \(z\in\mathbb Z^n\), with unused coordinates padded. Put \(K=2s+1\), \(A_0=\max_i|a_i|\), and choose an integer \(H>2(s^2 A_0+|T|+2s+1)\). Define the integral price row and index by
\[
        vz=K\left(\sum_{i=1}^s a_i x_i+\sum_{i=1}^s H^i(x_i+y_i)\right),
        \qquad j=u+vz .
\]
The lifted metric is \(\|z\|^2+u^2=\|z\|^2+(vz-j)^2\). The shear is unimodular and the graph superbase is explicitly the cube superbase in \((z,u)\). The row \(j\) is primitive because the coefficient of \(u\) is one. Take zero target and require the singleton \(j=K(T+\sum_i H^i)\). All integers have polynomial written length. [Karp, *Reducibility Among Combinatorial Problems*, 0–1 knapsack](https://www2.seas.gwu.edu/~simhaweb/champalg/tsp/papers/KarpOriginal.pdf#page=11)

Under squared cap \(s\), reduction modulo \(K\) gives \(u=0\). In the resulting base-\(H\) equality the constant coefficient \(\sum_i a_i x_i-T\) and every other coefficient \(x_i+y_i-1\) have absolute value less than \(H/2\). Successive reductions modulo \(H\) force every coefficient to vanish. Each integer pair summing to one costs at least one, so the cap forces precisely \((1,0)\) or \((0,1)\) in each pair and zero in the padding. The surviving words give exactly the subset-sum solutions, and a Boolean solution gives a word at the cap. All are physically nonzero. The bounded decision is in NP by the displayed coefficient bound.

Changing the graph superbase of this lifted cube cannot turn \(j\) into a vertex difference. Each graph weight in an integral cube superbase is an integer. Cauchy–Binet for the rooted edge incidence matrix expresses its determinant one as the sum over spanning trees of the products of their weights. Thus the positive graph itself is a tree with every weight one. Its edge differences give an orthonormal integral coordinate system of the cube, differing from the original one by signed permutation. A difference between any two vertex potentials sums distinct signed tree-edge differences, with absolute coefficient at most one on each original axis. The row \(j\) has a larger coefficient. The reduction supplies a graph superbase for the lift. An additional graph superbase for the physically sliced metric \(I+v^{\mathsf T}v\) would already price a fixed \(j\) by ordinary graph CVP. The complexity result concerns the arbitrary row on the supplied lifted graph.

## What a phase integral would compute

Take the separated monotone chart for an integral physical Gram through integer cap \(B+1\). Its pinned response is \(P(t)=\min_{x_D\ge1}(G[x]+(vx-t)^2)\). Each nonzero signed pair through the cap has one such representative. Their prices are positive, at least \(L_0>2\sqrt{B+1}\) apart and at least \(L_0\) from zero. Choose a rational \(U\ge(\|v\|_{G^{-1}}+1)\sqrt{B+1}\) of polynomial written length. Then every response interval through this cap lies in \([0,U]\). Let \(a_j\) count signed pairs at integral squared grade \(j\).

For \(0\le u\le B+1\) define unnormalized Lebesgue length \(L(u)\) of \(\{t\in[0,U]:P(t)\le u\}\), and put \(A(u)=\int_0^U (u-P(t))_+\,dt\). The disjoint interval centered at a price for grade \(j\) has half-length \(\sqrt{u-j}\). Its clipped parabola has area \(\tfrac43(u-j)^{3/2}\). A grade exactly at the endpoint contributes zero to both. Hence
\[
            L(u)=2\sum_{j\le u}a_j\sqrt{u-j},\qquad
            A(u)=\frac43\sum_{j\le u}a_j(u-j)^{3/2}.
\]
The previously established component count treats a singleton differently. [Separated interval and component formula](SINGLE_MONOTONE_GRAPH_PRICE.md#counting-price-intervals)

Either integral supplied with absolute error at most \(1/4\) recovers \(a_1,\ldots,a_B\) by \(B\) queries. At \(u=s+1\), subtract all terms with \(j<s\), whose counts have already been recovered exactly. Approximate their radical sum to absolute error \(1/8\). The remaining diagonal coefficient of \(a_s\) is \(2\) for length and \(4/3\) for area, so division and rounding recover the integer uniquely. Errors from earlier queries do not accumulate. The inverse Gram bounds the original word coordinates through the cap, giving a polynomial bit bound on each count. Binary square-root approximation therefore computes each subtraction in polynomial bit time for polynomial numerical \(B\).

The fixed-rank homogeneous annulus reduction has polynomial numerical upper cutoff, integral grades, and a supplied first shell. Compute the counts through its upper cutoff and test whether their sum over the annulus is positive. A polynomial-time supplier at the stated **absolute unnormalized** accuracy would therefore place NP in P, and a quasipolynomial supplier would place NP in the corresponding quasipolynomial class. This is a polynomial-query reduction for data above a known first minimum. If the supplier returns averages over the interval of length \(U\), achieving the same absolute guarantee by rescaling takes accuracy \(1/(4U)\). [Unconditional rank-two annulus reduction and its known first shell](HOMOGENEOUS_ANNULUS_THETA_HARDNESS.md)
