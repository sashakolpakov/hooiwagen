# Pair collisions give full-precision affine tower cuts

Let an affine node consist of the lattice $x_0+M$ with its original positive metric $G$, and let $A=O_F/\pi^t$ at an unramified place over three of residue degree $f$. In a fixed integral local basis its additive group is $(\mathbf Z/q)^f$, where $q=3^t$. The local arithmetic, the known affine offsets and the precision are inputs. Choose $N$ written affine $A$-readings $U_i(x)$ on this node. Name an edge $ij$ only if the linear part of $U_i-U_j$ is primitive on $M/\pi^t M$. The equation $U_i(x)=U_j(x)$ then specifies one affine child of index $3^{ft}$. At the determinant threshold it buys a proper scalar-rank drop at the original metric. There are at most $\binom N2$ children. [Absolute-reading descent and threshold](ABSOLUTE_TOWER_READINGS.md)

The following two tests certify that at least one such child preserves an affordable word or one of its affordable rotations. Neither endpoint reading is given. All counts below are ordinary nonnegative counts or certified upper bounds in the stated positive-semidefinite order.

## Short tests of an exact equality

Choose $L=3^e>f-1$. With a basis of $\mathbf F_L/\mathbf F_3$, form the $e\times f$ matrix $H_\tau$ whose columns are ternary coordinate representatives of $1,\tau,\ldots,\tau^{f-1}$, for each $\tau\in\mathbf F_L$. Use those integer matrices modulo $q$. For every $z\ne0$ in $A$,

$$
 \#\{\tau:H_\tau z=0\}\le f-1.
$$

Indeed divide the coefficient vector of $z$ by its largest common power $3^a$, $a<t$, and reduce modulo three. A collision implies that the resulting nonzero polynomial of degree at most $f-1$ vanishes at $\tau$. This works even for two readings with the same first $t-1$ digits. Each hash alphabet has size $q^e$. Taking the least power $L>2Nf$ costs $O(Nf)$ hashes. For a positive fraction of fully injective hashes for arbitrary distinct tuples, use $L>2(f-1)\binom N2$ instead. For $f=1$ a single identity test suffices.

## Optimizing a positive-semidefinite test

For one comparable physical record $x$, put

$$
 D_\tau(x)_{ij}=\mathbf1[H_\tau U_i(x)=H_\tau U_j(x)].
$$

This is the Gram matrix of unit coordinate vectors indexed by the respective hash symbols. Its diagonal is one. Suppose the input prices rational matrices $M_\tau$ such that $M_\tau\succeq\sum_{x\in O}D_\tau(x)$ whenever $O$ is a possible set of $R$ distinct affordable records of interest. For example $O$ may be a complete rotation orbit present in the node, or $R=1$ at an affine descendant. Only rotations known to belong to the priced domains with the required weight can be credited. Multiplicity in a many-to-one proxy reading requires preserving that multiplicity in its price.

If every pair is named and every $x\in O$ avoids the children, then

$$
 \sum_\tau M_\tau \succeq R\,[L-(N-1)(f-1)] I_N.
$$

For one $x$, the summed diagonal is $L$. Each off-diagonal entry lies between zero and $f-1$. Apply the quadratic-form inequality $2|a_i a_j|\le a_i^2+a_j^2$, then sum over $O$. Thus a failing eigenvalue supplies the full list of named children, even with diffuse individual marginals.

For a graph $E$ of named edges, take arbitrary rational symmetric $W_\tau\succeq0$ with $(W_\tau)_{ij}\ge0$ on other off-diagonal entries. Write $S_k(a)$ for the sum of the largest $\min(k,L)$ entries of a nonnegative length-$L$ array, including $S_0=0$. If $O$ avoids every named child, then

$$
 \sum_\tau\langle W_\tau,M_\tau\rangle\ge
 R\left[\sum_\tau\operatorname{tr} W_\tau
  -2\sum_{ij\in E}S_{f-1}\left(\left((-(W_\tau)_{ij})_+\right)_\tau\right)\right].
$$

Each allowed negative contribution requires a collision on a named edge, and each such edge collides at most $f-1$ times at each $x$. Positivity lets the proxy upper prices replace the genuine matrices on the left. Normalize the total trace to one. Maximizing the right minus the left is a semidefinite optimization with linear auxiliary inequalities since $S_k(a)=\min_{v\ge0}kv+\sum_\tau(a_\tau-v)_+$. Any rational feasible collection with strict positive gap gives an exactly checkable certificate. Arbitrarily small numerical gaps need a separate precision charge. For the common-matrix version rational symmetric inertia suffices. These tests search a whole space of preserving projections.

If the proxy is a priced additive digit transfer, each off-diagonal count needs only the $e$-coordinate counter of $H_\tau(U_i-U_j)$. All pair counts at the same hash must refer to the same proxy and weights when they are assembled into $M_\tau$. There is also an original-lattice construction for a small block of $s$ readers. Enumerate the at most $q^{e(s-1)}$ tuples of hashed differences from the first reader in the block. Each attainable tuple defines one actual affine lattice by integer normal form, and its Gram block is a known constant positive-semidefinite matrix. In that coset take a centered cyclic representative cover containing the entire physical ball and price a nonnegative polynomial square weight on it. Use a weight at least one on the target grade, or throughout the target interval if the grade is unknown. The constant one is always legal. A sum of these scalar prices times the Gram blocks majorizes the corresponding true block. A separate cover or weight is allowed for each bin. Polynomial moments and their dependence on degree and bit height are given in [joint physical moments](ACTUAL_GLUE_MOMENTS.md).

For a polynomial-size reader list one can sum separately priced PSD tests supported on at most $s$ readers each. Restrict each test to its block before summing. Each proxy needs only dominate its own true block. Different blocks may use different ghost records. In the edge penalty use the sum of the embedded test matrices at that hash, since the true records are common. All $N^{O(s)}$ supports can be tried. At the fixed-rank descent precision $t=O(\log D)$, the local alphabet $q^e$ and the bin source $q^{e(s-1)}$ are quasipolynomial for polynomial $N,f,D$ and polylogarithmic $s$. Degree and the cost of a different chosen proxy must be charged as well.

## Separate physical distances and a joint assignment

For the complete graph another price needs no joint bin table. For each hash, reader and possible symbol $v\in(\mathbf Z/q)^e$, supply a lower price $d_{\tau i}(v)\ge0$. For example, project the physical node by a rational rank-$s$ map $P_{\tau i}$ with positive metric $Q_{\tau i}$. Compute the minimum of that projected squared norm on the original coset with $H_\tau U_i(x)=v$. A representative and an image lattice from integer normal form reduce this to one rank-at-most-$s$ CVP. Omit unattainable symbols. Weights can be included in the prices and in their quadratic upper comparison. There are $LNq^e$ individual prices. For any actual $x$ at cap $B$ their sum at the observed symbols is at most $U=B\lambda_{\max}(\sum_{\tau i}P_{\tau i}^{\mathsf T}Q_{\tau i}P_{\tau i},G)$ when the projections apply to $x$ itself. For affine projected costs supply the corresponding certified upper bound, retaining known offsets.

If a hash is injective on the readings, their combined cost is at least the minimum-cost matching from readers to distinct symbols. On a collision-free exact tuple at most $(f-1)\binom N2$ hashes can be noninjective. Thus one can discard the largest that many per-hash lower bounds. If some perfect matchings are infeasible, count them against this same discard budget or use the finite-penalty formulation next.

Choose rational collision prices $r_\tau\ge0$. At hash $\tau$, use $N$ slots $(v,1),\ldots,(v,N)$ per symbol and compute a minimum-cost matching of readers into distinct slots. Its edge from reader $i$ to slot $(v,j)$ costs $d_{\tau i}(v)+r_\tau(j-1)$. Write $\Phi_\tau(r_\tau)$ for the result. For a fixed tuple of symbols, filling the cheapest slots charges its original costs plus $r_\tau\sum_v\binom{n_{\tau v}}2$, where $n_{\tau v}$ is its occupancy. On a tuple of pairwise distinct **full** readings each pair collides at most $f-1$ hashes. Consequently

$$
 \sum_{\tau,i}d_{\tau i}(H_\tau U_i(x))\ge
 \sum_\tau\Phi_\tau(r_\tau)-\binom N2 S_{f-1}(r).
$$

Exceeding $U$ forces an exact affine collision. The slot calculation permits collisions at every hash. It directly uses the total pair budget and retains all known separate distances. The best comparison of this form is an ordinary rational linear program. In the matching dual use free reader potentials $a_{\tau i}$, nonnegative slot prices $b_{\tau vj}$, and constraints $a_{\tau i}-b_{\tau vj}\le d_{\tau i}(v)+r_\tau(j-1)$ on written edges. Maximize the sum of reader potentials minus slot prices and the top-sum penalty above. Inputs, rational bit heights and the number $O(LN^2 q^e)$ of edges control the cost. If any reader has no attainable symbol, the domain being tested is empty. With at least one attainable symbol per reader there is always a finite matching with duplicate slots. A certified rational upper bound for $U$, or an exact PSD comparison for a proposed rational lower bound, suffices.

One can also average over original rotations. If no rotated affordable record is in any named child, the last lower bound holds for each orientation separately. Sum these inequalities and compare to the averaged upper quadratic form in the original metric. If the inequality is strict in the opposite direction, at least one rotation belongs to a child. A uniform distribution on the named children then has probability at least $1/|E|$ of selecting a preserving child whenever the corresponding orbit exists. Both tests certify a numerical inequality from the input. Whether one must succeed at each required descendant remains open.

An arithmetic control illustrates the effect of charging individual collisions. Use $f=4$, $q=9$, $N=4$, all nine evaluation points of $\mathbf F_9=\mathbf F_3[i]$, and the coordinate basis $(1,i)$ with $i^2=-1$. Among the 6,560 nonzero differences in $(\mathbf Z/9)^4$, exactly 4,326, 1,836, 366 and 32 collide at zero, one, two and three hashes respectively. These counts come from evaluating the lifted integer matrices on all differences. In a synthetic separate-distance table give every reader cost five at each nonzero symbol and zero at symbol zero. With unit penalties the four cheapest compatible slots cost $0+1+2+3=6$ per hash. The all-hash bound is $9\cdot6-6\cdot3=36$ even though the simple discard bound is zero. This control has 2,916 separate prices and 324 slots per hash. It tests the combinatorial certificate without providing a native ground-state fixture.
