# Exact monotone graph-CVP search on a cyclic extension

Alexander Kolpakov

Let a connected rationally weighted graph on vertices \(0,1,\ldots,D\) have grounded Laplacian \(H\), with ground potential zero. Thus \(H\) is positive definite, its off-diagonal entries are nonpositive, and its row sums are nonnegative. Write \(H[z]=z^\mathsf{T}Hz\). For an integer \(m\ge2\) and \(b\in\mathbb Z_{\ge0}^D\) of order \(m\) modulo \(m\), suppose \(Hb\ge0\). On
\[
              L=\mathbb Z^D+\mathbb Z b/m
\]
one can find a nonzero shortest word in \(O(1+\sum_i b_i)\) graph-CVP calls and \((1+\sum_i b_i)\operatorname{poly}(\beta)\) deterministic bit operations, including all unsuccessful probes. Here \(\beta\) is the written input length. The procedure always returns the exact answer. Its numerical call bound may be large.

### Recovering and pricing the active intervals

At \(0\le\theta\le1\) take the coordinatewise least minimizer \(z(\theta)\) of
\[
 F_\theta(z)=H[z]-2\theta(Hb)^\mathsf{T}z,\qquad z\in\mathbb Z^D.
\]
Each minimizer set is finite, nonempty and closed under coordinatewise meet and join. In fact the nonpositive off-diagonal entries give submodularity, and \(Hb\ge0\) gives
\[
 F_\theta(x\wedge y)+F_{\theta'}(x\vee y)
 \le F_\theta(x)+F_{\theta'}(y)\qquad(\theta\le\theta').
\]
For the least minimizers at the two endpoints, optimality makes the meet a minimizer at the first. It must equal the first least minimizer. Thus \(z(\theta)\le z(\theta')\). The endpoints are uniquely \(0,b\), giving at most \(1+\sum_i b_i\) distinct least responses. [Earlier monotone graph-price construction](SINGLE_MONOTONE_GRAPH_PRICE.md)

One exact query at rational \(\theta\) has polynomial bit cost. Vertex potentials give a known obtuse superbase, so the McKilliam–Grant–Clarkson algorithm uses at most \(D\) iterations with a minimum cut at each. Graph inner products suffice, including for a rational target given in lattice coordinates. Starting coordinates, rational cut capacities, and the intermediate integer coordinates after at most \(D\) binary updates have polynomial bit length. To select the least minimizer add \(\epsilon\sum_i z_i\), moving the target to \(\theta b-(\epsilon/2)H^{-1}\mathbf1\). Take \(\epsilon\) small enough that this shift has infinity norm at most one. Every closest response to a target \(y\) has \(\|z-y\|_\infty\le D/2\), by the gap argument below. All candidates before and after perturbation therefore have coordinates bounded by \(R=2+D+\|b\|_\infty\). If \(q\) clears the coefficients of \(F_\theta\), taking \(2DR\epsilon<1/q\) preserves its strict comparisons on these candidates. The least member uniquely minimizes the perturbing sum among original minimizers. These choices take polynomially many bits. [Published graph-CVP algorithm](https://arxiv.org/abs/1405.7014)

The lower envelope of the affine functions \(F_\theta(z)\) can now be found by interval subdivision. If both endpoints have the same active line, it is valid throughout. Otherwise query the intersection of their lines, which lies between the endpoints. When the optimum equals the common value, linearity certifies the first line all the way to the intersection and the second from there to its endpoint. This includes ties at an endpoint or at a single isolated parameter. A strict improvement supplies a new exposed line and an interior split. Equal slopes cannot give distinct active parallel lines. If two least responses have the very same line at two parameters, both words minimize at both, so leastness gives the same response. Each strict split introduces a new line, since the activity interval of an affine function is connected and previously processed endpoints separate the subproblems. Each successful split creates two children, giving linear total queries. All intersection parameters are ratios of differences of intercepts and slopes of responses in the displayed coordinate box, hence have polynomial bit length.

On a certified interval with response \(z\), add back \(\theta^2H[b]\) and restrict to \(\theta=k/m\), \(1\le k<m\). The allowed integers form a closed integer interval, possibly empty. Check the nearest integer or both neighbors of \(m b^\mathsf{T}Hz/H[b]\), clipped to that interval. The winning word is \(z-kb/m\). Each proper parameter gives a nonzero word by the order hypothesis. For the zero coset take the minimum nontrivial cut of the original graph and its indicator with ground value zero. This is the pure integer minimum: every nonconstant integral potential has a nontrivial level cut and pays at least that cut weight, while the indicator attains its cut weight. Compare all candidates in their original metric.

### How many responses must a graph rechart have?

Let \(\mu=\min_{0\ne w\in L}H[w]\) denote the squared minimum and \(g=(\det H/m^2)^{1/D}\) its squared normalized determinant. Write \(G\) for the grounded graph before removing vertex zero, \(b_0=0\), and \(\Delta=\max_{uv\in E(G)}|b_u-b_v|\). For every such presentation,
\[
       m\ \ge\ (\mu/(2g))^{D/2},\qquad
       \Delta\ \ge\ \frac{(\mu/g)^{D/2}}{\sqrt{D\,2^{D-1}}}.           \tag{1}
\]
The bounds concern numerical sizes, including after an exact change of graph basis or of cyclic generator. The second inequality also controls the number of *actual sampled responses*.

Every cut of \(G\) has weight at least \(\mu\), since its indicator gives a pure word. The same holds after contracting any single positive edge and keeping parallel edges with multiplicity. In a graph on \(t+1\) vertices with cut floor \(\mu\), each partition into \(j\ge2\) parts has crossing weight at least \(j\mu/2\). The fractional spanning-tree packing theorem gives a packing of total mass at least \(\mu/2\). Each unit tree has grounded Laplacian of determinant one. Positive semidefinite domination and concavity of the determinant to power \(1/t\) give weighted tree sum \(\tau\ge(\mu/2)^t\), by the matrix-tree theorem. Use \(\tau=1\) for a single vertex. Applying this to \(G\) gives the first part of (1). The tree packing estimate has been used for graph metrics in the earlier graph-price bounds. [Fractional tree packing, Chekuri–Quanrud–Xu](https://chekuri.cs.illinois.edu/papers/kcut-revisited-sidma.pdf#page=4) · [Earlier packing bound](GRAPH_PRICE_PROGRESSION_LIFT.md)

Put \(\delta_e=b_u-b_v\) for either orientation of an edge \(e=uv\). The nonzero word \(b/m\) gives \(\sum_e w_e\delta_e^2\ge m^2\mu\). Expanding tree sums with one marked edge gives
\[
 m^2\mu(\mu/2)^{D-1}
 \le \sum_e w_e\tau(G/e)\delta_e^2
 = \sum_T w(T)\sum_{e\in T}\delta_e^2
 \le D\Delta^2\tau(G).
\]
Since \(\tau(G)=m^2g^D\), this proves (1).

For the proximity assertion, sort all \(D+1\) residual potentials \(z_i-y_i\), including the grounded zero. If two successive sorted values differ by more than \(1/2\), move the side away from the ground one unit toward the other side. Every crossing edge strictly improves and the graph is connected. A closest word therefore has every consecutive gap at most \(1/2\), hence residual infinity norm at most \(D/2\). The whole residual range is also at most \(D/2\). Fix an edge of maximal nonzero slope \(\Delta\). If a given response \(z\) is chosen at the sample \(k/m\), then \(|\delta_e z-k\delta_e b/m|\le D/2\). The same response can therefore occur at most \(1+\lfloor mD/\Delta\rfloor\) times among the samples. The number of distinct proper responses is at least
\[
             \left\lceil\frac{m-1}{1+\lfloor mD/\Delta\rfloor}\right\rceil .
\]
This counting argument works for any choice among tied minimizers. In fact (1) and the count require a supplied graph Gram but neither the sign of \(b\) nor monotonicity.

For a sharp scale application start with an integral scalar multiple \(C\) of a canonical unimodular unary ideal having normalized minimum at least \(c n\), where \(D=n\) and \(c>0\) is absolute. The deterministic same-rank compiler gives \(L=F^{-1}C\) with the identity Gram and an odd cyclic modulus. Each singular value of \(F\) lies in \([s(1-\rho),s(1+\rho)]\) with \(\rho\le1/[100(B+1)]\) for the source incumbent \(B\). Hence \(\mu/g\ge ((1-\rho)/(1+\rho))^2 c n\). Sign changes of the cube coordinates make a centered generator nonnegative; undo these signs in its exact decoder. On **every** other monotone graph presentation of the same metric lattice, (1) and the sampled bound force \(2^{\Omega(n\log n)}\) distinct proper responses. On the original cube their number is already at least \(1+\lceil\sum_i b_i/n\rceil\) including \(k=0\): the odd modulus gives a unique rounding at each grid point, each coordinate rises at most one per step, and \(z((m-1)/m)=b\). This lower bound applies to enumerating responses, and does not bound algorithms that optimize without listing them. [High-minimum sources](../../IDEAL_CLASS_MINIMUM.md) · [Same-rank cyclic-cube compiler and decoder](SAME_RANK_CYCLIC_CUBE.md)

### Project first and price the remaining scalar exactly

Replace \(b\) by the primitive vector \(\gamma=b/\gcd_i b_i\). The order hypothesis makes the divided factor invertible modulo \(m\), so the lattice stays the same and \(H\gamma\ge0\). To recover an original residue label undo this generator change by modular inversion. First suppose every \(\gamma_i>0\). Put \(Q_b=H[\gamma]\), \(h=H\gamma\), and \(H_0=H-hh^\mathsf{T}/Q_b\). Denote \(H\)-orthogonal projection along \(\gamma\) by \(\operatorname{pr}\), and write \(\Lambda=\operatorname{pr}\mathbb Z^D\). For any \(v=\operatorname{pr}z\in\Lambda\) with \(v\ne0\), the exact best full grade among its lifts in \(L\) is
\[
 H_0[z]+\frac{Q_b}{m^2}
     \operatorname{dist}\!\left(\frac{m h^\mathsf{T}z}{Q_b},\mathbb Z\right)^2.        \tag{2}
\]
The nearest integer in (2) supplies the coefficient of \(-\gamma/m\) to add to \(z\). Replacing \(z\) by \(z+j\gamma\) changes the argument by \(mj\), preserving its price. Above \(v=0\) primitivity gives nonzero minimum \(Q_b/m^2\). A nearest *projected* vector can have a different phase penalty from its competitors. For example take \(H=I_2\), \(\gamma=(3,5)\), \(m=2\), and \(z\equiv(1,4)\bmod\operatorname{diag}(3,5)\). The projected coordinate \(3z_2-5z_1\) ranges over \(7+15\mathbb Z\), with nearest value \(7\). Its best lift costs \(5/2\) at \(z=(1,4)\), \(k=1\). The farther value \(-8\) has a lift of cost \(2\) at \(z=(1,-1)\), \(k=0\). This concerns the prescribed coset; the global sufficient condition below can still hold.

Let \(A=\operatorname{diag}(\gamma_i)\) and \(\Lambda_0=\operatorname{pr} A\mathbb Z^D\). The matrix \(AH_0A\) has nonpositive off-diagonals, annihilates the all-ones vector and has rank \(D-1\). It is therefore a connected Laplacian. In the integer parametrization of \(\Lambda_0\) one may ground any one of its vertices. Moreover
\[
 [\Lambda:\Lambda_0]=[\mathbb Z^D:A\mathbb Z^D]=\prod_i\gamma_i=:J.
\]
Indeed the full integer kernel of projection is \(\mathbb Z\gamma\subset A\mathbb Z^D\). Enumerate the \(J\) residue representatives \(r\bmod A\mathbb Z^D\) once. Each projected coset has the rank-\(D-1\) grounded graph quadratic in the remaining integer potentials, with a rational linear term from \(r\). This includes the rank-zero case \(D=1\).

There is a polynomial minimum-only solver on each of the \(J\) Schur cosets, *including* its scalar phase. In that coset write \(z=r+A t\). At \(\theta=k/m\) the actual cost is
\[
              (AHA)[\,t+A^{-1}r-\theta\mathbf1\,].
\]
The matrix \(AHA\) is a grounded graph Gram because its row sums are \(A H\gamma\ge0\). For the shifted target, the same least-response proof applies with direction \(\mathbf1\). The least integer response at \(1\) equals the least response at \(0\) plus \(\mathbf1\) by translation. There are at most \(D+1\) responses over the entire continuous interval, even when the scalar phase group has large order. Use the exact line-intersection algorithm above with the shift retained in the affine coefficients and in the final scalar rounding. Compare every proper \(k\) and add the pure integer mincut once across all cosets. This prices all phases and ties on each named coset with \(O(D+1)\) graph-CVP calls and gives an exact global minimum in \(J(D+1)\operatorname{poly}(\beta)\) bit operations. The same sweep works directly if a particular \(r\) alone is prescribed: also price \(k=0\) in that named coset, excluding zero there (for \(r=0\) use the pure mincut of \(AHA\)). Since \(J\ge1+\sum_i(\gamma_i-1)\), exhaustive use of these named cosets does not improve the order of the original variation bound in general.

One can also certify when a single closest *projected* vector per coset suffices for the global minimum. Compute \(\lambda_0=\mu(\Lambda_0)\) by mincut. The condition \(\lambda_0>4U\) suffices for any known incumbent \(U\). More intrinsically, \(\lambda_0\ge(\min_i\gamma_i)^2\mu/2\) for \(D\ge2\). Indeed the cut of the ungrounded Schur graph \(AH_0A\) between nonempty shores has weight \(e+ab/(a+b)\), where \(e\) is the internal crossing weight of \(AHA\) and \(a,b\) are its two totals of ground-edge weights. This is at least \(\min(e+a,e+b)/2\). Those two grounded cuts are \(H[A\mathbf1_S]\) and \(H[A\mathbf1_{S^c}]\); each is at least \((\min_i\gamma_i)^2\mu\) by just the edges of its corresponding original grounded cut. In particular, when all \(\gamma_i\ge3\), the projected difference of a true winner and a closest projected word in the same coset has squared norm at most \(4\mu<\lambda_0\), hence vanishes. Compute one projected CVP per coset, price (2), and include the nonzero pure fiber. No source minimum is needed for this test.

When the projected candidates themselves are wanted, fix a known squared incumbent \(U\), list all projected words through \(U\) in these cosets and apply (2). If \(N_U=\#\{v\in\Lambda:H(v)\le U\}\), the bit cost is
\[
                (J+D N_U)\operatorname{poly}(\beta,\log(2+U))
\]
for an integral incumbent, with its written bit size substituted for a rational one. One can always take \(U=Q_b/m^2\). To see the listing cost, pin the free integer vertex potentials in a fixed order. Named pins give a positive principal graph Gram and a rational linear term, so graph CVP computes the least extension. The feasible integers at the next pin form an interval. For any two integer potential vectors, their coordinatewise floor and ceiling midpoints together have no greater total graph-quadratic cost: on each edge the two new gradients are the nearest integer pair with the same sum, and the linear terms preserve the sum. This also holds with existing pins and after minimizing all other unpinned coordinates. Repeated midpoint filling gives the interval assertion. Begin at a minimizing extension; test both interval endpoints by binary search on the cap's polynomial-bit spectral coordinate bounds. Enumerate exactly the integers between them and recurse. Every retained prefix extends to an output, and each empty root costs only a polynomial-bit check. The enumeration treats all projected ties. The value of (2) and the original equality at the cap are tested exactly.

On the high-minimum family above, \(J\ge\max_i\gamma_i\ge\max_e|\gamma_u-\gamma_v|\), and (1) applies to the primitive generator itself. Thus full projected-coset enumeration costs \(2^{\Omega(n\log n)}\) on every everywhere-positive monotone graph presentation of this family. This argument does not presume that all cosets have an affordable representative.

Two boundary cases give direct solvers. If \(S=\{i:\gamma_i>0\}\) is proper, then for each \(i\notin S\) the inequalities \((H\gamma)_i\ge0\) and \(H_{ij}\le0\) force \(H_{ij}=0\) for \(j\in S\). The two blocks are orthogonal. Compare the pure mincut on \(S^c\) with the cyclic minimum on \(S\); that minimum also has an ordinary \(2^{O(|S|)}\operatorname{poly}(\beta)\) exact SVP algorithm by computing a basis of its cyclic extension. If the positive primitive coefficients are all one, a single common nearest integer to \(\theta\) minimizes every grounded edge term while making all other edge costs zero. In this case the answer on \(S\) is the smaller of its pure mincut and \(H[\mathbf1_S]/m^2\), independent of the numerical modulus. [Single-exponential ordinary SVP](https://doi.org/10.1137/100811970)
