# Searching several graph price periods together

Alexander Kolpakov

A graph metric on an integral extension permits an exact search through a specified ball of simultaneous price residues. With \(k\) auxiliary coordinates, listing the whole band at the physical first-minimum scale costs \(N^{O(k+1)}\) times a polynomial in the written input size. This includes unsuccessful searches and periods of arbitrary binary height. A second algorithm uses the metric on the remaining auxiliary coordinates to decide when one search covers every affordable physical word. The determinant bound below applies to every graph superbase of the extension. The single-period argument recovers a more precise two-cell bound for \(k=1\). [Single-period progression](GRAPH_PRICE_PROGRESSION_LIFT.md) · [Translated bands on the original lattice](GRAPH_PRICE_PERIOD_BATCHES.md)

## The price map and one affine optimization

Let \(\pi:\widehat L\to L\) be a supplied surjection of ordinary integral lattices, with \(\operatorname{rank}L=D\ge1\), \(K=\ker\pi\) of rank \(k\), and \(N=D+k\). Write \(Q\) for a rational positive metric with a supplied obtuse superbase on \(\widehat L\). Its real orthogonal quotient gives the physical metric \(G\) on \(L\). In an integral basis adapted to \(K\), a Schur complement verifies this hypothesis and gives
\[
                    \det Q=\det G\,\det\operatorname{Gram}_Q(K).
                    \tag{1}
\]
Determinants here are squared covolumes in integral bases. Set \(\mu=\min_{0\ne x\in L}G[x]\) and \(g=(\det G)^{1/D}\).

The price \(p(x)\) is a point of the flat torus \(K_{\mathbb R}/K\). Project any integral lift of \(x\) orthogonally onto \(K_{\mathbb R}\) and take its class modulo \(K\). For a rational offset \(\tau\in K_{\mathbb R}\),
\[
 \min_{\pi z=x} Q[z-\tau]
       =G[x]+\operatorname{dist}_{K}(p(x),\tau)^2 .
       \tag{2}
\]
For example, \(Q[x,j]=G[x]+\|Vx-Cj\|_2^2\), \(j\in\mathbb Z^k\), with an invertible rational matrix \(C\), gives the ordinary simultaneous residue \(Vx\bmod C\mathbb Z^k\), up to a common choice of sign. All claims allow integral basis changes mixing source and auxiliary coordinates.

Write the graph potential lattice as \(\mathbb Z^{N+1}/\mathbb Z\mathbf1\), with energy \(\sum_{ij}w_{ij}(z_i-z_j)^2\) and nonnegative rational capacities. For any rational target, one can minimize its \(Q\)-distance over all \(z\) with \(\pi z\ne0\) in polynomial bit time even when \(k\) is large. Compute a graph closest point \(z_0\). If it is pure, meaning \(\pi z_0=0\), take the nested integer levels of a feasible difference. Each individual level has nonnegative distance increment from \(z_0\), and their mutual inner products are nonnegative edge by edge. At least one level has nonzero projection, so some optimal feasible word is a single signed indicator added to \(z_0\). In rooted coordinates try both signs. The cut objective has only additional linear vertex terms. The identity \(a(S)+a(T)=a(S\cap T)+a(S\cup T)\) for \(a(S)=\pi\mathbf1_S\) makes \(a(S)\ne0\) a triple family in the sense of Goemans and Ramakrishnan, giving the polynomial pinned-cut optimization. Applied at \(\tau\), this computes the minimum of the right side of (2) over \(x\ne0\). [Graph CVP with syndromes](GRAPH_CVP_WITH_SYNDROMES.md) · [McKilliam, Grant and Clarkson](https://arxiv.org/abs/1405.7014) · [Goemans and Ramakrishnan, Theorem 2 and Corollary 3](https://math.mit.edu/~goemans/PAPERS/submodular.pdf)

At zero offset there is a direct implementation using a Gomory–Hu tree. Root the tree. Its fundamental cut indicators \(h_e\) form an integral basis, biorthogonal to the signed endpoint differences along its edges. Write \(\lambda_e=Q[h_e]\), the minimum cut separating the endpoints of \(e\). Every cut indicator is the signed sum of \(h_e\) over tree edges crossing the cut. If that indicator has nonzero projection, at least one of these \(h_e\) does too, and its weight is at most the cost of the original cut. Thus the least \(\lambda_e\) with \(\pi h_e\ne0\) gives the exact homogeneous lifted optimum. [Gomory and Hu, *Multi-Terminal Network Flows*](https://doi.org/10.1137/0109047)

## Quotienting the cheap auxiliary directions

Choose a rational scale \(T>0\) and put \(a=T/[4(k+1)]\). Start with all vertices in one cell. While a nonsingleton cell has an internal cut of weight strictly below \(a\), take a minimum such cut and let \(h\) be the indicator of one shore, zero outside the cell. After \(j\) splits the total capacity between different cells is less than \(ja\) if \(j>0\), and is zero initially. Thus \(Q[h]<(j+1)a\). If \(\pi h\ne0\), return the physical certificate \(G[\pi h]<T/4\). Otherwise split the cell. Each pure split adds a new independent indicator to \(K\). If \(j=k\), another proper split has to produce the certificate. There are at most \(k\) pure splits and all min-cut tests, including failures, have polynomial bit cost.

On termination without that certificate, let \(U\subset K\) be the integer potentials constant on every final cell, modulo the one global constant. The split indicators generate all of \(U\) integrally. Grounding one vertex in each cell identifies \(S=\widehat L/U\) with the direct sum of the integer internal potential lattices. In particular \(U\) is primitive in \(\widehat L\) and \(K'=K/U\) is primitive in \(S\). Let \(H\) be the sum of the internal graph energies, equivalently the graph obtained by identifying the grounded vertices. For the real quotient form \(Q_U=Q/U_{\mathbb R}\) one has
\[
                 H\preceq Q_U,\qquad \mu_H(S)\ge a .
                 \tag{3}
\]
Indeed the omitted crossing edges have nonnegative cost under every choice of the real cell constants. Each nonsingleton internal graph has minimum cut at least \(a\), and its least nonzero integer energy equals that minimum cut by nested levels. Singleton cells contribute zero dimensions. Since \(D\ge1\), \(S\) retains positive rank.

**A complete list for a named joint band.** For physical cap \(b\), squared price radius \(c\), and center \(\tau\), request all nonzero \(x\) satisfying \(G[x]\le b\) and \(\operatorname{dist}_K(p(x),\tau)^2\le c\). By (2) each has an integral lift whose image in \(S\) is within squared \(H\)-distance \(b+c\) of the image of \(\tau\). Compute an \(H\)-closest lattice point there. Translate by it the entire centered \(H\)-ball through \(4(b+c)\), project the resulting candidates to \(L\) and deduplicate. Check \(G[x]\) and the exact price distance in (2) for each candidate. The latter is one Euclidean CVP in dimension \(k\), using rational Gram arithmetic. The factor four follows from the triangle inequality, including for a boundary point or a tied closest point.

The centered ball of a supplied graph lattice through \(j\) times its squared minimum can be enumerated deterministically in \((N+1)^{O(1+j)}\operatorname{poly}(\mathcal S)\), where \(\mathcal S\) is the written bit length. Near-minimum cuts are enumerated with pinned cut tests. The sum of the integer cut charges in a nested level sequence is at most \(2\lceil j\rceil\), so the exponents add when forming the sequences. Exact verification of a \(k\)-dimensional price costs \(2^{O(k)}\operatorname{poly}(\mathcal S)\). Including every candidate and unsuccessful test, the band listing therefore costs
\[
       2^{O(k)}(N+1)^{O(1+(b+c)/a)}\operatorname{poly}(\mathcal S).
       \tag{4}
\]
All projections, quotients, grounded bases and closest-point targets have polynomial written bit size by integer normal forms and rational linear algebra. Word coordinates through a listed cap are bounded using the inverse of its rational Gram. [Graph ball enumeration and bit costs](../../MIDPOINT_FACET_SEARCH.md) · [Karger's near-minimum cut bound](https://arxiv.org/abs/cs/9812007) · [Micciancio and Voulgaris, exact Euclidean CVP](https://doi.org/10.1137/100811970)

For \(T=b\le2\mu\), the cheap physical certificate is impossible. Taking \(c=b\) gives the stated \(N^{O(k+1)}\) cost at the true scale for every offset. A bank of \(M\) supplied offsets costs at most \(M\) times (4). If its bands cover the price of a shortest word through \(b\), comparing the verified physical energies recovers \(\mu\). Choosing those offsets from the written input is a separate requirement for using the bank on every instance.

**Covering all physical words in one search.** Let \(R\) be any certified upper bound for the covering radius of \(K'\) in its induced \(Q_U\)-metric. A basis of \(K'\) obtained by integer linear algebra gives \(R^2=\tfrac14\sum_i\|b_i^*\|_{Q_U}^2\) by ordinary nearest-plane rounding, with \(R=0\) for \(K'=0\). Each \(G[x]\le b\) admits an integral lift in \(S\) of \(Q_U\)-energy at most \(b+R^2\). Orthogonally split an integral lift into its physical and kernel parts, and round the kernel part in \(K'\). Enumerate the centered \(H\)-ball through \(b+R^2\), project and verify \(G\) to obtain the full physical ball. With \(T=b\le2\mu\) the cost is
\[
            (N+1)^{O((k+1)(1+R^2/b))}\operatorname{poly}(\mathcal S).
            \tag{5}
\]
In particular this is \(2^{O(\log^2 N)}\operatorname{poly}(\mathcal S)\) for \(k=O(\log N)\) and \(R^2=O(b)\). The size of the periods already removed from \(K\) does not enter (5).

The unknown first scale can be reached by time-sharing caps that double from the reciprocal of a common Gram denominator through a basis-word incumbent, including the incumbent as the last cap. There are polynomially many written scales and one is in \([\mu,2\mu]\). A stage that returns the cheap certificate can be set aside. A stage that completes its **entire** physical ball and finds a nonzero word returns an actual minimum. This costs at most a polynomial times the runtime of the successful near-first stage, including the work at other stages. The band version requires the stated coverage at any stage used to conclude optimality.

## A determinant bound valid in every integral graph chart

Take any \(k\) independent words of \(K\), of \(Q\)-lengths \(c_1\le\cdots\le c_k\). They may generate a sublattice of finite index. For a Gomory–Hu tree of the supplied graph let \(E_*=\{e:\lambda_e<\mu\}\) and \(t=|E_*|\). The projective inequality \(G[\pi h_e]\le Q[h_e]\) puts all \(h_e\), \(e\in E_*\), in \(K\), so \(t\le k\). Then
\[
 \boxed{\displaystyle
    \prod_{i=t+1}^{k}\frac{c_i^2}{g}
      \ \ge\ \frac{(\mu/g)^{N-t}}{2^N(N+1)^t}.}
      \tag{6}
\]

Add capacity \(\mu\) between the two endpoints of every \(e\in E_*\), making the form \(Q^+\). Any old cut of cost less than \(\mu\) separates the endpoints of a tree edge, and the pairwise minimum cut for that edge is no greater than the old cut. The new minimum cut is therefore at least \(\mu\). In a graph of minimum cut \(\lambda\), a fractional spanning-tree packing has total weight at least \(\lambda/2\). Every unit tree has determinant one in the rooted potential lattice. Monotonicity and concavity of the logarithmic determinant on the normalized convex combination give \(\det Q^+\ge(\mu/2)^N\). [Chekuri, Quanrud and Xu, fractional tree packing](https://chekuri.cs.illinois.edu/papers/kcut-revisited-sidma.pdf#page=4)

Write \(d_e\) for a signed tree endpoint difference. Its original effective resistance obeys \(d_eQ^{-1}d_e^{\mathsf T}\le N/\lambda_e\). Indeed take a pairwise maximum flow of value \(\lambda_e\), remove cycles, and decompose it into simple paths of at most \(N\) edges. The edge loads satisfy \(|f_i|\le w_i\) and \(\sum_i|f_i|\le N\lambda_e\). The associated unit flow has energy \(\sum_{w_i>0} f_i^2/(w_i\lambda_e^2)\le N/\lambda_e\). Cauchy–Schwarz applied to this flow and any potential proves the claimed bound on the dual norm.

Use the matrix determinant lemma for \(Q^+=Q+\mu\sum_{e\in E_*}d_e^{\mathsf T}d_e\), then Hadamard's inequality on the \(t\)-dimensional update. By (1),
\[
 \det Q^+
  \le\det G\,\det\operatorname{Gram}_Q(K)
      \prod_{e\in E_*}\!\left(1+\frac{N\mu}{\lambda_e}\right)
  \le\det G\,\det\operatorname{Gram}_Q(K)
      \prod_{e\in E_*}\frac{(N+1)\mu}{\lambda_e}.
\]
Complete the \(t\) independent \(h_e\) by \(k-t\) of the supplied kernel words. Their sublattice has squared covolume at least \(\det\operatorname{Gram}_Q(K)\). Hadamard bounds it above by \(\prod_{e\in E_*}\lambda_e\prod_{i=t+1}^k c_i^2\). Cancelling the \(\lambda_e\) and using the lower bound on \(\det Q^+\) proves (6).

For the canonical unitary unary families with \(\mu/g\ge\alpha D\) for an absolute \(\alpha>0\), and \(1\le k=\operatorname{polylog}D\), (6) forces \(t<k\) and at least one supplied kernel period has \(c_i/\sqrt g=\exp(\Omega(D\log D/k))\). This holds in any graph chart, including one computed from the full marked metric. [High-minimum canonical unitary classes](../../IDEAL_CLASS_MINIMUM.md)

## Which residual prices have to be considered

The residual torus of the search has a volume bound. Write \(h=\operatorname{rank}K'\) for the terminal partition at \(T=b\in[\mu,2\mu]\). By (1) in \(S\), (3), and fractional tree packing,
\[
       \det\operatorname{Gram}_{Q_U}(K')
          =\det Q_U/\det G
          \ge \frac{(b/[8(k+1)])^{D+h}}{g^D}.
\]
If \(h>0\), covering this whole torus by balls of squared radius \(b\) takes at least
\[
   \frac{[\,b/(8(k+1)g)\,]^{D/2}}
        {\operatorname{vol}(B_2^h)\,[8(k+1)]^{h/2}}
\]
centers, by volume even when a ball overlaps its own translates. For \(h=0\) the preceding determinant inequality already requires \(b\le8(k+1)g\). Consequently an exhaustive residual-torus cover costs \(\exp(\Omega(D\log D))\) on the high-minimum families when \(k=\operatorname{polylog}D\).

There is also a bound on **prices attained by physical lattice words**. Use the terminal partition at \(T=\mu\), and define the residual price \(p'\) by (2) for \(S\to L\) in \(Q_U\). It is the image of the original \(p\) under orthogonal projection along \(U\) and reduction modulo \(K'\). Both price groups are finite because projection in a rational metric is rational. Let \(L_0=\ker p'\) and \(M=[L:L_0]=|p'(L)|\). Each \(x\in L_0\) has a unique integral \(Q_U\)-orthogonal lift \(s(x)\) perpendicular to \(K'\). These lifts form a rank-\(D\) integral sublattice of \(S\), and \(H[s(x)]\le G[x]\). On **every** rank-\(D\) integral sublattice of the internal graph, the Gram of each unit spanning tree has integer determinant at least one. Indeed the tree difference matrix maps an integral basis of the sublattice to an integer matrix of column rank \(D\), so Cauchy–Binet applies. Restrict the same fractional tree packing to this sublattice and apply logarithmic determinant concavity to get \(\det\operatorname{Gram}_H(s(L_0))\ge(a/2)^D\). Hence
\[
             |p(L)|\ \ge\ M\ \ge\
                    \left(\frac{\mu}{8(k+1)g}\right)^{D/2}.
\]
This lower bound survives the removal of the cheap directions. For \(h>0\), the exponent of the residual price group is at least \(M^{1/h}\), since all elements killed by an integer \(e\) in an \(h\)-torus form a group of order \(e^h\). Some of these labels may require words of large energy. The original finite group \(p(L)\) is computable from the projected basis columns by clearing denominators and taking Smith normal form. Enumerating it and running the affine optimization (2) once per label gives a deterministic \(|p(L)|\operatorname{poly}(\mathcal S)\) exact physical minimum. A center equal to the price of a shortest word gives value \(\mu\), and all other calls cost at least \(\mu\). [Related section determinant bound](ACQUIRING_ASYMMETRIC_METRIC_DIRECTIONS.md)

At a specified constant multiple of the first grade, actual prices still require many balls. Suppose \(\mu/g\ge\alpha D\), and put \(C_\alpha=\max(1,4/\alpha)\). In physical orthonormal coordinates a cube of side \(2\sqrt g\) has volume \(2^D\operatorname{covol}(L)\). Averaging over translations gives one containing at least \(2^D\) lattice points. Subtract one point from the others to get \(2^D-1\) distinct nonzero words through squared energy \(4Dg\le C_\alpha\mu\). Any one residual price ball of squared radius \(\mu\) accounts for at most \((N+1)^{O_\alpha(k+1)}\) such words. In fact, the band proof applies directly to \(S\to L\) with (3), \(b=C_\alpha\mu\) and \(c=\mu\). Therefore covering the attained prices through \(C_\alpha\mu\) requires at least \((2^D-1)/(N+1)^{O_\alpha(k+1)}\) balls. The same lower bound holds for the size of a largest subset of those prices with pairwise distances greater than \(\sqrt\mu\), since a maximal separated subset supplies a cover. A specially identified price can still contain a shortest word. Acquiring such a price at the exact first grade remains open.
