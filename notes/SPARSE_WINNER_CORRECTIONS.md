# Preserving one shortest orbit with sparse corrections

An integral marked lattice has a positive rational Gram form \(G\) and an integral isometry \(J\) giving the action of \(\mathbb Z[\zeta_{2n}]\). Write \(\mu=\min_{x\ne0}G[x]\). To recover a shortest vector it suffices that one queried form puts some original minimizer strictly below every original nonminimizer. Its ordering of the nonminimizers is immaterial. This observation gives a reduction to the bounded-numerical-minimum oracle under a promise on a single face of the near-profile polytope. The promise depends on the chosen measurements. A rank-one example below makes that dependence quantitative.

## A complete menu on each small set of coordinates

Use the integer measurements \(u(x)\in\mathbb Z^p\) of the [near-profile reduction](NEAR_PROFILE_UNIMODULAR_REDUCTION.md). In integer dimension \(d=nr\), that construction gives \(p=d(d+1)/2\), an incumbent \(\mu\le B\le F^2\mu\) with \(F=(d+7)^2\), and
\[
 |u_i(x)|\le W G[x]/\mu,\qquad W=n(Fd)^2.
\]
The construction uses an approximate primal incumbent and a short independent dual frame. The real linear span of its measurements contains \(G\), with computable rational coefficients. Each measurement is an invariant quadratic form whose double has integral bilinear Gram. The result below holds for any dictionary with these properties and the displayed growth bound. Set \(0<\eta\le1\), \(U=\lceil2W\rceil\), and \(\mathcal C=\{u(x):0<G[x]\le(1+\eta)\mu\}\). In the cluster \(\|u\|_\infty\le U\). An exact original energy is a function of \(u\), so we can speak of winning profiles.

Fix \(0\le k\le p\). The following deliberately generous integer bounds depend only on the preparation:
\[
\begin{split}
 K&=(1+k(1+2kU))^k,\quad C_* =1+(pU+1)kK,\\
 D_*&=(1+(k+1)(2U+1))^{k+1},\\
 C&=\left\lceil 8F^2W(p+kC_*)/\eta\right\rceil .
\end{split}
\]
One may increase \(C\). Round each coefficient of \(CG/B\) in the dictionary to a nearest integer, obtaining \(H\); call the residual \(b\), with \(\|b\|_\infty\le1/2\). Both \(H\) and the promise below refer to this scale and this representation.

**Theorem.** Suppose there exist a winning profile \(u_*\), a set \(I\) of at most \(k\) measurements and a real vector \(c\) on \(I\) such that
\[
 (H+c)\cdot(u-u_*)>0
 \quad\text{for every nonwinning }u\in\mathcal C.
\]
Coefficients outside \(I\) are zero in \(c\). Neither a bound on the entries of \(c\) nor a lower bound on the strict differences is part of the promise. Exact search for one original shortest vector reduces to at most
\[
 D_*\big(1+p(2D_*C_*+1)\big)^k
\]
exact searches on the same marked module, each with an integral bilinear Gram and numerical minimum at most \(3D_*C\). In particular the reduction has quasipolynomial cost for fixed ring rank, \(k=\log^{O(1)}(2d)\) and \(\log(1/\eta)=\log^{O(1)}(2d)\), apart from the cost of the bounded-minimum oracle. The dual/primal frame preparation uses the zero-error quantum approximation algorithm of the near-profile reduction. Given the frame and incumbent, the remaining reduction is classical and deterministic; its exact arithmetic per query is polynomial in input and query bit lengths.

**Proof.** Fix a successful \(u_*,I\). For each nonwinning \(u\) let \(m_i=(u-u_*)_I\) and \(z_i=H\cdot(u-u_*)\), integers indexed by those profiles. Then
\[
 \|m_i\|_\infty\le2U,\qquad
 z_i=\frac C B\bigl(G[x_i]-\mu\bigr)-b\cdot(u-u_*)\ \ge -pU.
\]
The upper bound on \(z_i\) can be arbitrarily large. The proof uses only the displayed lower bound. If there are no losing profiles, the rounded query already works. Discard dependent columns of the matrix \(M\) of rows \(m_i\), retaining \(\ell\le k\) independent columns spanning its column space. This preserves the set of attainable comparison vectors \(Mc\).

First maximize \(e\) subject to \(Mc+z\ge e\mathbf1\), \(0\le e\le1\). Finiteness and strict feasibility give positive optimum. The feasible polyhedron is pointed: a line has zero \(e\)-direction and its \(c\)-direction is in \(\ker M=0\). A finite attained optimum therefore occurs at a vertex. Each vertex has common denominator at most \(D_*\) by Cramer's rule and the determinant bound for \((\ell+1)\)-row integer matrices with entries of magnitude at most \(2U+1\). Thus \(e=1/D_*\) is feasible. This argument also covers \(\ell=0\).

At this fixed \(e\) minimize \(\|c\|_\infty\) subject to \(Mc\ge e\mathbf1-z\). Its linear-programming dual is
\[
 \max_{\lambda\ge0,\,\|M^{\mathsf T}\lambda\|_1\le1}
             (e\mathbf1-z)^{\mathsf T}\lambda .
\]
The primal is feasible and bounded below. The dual contains zero and is pointed, so an optimum occurs at a vertex even if the feasible set has rays. Such a vertex has at most \(\ell\) positive entries: otherwise a nonzero kernel perturbation on its positive support leaves \(M^{\mathsf T}\lambda\) unchanged in both directions. If the support has \(j>0\) entries, \(j\) independent active inequalities from
\(\langle s,M^{\mathsf T}\lambda\rangle\le1\), \(s\in\{-1,1\}^{\ell}\), must determine these entries. Each coefficient has magnitude at most \(2kU\), each right side is one, and a nonzero integer determinant has magnitude at least one. Cramer's rule gives \(\lambda_i\le K\). The zero vertex needs no estimate. Since \(e-z_i\le1+pU\) and every multiplier is nonnegative, strong duality gives a feasible \(c\) with \(\|c\|_\infty\le kK(1+pU)< C_*\). Large *negative* right sides cannot enlarge this bound.

Finally maximize \(e\) again, imposing \(\|c\|_\infty\le C_*\) as well. The optimum is still positive. At an optimal vertex, all coefficients have a common denominator \(q\le D_*\), by the same determinant argument with unit rows for the box bounds. Thus it suffices to try all supports \(I\) of size at most \(k\), denominators \(q\le D_*\), and \(qc\in\mathbb Z^I\) with \(\|c\|_\infty\le C_*\). The inequalities were used only to prove completeness of this menu. The algorithm never constructs the unknown cluster or its comparison matrix.

On each query use the Gram of \(Q[x]=2q(H+c)\cdot u(x)\). For every lattice vector,
\[
 \left|\frac{Q[x]}{2q}-\frac C B G[x]\right|
 \le W(p/2+kC_*)G[x]/\mu \le \frac{\eta}{8}\frac C B G[x].
\]
It follows that \(Q\) is positive definite on real space by rational homogeneity and continuity. Its minimum is at most \(3qC\) by testing an original shortest vector. Any \(Q\)-minimizer belongs to \(\mathcal C\), since \((1+\eta/8)/(1-\eta/8)<1+\eta\). On the successful query all possible oracle answers are original winners, including with adversarial tie breaking. Return the least original energy among the answers. \(\square\)

**What the promise measures.** A sufficient geometric test is that, on \(I\), the projection of a winning point lies outside the convex hull of the projections of all near nonwinners. Strict separation in the projected space, followed by multiplication by a large real number, gives the theorem's inequalities. The theorem additionally permits the rounded score \(H\) to handle some competitors. It requires no equality of original scores among winners. In the earlier sufficient criterion \(M_Ic=Mb\) one matched the whole residual comparison column, including distinctions between near nonwinners. The earlier affine-rank hypothesis is basis-independent and has an adaptive stopping certificate. The sparse winner promise is a sufficient hypothesis for selecting one correct answer across the menu; minimizing the reported original energy across that menu alone does not certify the hypothesis on an arbitrary input.

## An integral rank-one test, in three measurement systems

Set \(L=(1-X)\mathbb Z[X]/(X^n+1)=D_n\) in the power basis, for dyadic \(n\ge8\). This is the lattice of even-sum coefficient vectors, since evaluation at \(1\) modulo two has precisely that kernel. Write \(J\) for the signed shift, \(m=n/2-1\), \(c_j(x)=\langle x,J^jx\rangle\), \(q_0(x)=\|x\|^2\). Let \(a_1,\ldots,a_m\) be a permutation of \(1,\ldots,m\), and set
\[
     G[x]=M q_0(x)-2\sum_{j=1}^m a_jc_j(x),\qquad M=2^{n^2}.
\]
The input has polynomial bit size. Its cluster for \(\eta=1/4\) consists precisely of the \(2n(n-1)\) roots \(\pm e_i\pm e_j\), \(i<j\). Indeed, a nonzero nonroot has \(q_0\ge4\), so costs at least \(4(M-2\sum a_j)\); roots have costs in \([2M-2m,2M+2m]\). The lag vectors of the roots are exactly \(0,\pm e_1,\dots,\pm e_m\) in \(\mathbb Z^m\), where zero comes from coefficient positions separated by \(n/2\). The winning profile is \(+e_t\) at the unique \(a_t=m\), with \(2n\) winning vectors. The adjacent distinct energy is only two larger. Take the quadrant root of energy \(B=2M\) as incumbent. At any even quasipolynomial scale \(C\), for sufficiently large \(n\) all lag coefficients round to zero. This remains true after the polynomial-size change of readings in the next paragraph.

* **One lag selects the winner.** The cluster has affine dimension \(m\), and every residual fit in the lag coordinates must use all \(m\) columns: the pair of profiles \(+e_j,-e_j\) differs only at \(j\) and its original energy difference is nonzero. The one correction \(-c_t\) to the flat coarse query selects the winning profile. In fact the much smaller integral Gram \(5q_0-2c_t\) has precisely these \(2n\) shortest vectors at numerical minimum eight, since its value on any nonroot is at least \(3q_0\ge12\). All lags can be tried. This comparison is with the exact residual fit in these readings; the visible power-basis example also admits direct enumeration of roots.
* **An integral measurement change can force linear support.** Take \(t=1\) and use the readings \(w_1=\sum_j c_j\), \(w_i=w_1-c_i\) for \(2\le i\le m\), together with \(q_0\). This change is unimodular with polynomially bounded forward and inverse coefficients. In fact \(c_1=(2-m)w_1+\sum_{i=2}^m w_i\). The winning \(+e_1\) has every \(w_i=1\). The nonwinner \(+e_j\) for \(j\ge2\) has every \(w_i=1\) except \(w_j=0\). Thus every one of the \(m-1\) readings \(w_2,\ldots,w_m\) is indispensable for strict separation under a flat coarse query, whatever real coefficients are allowed. Their negative sum suffices. These are legitimate bounded invariant quadratic forms, obtainable by short sums of ordinary dual pair readings. This linear lower bound applies to the stated dictionary; it does not survive adding back the individual \(c_j\).
* **One entry can fail even in the full raw pair dictionary.** Choose \(t=2\), and independent integer readers \(v_i=4\mathbf1+e_i\). They are genuine dual readings of \(D_n\); their squared dual lengths in \(G\) are at most \((16n+9)/(M-2\sum a_j)\), within the preparation's polynomial bound. For a root with lag profile \(\pm e_h\), entries of the measured orbit matrix are \(2v_i^{\mathsf T}v_j\pm v_i^{\mathsf T}(J^h+J^{-h})v_j\). Write the latter summand without its sign as \(f_{ij}(h)\). Its leading term is \(32(n-2h)\), its two cross terms have combined magnitude at most 16, and its remaining entry has magnitude at most one. Consequently \(f_{ij}(1)>|f_{ij}(2)|\) for \(n\ge8\). The opposite lag-one profiles strictly straddle the winner in every raw coordinate. A flat coarse query therefore cannot select the winner by modifying a single raw entry, even if its coefficient is arbitrary. A flat query really occurs here: round at \(C\) a multiple of \(2n(1+4n)^2\), so the \(q_0\) part is exactly integral in the specified raw measurements since \(V=I+4\mathbf1\mathbf1^{\mathsf T}\); the remaining part rounds to zero at any such quasipolynomial scale for large \(n\).

The [standard-Python replay](../code/experiments/sparse_winner_corrections.py) enumerates every root and uses the displayed nonroot bound to certify the complete cluster. At \(n=32\) it finds 1,984 near vectors, 31 profiles and 64 winning vectors. Exact residual fitting takes 15 lag coordinates, the first correction takes one, the transformed dictionary requires 14, and all 528 entries of the full raw-pair frame straddle the lag-two winner.

The example rules out a basis-independent polylogarithmic support bound for general bounded integral dictionaries, and a one-entry theorem for every raw frame. Whether every rank-one input admits a quasipolynomially constructible frame or another comparably enumerable family of corrections selecting a winner at bounded numerical minimum remains open. Frank–Tardos [marked compression](MARKED_SVP_HEIGHT_COMPRESSION.md) bounds the written size of a form preserving every comparison; it supplies no such bound on its numerical first minimum.
