# Growing affine balls in a marked lattice with a hidden integral cube

Let \(n\ge2\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), and \(R=\mathbb Z[\zeta_{2n}]\). The input specifies a rank-\(r\) \(R\)-lattice \(L\) in an ordinary integral basis, its rational positive Gram \(G\), and the isometry \(J\) giving the action of \(\zeta_{2n}\). Put \(d=rn\), \(q(x)=x^{\mathsf T}Gx\), and \(g=(\det G)^{1/d}\). The center \(z\in L\otimes\mathbb Q\) and squared cap \(B\ge0\) are rational.

**Theorem.** Fix \(r\) and rational constants \(C\ge1\) and \(b>0\). Suppose there exists an injective ordinary integral map \(A:L\longrightarrow\mathbb Z^M\) and a real \(a>0\) such that
\[
  a\|Ax\|_2^2\le q(x)\quad (x\in L\otimes\mathbb R),\qquad g\le Ca.
\]
For \(B\le b\,g\lceil\log_2(2n)\rceil\), a bounded-error quantum algorithm lists all \(x\in L\) satisfying \(q(x-z)\le B\) in \(2^{O_{r,C,b}(\log^2(2n))}\operatorname{poly}(\beta)\) time, where \(\beta\) is the written input length. The data supplied to the algorithm are \(L,J,G,z,B\). The hidden map can have arbitrarily many rows and any relation to \(J\). This includes a lattice realized as an integral section of a higher dimensional cube. The guarantee includes empty balls and boundary ties. A homogeneous call gives the complete first shell whenever its least positive grade lies in the specified range.

The logarithmic normalized squared radius is the largest order compatible with a uniform explicit list at this clock, since on the standard unary cube any \(B/\log n\to\infty\) already gives at least \(\binom{n}{j}=2^{\omega(\log^2 n)}\) outputs for \(j=\min(\lfloor B\rfloor,\lfloor\sqrt n\rfloor)\). This argument prices complete lists and gives no ceiling for finding one shortest word. [Earlier binomial output bound](A_UNIFORM_GROWING_AFFINE_IDEAL_RADIUS_IN_QUASIPOLYNOMIAL_TIME.md)

## Acquiring the dual rows

Use the ordinary integral dual \(L^\vee=\operatorname{Hom}_{\mathbb Z}(L,\mathbb Z)\), with Gram \(G^{-1}\) on columns of covectors. Either contragredient mark \(J^{-\mathsf T}\) or its inverse has the same rational field spans. Each rank-\(j\) sublattice of \(L\) has physical covolume at least \(a^{j/2}\) in its span. Indeed a basis maps under \(A\) to \(j\) independent integral columns. The sum of squared \(j\)-row minors is at least one, and the metric lower bound contributes \(a^j\) to the Gram determinant. This also gives \(g\ge a\).

Let \(s_1(L^\vee)\) denote the least squared canonical slope. The first term of the ordinary canonical filtration is preserved by the dual mark by uniqueness. Write the term as \(L^\vee\cap V\), of ordinary rank \(s\). Its rational span is a \(K\)-space, so \(s\ge n\). Put \(N=L\cap\operatorname{ann}(V)\), a saturated primal sublattice of rank \(d-s\). Projection of \(L\) to the physical orthogonal complement of \(N\) has covolume \(\operatorname{covol}(L)/\operatorname{covol}(N)\), by extending a basis of \(N\) to one of \(L\). The dual of the projected lattice identifies isometrically with \(L^\vee\cap V\). The rank-zero covolume is one. Thus
\[
 s_1(L^\vee)
 =\left(\frac{\operatorname{covol}(N)}{\operatorname{covol}(L)}\right)^{2/s}
 \ge a^{-1}(a/g)^{d/s}\ge 1/(a C^r).
\]
Select any \(d\) independent rows \(\ell_i\) of \(A\) for the proof. Each belongs to \(L^\vee\) and has dual squared norm at most \(1/a\), since \(a|\ell_i(x)|^2\le q(x)\) for every real \(x\). Compute a dyadic rational \(g_0\) with \(g/2<g_0\le g\), by comparing integer powers against the exact determinant. Use the squared dual radius
\[
 R_0=C/g_0,\qquad 1/a\le R_0\le 2C^{r+1}s_1(L^\vee).
\]
One fixed-multiple homogeneous ball call on the actual marked dual therefore supplies a finite bank containing every \(\ell_i\). The polynomial height bound for its rational input follows from determinant and inverse formulas. This call uses the [complete fixed-rank affine ball theorem](COMPLETE_AFFINE_BALLS_IN_EVERY_FIXED_CYCLOTOMIC_MODULE_RANK.md).

## A basis for each residual

For a real residual \(v\) assign the hidden row \(\ell_i\) the cost \(c_i=\sum_{j=0}^{n-1}|\ell_i(J^jv)|^2\). The lower metric inequality and marked isometry give
\[
 \sum_{i=1}^d c_i\le\sum_{j=0}^{n-1}\|AJ^jv\|_2^2\le n q(v)/a.
\]
Order the hidden rows by increasing \(c_i\), and greedily retain rows independent over \(K\) in the rational dual under \(J^{\mathsf T}\). The span of the first \(h\) retained rows has ordinary dimension \(nh\). As the hidden rows are independent over \(\mathbb Q\), the \((h+1)\)-st retained row occurs by position \(nh+1\). Its cost is at most the average cost in sorted positions \(nh+1,\dots,nh+n\). Thus \(r\) retained rows have total cost at most \(q(v)/a\). The choice may depend on \(v\), and the bank from the previous section contains every possible choice.

Enumerate all \(r\)-tuples from the bank. For a tuple \((u_i)\) form the \(d\)-row integral matrix \(P\) with rows \(u_i^{\mathsf T}J^j\) for \(0\le j<n\), and keep it when its ordinary rank is \(d\). This is exactly the \(K\)-independence test. For each retained matrix enumerate integer scores \(y\) in the ordinary Euclidean ball about \(Pz\) of squared radius \(H=R_0B\). Round each coordinate of \(Pz\) to a nearest integer, giving \(c\). For \(y_i\ne c_i\), one has \(|y_i-c_i|\le 2|y_i-(Pz)_i|\). Integrality gives \(\|y-c\|_1\le\|y-c\|_2^2\le4H\). Enumerating sums of at most \(\lfloor4H\rfloor\) signed unit steps, including the empty sum, suffices. Keep \(P^{-1}y\) only on exact original membership and grade tests and deduplicate. For every through-cap \(x\), the preceding greedy argument at \(v=x-z\) supplies a retained \(P\) with \(\|Px-Pz\|_2^2\le B/a\le H\). This proves completeness even for large centers and for several physical minima at a shared grade.

Here \(H\le2Cb\lceil\log_2(2n)\rceil\). The score sweep has at most \((2d+1)^{\lfloor4H\rfloor}\) trials per tuple. All source inversions, powers \(J^j\), integral scores and comparisons have polynomial binary height in \(\beta\). For example the coordinate sizes of radius-\(R_0\) dual vectors are bounded by the largest eigenvalue of \(G\) and \(R_0\), both of polynomial log size. The fixed-\(r\) tuple count raises the size of the quasipolynomial bank to a fixed power. Only the dual call affects confidence. Repeating it independently and taking the union of exactly filtered outputs gives success \(1-\eta\) at cost \(O(\log(2/\eta))\) times the stated clock. A rational cap may also be chosen directly from \(g_0\). To cover an algebraic cutoff \(b\,g\lceil\log_2(2n)\rceil\), use \(2b\,g_0\lceil\log_2(2n)\rceil\) as the rational working cap and compare \(d\)-th powers in the final tests.

There is an optional certificate on the finite acquired bank. For every real \(X\succeq0\) with \(\operatorname{tr}(GX)=1\), replace each squared reading in the greedy proof by the trace of its quadratic form against \(X\). The same proof gives an invertible tuple \(P\) with \(\operatorname{tr}(P^{\mathsf T}P X)\le 1/a\). On the compact convex sets of these covariances and distributions on tuples, finite-dimensional minimax gives a probability mixture of \(P^{\mathsf T}P\) dominated by \(G/a\). Dividing each dual row by its integral content preserves invertibility and lowers its quadratic form. The [finite-menu certificate](COMPATIBLE_BLOCK_SHAPES_AND_COMPLETE_AFFINE_LABEL_READOUT.md) at block dimension one can then verify a rational price at any fixed positive slack above \(R_0\). A verified price gives an unconditional ball readout with that larger score radius on the observed bank. The coverage proof above uses the envelope promise directly.

In particular, a square hidden integral chart of index \(I\) with \(I^{2/d}\le C_0\) and \(a\|Ax\|^2\le q(x)\le\kappa a\|Ax\|^2\) satisfies the theorem with \(C=\kappa C_0\), by taking determinants. In this case one can also see \(s_1(L^\vee)\ge1/(\kappa a C_0^r)\) directly. In the hidden coordinates, \((AL)^*\) contains \(\mathbb Z^d\) with index \(I\). Its rank-\(s\) canonical first term intersects \(\mathbb Z^d\) in index at most \(I\), and this intersection has Euclidean covolume at least one. The lower bound on the dual metric is \(1/(\kappa a)\) times the Euclidean metric, which gives the claimed slope estimate.

## An unbounded normalized minimum

For each sufficiently large \(n\) choose a prime \(p\equiv1\bmod 2n\) with \(p\le n^L\) for a fixed effective \(L\), and an order-\(2n\) element \(\xi\) modulo \(p\). Both can be found by a polynomial numerical scan. The required bound on the least prime follows from [Xylouris, *On Linnik's constant*](https://arxiv.org/abs/0906.2749).

Put \(k=\lceil\log_2 n\rceil\). Choose \(w\) distinct sites from \(\xi^{1+2j}\), \(0\le j<n\), containing \(k\) consecutive sites in this order, with \(k\le w\le c k\) for a fixed \(c\). Let \(D\subset R\) be the ideal defined by vanishing at all chosen sites modulo \(p\). Evaluation at the distinct roots is onto \(\mathbb F_p^w\), so \([R:D]=p^w\). A word with a nonzero reduction having \(h\le k\) nonzero coefficient positions \(i_1,\dots,i_h\) cannot vanish on the window. On its first \(h\) sites the evaluation matrix is a Vandermonde on the distinct \(\xi^{2i_j}\), times nonzero column factors. A nonzero word reducing to zero costs at least \(p^2\) in coefficient squared norm. Therefore the minimum in \(D\) is at least \(k+1\).

Conversely, put \(t=\lceil(L+3)w\rceil\). For large enough \(n\), \(\binom nt\ge(n/t)^t>p^w\), since \(t=O(\log n)\) and \(p\le n^L\). Two distinct weight-\(t\) binary vectors have the same evaluations at all selected sites. Their difference is a nonzero element of \(D\) of squared norm at most \(2t\). In particular the normalized squared minimum in the coefficient metric is \(\Theta(\log n)\), since \(g(D)=p^{2w/n}=1+o(1)\). This argument uses one standard [Vandermonde sparsity test](../../VANDERMONDE_SWITCH_SHELLS.md). The other \(w-k\) sites can be arbitrary.

For any fixed rank take \(D^{\oplus r}\) inside the ordinary cube of dimension \(rn\). Its index is \(p^{wr}\). Every marked Gram between the coefficient Gram and a fixed multiple preserves the order of the minimum and determinant scale. For an explicit dense choice in the ambient cube write \(S\) for the signed coefficient shift, \(\mathbf 1\) for the \(r\)-vector of ones, and fix rational \(\delta>0\). Use
\[
 (1+\delta)I_d+
 \frac{\delta}{rn}\,\mathbf 1\mathbf 1^{\mathsf T}\otimes
 \sum_{j=1}^{n/2-1}(S^j+S^{-j}).
\]
The second summand has ordinary operator norm at most \(\delta(n-2)/n\), and the full Gram commutes with \(I_r\otimes S\). It lies between \(I_d\) and \((1+2\delta)I_d\), with nonzero entries across distinct tracks and through \(n-2\) offsets when those tracks are present. Restrict this Gram to the ideal module and take any ordinary integral change of its input basis, transporting metric and mark together. The algorithm still lists the whole affine ball at logarithmic normalized cap and the whole homogeneous first shell for a sufficiently large fixed \(b\). It uses no split-prime search on the given instance. The cube hypothesis alone makes no promise on which cap contains a nonzero word.

The same coefficient chart also gives examples with unbounded upper distortion. Write \(v=1+\zeta+\cdots+\zeta^{n-1}=2/(1-\zeta)\), where \(\zeta=\zeta_{2n}\). On \(D\) put \(q_*(y)=q_0(y)+q_0(vy)\), where \(q_0\) is the coefficient sum of squares. This integral, marked form dominates \(q_0\), and its largest eigenvalue relative to \(q_0\) grows as \(\Theta(n^2)\). At every embedding \(\sigma\), its multiplier is at most \(8/|1-\sigma\zeta|^2\). Since \(|N_{K/\mathbb Q}(1-\zeta)|=2\), the squared determinant scale on \(D\) is at most \(8p^{2w/n}\). For a sparse collision \(x\) above, \((1-\zeta)x\in D\) is nonzero and costs at most \(8q_0(x)\), using \(\|1-S\|_{\rm op}\le2\) and \(v(1-\zeta)=2\). The normalized minimum remains \(\Theta(\log n)\); the one-sided theorem applies with a fixed \(C\) to the direct sum of any fixed number of these tracks. This comparison describes the specified coefficient chart.
