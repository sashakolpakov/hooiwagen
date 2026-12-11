# How much radius can integral linear readings certify?

Let \(M\) be a Euclidean lattice of ordinary dimension \(D\). Write \(g(M)=\operatorname{covol}(M)^{2/D}\), \(\mu(M)\) for its squared minimum, and \(M^\#\) for its Euclidean dual. We analyze methods which write its energy as a positive sum of lower-dimensional energies and fund the reconstruction of a word from the resulting lists. Integrality refers to the actual source and target lattices, so the targets and their metrics may differ.

## The determinant cost of recovering from any \(k\) readings

Let \(M\) have rank \(k\) over a standard dyadic cyclotomic field \(E\) of degree \(d\), so \(D=kd\), with an invariant Hermitian metric. Suppose \(l_i\) are \(E\)-linear readings mapping \(M\) into fractional ideals \(I_i\) in \(E\). Give the targets metrics \(q_i\) from totally positive Hermitian weights and put \(g_i=g(I_i,q_i)\). Assume \(q_M(x)=\sum_i w_i q_i(l_i x)\) for positive \(w_i\), and that every \(k\)-tuple of rows has full field rank. For \(|S|=k\) write \(j_S=[\bigoplus_{i\in S} I_i:l_S(M)]\). Then
\[
          g(M)^k\ \ge\
          \sum_{|S|=k} j_S^{2/d}\prod_{i\in S} w_i g_i .             \tag{1}
\]

In an \(E\)-basis of the source, take the determinant of the Hermitian Gram at each embedding. Weighted Cauchy–Binet expresses it as the sum over \(S\) of the squared absolute determinant of the row minor times the product of the corresponding target weights, including the \(w_i\). The geometric mean over embeddings of this sum is at least the sum of the individual geometric means, by Hölder. The common coefficient covolume factor is the same for all \(S\). Its product with the geometric mean of each unweighted summand is exactly \(j_S^{2/d}\prod_{i\in S}g_i\), since the parent lattice with the pullback metric for these \(k\) rows is isometric to its image of index \(j_S\) in their orthogonal sum. This proves the normalization for fractional presentations without a free integral basis.

For caps \(B_i>0\) and parent cap \(B>0\), a sufficient budget for \(k\) affordable readings at every point is that deletion of any \(k-1\) rows leaves \(\sum w_iB_i\ge B\). Under this condition put \(x_i=w_iB_i/B\). The sum of all ordered products of \(k\) distinct \(x_i\)'s is at least one, because at each successive sum the remaining mass is at least one. Applying (1), with every \(j_S\ge1\), gives
\[
              \frac{B}{g(M)}
                  \le (k!)^{1/k}\max_i\frac{B_i}{g_i}.               \tag{2}
\]
This addresses the specified cap budget. Other proofs that enough readings are affordable require their own analysis.

When each unary child is again restricted to a smaller field, take a maximizing child in (2) at each level. For arities \(k_j\ge2\) one has \((k_j!)^{1/k_j}\le k_j/\sqrt2\), by direct calculation at two and AM–GM at larger integers. If the terminal normalized cap is at most \(C d_{\rm leaf}\), and \(\prod k_j=D/d_{\rm leaf}\), then
\[
                       B/g(M)\le CD\,2^{-\mathrm{depth}/2}.           \tag{3}
\]
A cap at a constant fraction of \(Dg(M)\) therefore needs a bounded-depth maximizing path under these hypotheses. This permits high arity, larger terminal caps, and different proofs of coverage. The two-child sufficient tests for twisted ideal towers give examples where exact list reconstruction is possible. [Twisted towers from a marked Gram](RECOGNIZING_TWISTED_TOWERS_FROM_A_MARKED_GRAM.md) · [Small-index tower lists](ALL_DEPTH_SMALL_INDEX_TOWER_LISTS.md)

## A dual constraint at arbitrary arity

There is an independent estimate requiring only Euclidean lattices. Let \(P_i:M_{\mathbb R}\longrightarrow(L_i)_{\mathbb R}\) be real surjections with \(P_i(M)\subset L_i\), where \(d_i=\operatorname{rank} L_i>0\). Assume \(q_M=\sum_i w_i(q_i\circ P_i)\) with positive weights and \(B\le\sum_i w_iB_i\). Such a cap inequality is already implied by the deletion budget above. For a complete recursive tree these hypotheses pass to the composite surjections and the products of their positive weights. Then
\[
     \boxed{\displaystyle \frac{B\,\mu(M^\#)}{D}
         \ \le\ \max_i \frac{\gamma_{d_i}}{d_i}\frac{B_i}{g(L_i)} ,}  \tag{4}
\]
where \(\gamma_d\) denotes the ordinary Hermite constant.

Indeed the adjoint \(P_i^*\) injects \(L_i^\#\) as a lattice of dimension \(d_i\) inside \(M^\#\). Its minimum is at least \(\mu(M^\#)\), so its squared determinant scale is at least \(\mu(M^\#)/\gamma_{d_i}\). Dividing this scale by \(g(L_i^\#)=1/g(L_i)\) gives \(\det(P_iP_i^*)^{1/d_i}\) in orthonormal coordinates. The arithmetic and geometric mean inequality on its singular squares yields
\[
          \|P_i\|_{\rm HS}^2
             \ge d_i\,\mu(M^\#)g(L_i)/\gamma_{d_i}.
\]
Taking the trace of the energy identity gives \(\sum_i w_i\|P_i\|_{\rm HS}^2=D\). The cap inequality now gives (4). It remains valid under the weaker quadratic inequality \(\sum_i w_i(q_i\circ P_i)\le q_M\).

For example, suppose \(M\) is integral self-dual with \(\mu(M)\ge cD\), and \(B\ge\mu(M)\). At least one normalized leaf cap is \(\ge c^2 D\) because \(\gamma_d\le d\). If each leaf is funded only through \(C d_i g(L_i)\), some leaf has \(d_i\ge c^2D/C\). This applies even to different fields or to ordinary additive coordinates and depends on the written metric through its dual minimum. A small-dimensional leaf through a much larger normalized cap can still be affordable by direct enumeration; (4) concerns coverage and scale, and does not by itself price combining the leaf lists. [Unitary ideals with linear minimum](../../IDEAL_CLASS_MINIMUM.md) · [Earlier projected-ball and dual-spacing calculation](PARITY_CVP_FOR_AFFORDABLE_AFFINE_HULLS.md)

A rational normal curve of physical reading rows admits a polynomial-time joint decoder from priced unary lists with sufficient agreement. At a linear minimum, the separable energy-only certificate has a stronger obstruction for ordinary scalar readings and fixed CM fields. [Constructing the frames](AFFINE_QUADRATURE_FRAMES_FROM_A_HERMITIAN_GRAM.md) · [Recognizing and decoding the rows](RECOGNIZING_PHYSICAL_REED_SOLOMON_READINGS.md) · [Scalar scores at a linear minimum](SCALAR_REED_SOLOMON_SCORES_AT_A_LINEAR_MINIMUM.md)
