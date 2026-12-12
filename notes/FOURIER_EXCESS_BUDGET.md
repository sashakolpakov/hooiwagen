# Exact successive minima with large and small Fourier eigenvalues

Let \(R=\mathbb Z[\zeta_{2n}]\) with dyadic \(n\), let \(pR^r\subset I\subset R^r\), and write \(N=rn\). The positive rational physical Gram has Hermitian operator \(H\) in the native coefficient frame. Write \(\lambda_1,\ldots,\lambda_N\) for its eigenvalues with ordinary real multiplicity. For a scale \(a>0\) and fixed \(K\ge1\), put

\[
 E_+=\sum_i\log^+\frac{\lambda_i}{Ka},\qquad
 E_-=\sum_i\log^+\frac{a}{\lambda_i},\qquad \log^+ t=\max(0,\log t).
\]

**Theorem.** Suppose \(p,r,K,C\) are fixed and some \(a\) satisfies \(E_++E_-\le C\log^2(2n)\). A supplied native chart gives a deterministic classical \(N^{O(\log N)}\operatorname{poly}(\beta)\) algorithm for the entire shortest shell and independent witnesses attaining all successive minima, where \(\beta\) is the written input length. If \(E_++E_-=O(\log(2n))\), its cost is polynomial. For \(p=2\) and \(K<(9+\sqrt{17})/8\) with fixed slack, the same outputs take zero-error expected quantum \(N^{O(\log N)}\operatorname{poly}(\beta)\) time from the physical Gram and the integral native marking alone. The algorithm can omit \(a\), both sums, all exceptional directions and the code dimension. The logarithmic bound extends the [one-sided product criterion](FEW_EXCEPTIONAL_FOURIER_MODES.md) to spectra with small eigenvalues as well.

## Counting the actual enumeration nodes

The following estimate applies to any positive rational \(N\)-by-\(N\) matrix \(H\) in an integer coordinate frame. Fix an arbitrary coordinate order, a rational center \(z\), and a rational squared cap \(T>0\). Exact coordinate-order ellipsoid enumeration of \((x-z)^t H(x-z)\le T\) visits at most

\[
 (N+1)\exp\!\left[\left(\tfrac12+\frac{\log 6}{\log 2}\right)E_-\right]
 (2N+1)^{\lfloor12T/a\rfloor}                                      \tag{1}
\]

feasible partial assignments, including the root and all leaves. The count applies before any lattice-membership filter. The underlying enumeration is the classical [Fincke–Pohst algorithm](https://doi.org/10.1090/S0025-5718-1985-0777278-8).

For a projection \(P\) onto \(j\) assigned coordinates, the partial assignments admitting a real completion form the ellipsoid with center \(Pz\) and Gram \(S=(PH^{-1}P^t)^{-1}\). This follows by minimizing the original quadratic form over the remaining real coordinates. The decreasing eigenvalues of the principal submatrix \(PH^{-1}P^t\) are bounded termwise by those of \(H^{-1}\). Therefore, writing \(s_i\) for the eigenvalues of \(S\), we have \(\sum_i\log^+(a/s_i)\le E_-\). [Cauchy interlacing, Theorem 2.2](https://tropp.caltech.edu/notes/Tro22-Matrix-Analysis-LN.pdf#page=231)

Split the prefix ellipsoid at \(s_i=a/2\). In units of \(\sqrt{T/a}\), its projection onto the \(d\) smaller eigendirections lies in an ellipsoid \(\mathcal A\) with axes \(b_i=\sqrt{a/s_i}>\sqrt2\). Here \(d\le E_-/\log2\) and \(\prod b_i\le e^{E_-/2}\). A maximal unit-separated subset covers \(\mathcal A\) by unit balls. Its disjoint half-balls lie in \(\mathcal A+\tfrac12 B_d\subseteq2\operatorname{diag}(b_i+\tfrac12)B_d\), by the triangle inequality after diagonal rescaling. Comparing volumes gives at most \(4^d\prod_i(b_i+\tfrac12)\le6^d\prod_i b_i\) centers. For \(d=0\) use one center. The complementary projection has radius at most \(\sqrt2\) in these units. Orthogonality thus covers the entire prefix ellipsoid by this many translated balls of squared radius \(3T/a\).

In any nonempty translated ball of squared radius \(R^2\), fix one integer point. Every other integer point differs by an integer vector \(v\) with \(\|v\|_1\le\|v\|_2^2\le4R^2\). Signed coordinate units and blanks encode these differences in \(\lfloor4R^2\rfloor\) positions, giving at most \((2N+1)^{\lfloor4R^2\rfloor}\) points. Summing over all prefix depths proves (1). The covers enter only the count. Rational triangular completion gives the exact interval of feasible children at each node. Its arithmetic and the coordinate bit lengths are polynomial in the written Gram, center, and cap, by determinant bounds on the triangular denominators and on \(\|H^{-1}\|\).

## Obtaining the cap and the chart

The [weighted subset-sum argument](FEW_EXCEPTIONAL_FOURIER_MODES.md) uses only the upper excess. Indeed \(H/a\preceq 2KI+(H/a-2KI)_+\), irrespective of the smallest eigenvalues. As soon as \(\log\binom nk>c_K E_+\) for a fixed constant \(c_K\), a difference of two \(k\)-site indicators on each native lane gives a nonzero vector in \(I\) of squared cost at most \(a p^2(4K+1)k\) after multiplication by \(p\). Its \(n\) rotations span the lane. Thus one can use \(k=O(1+\log n)\), or \(k=O(1)\) under a logarithmic upper-excess budget. For the finitely many smaller degrees the condition bounds every eigenvalue above by \(Ka\exp(E_+)\), and the doubled or \(p\)-fold axes give a cap with a fixed constant.

Let \(g=(\det G)^{1/N}\) in the supplied integral lattice basis. The index factor between \(1\) and \(p^2\) and the two excess sums give

\[
 a e^{-E_-/N}\le g\le p^2 K a e^{E_+/N}.
\]

Start at a rational power of two within a factor of two of \(g\), and double the physical cap until the integral lattice words in the enumerated ball span rank \(N\). The last cap has \(T/a=O(1+k)\), since \(E_\pm/N\) is bounded under the promise. Apply (1) in the actual coefficient frame and filter for \(I\). At termination the entire shortest shell and all successive minima are determined by the complete physical ball. This supplies the claimed known-chart costs.

For the hidden binary chart, use the [coupled-graph filtration criterion](SCALAR_GRAPH_CODE_SVP.md). Clip every eigenvalue to \([a,Ka]\). The bulk threshold on \(K\) supplies fixed \(0<\rho<1\), a relative scale mesh with one good scale \(s\), and a uniform bound \(m_0\) on \(f(\lambda/s)\) for the clipped spectrum, where \(f(t)=t+t^{-1}-2\rho\) and \(2m_0<\sqrt{1-\rho^2}\) with fixed slack. With \(t=e^u\), the absolute logarithmic derivative is \(|\sinh u|/(\cosh u-\rho)\le1/\sqrt{1-\rho^2}\). At each embedding apply this bound to the largest original value of \(f\), then sum the log displacements over all ordinary eigenvalues. Undoing both clips bounds the geometric mean of the embeddingwise maxima by

\[
 m_0\exp\!\left(\frac{E_++E_-}{n\sqrt{1-\rho^2}}\right).
\]

The quotient by \(n\) averages over all complex embeddings, including conjugate pairs. Consequently the graph separation holds for all sufficiently large \(n\). The determinant bound places the desired \(s\) within fixed factors of \(g\). At the finitely many smaller degrees, the promise bounds the physical condition number and index, so exact enumeration in a reduced lattice basis takes polynomial bit time at fixed dimension.

On each coefficient-Gram candidate, use the marked [binary hull-root algorithm](BINARY_HULL_FRAME_RECOVERY.md) and verify a frame \(F\) with \(F^tG_0F=I\) and \(2F\mathbb Z^N\subseteq I\subseteq F\mathbb Z^N\) in the written space. On the genuine coefficient Gram every passing frame has the original physical eigenvalues. The existential cap obtained in the native lanes remains a cap in any frame. On every verified frame the complete coordinate enumeration and original membership test give the true physical ball. To handle expensive false candidates, time-cap the graph and frame trials and the enumeration at the proven quasipolynomial budget, with all scale and candidate trials served in each round. Retain an output only when exhaustive pricing finishes and its words have full rank. A round on the genuine candidate succeeds with fixed positive probability by the filtration and root-list algorithms. Independent retries give zero output error and expected quasipolynomial time.

As a simple separation, start with the explicit totally positive peak in the [one-place construction](ONE_HOT_FOURIER_PLACE.md) and use \(H=(1+w)^{-1}I\) in rank one. Taking its exponent \(n^2\lceil\log_2 n\rceil\) makes \(w\ge n\) at the chosen pair and \(w\le1/n\) elsewhere. Also \(t_0\le(1-4/n^2)^{-1}\), so \(w\le n^{O(1)}\) there. With \(a=K=1\), \(E_+=0\) and \(E_-=O(\log n)\). In the one-sided criterion every admissible reference scale is at most \(1/(1+n)\), forcing upper excess \(\Omega(n\log n)\) for any fixed bulk width. In the acoustic example with height \(2^n\), the two low modes after taking differences have \(E_-=\Theta(n)\) at the bulk scale. Exponentially many coordinate prefixes can then have a real completion. [Critical-band lower bound](CRITICAL_BAND_BLOCK_PRICE.md)

## Exact degree-eight checks

Both fixtures use the known rank-two binary lattice \(y\equiv(1+S+S^2)x\pmod2\), where \(S\) is the degree-eight signed shift. Set \(w=(I+S+S^t)^{16}/2^{18}\), \(A=[I\ \ I+S]\), and \(H=I+A^t w A\). For the second metric multiply both lanes of \(H\) by \((I+4w(S^7))^{-1}\), where \(w(S^7)\) substitutes \(S^7\) for \(S\). All spectral intervals below were checked by exact rational inertia. Each reported ball was independently enumerated in an integral lattice basis using its physical Gram. [PARI/GP replay](../code/experiments/few_exceptional_fourier_modes.gp)

| Metric | Ordinary spectrum | Verified physical ball | Successive ranks |
|---|---|---|---|
| \(H\) | 14 in \([1,6/5]\), 2 in \((340,350)\) | 81 words through 9, with 16 shortest | Rank 8 at \(223163/32768\), rank 16 at \(2134693/262144\) |
| Rescaled \(H\) | 4 in \((1/300,1/250)\), 10 in \((4/5,6/5)\), 2 in \((340,350)\) | 65 words through 2, with 16 shortest | Rank 8 at \(28176114096209467089/D\), rank 16 at \(32935742961771088652/D\), where \(D=17003390616907571873\) |

For the first metric every embedding has a unit eigenvalue. At every scale \(s\) the arithmetic graph parameter is at least \(\max(s,2\lambda_{\max}/(8s))\), so \(\tau^2>85\), above the binary arithmetic threshold \(17/4\). In the second metric every shortest word has squared coefficient norm 118. Unreduced coordinate-order enumeration through physical cost 2 visits 1,181,921 feasible prefixes and 16,929 full ambient words before the binary membership test retains 65. The finite programs price known charts. Hidden-chart acquisition uses the filtration and binary-frame theorems above.

```sh
gp -q -f -s 256M experiments/few_exceptional_fourier_modes.gp
```
