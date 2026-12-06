# Finding exceptional Fourier steps from the prime

On the native interval \(2^{n/4}\le p<2^{1+n/4}\), the degree tower can acquire the unknown step in the [Fourier shell selector](FOURIER_SHELL_SELECTION.md). Fix a length \(1\le l\le p\) and trial bound \(R\ge1\), both at most \(\exp((\log n)^{O(1)})\). If some progression and normalized weights at the true minimum satisfy \(Z_\mu\le R M_\mu\), there is an input-only bounded-error optimizer taking \(2^{O(n/\log n)}\) total time. Shorter filters can be padded with zeros. The existence of a successful filter remains an assumption.

## A useful difference gives a short dual point

Let \(F_e(t)=\sum_{x\in S_e}\exp(2\pi i\,t s(x)/p)\). If all \(l-1\) off-diagonal Fourier values on a progression of step \(g\) have magnitude at most \(A_e/(2l)\), its Gram matrix dominates \((A_e/2)I\). Every sum-one filter then has mass at least \(A_e/(2l)\). A step beating this threshold supplies some \(1\le j<l\) with \(|F_e(jg)|>A_e/(2l)\). For \(l=1\) the constant filter suffices.

For \(n/(\log n)^2\le e\le n/4+1\), let \(z_i(t)\in[-1/2,1/2]\) represent \(2t\omega^i/p\bmod 1\). For all sufficiently large \(n\) and an absolute \(c>0\),
\[
 \frac{|F_e(t)|}{A_e}\le\exp(-ce)+
 \exp\left(-\frac{2e}{9n}\sum_{i<n}z_i(t)^2\right).
\]
Indeed a word with fewer than \(e/9\) unit coordinates has support at most \(k=\lfloor e/3\rfloor\), since each larger magnitude contributes at least four. Choose \(k\) covering positions. On these the count is at most \(\exp(e/6)(1+\sqrt{6\pi})^k\), using the Gaussian weight \(\exp(-a^2/6)\) on each digit and bounding its sum by one plus its integral. Signed unit words give \(A_e\ge(2n/e)^e\). With \(\binom nk\le(3\exp(1)n/e)^{e/3}\) the bad fraction is at most
\[
 \left[\frac{3\exp(3/2)(1+\sqrt{6\pi})}{8}(e/n)^2\right]^{e/3}.
\]
For \(n\ge64\) the bracket is at most \(3/4\), so \(c=1/12\) suffices. For every remaining magnitude multiset, average over independent signs. Bound the nonunit factors in absolute value by one. The unit locations form a uniform subset, and the elementary symmetric mean of their absolute cosine factors is at most their arithmetic mean raised to the number of units. Each factor is at most \(1-2z_i(t)^2\). This proves the estimate. For \(e\ge12\log_2(4l)\) the first term is at most \(1/(4l)\). Thus the centered vector \(z(jg)\) has squared norm at most the polylogarithmic bound
\[
 K=\left\lceil\frac{9n}{2e}\lceil\log_2(4l)\rceil\right\rceil.
\]
Degrees below 64 can use direct exact search.

## Recovering the carrier from one block

Choose the smallest dyadic \(d\ge2n/\log_2 n\) and put \(\alpha=\omega^{n/d}\). The coordinates at indices \(i(n/d)\), \(0\le i<d\), of \(z(jg)\) lie in
\[
 \Lambda_d=\mathbb Z^d+\mathbb Z(1,\alpha,\ldots,\alpha^{d-1})/p
\]
using integer representatives. The determinant is \(1/p\). The lattice is invariant under the signed cyclic shift since \(\alpha^d=-1\bmod p\). Its canonical first Harder–Narasimhan subspace is shift-invariant. Irreducibility of \(X^d+1\) gives semistability. Every sublattice of \(p^{1/d}\Lambda_d\) therefore has covolume at least one. [Rank-one semistability](HN_LINE_EXPOSURE.md)

The reverse Minkowski theorem gives
\[
 |\Lambda_d\cap B(0,\sqrt K)|\le\tfrac32
 \exp\left(100\pi(\log d+2)^2p^{2/d}K\right).
\]
Each point in the ball contributes at least the reciprocal exponential to the Gaussian mass. The chosen \(d\) gives \(p^{2/d}\le2n^{1/4}\), so the logarithm of this count is \(o(n/\log n)\). [Regev and Stephens-Davidowitz, Theorem 1.2](https://annals.math.princeton.edu/2024/199-1/p01)

Compute all Voronoi-relevant vectors in dimension \(d\), clearing rational denominators. From zero visit all neighbors obtained by adding a relevant vector that keep the point in the closed ball, recording visited points. Every nonzero lattice point violates some facet inequality of the origin's Voronoi cell strictly. It has a strictly shorter neighbor, so reversing this descent reaches it inside the ball. The relevant list and its computation cost \(2^{O(d)}\operatorname{poly}(d,\log p)\). Multiplying by the point count still gives \(2^{O(n/\log n)}\) bit operations, including the exact norm and lookup operations. [Micciancio and Voulgaris, Voronoi cell algorithm](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf)

For each listed \(x\) with \(u=p x_0\bmod p\ne0\), try \(g=u/(2j)\bmod p\) for \(1\le j<l\). The desired projection has norm at most \(\sqrt K\) and first coordinate \(u=2jg\bmod p\). This recovers **every** step whose optimal mass is below \(A_e/(2l)\), regardless of the other coordinates of its projection. Its weights can be fitted to additive cost error \(1/4\) in time polynomial in \(l,n,\log p\). [Coefficient fit](FOURIER_SHELL_SELECTION.md)

## Total cost

A binary collision on the first \(\lfloor\log_2p\rfloor+1\) axes gives \(\mu\le n/4+1\). For \(e<\max(n/(\log n)^2,12\log_2(4l))\), enumerate words by at most \(e\) signed unit increments, padding with zero. This takes \(2^{O(n/\log n)}\) time. Check nonzero status, energy and native membership. At the remaining energies try the constant filter and the acquired steps. If \(R M_\mu\ge A_\mu/(2l)\), uniform sampling succeeds with probability at least \(1/(2lR)\). Otherwise every promised successful step is acquired. Fitting to error \(1/4\) preserves success at least \(1/(2R)\), since \(M_\mu,R\ge1\). Use \(O(lR\log(1/\delta))\) trials per filter, budget sampling precision across all calls and retain the least verified energy. For fixed confidence the extra factors are quasipolynomial. Neither a construction of a successful filter for all native inputs nor quasipolynomial acquisition follows from this bound.

## A smaller dual radius

For each fixed rational \(0<K_0<\sqrt{\exp(1)}\), one can acquire **all** nonzero parameters \(u\) whose full centered vector \((u\omega^i/p\bmod1)_{i<n}\) has squared norm at most \(K_0\), in quasipolynomial quantum time. One of its two parity blocks has squared norm at most \(K_0/2\). Both lie in \(\Lambda_{n/2}\) with \(\alpha=\omega^2\). The ratio of that threshold to the squared normalized determinant is
\[
 (K_0/2)p^{4/n}<K_0\,2^{4/n}.
\]
For all sufficiently large \(n\) this is bounded by a fixed rational \(c<\sqrt{\exp(1)}\). Clear denominators by multiplying the lattice by \(p\) and use the integer squared threshold \(\lfloor p^2K_0/2\rfloor\). In binary-form descent each computed form vanishes on **all** bounded points. Visit every retained line and enumerate every bounded point at the leaves. At fixed leaf dimension these lists are bounded by a constant depending on \(c\), by semistability and ball packing. The same quasipolynomial tree bound and amplified success probability apply. After undoing the scale, divide the residue \(p x_0\bmod p\) by \(1\) or by \(\omega\) according to block parity, and verify each proposed parameter in the full dimension. The general large-Fourier-coefficient estimate above gives a growing \(K\). [Binary-form descent](BINARY_FORM_DESCENT.md)
