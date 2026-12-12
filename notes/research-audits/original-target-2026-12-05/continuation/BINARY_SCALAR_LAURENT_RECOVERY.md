# Recovering a common scalar on a marked binary Construction A lattice

Write \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathcal O_K\), \(F=K^+\), and \(\pi=1-\zeta_{2n}\), with \(n\) dyadic. The input gives a Gram and scalar action of ring rank \(r\). Suppose some compatible chart has \(2R^r\subset I\subset R^r\) and the physical squared length is \(\operatorname{av}(h\sum_i|x_i|^2)\) for a totally positive \(h\in F\). Neither the coordinates nor \(h\) are supplied. Set \(\chi=\operatorname{av}(h)\operatorname{av}(h^{-1})\).

**For each fixed \(\chi_0<(1+\sqrt e/2)^2=3.3282917\ldots\), the promise \(\chi\le\chi_0\) gives the entire shortest shell and witnesses for all successive minima in expected zero-error quantum time**
\[
 \beta^{O(1)}\,2^{O_{\chi_0}(\log^2(2N)+r^3\log(2N))},\qquad N=rn .
\]
Here \(\beta\) is the written input length in bits. The bound is \(2^{O_{r,\chi_0}(\log^2(2n))}\operatorname{poly}(\beta)\) at fixed rank and remains quasipolynomial for \(r\le(\log (2n))^{O(1)}\). The exponent on \(\beta\) is independent of \(r\). This concerns a scalar common to all lanes. In the matrix-valued case the pairing ideal need not be a scalar multiple of a dyadic ideal. [Rank and bit-cost audit](BINARY_METRIC_RANK_COMPLEXITY.md) · [Matrix graph theorem](../../../SCALAR_GRAPH_CODE_SVP.md)

## Reduction to positive generators

From the marked Gram compute the fractional \(R\)-ideal \(P\) of *all* Hermitian pairings. For basis vectors \(u,v\) its generators are \(\sum_{k=0}^{n-1}\langle u,J^kv\rangle\zeta^k\). In the hidden chart \(P=hP_0\) with \(4R\subseteq P_0\subseteq R\), by the pairings of doubled axes and integrality of coordinates. Since \(2R=\pi^n R\), one has \(P_0=\pi^aR\) with \(0\le a\le2n\). Try all \(2n+1\) exponents, dividing in \(K\) before contracting. At the true exponent the fractional ideal \(V=(P/\pi^a R)\cap F\) is exactly \(h\mathcal O_F\). [Polarization](../../../POLARIZATION_DECODING.md)

A direct application of the existing scalar trace lemma to \(V\) and \(V^{-1}\) suffices whenever either \(\operatorname{av}(h)/\operatorname{GM}(h)\) or \(\operatorname{av}(h^{-1})\operatorname{GM}(h)\) is at most a fixed \(c<c_{\rm tr}\). For each ideal use a rational cap just above \(c\) times its norm to the reciprocal degree, preserving the fixed margin. The product of the two ratios is \(\chi\). Thus fixed \(\chi_0<c_{\rm tr}^2=3.0054054\ldots\) follows directly, where the displayed \(c_{\rm tr}\) is the available optimized Laguerre parameter. Invert reciprocal candidates and verify the fractional principal ideal. [Unshifted scalar trace lemma](../../../TRACE_BOUND_EXACT_SVP.md) · [Parameter refinement](../../../NONRATIONAL_SHIFTED_TRACE.md)

## A two-sided Laurent bound

Write \(g=N_F(V)^{1/[F:\mathbb Q]}\). For a generating \(h\), \(g=\operatorname{GM}(h)\). At \(s_*=\sqrt{\operatorname{av}(h)/\operatorname{av}(h^{-1})}\) the mean of \(Y=h/s+s/h-2\) is \(2(\sqrt\chi-1)\). Since \(s_*/g\in[1/\sqrt\chi,\sqrt\chi]\), a fixed rational multiplicative grid relative to an approximate \(g\) includes \(s\) for which \(\operatorname{av}(Y)\le E\), for some fixed rational \(E<\sqrt e\). The strict margin in \(\chi_0\) pays for this grid. The value \(Y\) is nonnegative at every embedding.

Take the polynomial lattice \(M=\bigoplus_{j=-k}^k(VR)^{-j}T^j\), so evaluation at \(h\) maps \(M\) to \(R\). For the formal variables \(z=T/s,\ Y=z+z^{-1}-2,\ t=k/E\), declare the following Laurent polynomial basis orthonormal at each embedding:
\[
  L_j(tY)\quad(0\le j\le k),\qquad
  (z-z^{-1})L_j(tY)\quad(0\le j<k).
\]
Here \(L_j\) denotes the ordinary Laguerre polynomial. In the Laurent monomial order \(1,z,z^{-1},z^2,z^{-2},\ldots\), the absolute change-of-basis determinant is
\[
 C=\frac{2^k t^{k^2}}{k!\prod_{j=1}^{k-1}(j!)^2}.
\]
Indeed the two new leading rows at level \(j\) are proportional to \((1,1)\) and \((1,-1)\), with leading multipliers \((-t)^j/j!\) and \((-t)^{j-1}/(j-1)!\). The symmetric ideal and scale exponents sum to zero. With determinant in length units one gets \(\operatorname{nd}(M)^2=C^{-2/(2k+1)}\). [Laurent determinant precedent](../../../manuscript/src/dyadic-decoding/hidden-window.tex)

Let \(U\) denote the local evaluation norm. Since \(|L_j(x)|\le e^{x/2}\) on \(x\ge0\) and \(1+(z-z^{-1})^2=1+4Y+Y^2\le(1+2Y)^2\), the geometric mean obeys
\[
 \operatorname{GM}(U^2)\le(2k+1)e^k(1+2E)^2.
\]
Here \(z=h/s>0\) in the real evaluations, and the last factor follows by concavity of the logarithm. Stirling's formula gives
\[
 \frac1k\log\!\left[C^{-2/(2k+1)}(2k+1)e^k(1+2E)^2\right]
 \longrightarrow\log E-\tfrac12.
\]
Choose fixed \(k\) large enough to make the expression inside the logarithm below one. For example at \(E=8/5,\ k=768,\ t=480\), the following strict inequality was checked by integer powering, with \(e<68/25\):
\[
 [(2k+1)68^k\,441]^{2k+1}
 \left(k!\prod_{j=1}^{k-1}(j!)^2\right)^2
 <25^{(k+1)(2k+1)}(2^k480^{k^2})^2.
\]
The existing evaluation lemma now forces every qualifying \(h\) to be a zero of every polynomial in the first canonical filtration term. Factor any nonzero such polynomial after multiplication by \(T^k\). Verify reality, positivity, and the principal ideal for its nonzero linear roots. The auxiliary ring rank \(2k+1\) is a constant depending only on the margin. Exact rational linear algebra, ideal operations, the existing fixed-rank quantum filtration algorithm and number-field factoring supply the stated bit bound. [Evaluation lemma and Laguerre bound](../../../TRACE_BOUND_EXACT_SVP.md)

## Verified reconstruction without selecting a frame

For each candidate form \(G_0=G\,h(J)^{-1}\), and check that it is integral, symmetric, positive definite and preserved by \(J\). Set \(D=L\cap2L^\#_0\), where the dual uses \(G_0\). Its Gram under \(G_0/2\) is integral. The existing norm-two algorithm lists its roots, each verified in \(D\) at squared length two. Every returned \(w\) is a physical primal word, and \(v=G^{-1}G_0w/2\) is a physical dual word: \(Gv=G_0w/2\) is an integral covector. Check both memberships and their energies directly. [Binary hull root list](../../../BINARY_HULL_FRAME_RECOVERY.md)

At the true candidate the list contains all \(w=2e_i\) from the hidden native axes. Their original squared energies are \(4\operatorname{av}(h)\); their associated dual vectors have squared energies \(\operatorname{av}(h^{-1})\). Thus the primal and dual lists each contain an independent set of size \(N\). Select independent spanning sets greedily by increasing physical squared energy, separately on the two sides, and let their largest squared energies be \(T,S\). Then \(TS\le4\chi_0<14\) on the true complete list.

Reject any candidate whose lists fail to span or whose measured product exceeds 14. For any accepted candidate, let \(V\) be the integer span of its selected physical dual words. Enumerate the ball through \(T\) in \(V^\#\), and filter membership in the original \(L\). Reverse dual Gram–Schmidt lengths are at least \(1/\sqrt S\). The Fincke–Pohst cost is \(N^{O(1+ST)}\operatorname{poly}(\beta)\), including false candidates. The selected primal set certifies that this ball contains every shortest vector and enough vectors to witness all successive minima. No orthogonal-frame search is used. [Exact spanning-set certificate and bit cost](BINARY_GRAPH_ROOT_SPANS.md)

Run bounded acquisition and root-list rounds and restart if no candidate passes. The true scalar occurs with constant probability in a round under the promise, and its complete root list passes. Every accepted candidate yields an exact answer by membership, span and energy checks followed by complete classical enumeration, even when a quantum candidate list was incomplete. Hence the final algorithm has zero output error and expected quasipolynomial time on the promise. Off-promise recognition is not asserted.

