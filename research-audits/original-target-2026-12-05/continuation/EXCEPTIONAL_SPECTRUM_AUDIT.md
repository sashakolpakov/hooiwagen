# Exact search with exceptional Fourier eigenvalues

The [exceptional-spectrum theorem](../../../FEW_EXCEPTIONAL_FOURIER_MODES.md) passes the audit. Its entropy hypothesis can be stated using one eigenvalue per embedding. In a marked native chart $pR^r\subseteq L\subseteq R^r$, let $H\succeq aI$ and fix $K\ge1$. Write

$$
E_{\rm place}=\sum_{\sigma:K_n\hookrightarrow\mathbb C}
       \log^+\!\left(\lambda_{\max}(H_\sigma)/(Ka)\right).
$$

The subsequent [binomial accounting](SPECTRAL_EXCESS_SUBEXPONENTIAL.md) strengthens this to fixed-rank cost exponential in `E_place+log N` on a supplied chart and in `E_place+log²N` on a hidden binary chart. It counts rejected prefixes and schedules unsuccessful quantum trials explicitly.

The sum includes both embeddings in each conjugate pair. Assume $E_{\rm place}\le C\log^2(2n)$. Then in a supplied chart the whole shortest shell and witnesses for all successive minima take deterministic classical $N^{O_{p,K,C}(\log N)}\operatorname{poly}(\beta)$ time, $N=rn$. In the hidden binary case the same bound holds in expected zero-error quantum time at fixed $r$ when $K<(9+\sqrt{17})/8$ with fixed slack. At polylogarithmic $r$ the classical enumeration still has the displayed exponent; the hidden-chart quantum steps have the larger rank-dependent quasipolynomial bound of the [graph theorem](../../../SCALAR_GRAPH_CODE_SVP.md).

For the sum $E$ in the original theorem, $E_{\rm place}\le E\le rE_{\rm place}$. Thus the per-embedding refinement has the same asymptotic hypothesis at fixed rank. At growing rank it avoids charging all large eigenvalues at a given embedding separately. The sharp distinction from the [one-place universal reduction](../../../ONE_HOT_FOURIER_PLACE.md) is the allowed size of the exceptional eigenvalue relative to $a$. The uniform reduction can require a logarithmic height polynomial in the original input length; it does not give a polylogarithmic bound in $n$.

## Entropy and the physical cap

On the $i$-th native lane, the restricted metric is scalar with values $h_{\sigma i}=\langle e_i,H_\sigma e_i\rangle$. These are real, paired across complex conjugation, and at most $\lambda_{\max}(H_\sigma)$. Consider the real operator $D_i$ on this lane having Fourier eigenvalues $\sqrt{(h_{\sigma i}/a-2K)_+}$. Its unit-ball image is an ellipsoid with positive semiaxes $b_j=\sqrt{h_{\sigma i}/a-2K}$, counted with real multiplicity. Its dimension $d_i$ satisfies $d_i\log2\le E_{\rm place}$.

A maximal $1/2$-separated set of centers covers the ellipsoid by sets of diameter one. The disjoint $1/4$-balls about the centers lie in the sum of the ellipsoid and a $1/4$-ball. This sum lies in $2\operatorname{diag}(b_j+1/4)B_2^{d_i}$, since rescaling by $\operatorname{diag}(b_j+1/4)^{-1}$ sends each summand into the unit ball. The cover size is therefore at most $2^{d_i}\prod_j(1+4b_j)$. For $t=h_{\sigma i}/(Ka)>2$, $\log(1+4\sqrt{K(t-2)})\le\log(1+4\sqrt K)+\frac12\log t$. The logarithm of the cover size is at most a constant depending only on $K$ times $E_{\rm place}$. A zero-dimensional image costs one cell.

Each sum of $k$ distinct coordinate units on the lane has norm $\sqrt k$. Map the $\binom nk$ sums to the ellipsoid by dividing by $\sqrt{k}$ and applying $D_i$. Once this count exceeds the cover size, two distinct sums have a nonzero difference $x$ with $\|x\|^2\le2k$ and $\|D_ix\|^2\le k$. Consequently $px\in L$ and

$$
q(px)\le ap^2(2K\|x\|^2+\|D_ix\|^2)\le ap^2(4K+1)k .
$$

The $n$ rotations of this word are rationally independent by irreducibility of $X^n+1$ and have the same energy. Repeating on each lane yields $N$ independent words through the same cap. Since $\binom nk\ge(n/k)^k$, one can choose $k=O_{K,C}(1+\log n)$ in all sufficiently large degrees. In particular, $E_{\rm place}=O(\log n)$ allows constant $k$ and polynomial classical enumeration after chart recovery. The projected cells and collision witnesses are only used in this proof of coverage.

## Hidden metric acquisition

Clip every eigenvalue to $Ka$ from above. The floor $a$ survives. At a sufficiently fine rational trial near $s=a\sqrt{K'}$, with fixed $K<K'<(9+\sqrt{17})/8$, the clipped spectrum gives a uniform bound $m_0$ on $f(\lambda/s)$ at all embeddings, with $2m_0<\sqrt{1-\rho^2}$ for a fixed rational $\rho\in(0,1)$. Here $f(t)=t+t^{-1}-2\rho$. For $u=\log t$,

$$
\left|\frac{d\log f(e^u)}{du}\right|
  =\frac{|\sinh u|}{\cosh u-\rho}\le(1-\rho^2)^{-1/2}.
$$

The squared inequality follows from $(\cosh u-\rho)^2-(1-\rho^2)\sinh^2u=(\rho\cosh u-1)^2$. Restoring the original eigenvalues multiplies the maximum at each embedding by at most $\exp(\log^+(\lambda_{\max}(H_\sigma)/(Ka))/\sqrt{1-\rho^2})$. Hence the geometric mean of those maxima is bounded by

$$
m_0\exp\{E_{\rm place}/(n\sqrt{1-\rho^2})\}.
$$

The denominator is $n$, the number of embeddings. Fixed slack survives since $E_{\rm place}/n\to0$. The [canonical-filtration lemma](../../../SCALAR_GRAPH_CODE_SVP.md#the-full-graph-occurs-in-the-canonical-filtration) identifies the true coefficient Gram on this trial. The scale $a$ is unknown. With $g=(\det G)^{1/N}$, the index contributes a factor in $[1,p^2]$ and the spectrum gives

$$
a\le g\le p^2 K a\exp(E_{\rm place}/n).
$$

This provides a fixed extent for the rational multiplicative mesh in $s/g$ in all sufficiently large degrees. When using the original sum $E$, the sharper scale upper bound has $\exp(E/N)$. None of the eigenspaces, clipping operations, or exponential evaluations have to be computed on the hidden input.

## Certification, bit cost, and small degrees

For each candidate coefficient Gram compute a dyadic $a_0$ with $a_0\le\lambda_{\min}(G,G_0)<2a_0$ by rational inertia tests. On the true candidate $a\le2a_0$, so use squared physical cap $T=2a_0p^2(4K+1)k$, allowing a rational overestimate of $K$. On a supplied chart, testing integer coefficient words through $T/a_0$ suffices. On hidden binary inputs each verified root $w$ of $L\cap2L^\#_{G_0}$ under $G_0/2$ provides an integral physical dual covector $G_0w/2$ of squared length at most $1/a_0$. This follows directly from $G\succeq a_0G_0$ and $w^{\mathsf T}G_0w=4$, also on false candidates. For the true candidate the list includes $2e_j$ for every native axis, so these duals span.

Select $N$ independent verified duals and enumerate the lattice dual to their integral span through $T$, filtering for original membership. This contains all original words through the cap. The [Fincke–Pohst bound](../../../DUAL_ORBIT_TRACE_SVP.md#enumeration-with-a-single-known-probe) costs $N^{O(1+T/a_0)}\operatorname{poly}(\beta)$, including unsuccessful nodes. Require $N$ independent vectors in the filtered ball before accepting. This condition certifies the entire first shell and all successive minima even on a false candidate or a partial root list. Fresh bounded trials terminate with constant success probability on the true candidate. The previously proved [binary frame extraction](../../../BINARY_HULL_FRAME_RECOVERY.md) is another valid route to a verified cube; direct dual spans save that step here.

Rational determinant and inertia computations give polynomial-bit scale bounds and exact radius comparisons; span, dual-basis and Gram–Schmidt coordinates have polynomial bit lengths by minor bounds. In the finitely many degrees below the fixed separation threshold, the promise bounds $\lambda_{\max}/a\le K\exp(E_{\rm place})$ by a constant depending only on the fixed parameters. At fixed or polylogarithmically bounded rank these degrees have bounded ordinary dimension. An ordinary exact fixed-dimensional computation, listing through the last successive minimum, has polynomial written-bit cost there; packing bounds the list size by a constant under the same condition and index bounds.

If a candidate list for the hidden coefficient Gram is required in these bounded initial degrees as well, reduce the *physical* basis by LLL. The last successive minimum is at most $p\sqrt{\lambda_{\max}}$, from the doubled axes in the binary case or their $p$-multiples generally. Every reduced basis vector consequently has physical squared length at most $2^{O(N)}p^2\lambda_{\max}$. Its true coefficient squared norm is at most this quantity divided by $a$. By Cauchy–Schwarz every entry of the integral coefficient Gram in this reduced basis is bounded in absolute value by $2^{O(N)}p^2K\exp(E_{\rm place})$. In the bounded degrees this is a constant. Enumerate the resulting integral symmetric matrices and transform candidates back by the recorded unimodular basis change. This supplies a constant-size list containing the true Gram even where the graph separation inequality has no guarantee.

## Related structured-SVP algorithms

Sahraei–Gastpar treat supplied Gram matrices that are a diagonal matrix minus a fixed-rank positive semidefinite matrix. Their exact algorithms reduce the search to a low-dimensional arrangement with numerical parameter `psi=sqrt(G_min/lambda_min)`; equation (30) prices that parameter. This is relevant prior work on exploitable spectral structure. It does not supply hidden-coordinate recovery or a polynomial-bit algorithm at unrestricted spectral height. The present positive excess proof also uses standard packing and enumeration; its contribution is the coverage bound and its connection to certified metric acquisition, not the general idea of exploiting structured Grams. [Theorem 3, Section IV and equation (30)](https://arxiv.org/pdf/1512.06667)
