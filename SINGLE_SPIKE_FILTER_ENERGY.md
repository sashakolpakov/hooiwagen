# A hidden single convolution filter with a deterministic spike

Let \(n\) be a power of two, \(R=\mathbb Z[X]/(X^n+1)\), and \(\xi_k\) independent draws from a fixed centered, nonconstant, bounded integer law of variance \(v\). For an integer \(b_n\) and a fixed or deterministically chosen position \(j_n<n\), put
\[
 f=b_nX^{j_n}+\sum_{k<n}\xi_kX^k,\qquad
 \lambda_n=\frac{b_n^2}{nv}.
\]
The input consists of the Gram of \(q(x)=c\|fx\|_{\rm coeff}^2\), for any positive rational \(c\), and multiplication by \(X\) in the same arbitrary integral basis of the free rank-one module. The coefficient basis, filter, spike position and spike size may all be hidden.

**Theorem.** Fix \(A,\Lambda>0\). If \((\log(2n))^{-A}\le\lambda_n\le\Lambda\), a fraction tending to one of these inputs admits zero-output-error quantum recovery of the whole shortest shell and witnesses for all successive minima in expected \(\exp(\operatorname{polylog} n)\operatorname{poly}(\beta)\) time, where \(\beta\) is the written input length. For \(0<\lambda_*\le\lambda_n\le\Lambda\) the bound is \(\exp(O_{\lambda_*,\Lambda}(\log^2(2n)))\operatorname{poly}(\beta)\). The expected time is per good input over the algorithm's randomness. The argument concludes by exact enumeration in a recovered chart and makes no prediction about which coefficient vectors minimize. At \(\lambda=0\) the energy margin vanishes. [Unspiked filter and exact coefficient enumeration](RANDOM_INTEGER_FILTER_SVP.md) · [Hidden generator recovery from a value ideal](UNEQUAL_FILTER_HIDDEN_SVP.md)

## The sign of the logarithmic energy

Let \(Z\) be a standard circular complex Gaussian, so \(|Z|^2\) is exponential of mean one. Take \(W_\lambda=|Z+\sqrt\lambda|^2\) and an independent copy \(W'_\lambda\). Write \(g_\lambda=\exp\mathbb E\log W_\lambda\). The normalized logarithmic energy is
\[
 I(\lambda)=\mathbb E\log|W_\lambda-W'_\lambda|-\mathbb E\log W_\lambda
           =-\frac12\int_0^\lambda \frac{(1-e^{-s})^2}{s}\,ds .
\]
In particular \(I(\lambda)<0\) for every \(\lambda>0\), and \(I(\lambda)=-\lambda^2/4+O(\lambda^3)\) at zero.

Indeed the density of \(W_\lambda\) at \(w>0\), obtained by polar integration of \(\pi^{-1}e^{-|z-\sqrt\lambda|^2}\), is
\[
  e^{-w-\lambda}\sum_{k\ge0}\frac{(\lambda w)^k}{(k!)^2}.
\]
Equivalently \(W_\lambda\) is gamma of shape \(K+1\) and scale one conditional on \(K\) Poisson of mean \(\lambda\). Its expected logarithm is \(\mathbb E H_K-\gamma\), where \(H_k=\sum_{i=1}^k1/i\). Differentiating the Poisson series gives \(\partial_\lambda\mathbb E\log W_\lambda=\mathbb E(1/(K+1))=(1-e^{-\lambda})/\lambda\).

The characteristic function of \(W_\lambda-W'_\lambda\) is
\[
 \phi_\lambda(u)=(1+u^2)^{-1}
       \exp\!\left(-2\lambda u^2/(1+u^2)\right).
\]
The change in its expected log absolute value from \(\lambda=0\) equals \(\int_0^\infty(\phi_0(u)-\phi_\lambda(u))\,du/u\). This follows by inserting \(e^{-\delta u}\) in the integral and using the cosine difference identity, which replaces \(\log|x|\) by \(\tfrac12\log(x^2+\delta^2)\). The difference variable has a bounded density and exponentially decaying tails, giving convergence of these logarithms in mean. The integrand and its local \(\lambda\)-derivative admit an integrable majorant. With \(w=u^2/(1+u^2)\), differentiation gives \(\int_0^1 e^{-2\lambda w}dw=(1-e^{-2\lambda})/(2\lambda)\). At zero both \(W_0\) and \(|W_0-W'_0|\) are exponential of mean one. Subtraction and integration prove the formula. Direct quadrature of both forms gives \(I(0.01)=-0.0000248340600071581\), \(I(0.1)=-0.00234038200121506\) and \(I(1)=-0.136967921212283\).

## A probability bound for the growing polynomial degree

Throughout \(0\le\lambda_n\le\Lambda\). For the \(n\) complex embeddings with roots \(\omega_\ell\), put \(w_\ell=|f(\omega_\ell)|^2/(nv)\). Let \(F_n\) be their empirical distribution function and \(F\) that of \(W_{\lambda_n}\). Uniformly in \(s\ge0\),
\[
 \mathbb E|F_n(s)-F(s)|=O(n^{-1/4}).
\]
For one root the centered Fourier vector in two real dimensions has covariance \(I_2/2\). Two distinct nonconjugate roots give covariance \(I_4/2\) by row orthogonality. The sum of the third absolute moments of the standardized summands is \(O(n^{-1/2})\) in either dimension. Apply the multivariate convex-set Berry–Esseen inequality to a disk, or a product of two disks centered at the negatives of their deterministic spike vectors. The Gaussian disks have probability \(F(s)\) each and are independent for the pair. Hence the bias is \(O(n^{-1/2})\) and the variance is \(O(n^{-1/2}+1/n)\), allowing for the at most \(2n\) equal or conjugate ordered pairs. [Bentkus, *A Lyapunov-type bound in* \(\mathbb R^d\)](https://doi.org/10.1137/S0040585X97981123)

The centered Fourier vectors have uniform subgaussian tails by boundedness and independence. Integrating the CDF bound up to \(C\log(2n)\) and then the tails gives an expected Wasserstein \(W_1\) error \(O_\Lambda(n^{-1/4}\log(2n))\). The translated small-ball estimate \(\Pr(w_\ell\le s)\le Cs\) for \(n^{-2}\le s\le1\) also gives \(\Pr(\min_\ell w_\ell<n^{-2})=O(1/n)\). To compare empirical and limiting mean logarithms, first clip both laws below \(n^{-2}\). Integrating the same CDF bound against \(ds/s\) from \(n^{-2}\) to \(C\log(2n)\) costs \(O_\Lambda(n^{-1/4}\log(2n))\) in expected absolute error, including the exponentially small upper tails. The model's lower clipping bias is \(O(n^{-2})\) by its bounded density. On the no-small-mode event no empirical logarithm was clipped. Thus, outside probability \(O_\Lambda(n^{-1/8}\log(2n))\), the \(W_1\) error and the absolute difference of the two mean logarithms are both \(O(n^{-1/8})\). Since the first moments are bounded and \(g_\lambda\) is bounded above and away from zero uniformly here, the empirical law divided by its own geometric mean is within \(O_\Lambda(n^{-1/8})\) in \(W_1\) of \(W_{\lambda_n}/g_{\lambda_n}\). [Translated small balls at primitive Fourier roots](RANDOM_INTEGER_FILTER_SVP.md#a-small-ball-bound-uniform-over-all-primitive-frequencies)

The density of \(W_\lambda\) is at most one by polar integration, or by bounding its series factor by \(e^{2\sqrt{\lambda w}}\). Also \(\Pr(W_\lambda>u)\le e^{-(\sqrt u-\sqrt\lambda)^2}\) for \(u\ge\lambda\). Thus the normalized laws have uniform density and exponential tail bounds depending only on \(\Lambda\). With \(\epsilon=-I(\lambda)\), take
\[
 d=O_\Lambda\!\left(1+\epsilon^{-1}\log(2+1/\epsilon)\right)
   =O_\Lambda\!\left(1+\lambda^{-2}\log(2+1/\lambda)\right)
\]
with a sufficiently large constant. The midpoint-quantile construction gives \(d\) positive nodes \(a_i\) separated by \(\gg_\Lambda 1/d\), at magnitude \(O_\Lambda(\log(2d))\), with log determinant-plus-evaluation margin at most \(-1\). Rounding to a dyadic mesh \(c_\Lambda d^{-4}\) retains fixed slack. For \(P_i(z)=\prod_{j\ne i}(z-a_j)\) put \(U(z)=(\sum_i P_i(z)^2)^{1/2}\). The Lipschitz norm of \(\log U\) after rounding is \(O_\Lambda(d^2)\). Thus the empirical substitution above costs \(O_\Lambda(d^2 n^{-1/8})=o(1)\) for polylogarithmic \(d\). This uses a Lipschitz function with no simultaneous zero, even if empirical conjugate values repeat. [Quantile, rounding and stability proof](QUANTILE_STENCIL_FILTER_ENERGY.md)

## Exact recovery and cost on the marked input

Write the public marked lattice in fractional-ideal coordinates as \((J,\alpha)\), with \(q(x)=\operatorname{av}(\alpha x\bar x)\). In the hidden free chart \(J=v_0R\) and \(h=\alpha v_0\bar v_0=c f\bar f\). The public real ideal \(V=\alpha N_{K/K^+}(J)=h\mathcal O_{K^+}\) supplies \(b=N(V)^{1/[K^+:\mathbb Q]}\), and the real conjugates of \(h/b\) have the normalized empirical law just analyzed. Form the degree-\((d-1)\) polynomial module with coefficient ideals \((VR)^{-j}\) in degree \(j\). At every embedding use the metric making \(P_i(T/s)\) orthonormal, where \(s\) is a positive rational within relative \(n^{-1}\) of \(b\). If \(\Delta=\prod_{i<j}|a_i-a_j|\), the log determinant plus geometric mean evaluation cost at \(h\) is
\[
 \frac{d-1}{2}\log(s/b)-\frac1d\log\Delta+
 \operatorname{av}_\sigma \log U(h_\sigma/s).
\]
The rational scale approximation costs \(O_\Lambda(d^2/n)\) across the expression since the normalized first moment is bounded. At a successful stencil the expression is negative. Evaluation maps into \(R\), so every polynomial of the first nonzero canonical filtration term vanishes at \(h\). Factor any nonzero polynomial in that term over \(K\). For its at most \(d-1\) candidate roots \(h'\), require reality, total positivity and \(h'\mathcal O_{K^+}=V\). The prescribed-generator algorithm on \((J,h'/\alpha)\) then finds a generator \(v'\) when one exists. Check \(v'R=J\) and \(\alpha v'\bar v'=h'\) exactly. [Filtration evaluation lemma](TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration) · [Lenstra–Silverberg, Theorem 1.3](https://www.math.uci.edu/~asilverb/bibliography/CMorders.pdf#page=2)

For a verified generator calculate \(\chi=(\operatorname{Tr}H/n)(\operatorname{Tr}H^{-1}/n)\) in its rotation basis. Only start terminal enumeration when \(\chi\le 3\lceil\log_2(2n)\rceil\). Through the common squared length of the coordinate axes, Fincke–Pohst visits at most \((n+1)(2n+1)^{\lfloor4\chi\rfloor}\) prefixes. These axes are independent, so the exact ball contains every minimizer and witnesses for all successive minima. Any chart that passes proves the returned answer on the physical input. [Exact prefix bound](RANDOM_INTEGER_FILTER_SVP.md#from-small-balls-to-exact-enumeration)

In the planted chart the centered Fourier heat calculation gives the stronger estimate
\[
 \frac{\chi}{\log n}-(1+\lambda_n)e^{-\lambda_n}
       \longrightarrow 0\qquad\text{in probability}.
\]
Indeed the deterministic shifts in the characteristic-function comparisons for one or two frequencies multiply both sides by the same unit-modulus phase. The variance bound (4) for the empirical heat sums and the clipping argument based on translated small balls therefore apply unchanged. At parameter \(s\) the one-frequency Gaussian heat expectation is \((1+s)^{-1}\exp(-\lambda_n s/(1+s))\). Its integral from 1 to \(n/\log^2 n\) equals \(e^{-\lambda_n}\log n+O_\Lambda(\log\log n)\). The cited variance and tail estimates show that the empirical reciprocal mean differs from \(e^{-\lambda_n}\log n\) by \(o_{\mathbb P}(\log n)\). Parseval gives the forward mean \(1+\lambda_n+o_{\mathbb P}(1)\), since the cross term is \(2b_n\xi_{j_n}/(nv)=O_\Lambda(n^{-1/2})\). This proves the terminal check succeeds with probability tending to one. A simpler bound using only clipped first moments and Markov gives \(O(\log^2 n)\) for \(\chi\), which would cost an extra logarithm in the running-time exponent for fixed spikes. The limiting law has infinite reciprocal mean at every finite \(\lambda\), as its density at zero is \(e^{-\lambda}\). [Heat variance and reciprocal tail estimates](RANDOM_INTEGER_FILTER_SVP.md#concentration-at-the-logarithmic-scale-for-one-filter)

The solver need not know \(\lambda_n\) or be able to compute a noncentral distribution function. Enumerate every ordered increasing \(d\)-tuple on the above bounded rational mesh for the tested degrees. There are \(\exp(O_\Lambda(d\log(2d)))\) tuples for degrees through \(d\). The good rounded tuple occurs among them. Products, the inverse coefficient metric, powers of the written ideal, and their rational Gram have polynomial bit size in \(n,d,\beta\). A canonical filtration call at ring rank \(d\) costs
\[
 \beta^{O(1)}\,2^{O((d^2\log(2n)+d^4)^2)}
\]
including the polynomial dependence on the auxiliary input. Its certificate verifies every successful call and the success probability is at least \(1/2\). Retrying each failed call until it returns its certificate prices the whole finite menu by at most twice its sum of bounds in expectation. Factoring, prescribed-generator tests, rational arithmetic and the terminal check cost polynomial in each call's written input and output, plus the bounded enumeration above. One may test degrees in increasing order to charge the actual first qualifying degree. For an unknown parameter range one may equally use the mesh \(d^{-5}\) on \([0,d]\) for all large enough \(d\), increasing the starting degree by a constant depending on \(\Lambda\). An exact generic search can run in parallel for exceptional inputs. For \(\lambda_n\ge(\log(2n))^{-A}\) the sufficient rank is \(O_{A,\Lambda}((\log(2n))^{2A}\log\log(3n))\). These are theoretical rank and bit bounds. [Canonical filtration rank and failure convention](research-audits/original-target-2026-12-05/continuation/BINARY_METRIC_RANK_COMPLEXITY.md#filtration)

**Two unequal filters.** The same uniform empirical argument completes the growing-degree step for \(W=|Z_1|^2+t_n|Z_2|^2\), \(0<t_n\le1\). Its sublevel sets are convex ellipsoids in four dimensions, and products at two nonconjugate roots are convex in eight. Apply the same theorem before weighting the standardized Gaussian coordinates so the covariance bound stays uniform as \(t_n\downarrow0\). The first filter alone supplies the lower-tail bound down to \(n^{-2}\); both forward means stay bounded and the reciprocal mean is at most that of the first filter. Thus a verified chart again passes the same terminal cutoff with probability tending to one. Here \(-I(t)=t\log(1/t)/(1-t^2)\) with continuous limit \(1/2\) at \(t=1\), so the sufficient rank is \(O(1/t_n)\). In particular \(t_n\ge(\log(2n))^{-A}\) gives the same unconditional, per-good-input quasipolynomial conclusion. [Two-filter value ideal](UNEQUAL_FILTER_HIDDEN_SVP.md) · [Rank pricing](research-audits/original-target-2026-12-05/continuation/UNEQUAL_FILTER_RANK_PRICING.md)

**Hidden single-filter follow-up.** The [ratio-to-sum theorem](HIDDEN_RANDOM_PRINCIPAL_IDEAL_SVP.md) now covers pure centered filters, including unmodified fair signs and centered ternary coefficients. It uses an arithmetic residue of the ratio, independent of the original coefficient residue.
