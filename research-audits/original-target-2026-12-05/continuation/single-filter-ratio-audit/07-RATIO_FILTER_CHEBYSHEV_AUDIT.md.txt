# A fixed rational interpolation metric for the one-filter ratio

Let \(n\ge4\) be dyadic, \(\tau(\zeta)=-\zeta\), \(H=c f\bar f\) with \(c>0\) rational and \(f\) sampled from independent copies of a fixed centered bounded nonconstant integer law with variance \(v>0\). Put \(y=H/\tau H\) on the nonsingular draws. Assume the arithmetic step supplies the fractional ideal \(A=(y)\), of absolute norm one, and an affine class \(r+2A\) containing \(y\). This note verifies the distributional input and gives a fixed rational degree-127 metric. The proof needs just one empirical logarithmic statistic. It also gives a distribution-specific alternative to heavy-tail quantile interpolation. [Complete rank-128 theorem](../../../RATIO_TO_SUM_FILTER_ACQUISITION.md) · [Fourier probability estimates](FILTER_PROBABILITY_UNIFORMITY_AUDIT.md)

## Exact ratio energy

For independent mean-one exponential variables \(E_1,E_2\), the ratio \(Y=E_1/E_2\) has law \(U/(1-U)\) with \(U\) uniform on \((0,1)\). Its density is \((1+y)^{-2}\). Its mean is infinite, and \(\mathbb E\log Y=0\) and \(\mathbb E\log(1+Y)=1\). For independent \(U,U'\),
\[
\log|Y-Y'|=\log|U-U'|-\log(1-U)-\log(1-U').
\]
The density of \(|U-U'|\) is \(2(1-u)\) on \((0,1)\), giving \(\mathbb E\log|U-U'|=-3/2\). The ratio energy is therefore \(1/2\), and subtracting the logarithm of the ideal modulus gives \(1/2-\log 2<0\). A first-Wasserstein comparison of the raw ratio against this reference is unavailable because the reference has infinite first moment.

## The empirical statistic

Write \(X_\sigma=|f(\sigma\zeta)|^2/(nv)\). There are \(n/2\) distinct indices modulo complex conjugation. The involution pairs each such index with a different one, since \(\sigma\zeta\) and \(-\sigma\zeta\) are neither equal nor conjugate for primitive order \(2n>4\). A single ordered pair of Fourier values converges to two independent standard circular Gaussians. For the joint second-moment calculation two pairs on disjoint \(\tau\)-orbits have four distinct nonconjugate frequencies, hence eight orthogonal real sine/cosine rows with squared length \(n/2\). The remaining overlapping ordered pairs number \(O(n)\). These facts give convergence in probability of the empirical ratio against fixed bounded continuous tests by the triangular-array central limit theorem and the continuous mapping theorem, since the limiting denominator is positive almost surely. The set defining a ratio sublevel need not be convex. No convex-set Berry–Esseen inequality is applied to that event.

For the actual proof just use
\[
\operatorname{av}_\sigma\log(1+y_\sigma)
=\operatorname{av}_\sigma\log(X_\sigma+X_{\tau\sigma})
-\operatorname{av}_\sigma\log X_\sigma.
\]
The reference laws on the right are respectively \(\mathrm{Gamma}(2,1)\) and \(\mathrm{Exp}(1)\). Their mean logs are \(1-\gamma\) and \(-\gamma\). Their sublevel sets before taking a logarithm **are** convex: ordinary balls on the four or two real Fourier coordinates, and products of balls for two disjoint pairs. The fixed-dimensional Bentkus bound gives \(O(n^{-1/2})\) single and joint probability errors, hence \(\mathbb E|F_n(u)-F(u)|=O(n^{-1/4})\) pointwise in either comparison. Bounded coefficients give uniform exponential upper tails for both squared statistics. The primitive-frequency translated small-ball estimate gives \(\Pr(X_\sigma\le u)\le C u\) for \(n^{-2}\le u\le1\), and the positive sum inherits this bound. Exclude all \(X_\sigma<n^{-2}\) with failure \(O(1/n)\). Integrate the CDF errors against \(du/u\) from \(n^{-2}\) up to \(C\log n\), and then the upper tails. On the stated exclusion this gives a deviation \(O(n^{-1/8})\) in both means outside probability \(O(n^{-1/8}\log n)\), by Markov's inequality applied to the clipped log. Thus the displayed empirical statistic tends to one in probability. The common scale cancels. The same proof gives the scaled trace ratio of the sum \(H+\tau H\) tending to \(2e^{\gamma-1}\); the numerator follows from Parseval. [Bentkus, Theorem 1.1](https://epubs.siam.org/doi/10.1137/S0040585X97981123) · [Translated Fourier small balls](../../../RANDOM_INTEGER_FILTER_SVP.md#a-small-ball-bound-uniform-over-all-primitive-frequencies)

There is a shorter way to identify the sum statistic. Write \(f(X)=f_e(X^2)+Xf_o(X^2)\). Then \(H+\tau H=2c\bigl(|f_e(\zeta^2)|^2+|f_o(\zeta^2)|^2\bigr)\) exactly. The even and odd coefficient filters are independent and each has degree \(n/2\). Dividing the sum by \(cnv\) is precisely the standard normalization for the sum of their squared amplitudes in the smaller field. Thus the previous two-filter mean-log limit and the one-filter mean-log limit already prove \(\operatorname{av}\log(1+y_\sigma)\to1\). A separate convergence theorem for ratios is optional for this metric. [Two-filter law and log tails](../../../UNEQUAL_FILTER_HIDDEN_SVP.md#the-law-of-two-unequal-filters) · [One-filter log limit](../../../RANDOM_INTEGER_FILTER_SVP.md#the-true-dual-minimum-for-one-centered-iid-filter)

If a general fixed interpolation test is desired instead, \(\log^+y_\sigma\le|\log X_\sigma|+|\log X_{\tau\sigma}|\). On the simultaneous small-mode exclusion, clipping \(X\) below \(n^{-2}\) changes nothing. The uniform expectation of the tail of \(|\log \max(X,n^{-2})|\) past \(L\) is \(O((L+1)e^{-cL})\) by the preceding small-ball and upper-tail bounds. Truncation, the empirical bounded-test limit, and Markov therefore give convergence of every fixed continuous test dominated by \(C(1+\log^+y)\). This argument bypasses both an independent-ratios hypothesis and a finite first moment.

## A fixed rational basis with a strict margin

Let \(k=127\), \(d=k+1=128\), and let \(T_j\) be the Chebyshev polynomial of the first kind. For \(0\le j\le k\) define
\[
Q_j(x)=(1+x)^kT_j\!\left(\frac{x-1}{x+1}\right).
\]
These are integer polynomials of degree at most \(k\). To compute the absolute coefficient determinant, start with \(T_j(2u-1)\). Its leading coefficient is \(2^{2j-1}\) for \(j\ge1\), with \(T_0=1\). The map \(p(u)\mapsto(1+x)^kp(x/(1+x))\) sends \(u^i\) to \(x^i(1+x)^{k-i}\) and has triangular determinant one. Hence \(|\det Q|=2^{k^2}\). At every real \(x\ge0\),
\[
\left(\sum_{j=0}^kQ_j(x)^2\right)^{1/2}\le\sqrt{k+1}\,(1+x)^k .
\]
Use the metric making these \(Q_j\) orthonormal. Relative to the plain evaluation module, write the shifted coefficient module with generators \((2A)^{-j}(X-r)^j\). It evaluates integrally at \(y\). The shear in changing from \((X-r)^j\) to \(X^j\) is triangular with determinant one at each embedding. Since \(N(A)=1\), the affine modulus changes the log normalized determinant by \(-k\log 2/2\). The total log determinant-plus-evaluation bound is at most
\[
\tfrac12\log(k+1)+k\,\operatorname{av}\log(1+y_\sigma)
-\left(\frac{k^2}{k+1}+\frac{k}{2}\right)\log2 .
\]
At the empirical limit and \(k=127\) this is \(-1.93079079\ldots\). For an elementary strict bound the expression is \(127-(186+1/128)\log2\), and \(\log2>56/81\) follows from the first two terms of \(2\operatorname{arctanh}(1/3)\). The finite metric therefore has constant slack for all good inputs at sufficiently large degree. The module rank is 128, fixed independently of the coefficient law and \(n\). Its integral coefficient basis may be generated by the Chebyshev recurrence. This is an asymptotic rank and bit-cost guarantee; no quantum timing is inferred. [Filtration evaluation lemma](../../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration)

Even when \(f\) has repeated coefficients or conjugate spectral values, the shift \(r\) belongs to the coefficient-module shear, while \(Q_j\) are the same at every embedding. Translating the evaluation argument of the \(Q_j\) by \(-r_\sigma\) would lose the bound above. Once a valid ratio candidate has been acquired, \((1+y^{-1})(H)=(H+\tau H)\) supplies the actual sum ideal; its empirical trace ratio is inside the earlier \(1.733458\ldots\) scalar-list radius. The prior filtration's scalar candidate list and the eventual physical certificate are still required. [Existing trace algorithm](../../../TRACE_BOUND_EXACT_SVP.md)
