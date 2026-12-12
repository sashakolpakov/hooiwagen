# A classical certificate for shortest vectors of two Gaussian negacyclic filters

Let \(R=\mathbb Z[X]/(X^n+1)\), \(n\ge2\) dyadic, in its supplied coefficient basis. Let \(f,g\) have mutually independent real coefficients \(N(0,1/n)\). Write \(M_f,M_g\) for negacyclic multiplication and \(H=M_f^{\mathsf T}M_f+M_g^{\mathsf T}M_g\). With probability tending to one, the full shortest shell consists of the \(2n\) signed coefficient axes. A classical polynomial-bit certificate verifies that conclusion for rational inputs.

## Deterministic certificate

For a scalar positive definite negacyclic Gram \(H\), let \(T=\operatorname{Tr}H/n\), \(d=\operatorname{Tr}H^{-1}/n\), \(c=\max_{i\ne j}|(H^{-1})_{ij}|\), and \(a=\max_{i\ne j}|H_{ij}|\). Rotation makes the diagonals of \(H,H^{-1}\) constant at \(T,d\). Either of the following strict tests certifies the full signed-axis shell:
\[
              T(d+c)<2,\qquad\hbox{or}\qquad
              T(d+2c)<3\quad\hbox{and}\quad 2a<T .
\]
Indeed for every nonzero integral word with \(x^{\mathsf T}Hx\le T\), let \(s=\sum_i x_i^2\). Cauchy–Schwarz gives \(s^2\le T x^{\mathsf T} H^{-1}x\le T[(d-c)s+c\|x\|_1^2]\). Integrality gives \(\|x\|_1\le s\). Hence \((1-Tc)s\le T(d-c)\). Both tests give \(Tc<1\) since \(d\ge c\). The first forces \(s<2\). The second forces \(s<3\), and the only words of coefficient energy two are signed sums of two distinct axes, of physical energy at least \(2(T-a)>T\). Computing the inverse and checking the inequalities uses exact rational linear algebra.

## A finite probability bound

Put \(m=n/2\). For any \(b\ge1\), \(u>0\), set
\[
 P=2\sqrt{u/m}+u/m,\qquad V=\sqrt{2(1+\log b)u/m}+\frac{bu}{3m}.
\]
Except with probability at most \(m/(2b^2)+4n e^{-u}\), all eigenvalues of \(H\) exceed or equal \(1/b\) and
\[
 |T-2|\le P,\quad a\le P,\quad c\le V,\quad
       1-V-\frac1{2b}\le d\le1+V .
\]
In particular \((2+P)(1+3V)<3\) and \(3P<2\) suffice with that probability. Taking \(b=m^{2/3}\), \(u=3\log(2n)\) yields \(P,V=o(1)\) and failure probability at most \(\tfrac12m^{-1/3}+\tfrac1{2n^2}\). Thus \(Td\to2\) and \(Tc,a/T\to0\) in probability.

At the embeddings \(\xi_j=\exp((2j+1)\pi i/n)\), \(0\le j<m\), the jointly complex Gaussian values \(f(\xi_j)\) satisfy \(\mathbb E f(\xi_j)\overline{f(\xi_l)}=\mathbf1_{j=l}\) and \(\mathbb E f(\xi_j)f(\xi_l)=0\) by geometric summation. Their real and imaginary parts are independent \(N(0,1/2)\). The same holds independently for \(g\). Thus the eigenvalues \(\Lambda_j=|f(\xi_j)|^2+|g(\xi_j)|^2\) are independent with density \(x e^{-x}\), each repeated twice. Fourier inversion gives the \(k\)-th lag of \(H\) as \(m^{-1}\sum_j w_j\Lambda_j\), with \(w_j=\cos((2j+1)\pi k/n)\). The weights have magnitude at most one and mean \(\mathbf1_{k=0}\), for \(0\le k<n\). Matrix entries differ from such lags only by possible wrap signs. The inverse lags use the same weights and \(X_j=1/\Lambda_j\).

For a forward lag, the log moment generating function of either sign of the unnormalized centered sum is at most \(mt^2/(1-t)\), \(0<t<1\). This follows from \(-2tw-2\log(1-tw)\le t^2w^2/(1-|tw|)\). Chernoff at \(t=\sqrt u/(\sqrt m+\sqrt u)\) gives a two-sided tail of \(2e^{-u}\) beyond \(mP\).

For the inverse variables \(\mathbb E X_j=1\), and \(\Pr(X_j>z)=\int_0^{1/z}x e^{-x}\,dx\le1/(2z^2)\). Write \(Y_j=\min(X_j,b)\). Tail integration gives \(0\le1-\mathbb E Y_j\le1/(2b)\) and \(\mathbb E Y_j^2\le1+\log b\). Any clipping has probability at most \(m/(2b^2)\). A centered summand \(W=w_j(Y_j-\mathbb EY_j)\) obeys \(|W|\le b\) and \(\mathbb EW^2\le1+\log b\). For \(0<t<3/b\), the exponential series and \(l!\ge2\cdot3^{l-2}\) for \(l\ge2\) give \(\log\mathbb Ee^{tW}\le t^2(1+\log b)/(2(1-tb/3))\). Chernoff on either sign at \(t=s/(1+bs/3)\), \(s=\sqrt{2u/[m(1+\log b)]}\), gives the two-sided tail \(2e^{-u}\) beyond \(mV\). The clipped means cancel at every nonzero lag. Union over the \(n\) forward and \(n\) inverse lags, together with the single clipping event, proves the claim.

## Rational inputs and prior coverage

Clip each coefficient draw to \([-2,2]\) and round to the nearest multiple of \(n^{-6}\). These coefficients use \(O(\log n)\) bits each. On the good event above with \(b=m^{2/3}\), \(T<3\) for sufficiently large \(n\), and Parseval gives \(T=\|f\|_2^2+\|g\|_2^2\). Hence coefficient clipping makes no change. Rounding changes each evaluated filter by at most \(n^{-5}\). Since \(\Lambda_j\le mT\), expanding the two squared magnitudes bounds each absolute eigenvalue change by \(\delta_n=2\sqrt{6m}\,n^{-5}+2n^{-10}\). For large \(n\), \(\delta_n<1/(2b)\), and the change of each reciprocal eigenvalue is at most \(2b^2\delta_n=o(1)\). Fourier inversion gives the same respective uniform error bounds for all entries. The two strict inequalities of the second certificate therefore persist. This proves the asymptotic shell result for the finite rational distribution induced by the rounding rule.

For these two filters, the ratio of arithmetic to geometric mean of the eigenvalues tends in probability to \(2e^{\gamma-1}\simeq1.31044\), where \(\gamma\) is Euler's constant. Indeed \(\mathbb E\log\Lambda=\Gamma'(2)=1-\gamma\) and \(\mathbb E|\log\Lambda|<\infty\), so the law of large numbers applies. The rounding above changes all log eigenvalues by \(o(1)\) on the same good event. Since every axis costs \(T\), this ratio is below the previous quantum quasipolynomial trace bound \(1.733458\ldots\) with high probability. Also \(\chi=Td\to2\), within the earlier \(3.328\ldots\) scalar sufficient range. Classical Fincke–Pohst enumeration on the supplied coefficient axes already runs in polynomial time with high probability for two filters, as shown below. The new conclusion identifies the entire signed-axis shell and gives a polynomial-bit test that certifies it without enumeration. With one Gaussian filter the trace ratio tends to \(e^\gamma\simeq1.78107\) and the reciprocal eigenvalue has infinite mean. [Previous trace theorem](../../../TRACE_BOUND_EXACT_SVP.md) · [Scalar metric bounds](../../../BINARY_CHART_DETERMINANT_REWEIGHTING.md)

## Prior classical enumeration and the one-filter consequence

In the supplied coefficient chart, enumeration through the axis energy \(T\) finds the minimum and its complete shell. The classical bound is \(n^{O(Td)}\operatorname{poly}(\beta)\) in the regimes below, where \(\beta\) is the rational input bit length. To see the count directly, factor \(H=R_0^{\mathsf T}R_0\) with \(R_0\) upper triangular. The rows of \(R_0^{-1}\) have squared norm \(d\), since their Gram is \(H^{-1}\). Thus every diagonal entry of \(R_0\) is at least \(1/\sqrt d\). In the usual suffix recursion, the option of zero-based rank \(j\) in order of increasing distance from the real conditional center costs at least \(j^2/(4d)\). Every accepted suffix therefore has nonnegative integer option indices with sum at most \(\lfloor4Td\rfloor=L\). Through all depths this gives at most \((n+1)\binom{n+L}{L}\) nodes. Each node takes polynomial work including termination of its range of children. Rational Gram–Schmidt and exact squared comparisons implement these decisions. This is the short-dual-basis Fincke–Pohst estimate. In particular \(Td\to2\) gives the earlier classical polynomial bound on two-filter supplied-chart inputs. [Fincke–Pohst, Theorem 3.15 and Corollary 3.17](https://doi.org/10.1090/S0025-5718-1985-0777278-8) · [Exact bit and node accounting](../../../REFLECTION_SPAN_PRIOR_ART.md)

For one real Gaussian filter the Fourier eigenvalues are independent \(\Lambda_j\sim{\rm Exp}(1)\) on the \(m=n/2\) conjugate pairs. The same classical algorithm runs in \(\exp(O(\log^2 n))\operatorname{poly}(\beta)\) time with probability tending to one on the rounded ensemble. For an explicit tradeoff fix \(A\ge1\), put \(b=mA\), \(X_j=1/\Lambda_j\), and \(Y_j=\min(X_j,b)\). We have \(\Pr(X_j>z)=1-e^{-1/z}\le1/z\), so any clipping has probability at most \(1/A\). Integration gives \(\mathbb E Y_j\le1+\log b\) and \(\mathbb E Y_j^2\le2b\). The mean of the independent \(Y_j\)'s consequently has variance at most \(2A\). Chebyshev gives
\[
 \Pr\{d>1+\log(mA)+A\ \text{or}\ \min_j\Lambda_j<1/(mA)\}\le3/A .
\]
Also \(\mathbb ET=1,\ {\rm Var}(T)=1/m\), so \(T\le2\) except with probability at most \(1/m\).

For \(A=\log m\) and sufficiently large \(m\), this gives \(Td=O(\log n)\) off an event of probability \(O(1/\log n)\). For \(A=(\log m)^2\), it gives \(Td=O(\log^2 n)\) off an event of probability \(O(1/\log^2 n)\), hence time \(\exp(O(\log^3 n))\operatorname{poly}(\beta)\) at that confidence level. In both cases rounding clipped coefficients to multiples of \(n^{-6}\) preserves the estimates. On the good event no coefficient needs clipping, each eigenvalue changes by at most \(2\sqrt{2m}\,n^{-5}+n^{-10}=\delta_n'\), and each reciprocal changes by at most \(2(mA)^2\delta_n'=o(1)\). Positive definiteness is preserved. These are high-probability runtime bounds for the supplied chart. Expected runtime and concentration of the one-filter shortest shell on the signed axes require additional arguments.
