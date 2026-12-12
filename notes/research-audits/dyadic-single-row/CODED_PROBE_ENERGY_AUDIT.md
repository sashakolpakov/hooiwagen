# How much energy information reaches a coded probe

Alexander Kolpakov

Let \(L\) be a physical Euclidean lattice of dimension \(d\), \(g=\det(L)^{2/d}\), and \(y_1,\ldots,y_N\) integral dual rows. The encoded symbol at site \(i\) is a known nonzero field multiple of \(\langle y_i,x\rangle\bmod p\). Suppose the code is a Reed–Solomon evaluation code of dimension \(d\), with distinct sites, \(d\le N\le p\), and injective source reduction modulo \(p\). The materialized code, decoding of the systematic coordinates, and weighted interpolation are described in the existing construction. [Coded primary and parity probes](../../CODED_PRIMITIVE_DUAL_FRAMES.md) · [Soft decision criterion](../../CODED_AFFINE_TOWER_READINGS.md#a-certificate-learned-from-window-marginals)

## A joint score computed from the Gram

In source coordinates with Gram \(G\) let \(\ell_i=y_iG^{-1}y_i^{\mathsf T}\) and \(l_i(a)\) be the least square of an integer reading in the residue class for \(a\), after undoing its scaling. Choose nonnegative rational weights \(t_i\). For every \(x\) with \(q(x)\le B\),
\[
 \sum_i t_i l_i(a_i(x))\le B\lambda,\qquad
 \sum_i t_i y_i^{\mathsf T}y_i\preceq\lambda G .
\]
Use a verified rational upper bound \(\lambda\). Thus row scores \(w_{ia}=(c_i-t_i l_i(a))_+\) have total score at least \(S=\sum_i c_i-B\lambda\) on every word under the cap. When \(S>0\) and \(S^2>(d-1)\sum_{i,a}w_{ia}^2\), soft interpolation lists every such word, at a cost polynomial in the numerical table size and inverse normalized score margin. All candidates are checked in the original space. This is a concrete Gram-derived instance of the earlier general convex marginal certificate. One simple search takes \(c_i=1,\ t_i=t/(B\ell_i)\). The normalized frame has an upper spectral bound \(\rho\) by rational bisection and PSD checks, so \(S=N-t\rho\). On \(0\le t<N/\rho\) maximize \(S^2-(d-1)\sum w^2\) by testing the endpoints and stationary points of explicit rational quadratics between consecutive score breakpoints. No hidden reliability table is needed. The test can return inconclusive.

## A bound for every choice of integral representatives

Every \(d\) rows are independent over the reals because the corresponding evaluation minor modulo \(p\) is nonsingular. For a discrete Gaussian \(X\) on \(L\) of width \(s\), the probability that a single reading is zero is at least \(1/(1+s\|y_i\|)\). Indeed each fiber of a nonzero reading at integer \(j\) has Gaussian mass at most the zero-fiber mass times \(\exp(-\pi j^2/(s^2\|y_i\|^2))\), by orthogonal splitting and the maximal shifted mass of the centered kernel. The sum of these scalar factors is at most \(1+s\|y_i\|\) by monotonicity and integration. A nonzero word has at most \(d-1\) zero readings. Taking \(s=\sqrt g(2N)^{1/d}\), Poisson summation gives \(\Pr[X=0]\le1/(2N)\). Therefore
\[
          \sum_i\frac1{1+s\|y_i\|}\le d-1+\frac{N-d+1}{2N}.
\]
This bound allows Gram-dependent rows and arbitrary integral representatives of admissible modular scalings.

The complete one-coordinate Cauchy intervals at energy \(B\) give lists of sizes \(m_i=\min(p,1+2\lfloor\sqrt B\|y_i\|\rfloor)\). Suppose \(N\) is polynomial, \(B/g=\Omega(d)\), and \(g\lambda_1(L^\#)^2=\Omega(d)\). Then uniformly \((1+s\|y_i\|)/(1+2\lfloor\sqrt B\|y_i\|\rfloor)=O(d^{-1/2})\), and
\[
                   \sum_i m_i^{-1}\le O(\sqrt d)+N/p .
\]
For any table claiming a score on the entire product of those lists, its minimum score squared divided by the squared table norm is at most \(\sum_i 1/m_i\), by averaging independent uniform symbols and Cauchy–Schwarz. For large \(d\) even polynomial redundancy fails to reach \(d-1\). This argument concerns the interval-product score criterion. The physical symbols have additional joint restrictions.

## The actual parity banks and a common matrix budget

The explicit construction has a primary bank \(A\) and banks \(B_j=(pk I+C_0+W_j)A\) with \(k=4d\), \(\|C_0+W_j\|_{\rm op}\le d(p+1)/2\), and \(\ell G\preceq A^{\mathsf T}A\preceq hG,\ h/\ell=25/9\). Put \(U_0=AG^{-1/2}\), \(U_j=B_jG^{-1/2}\). Then \(\sigma_{\min}(U_0)^2\ge\ell\) and \(\sigma_{\min}(U_j)\ge3pd\sqrt\ell\) for \(j>0\). Here \(B\) denotes the physical cap, distinct from the bank matrices.

If \(B\lambda_1(L^\#)^2\ge c d^2\), then \(B\ell\ge(9/25)c d^2\), since \(h\ge\lambda_1(L^\#)^2\). Fix a sufficiently small constant \(\epsilon>0\) depending on \(c\). Use any primary digit vector \(z_0\) having at most \(\epsilon d\) entries equal to \(1\) or \(-1\) and the rest zero. Interpolate its exact modular codeword and independently center each resulting parity bank \(z_j\) in unscaled residue coordinates. For all large \(d\),
\[
 \|U_0^{-1}z_0\|^2\le\epsilon d/\ell\le B/d,\qquad
 \|U_j^{-1}z_j\|^2\le (p^2d/4)/(9p^2d^2\ell)\le B/d .
\]
For every choice of positive semidefinite matrices \(T_j\), including dense matrices coupling coordinates within each bank, every one of these codewords consequently satisfies
\[
 \sum_j z_j^{\mathsf T}T_j z_j
 \le (B/d)\sum_j\operatorname{tr}(U_j^{\mathsf T}T_jU_j)
 \le B\,\lambda_{\max}\Big(\sum_j U_j^{\mathsf T}T_jU_j\Big).
\]
There are exponentially many distinct modular messages by systematic injectivity. They pass **all** the displayed joint budget tests with the same integer lifts. Every modular message is native modulo \(p\). The chosen lifts need not come from one physical word over the integers. The scalar soft-score construction above grants every such message the asserted score, so with an inverse-polynomial or inverse-quasipolynomial margin it cannot certify a short list on these banks in this regime. The list bound is \((N-d+1)W/(S^2-(d-1)W)\) for \(W=\sum w^2\), by pairwise agreement of distinct codewords. Cross-bank integer compatibility, adaptive mixed measurements, and choosing a single minimum-bearing message remain outside this argument.

For a separate exact joint computation on the native ternary quotient, low-dimensional signed and norm histograms can be evaluated and compatible digits can be constructed. That computation retains correlations of the native symbols. It still leaves many physical completion choices. [Ternary signed and norm histograms](TERNARY_SIGNED_NORM_HISTOGRAMS.md)

