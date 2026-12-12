# One free padding track for a fixed original shell

Let \(P\) be a marked lattice of ordinary dimension \(d\) and fixed native rank \(d/n\), with integral working Gram \(q\). Let \(B\ge1\) bound the working squared length of every word to be protected, and let \(\lambda\ge1\) bound the largest canonical slope of \(P\) in length units. Assume both bounds are polynomial numerically in \(n\), with fixed exponents. Take an integer \(s\) between \(s_0\) and \(2s_0+1\), where \(s_0=\max\{\sqrt B,300\sqrt d\,\lambda\}\). Write \(R=\mathbb Z[\zeta_{2n}]\), with dyadic \(n\) and ordinary coefficient squared norm \(q_0\). We use the source reduction, the Gaussian preparation and the relative orbit incidence bound of the [sampled-shell construction](FINDING_SAMPLED_SHELLS_WITH_A_RELATIVE_ROOT_ORBIT_THROUGH_AN_ORIGINAL_MINIMUM.md). The [two-track fixed-shell theorem](ONE_FIXED_PREPARABLE_SHELL_FOR_ALL_SHORT_ROTATION_PACKETS.md) first gave one common grade, using one unscaled and one scaled free track.

On \(P\perp R\) with its **unscaled** integral metric \(q(U)+q_0(b)\), one input-computable positive integer \(G=O(ds^2)\) has inverse-polynomial Gaussian mass. For every nonzero \(v\in P\) with \(q(v)\le B\), the uniform measure on this same full shell gives \(U-v\perp \mathbb Q(\eta)v\) probability at least \(2^{-O((k+1)\log(2n))}\). Here \(\eta=\zeta_{2n}^{n/k}\) and \(k\mid n\) is dyadic with \(k=O(\log(2n))\). The physical points \((U-v+\eta^jv,b)\), \(0\le j<2k\), then share both the grade and the padding. This statement holds for sufficiently large \(n\), with constants depending only on the fixed rank ratio, height exponents and the constant in the bound on \(k\). The original search in the finitely many smaller dimensions is handled by fixed-dimensional exact optimization.

## An interval of constant width for independent Gaussian squares

For \(z\) drawn on \(\mathbb Z\) with weights \(e^{-\pi z^2/s^2}\), write \(Y=z^2/s^2\), \(\mu_s=\mathbb E Y\). For \(-1\le t\le1\) let \(P_t\) tilt its law by \(e^{tY}/M(t)\), \(M(t)=\mathbb E e^{tY}\). Put \(K(t)=\log M(t)\), \(\mu_t=K'(t)\), \(\sigma_t^2=K''(t)\), so here \(\mu_0=\mu_s\). Uniformly for \(s\ge10\) and all these \(t\),
\[
 0<c\le \sigma_t^2\le C,\qquad \mathbb E_t|Y-\mu_t|^3\le C .
\]
Indeed the one-dimensional weights are \(e^{-(\pi-t)(z/s)^2}\). The normalization is comparable to \(s\), and grouping the integers according to \(\lfloor |z|/s\rfloor\) bounds each of the first three moments of \(Y\) by an absolute constant. Both intervals \(|z|\le s/4\) and \(s\le |z|\le2s\) have probability bounded below by absolute positive constants, proving the lower variance bound by the independent-copy formula. Differentiation of \(M\) on the indicated compact interval is justified by these Gaussian tails.

There exist absolute \(A,c_1>0\) and \(N_0\) such that, for all \(N\ge N_0\) and independent \(Y_i\) of law \(P_t\),
\[
       \Pr_t\!\left(\left|\sum_{i=1}^{N}Y_i-N\mu_t\right|\le A\right)
                    \ \ge\ c_1/\sqrt N .                                    \tag{1}
\]
Here is an elementary proof uniform in \(s,t\). The centered characteristic function \(\phi(v)\) satisfies \(\log\phi(v)=-\sigma_t^2v^2/2+O(|v|^3)\) and \(|\phi(v)|\le e^{-c_2v^2}\) on a fixed neighborhood \(|v|\le v_0\), by Taylor's theorem and the preceding moment bounds. Choose \(0<4\tau<v_0\). Let \(q_4\) be the density of the sum of four independent real uniforms on \([-\tau,\tau]\). Its piecewise cubic density is twice continuously differentiable, supported on \([-4\tau,4\tau]\), with \(q_4(0)>0\). These facts follow by successive convolution, each time taking an interval integral of the previous density. Two integrations by parts give
\[
 f(x)=(1-x^2/A^2)\left(\frac{\sin(\tau x)}{\tau x}\right)^4
     =\int e^{ivx} g(v)\,dv,\qquad
       g=q_4+q_4''/A^2 .
\]
Choose a fixed \(A\) large enough that \(g(0)>0\). Then \(f(x)\le{\bf1}_{[-A,A]}(x)\). For \(Z=\sum_i(Y_i-\mu_t)\), scaling \(v=w/\sqrt N\) gives
\[
  \sqrt N\,\mathbb E_t f(Z)
     =\int_{\lvert w\rvert\le4\tau\sqrt N}
             g(w/\sqrt N)\phi(w/\sqrt N)^N\,dw
     =g(0)\sqrt{2\pi}/\sigma_t+o(1).
\]
The error is uniform. On every fixed compact interval of \(w\) the Taylor remainder in the exponent is \(O(|w|^3/\sqrt N)\); the remaining tails of both integrals are bounded by constant multiples of \(\int_{|w|>L}e^{-c_3w^2}dw\) for a common cutoff \(L\). This proves (1) even though the individual square distribution is discrete.

## One fixed grade

Put \(N=n-4\). Choose an integer \(G\) with
\[
     |G/s^2-(d/(2\pi)+N\mu_s)|\le2 .                                       \tag{2}
\]
For example approximate \(1/(2\pi)\) and \(\mu_s\) within \(1/[8(d+n)]\), then round the resulting multiple of \(s^2\) to an integer. The latter approximation uses the one-dimensional normalization and second-moment sum: truncation at \(s\lceil C_4\log(2+d+n)\rceil\) makes the relative-to-normalization tail \(O((d+n)^{-2})\) by the shell estimate above, for an absolute sufficiently large \(C_4\). Evaluating the finite sums with rational error bounds costs polynomial time at the stated numerical width. These choices fix \(G\) before any source event or word is specified.

Let \(U\sim D_{P,s}\) and independently draw all \(n\) coefficients of \(b\) from \(D_{\mathbb Z,s}\). If an event \(\mathcal A\) of \(U\) has probability at least \(p\), set \(H=\log(8/p)\). Suppose \(H\le c_4 n\), for a sufficiently small constant depending on \(d/n\). The Poisson exponential-moment argument of the two-track theorem, applied to \(P\) alone, gives
\[
  \Pr\!\left(\left|q(U)/s^2-d/(2\pi)\right|
         > C_5(\sqrt{dH}+H)\right)\le p/2 .
\]
Thus on mass at least \(p/2\) both \(\mathcal A\) and this energy bound hold. Fix any such \(U\) and write \(h=(G-q(U))/s^2\). By (2), \(|h-N\mu_s|=O(\sqrt{nH}+H)\). The derivative of \(\mu_t\) is \(\sigma_t^2\ge c\) on \([-1,1]\). Taking \(c_4\) small and \(n\) sufficiently large, one can therefore choose a tilt with \(N\mu_t=h-A\) and \(|t|=O(\sqrt{H/n})\). This parameter is used in the proof only.

By (1), the sum \(S=\sum_{i=1}^N b_i^2/s^2\) under this tilt lies in \([h-2A,h]\) with probability at least \(c_1/\sqrt N\). On that event the logarithm of the original-to-tilted likelihood ratio is
\[
      NK(t)-tS\ \ge\ N(K(t)-tK'(t))-|t|A
                    \ \ge\ -C_6Nt^2-|t|A .
\]
The last inequality follows by integrating the derivative \(-tK''(t)\) from zero. Hence under the original law the interval has probability at least \(c_1 e^{-C_7 H}/\sqrt N\). The remaining required grade \(r=G-q(U)-s^2 S\) is an integer in \([0,2As^2]\). Lagrange's four-square theorem gives an integral representation by the four unused coefficients. Its probability is at least \(e^{-2\pi A}(1+s)^{-4}\), since the one-dimensional Gaussian mass is at most \(1+s\). We obtain
\[
   \Pr(\mathcal A,\ q(U)+q_0(b)=G)\ \ge\
       \frac{c_8\,p\,e^{-C_7H}}{\sqrt n\,(1+s)^4}.                         \tag{3}
\]

## Preparation and original words

Taking the certain event in (3) prices conditioning at inverse-polynomial acceptance. For the event \(U-v\perp\mathbb Q(\eta)v\) the sampled-shell theorem gives \(p=[32(1+s\sqrt{kB})^k]^{-1}\); here \(H=O((k+1)\log(2n))=O(\log^2(2n))\), within the above range for large \(n\). The joint probability is a lower bound for the conditional probability on the written shell. The clean width-\(s\) source preparer imported in that theorem and the \(n\) elementary padding Gaussians give equal positive amplitudes on this shell. Computing the total grade and retaining \(G\) therefore prepares its full uniform state. Before projection one may use vector error \(2^{-\Theta(d)}\), with the precision and width relation in the cited preparer; projection magnifies this error by at most twice the reciprocal square root of the ideal acceptance. All Gaussian truncations and grade arithmetic take the previously charged polynomial or fixed-native-rank quasipolynomial bit time. Fresh copies are produced by bounded repetition with a failure flag.

The packing bound \((1+2\sqrt B)^d\) and (3) give simultaneous coverage of every protected word at probability at least \(0.99\) using \(2^{O((k+1)\log(2n))}\) measured endpoints, including the polynomial logarithm of the packing count and implementation errors. For integral unimodular marked inputs, \(B=d,\lambda=1,s=O(\sqrt d)\) give \(G=O(d^2)\). For arbitrary fixed-rank rational marked inputs the primitive compiler section, polynomial numerical cap and slope bound, and inverse for the exact original objective are those of the sampled-shell theorem. The affine reading trials and original objective checks of the two-track reduction work on the \(U\) coordinate unchanged. Finding an original shortest displacement from one of the covered endpoints remains a separate optimization problem.
