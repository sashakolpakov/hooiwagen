# A relative reduction of posterior phase variance using three binary probes

Consider any light-word law \(\nu\) on \(h\in\mathbb F_p\), including an already conditioned law. Suppose its named characteristic values \(\kappa(a)=\mathbb E_\nu e_p(ah)\) are computable to the requested precision. Fix a physical score \(s\) and one reference \(q\). Put \(Z=e_p((s-q)h)\), \(\mu_Z=\mathbb E Z\), and \(d=1-|\mu_Z|^2=\operatorname{Var}(Z)\). The following step is useful when \(d>0\), including \(d\) exponentially small. Choose the rotation \(z_0=\mu_Z/|\mu_Z|\), using \(1\) when \(\mu_Z=0\), and let \(\delta\in[-\pi,\pi]\) be the angle of \(Z\bar z_0\). Then \(\mathbb E\sin\delta=0\) and \(\mathbb E\cos\delta=|\mu_Z|\).

Let \(L=2+\lceil\log_2(8p)\rceil\). Draw \(k\) uniformly from \(0,\ldots,L-1\) and put \(M=2^k\). Independently choose \(m,m'\in\{1,\ldots,M\}\) with probabilities \(2(M+1-j)/(M(M+1))\) at \(j\). These integers have \(O(\log p)\) bits and can be sampled by inverting the quadratic cumulative weight. Conditional on the light word, use three independent bits \(C,C',S\in\{-1,1\}\) of respective means
\[
             \cos\delta,\qquad \cos(m'\delta),\qquad \sin(m\delta).
\]
Their eight-bin probabilities and their first \(Z\)-moments are each linear combinations of at most 27 named characteristic values. This follows by multiplying the three factors \((1+j\,\mathbb E[J\mid h])/2\). Signed coefficients include powers of the known scalar \(z_0\).

**Theorem.** With probability at least \(c/L^2\) over the choice of \(k,m,m'\), these eight bins decrease the expected conditional variance by at least \(c d/L^2\), for an absolute \(c>0\). One can find a window meeting this bound by testing \(O(L^2\log(1/\rho))\) independent proposals with failure probability at most \(\rho\). The gain is
\[
 \Gamma=\sum_j \Pr[j]\big|\mathbb E[Z\mid j]-\mu_Z\big|^2 ,
\]
which is computed at named shifts. A single reference with regularizer \(\lambda\) has squared ridge residual \(1-|\mu_Z|^2/(1+\lambda)\); its certified decrease is \(\Gamma/(1+\lambda)\). A constant phase has \(d=0\) and requires no variance reduction.

## Angular estimate

For each trial define the complex statistic
\[
 W=z_0\left[-2{\bf1}_{C=-1}
       +i\,\frac{L}{M}\,{\bf1}_{C'=-1}S\right].
\]
It is determined by the three outputs and the trial parameters. Write \(s_M(\delta)=\mathbb E_m\sin(m\delta)\) and \(b_M(\delta)=\mathbb E_{m'}[(1-\cos(m'\delta))/2]\). On \((0,\pi)\), \(s_M\ge0\), and on \((-\pi,0)\) it is nonpositive. Indeed for \(x\ne0\bmod 2\pi\),
\[
 \sum_{j=1}^{M}(M+1-j)\sin(jx)
       =\frac{(M+1)\sin x-\sin((M+1)x)}{2(1-\cos x)} .
\]
For \(0\le x\le\pi\), \(|\sin((M+1)x)|\le(M+1)\sin x\), by the finite geometric sum for \(\sin((M+1)x)/\sin x\).

After averaging over the trial choices, the real covariance with \(W\) equals
\[
 \Re\,\mathbb E[\overline{Z-\mu_Z}\,W]
 =\operatorname{Var}(\cos\delta)
  +\mathbb E\left[\sin\delta\,
        \sum_{k=0}^{L-1} 2^{-k} b_{2^k}(\delta)s_{2^k}(\delta)\right].
\]
Every summand in the last product is nonnegative. If \(1/(8p)\le|\delta|<1\), some dyadic \(M\) satisfies \(1\le M|\delta|\le2\). The triangular law places a positive absolute fraction of its mass in \(M/4\le m\le M\). All phases there have magnitude between \(1/4\) and \(2\), and all phases in the full law have the same sine sign. Thus \(|s_M|\) and \(b_M\) are bounded below by positive constants and \(1/M\ge|\delta|/2\). The contribution is at least \(c_1\sin^2\delta\). If \(|\delta|\ge1\), take \(M=1\), giving the same bound since \((1-\cos\delta)/2\) is bounded below.

At most one possible phase lies within \(1/(8p)\) of the center, by the \(p\)-grid spacing. Its contribution to \(\mathbb E\sin^2\delta\) is controlled by a constant multiple of \(\operatorname{Var}(\cos\delta)+\mathbb E[\sin^2\delta\,{\bf1}_{|\delta|\ge1/(8p)}]\). To check this, call its mass \(a\) and its angle \(\delta_0\). If \(a>1/2\), the identity \(\mathbb E\sin\delta=0\) and Cauchy–Schwarz give a contribution of at least \(a^2\sin^2\delta_0/(1-a)\) on the other phases, unless \(a=1\), in which case \(d=0\). If \(a\le1/2\), either mass at least \(1/4\) lies on other points with \(\cos\delta\ge0\), or mass at least \(1/4\) lies on points with \(\cos\delta<0\). In the former case the other points with nonnegative cosine have \(|\sin\delta|\ge 2/(8\pi p)\), which suffices. In the latter case the independent-pair formula for \(\operatorname{Var}(\cos\delta)\) gives at least \(a\cos^2\delta_0/4\). The covariance above is therefore at least \(c_2d\), since \(d=\operatorname{Var}(\cos\delta)+\mathbb E\sin^2\delta\).

The second moment is small on the same scale. The real part of \(W/z_0\) contributes \(2\mathbb E(1-\cos\delta)\). For the imaginary part use \(b_M(\delta)\le\min(1,M^2\delta^2/4)\) and \(S^2=1\). The conditional second moment after averaging the settings is at most \(L\sum_{k=0}^{L-1}\min(2^{-2k},\delta^2/4)\le L^2\delta^2\). On this interval \(\delta^2\le(\pi^2/2)(1-\cos\delta)\), and \(1-|\mu_Z|\le d\). Thus \(\mathbb E|W|^2\le C L^2d\).

## Finding the actual window

The settings are drawn independently of \(Z\). Replace \(Z-\mu_Z\) in the covariance by its conditional mean given those settings and the three outputs. Cauchy–Schwarz now gives
\[
      \mathbb E_{\rm settings}\Gamma
           \ \ge\ \frac{|\mathbb E[\overline{Z-\mu_Z}\,W]|^2}
                          {\mathbb E|W|^2}
           \ \ge\ c_3 d/L^2 .
\]
Each \(\Gamma\le d\) by total variance, proving the theorem by a bounded-mean argument. Verification skips empty bins. If a numerical bin has mass at most \(\epsilon\), its gain term is at most \(4\epsilon\). Thus bounding eight tiny masses pessimistically permits additive precision \(o(d/L^2)\) without division by an arbitrarily small calibrated bin probability. With a factor of slack in the gain threshold the bit costs depend on \(\log(L/d)\), the angular multiplier bit length, and the cost of the inherited kernel. For rotation computation one may instead use the fixed orientation \(1\) if \(|\mu_Z|\) is too small to determine its angle accurately. For example if \(|\mu_Z|<1/4\), the two simple trials with means \(\Re Z,\Im Z\) directly give some gain \(\Omega(1)\): the real and imaginary variances sum to \(d>15/16\), and the larger one gives covariance at least \(d/2\) with its corresponding bit. Otherwise normalizing \(\mu_Z\) is numerically well-conditioned.

This prices one next spectral window under the actual previously fitted law. Unrelated active bins may require different settings. Repeating the construction on many bins requires pricing all of their inherited likelihoods. It proves neither an affordable bound on that collection nor a uniform joint physical prefix contraction. [Integrated regression and its physical prefix budget](INTEGRATED_PHASE_PIVOTS.md)

## A deterministic window removing a constant fraction

There is a single larger window with \(\Gamma\ge c d\) for an absolute constant \(c>0\), regardless of the initial variance. It has \(O(\log p)\) possible outcomes. Their marked integrals use \(\exp(O((\log\log(4p))^2))\) named characteristic values, including on any named shift. This selects a spectral window from the input and the named failed score before choosing a spectral outcome. The logarithm of \(1/d\) enters only through numerical precision. Here is the construction.

**Sparse interval averages.** For \(M=2^k\) put \(f_M(z)=M^{-1}\sum_{j=0}^{M-1}z^j\) on the unit circle. For every \(0<\tau<1/2\) there is a deterministic multiset of indices \(A_M\) in \([0,M-1]\) such that the positive probability polynomial \(a_M(z)=\mathbb E_{j\in A_M}z^j\) satisfies \(\sup_{|z|=1}|a_M(z)-f_M(z)|\le\tau\). Its construction takes \(\exp(O(\log(k+2)\log((k+2)/\tau)))\) operations with polynomial bit heights in \(k,\log(1/\tau)\). Take \(a_1=1\).

For \(k>0\), the independent choices at \(k\) bit sites have exponents \(0,2^j\) at site \(j\). Pad with duplicated zero sites up to a power-of-two number \(k'<2k+1\) of sites. Merge the frequency lists on a balanced tree. At each level they have the same size \(2^\ell\). In place of all pairs from two lists \(A,B\), write \(A_i+B_{i\oplus u}\) with \(i\) uniform in \(\mathbb F_2^\ell\) and \(u\) running over a deterministic multiset of bias at most \(\tau/(2k')\). In the Walsh basis this shift-average operator is one on constants and has all other eigenvalues of magnitude at most that bias. Thus the average product of any two functions of the indices with modulus at most one differs from the product of their independent means by at most the bias, by Cauchy–Schwarz. Apply this simultaneously to the complex exponentials at any angle. Errors add across the internal merges since each partial mean has modulus at most one.

To construct the shifts take a field of order \(Q=2^b\ge 2k'\ell/\tau\), at most twice that bound. For uniform \(x,y\) in the field set \(u_j=\operatorname{Tr}(xy^j)\), \(0\le j<\ell\). Every nonconstant Walsh character averages to zero over \(x\) unless its nonzero polynomial of degree at most \(\ell-1\) vanishes at \(y\). This proves the bias bound. An irreducible binary polynomial of degree \(b\) can be found by enumeration with polynomial cost in \(Q\). The new index dimension is \(\ell+2b\). Over \(O(\log(k+2))\) levels this gives the asserted list bound. The completed list consists of actual \(k\)-bit indices. The bound is simultaneous for continuum angles and requires no prime-size validation.

We also need the positive triangular distribution used in the first proof. Weight each sampled \(j\) by \(1-j/M\), normalize, and take the imaginary part of the mean of \(z^{j+1}\). Denote the resulting function by \(\tilde s_M(\delta)\) at \(z=e^{i\delta}\); it always lies in \([-1,1]\). It approximates \(s_M(\delta)\) uniformly to \(C\tau\). To verify this, put \(E=a_M-f_M\). On a circle of radius \(1/M\) about any unit point, \(|E|\le e\tau\): inside the unit circle use the maximum-modulus principle and outside use it on the reversed polynomial, giving \(|E(z)|\le|z|^{M-1}\tau\). Cauchy's derivative estimate now gives \(\sup_{|z|=1}|E'(z)|\le eM\tau\). The unnormalized weighted averages therefore differ by at most \((1+e)\tau\), by the formula \(z(E-zE'/M)\). The true mean of \(1-j/M\) is at least \(1/2\). Taking \(\tau\) sufficiently small proves the normalized bound.

**A pointwise positive partition.** Use the same dyadic scales up to \(2^{L-1}\), choosing \(\tau=\min(c_0,1/(4\sqrt L))\) with a sufficiently small absolute constant \(c_0>0\). At a spectral point of angle \(\delta\) give scale \(M\) probability
\[
          w_M(\delta)=\tfrac14 |a_M(e^{i\delta})|^2
                                  \sin^4(M\delta/2).
\]
These nonnegative probabilities sum to at most one at every point. Indeed \(|f_{2M}|^2=|f_M|^2\cos^2(M\delta/2)\), so the sum of \(|f_M|^2\sin^4(M\delta/2)\) telescopes by comparison with the squared-sine version to at most one. The bound \(|a_M|^2\le2|f_M|^2+2\tau^2\) now gives \(\sum_M w_M\le(2+2L\tau^2)/4<1\). Add one leftover outcome. If a scale is selected emit a sign \(S\) of conditional mean \(\tilde s_M(\delta)\). Emit also the independent real bit \(C\) with mean \(\cos\delta\), including on the leftover branch. These are \(4L+2\) possible outcomes. Each likelihood is an explicitly bounded nonnegative Laurent polynomial in \(e^{i\delta}=\bar z_0 Z\); the leftover uses \(1-\sum_Mw_M\). Each marked probability or first \(Z\)-moment is therefore priced by the claimed sparse list of named shifts, even at the largest scale.

**Variance gain.** Given the outcome, estimate \(Z-\mu_Z\) by
\[
 W=z_0\left[-2{\bf1}_{C=-1}
       +i\,{\bf1}_{\text{a scale selected}}\frac{S}{M}\right],
\]
where the imaginary term is zero on the leftover branch. At any angle,
\[
 \sum_M w_M/M^2
   \le C\sum_M \min(M^{-2},M^2\delta^4)
   \le C'\delta^2 .
\]
The last inequality sums a rising and a falling geometric progression at \(M=1/|\delta|\). In particular \(\sum_M w_M/M\le C''|\delta|\) by Cauchy–Schwarz. The second moment of \(W\) is \(O(d)\), by the same real-part estimate and the bound on \(\mathbb E\delta^2\) from the first proof.

First use the exact \(s_M\) as the imaginary sign mean in the covariance. All \(\sin\delta\,s_M(\delta)\) are nonnegative. On the matching scale \(1\le M|\delta|\le2\), the geometric formula gives
\[
 |f_M(e^{i\delta})|=\frac{|\sin(M\delta/2)|}{M|\sin(\delta/2)|}
                     \ge\sin(1/2).
\]
Thus \(w_M\) is bounded below by an absolute positive constant. At \(|\delta|\ge1\), \(M=1\) has the same property. The angular covariance argument above, including its treatment of the possible single point within \(1/(8p)\) of the center, yields
\(\Re\mathbb E[\overline{Z-\mu_Z}\,W]\ge c_1 d\).
Replacing \(s_M\) by the actual \(\tilde s_M\) changes this expectation by at most
\[
 C\tau\,\mathbb E\!\left[|\sin\delta|\sum_M w_M/M\right]
       \le C'\tau\,\mathbb E\delta^2
       \le C''\tau d .
\]
The chosen \(c_0\) can keep half the lower bound. Finally project the covariance onto the outcome sigma field. Since \(W\) depends only on the output, Cauchy–Schwarz bounds the explained variance below by \(c_2 d^2/\mathbb E|W|^2\ge c d\). All estimators in this proof are for analysis; the algorithm computes the marked probabilities directly. For \(O(L)\) numerical bins the tiny-bin bound used earlier applies at precision \(o(d/L)\).

The same construction works during a conditioned branch whenever its named kernels are affordable. Products of a logarithmic number of these likelihoods still use quasipolynomially many named shifts when \(\log p=\operatorname{poly}(n)\). Repeated conditioning also creates multiple physical contexts. A constant relative decrease for one named phase in each such context does not bound their total number on an unrestricted input.

## Precision on a diffuse native light law

The number of posterior labels can matter even when the integrated light response already gives excellent native/foreign separation. On a typical dense native prime this can be seen for the actual light ball before choosing any pivot. Use the prime interval, coefficient metric, entropy function \(H\), and first-shell cap \(B=\mu\) from the [dense physical-width proof](DENSE_PHYSICAL_PHASE_WIDTH.md#uniformly-many-labels-on-two-half-coordinate-sets). Put \(p\asymp e^{cn}\) and choose \(b_*\) with \(H(b_*)=c\). The one-coordinate tilted energy has strictly positive variance, hence \(H'\) strictly decreases and \(H\) is strictly concave, with \(H(0)=0\) by continuity. Thus \(H(b_*/2)>c/2\). Choose fixed \(b<b_*\) sufficiently close that \(H(b/2)>c/2+2\epsilon\) for some fixed \(\epsilon>0\). On all but an exponentially small fraction of the interval primes, \(B>bn\) by the norm charging argument in that proof. The actual light ball of radius squared \(\lceil B/2\rceil\) therefore has cardinality \(N\ge e^{(c/2+\epsilon)n}\). Its native residue multiplicities are at most \(2n+1\), by the [integer obtuse-set argument](QUADRATIC_PHASE_ALLOCATION_TEST.md).

For two independent uniform dilations \(t_1,t_2\in\mathbb F_p\), form the law \(\nu\) of the sum of the two dilated light residues as in the integrated regression. At each nonzero Fourier frequency, the mean squared modulus of one light factor is at most \((2n+1)/N\), by averaging over the dilation. Independence and Parseval give
\[
  \mathbb E_{t_1,t_2}\,p\sum_{h\in\mathbb F_p}|\nu(h)-1/p|^2
       \le (p-1)((2n+1)/N)^2
       =e^{-\Omega(n)} .
\]
Consequently with probability \(1-e^{-\Omega(n)}\) the light law has total variation distance \(e^{-\Omega(n)}\) from uniform, by Markov and Cauchy–Schwarz. Adding more independent light sums can only decrease this distance. The event holds simultaneously for every prospective nonzero score difference because multiplication by one permutes the prime field.

For any resulting posterior window, including an adaptive sequence, let \(K\) bound the number of its terminal outcomes. Write \(z_j=\mathbb E[Z\mid j]\). For a uniform prime-grid phase, any Euclidean disk of radius \(r\le 1/4\) contains at most \(1+Cpr\) grid points. Indeed all the captured phases lie within chordal distance \(2r\) of one of them, and their angular separation is \(2\pi/p\). Therefore the union of the \(K\) disks about the \(z_j\) of radius \(r=c_1/K\), with a sufficiently small absolute \(c_1\), contains less than half the uniform mass when \(K\le p/8\). Under the displayed near-uniform event at least a third of the actual mass lies outside the union, independently of the choice of centers. Every such phase has squared error at least \(r^2\) whichever label is output. In particular
\[
               \sum_j p_j\operatorname{Var}(Z\mid j)
                   \ \ge\ c_2/K^2 .
\]
The conclusion holds even if the window is designed using the entire input law and adaptive pricing is free. It concerns approximation by one conditional mean per output for a single reference character. It leaves open a joint contraction that uses cancellation after combining the outputs, several fitted references in each bin, or a physical window that already excludes many score pairs.
