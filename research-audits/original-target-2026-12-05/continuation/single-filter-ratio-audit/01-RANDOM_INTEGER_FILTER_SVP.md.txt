# Exact SVP with bounded integer random filters in a supplied coefficient chart

Let \(n\ge2\) be dyadic, \(R=\mathbb Z[X]/(X^n+1)\), and \(M_f\) the negacyclic coefficient multiplication matrix of \(f\in R\). Use the supplied coefficient coordinates of \(R\), or a supplied lattice \(p\mathbb Z^n\subseteq L\subseteq\mathbb Z^n\) in these coordinates with known \(p\). The exact rational Gram on the ambient chart is available. For a principal ideal \(fR\) with the ordinary coefficient metric, its basis of rotations of \(f\) supplies this chart with \(L=R\) and Gram \(M_f^{\mathsf T}M_f\). An arbitrary HNF basis of \(fR\) without its generator does not by itself supply the same chart.

**One filter.** Let the coefficients of \(f\) be independent integers in \([-K,K]\) for a fixed \(K\), each having two different atoms of probability at least a fixed \(\rho>0\). Their laws and means may vary across the coordinates. For \(H=M_f^{\mathsf T}M_f\), with probability \(1-O_{K,\rho}(\log\log n/\log n)\),
\[
  \chi(H)=\left(\frac{\operatorname{Tr}H}{n}\right)
               \left(\frac{\operatorname{Tr}H^{-1}}{n}\right)
                        = O_{K,\rho}(\log n).
\]
For centered identically distributed coefficients of nonzero variance, \(\chi(H)/\log n\to1\) in probability, with natural logarithms. On every nonsingular input the algorithm gives the exact first shell and witnesses for all successive minima. Its deterministic bit cost on the displayed high-probability set is
\[
             n^{O_{K,\rho}(1+p^2\log n)}
                    \operatorname{poly}(\text{input bits}).
\]
For fixed \(p\) this is classical quasipolynomial bit time with probability tending to one. These are bounds on fractions of inputs. They do not assert an expected running time after an unrestricted fallback.

**Several filters.** Let \(s\ge2\) be fixed, and let all coefficients of \(f_1,\dots,f_s\) be independent draws from a fixed centered, nonconstant bounded integer law. Set \(H=\sum_a M_{f_a}^{\mathsf T}M_{f_a}\). Then \(\chi(H)\to s/(s-1)\) in probability, so for fixed \(p\) the same deterministic enumeration runs in polynomial bit time with probability tending to one. On \(L=R\), with probability tending to one the entire first shell consists of the \(2n\) signed coefficient axes. Both conclusions have deterministic, exact certificates on the input Gram. The result extends the earlier two-filter Gaussian axis-shell theorem to bounded integer laws, for which the Fourier evaluations are dependent. [Previous Gaussian result and deterministic certificate](research-audits/original-target-2026-12-05/continuation/CONVOLUTION_COHERENCE_SVP.md)

## A small-ball bound uniform over all primitive frequencies

Let \(\omega=e^{\pi i a/n}\), \(a\) odd, and \(Z=n^{-1/2}\sum_{j<n}f_j\omega^j\). For all \(1/n\le t\le1\) and \(z\in\mathbb C\),
\[
                       \Pr(|Z-z|\le t)\le C_{K,\rho}t^2.            \tag{1}
\]
Write \(\Phi(\xi)=\mathbb E e^{i\langle\xi,Z\rangle}\), using the usual Euclidean real scalar product on the complex plane, \(r=|\xi|\) and \(u=r/\sqrt n\). For a coefficient \(Y\), choose atoms at integer distance \(d\in[1,2K]\). Expanding \(|\mathbb E e^{ivY}|^2=\mathbb E\cos(v(Y-Y'))\) for an independent copy shows
\[
       |\mathbb E e^{ivY}|\le
       \exp[-c_\rho\,\operatorname{dist}(dv,2\pi\mathbb Z)^2].
\]
The projected arguments of the independent coefficients are \(u\cos\theta_j\). Modulo \(\pi\) their angles form an equally spaced grid of \(n\) points with arbitrary common offset. This uses \(\gcd(a,n)=1\). Put \(a_0=1/(10K)\). If \(u\le a_0\) there is no wrap in the displayed distance, and \(\sum_j\cos^2\theta_j=n/2\) gives \(|\Phi(\xi)|\le e^{-c r^2}\).

For \(a_0\le u\le3\sqrt n\), take an interval near the perpendicular direction on which \(u|\cos\theta|\in[a_0/4,a_0/2]\). Its length is at least \(a_0/(4u)\) since cosine is 1-Lipschitz. At least \(c_K n/u\) grid points lie in this interval for all sufficiently large \(n\), since \(n/u\ge\sqrt n/3\). For each, even if the selected atom gaps differ, \(d u|\cos\theta_j|\) is bounded away from zero and below \(\pi\). Hence throughout these intermediate frequencies,
\[
                    |\Phi(\xi)|\le \exp(-c_{K,\rho} n/u)
                                      \le e^{-c'_{K,\rho}\sqrt n}. \tag{2}
\]
For an explicit smoothing argument, \(g(s)=(\sin s/s)^2\) is bounded below by an absolute positive constant on \([-1,1]\), and its Fourier transform is bounded and supported in \([-2,2]\). Majorize the indicator of the radius-\(t\) ball at \(z\) by a constant times the product of the two translated, scaled copies of \(g\). Fourier inversion gives
\[
                \Pr(|Z-z|\le t)\le C t^2\int_{|\xi|\le3/t}|\Phi(\xi)|\,d\xi .
\]
The small-frequency Gaussian is integrable, and (2) gives at most \(O(n^2)e^{-c'\sqrt n}\) in the remaining disk, since \(3/t\le3n\). Enlarging the constant for the finitely many small \(n\) proves (1). This proof exploits the exact dyadic frequency grid. Related characteristic-function small-ball estimates for random trigonometric polynomials address more general angles and the continuous circle. [Cook and Nguyen](https://discreteanalysisjournal.com/article/28985-universality-of-the-minimum-modulus-for-random-trigonometric-polynomials)

## From small balls to exact enumeration

Write \(Z_j=f(\omega_j)/\sqrt n\) at the \(n\) roots of \(X^n+1\). By (1) and the union bound, with probability \(1-O(1/n)\) all \(|Z_j|>1/n\). In particular \(H\) is positive definite there. For each \(j\), integrate (1) over the inverse-square tail between 1 and \(n^2\) to obtain
\[
               \mathbb E\min(n^2,|Z_j|^{-2})\le1+C\log(n^2).
\]
The clipping defines the summand even when \(Z_j=0\). Linearity of expectation and Markov's inequality bound the average of the clipped summands by \(O(b_n\log n)\) with failure \(O(1/b_n)\), for any \(b_n\ge1\); on the simultaneous event there is no clipping. This already gives the quasipolynomial result with a slowly diverging extra factor \(b_n\) in the exponent. Parseval gives \(n^{-1}\sum_j |Z_j|^2=n^{-1}\sum_k f_k^2\le K^2\). The eigenvalues of \(H\) are \(n|Z_j|^2\), so their common factor \(n\) cancels out of \(\chi(H)\). As a control on the hypotheses, \(f=1+\cdots+X^{n-1}\) is a possible sign input and \(1/f=(1-X)/2\) in the cyclotomic field. Here \(\chi=n/2\), and for \(n>4\) the physical word \((1-X)f=2\) already beats the energy \(n\) of \(f\).

The enumeration step is the supplied-primal-and-dual-basis use of Fincke–Pohst. Rotation makes all coordinate axes have squared \(H\)-cost \(T=\operatorname{Tr}H/n\), and all dual coordinate covectors have squared cost \(d=\operatorname{Tr}H^{-1}/n\). Thus \(p^2T\) covers independent words \(p e_j\) of \(L\). In the reversed primal basis every Gram–Schmidt length is at least \(1/\sqrt d\), by duality. At each row, a displacement \(m\ne0\) from its nearest-integer choice costs at least \(m^2/(4d)\). Each visited prefix has total absolute displacement at most \(4dp^2 T\). Encoding its level and its signed nonzero displacements bounds the total by \((n+1)(2n+1)^{\lfloor4p^2\chi\rfloor}\) feasible nodes. Test original membership at leaves, sort by exact energy and keep independent vectors. Trace, inverse, membership and enumeration use exact rational arithmetic of polynomial bit length per node. The input test for \(\chi\) is also exact. The random-input contribution is the reciprocal spectral estimate; the enumeration algorithm and its deterministic certificate are established. [Fincke and Pohst, Corollary 3.17](https://doi.org/10.1090/S0025-5718-1985-0777278-8) · [Orbit enumeration and bit costs](DUAL_ORBIT_TRACE_SVP.md) · [Trace-product criterion on native sublattices](SCALAR_GRAPH_CODE_SVP.md)

## Concentration at the logarithmic scale for one filter

Put \(\Lambda_j=|Z_j|^2,\ t_* = n/(\log n)^2\), and \(S_t=n^{-1}\sum_j e^{-t\Lambda_j}\). The longer gain from concentration is needed only through \(1\le t\le t_*\). All constants in this section depend only on \(K,\rho\).

For one frequency, or two different nonconjugate frequencies, collect the real and imaginary evaluation coordinates into \(W\in\mathbb R^m\), \(m=2\) or 4. Thus \(W=n^{-1/2}\sum_i f_i v_i\), where the sine/cosine rows satisfy \(\sum_i v_i v_i^{\mathsf T}=nI_m/2\) and \(\|v_i\|\le\sqrt2\). Orthogonality follows by summing geometric series: a nonconjugate pair gives neither equal nor opposite angles modulo \(2\pi\). Uniform nondegeneracy gives upper and positive lower bounds on all \(\operatorname{Var} f_i\). Both the covariance \(\Sigma\) of \(W\) and the matrix formed by deleting its cross-covariance blocks therefore have eigenvalues in a fixed positive interval.

Let \(\mu_W=\mathbb EW\). On \(|\xi|\le c_0\sqrt n\), with \(c_0>0\) sufficiently small, Taylor expansion of the centered coefficient characteristic functions gives
\[
 \left|\mathbb E e^{i\xi\cdot W}-
           e^{i\xi\cdot\mu_W-\xi^{\mathsf T}\Sigma\xi/2}\right|
       \le C n^{-1/2}|\xi|^3 e^{-c|\xi|^2}.                       \tag{3}
\]
Indeed the single-coordinate log error after the quadratic term is at most \(C|\xi\cdot v_i/\sqrt n|^3\); summing gives \(O(|\xi|^3/\sqrt n)\). The centered logarithms exist in this disk, and their real parts after summing are bounded by \(-c|\xi|^2\), using the characteristic-function estimate from (1) at small arguments. The Gaussian log has the same real-part bound. Integrating the exponential along the line segment between the two logs retains the displayed Gaussian factor, even when the total log error is larger than one. The factor \(e^{i\xi\cdot\mu_W}\) has modulus one.

For a pair \(a,b\), let \(R_{ab}\) be the \(2\times2\) cross-covariance of its two real evaluation vectors. In the four-dimensional Gaussian comparison, replacing \(\Sigma\) by its block diagonal changes the characteristic function by at most \(C\|R_{ab}\||\xi|^2 e^{-c|\xi|^2}\), by interpolation of the covariance matrices. The same log estimate compares the product of the actual two marginal characteristic functions with the block-diagonal Gaussian. The mean phases agree in all comparisons. Although the coefficient variances may differ,
\[
                n^{-2}\sum_{a,b}\|R_{ab}\|=O(n^{-1/2}).
\]
Indeed the entries are linear combinations of the normalized discrete Fourier coefficients of the bounded variance sequence at lags \(a-b\) and \(a+b+1\bmod n\), for roots \(\omega_a=e^{(2a+1)\pi i/n}\). Each lag occurs \(n\) times, and the sum of the squared Fourier coefficients is \(O(1)\) by Parseval. Cauchy–Schwarz gives the stated average.

The Fourier transform of \(e^{-t|z|^2}\) in \(m\) real dimensions is a constant times \(t^{-m/2}\exp(-|\xi|^2/(4t))\). Its integrated mass outside \(|\xi|\le c_0\sqrt n\) is \(O(\exp(-c'n/t))\) for \(1\le t\le t_*\), in both dimensions. Inside that disk the polynomial times Gaussian errors in (3) are integrable. Thus the one-frequency heat expectation is \(O(1/t)+O(e^{-c'n/t})\). For identically distributed centered coefficients standardized to variance one, the normal has covariance \(I_2/2\), giving the more precise expectation
\[
             (1+t)^{-1}+O(n^{-1/2}/t)+O(e^{-c'n/t}).
\]
For a nonconjugate distinct pair, integrating the joint-minus-product bound gives absolute covariance of the two heat functions at most \(C(n^{-1/2}+\|R_{ab}\|)/t^2+O(e^{-c'n/t})\). For equal or conjugate indices, use the marginal upper bound. There are at most \(2n\) ordered pairs of the latter types. Hence
\[
        \operatorname{Var} S_t
          \le C\bigl((nt)^{-1}+n^{-1/2}t^{-2}+e^{-c'n/t}\bigr).    \tag{4}
\]
By the triangle inequality in \(L^2\), the standard deviation of \(\int_1^{t_*} S_t\,dt\) is at most the integral of the square root of (4). This is
\[
        O\!\left(\sqrt{t_*/n}+n^{-1/4}\log t_*+
                                t_*e^{-c'n/(2t_*)}\right)=o(1).
\]
Its mean is \(O(\log n)\) in general, and \(\log t_*+O(1)\) in the standardized centered i.i.d. case.

To restore the full reciprocal, put \(v_0=1/(n\log n)\). By (1) the chance any \(\Lambda_j<v_0\) is \(O(1/\log n)\). On the complementary event, each missing contribution is at most \(1+e^{-t_*\Lambda_j}/\Lambda_j\). Uniformly in \(j\),
\[
  \mathbb E\left[\frac{e^{-t_*\Lambda_j}}{\Lambda_j}
                         \mathbf1_{\Lambda_j\ge v_0}\right]
                    =O(1+\log(1/(t_*v_0)))=O(\log\log n).
\]
Indeed, between \(v_0\) and \(1/t_*\), each doubling interval costs \(O(1)\) by (1). Above \(1/t_*\) and below one, the corresponding costs are bounded by \(C e^{-2^r}\) on successive doubling intervals, again by (1); above one the integrand is bounded by one. Constants in (1) can be adjusted for the fixed variance standardization. Markov's inequality at \(\log n\), Chebyshev's inequality for the truncated heat integral, and Parseval now give the claimed failure bound. In the standardized i.i.d. case the same argument at \(\delta\log n\) for any fixed \(\delta>0\) gives \(n^{-1}\sum_j\Lambda_j^{-1}/\log n\to1\) in probability. The forward average tends to one by the ordinary law of large numbers. Their product proves the sharp \(\chi/\log n\) limit; common scaling by the variance cancels.

## Several independent bounded integer filters

Normalize all coefficient variables by their common standard deviation for this proof, and divide the resulting Gram by \(n\); this is a common scalar on the original metric. Write \(Z_{aj}=f_a(\omega_j)/(\sqrt n\,\operatorname{sd}(f_{a0}))\), \(Z_j=(Z_{1j},\ldots,Z_{sj})\), and \(\Lambda_j=\sum_a|Z_{aj}|^2\) for the normalized eigenvalues. Rescaling the constants in (1) gives \(\Pr(|Z_{aj}|\le t)\le C t^2\) for \(1/n\le t\le1\). If the rescaling moves \(t\) below the previously proved lower endpoint, monotonicity from that endpoint costs just a constant depending on the law. Independence across filters yields
\[
           \Pr(\Lambda_j\le t)\le C_s t^s\qquad(n^{-2}\le t\le1).
                                                                    \tag{5}
\]
In particular no \(\Lambda_j\le n^{-2}\) occurs with probability \(1-O(n^{1-2s})\).

At every frequency, \(Z_j\) converges to \(s\) independent standard circular complex Gaussians. The convergence is uniform in the frequency when tested against any fixed bounded continuous function. To see it, take any sequence of selected frequencies. In each filter the real and imaginary parts are a sum of independent centered real two-vectors with each norm \(O(1/\sqrt n)\). Their covariance sum is exactly \(I_2/2\), by \(\sum_{k<n}\omega_j^{2k}=0\). The fixed-dimensional triangular-array central limit theorem applies by its bounded-summand condition; a subsequence argument gives uniformity. Independent filters give the joint \(2s\)-dimensional statement. The limiting squared length has density \(x^{s-1}e^{-x}/(s-1)!\) on \(x>0\), with inverse mean \(1/(s-1)\).

The forward diagonal \(T_n=n^{-1}\sum_j\Lambda_j\to s\) in probability by Parseval and the ordinary law of large numbers. Each nonzero forward lag \(n^{-1}\sum_j\cos(k\arg\omega_j)\Lambda_j\) has mean zero and is a sum of signed coefficient autocorrelations divided by \(n\). Changing a single bounded coefficient alters at most two products in its filter's autocorrelation at that lag, so its change is \(O(1/n)\). The bounded-differences inequality, followed by a union over the \(n-1\) lags, shows their maximum absolute value tends to zero in probability.

### Uniform estimates for inverse lags

For \(\delta>0\) fixed put \(\psi_\delta(z)=1/(\delta+\|z\|^2)\) on \(\mathbb R^{2s}\). For real \(|w_j|\le1\) define
\[
                         Y=\frac1n\sum_j w_j\psi_\delta(Z_j).
\]
There is a uniform fourth-moment estimate \(\mathbb E(Y-\mathbb E Y)^4\le C_{\delta,s}/n^2\), with a constant also depending on the fixed coefficient law. In fact the real gradient and Hessian of \(\psi_\delta\) are bounded by constants depending only on \(\delta,s\). The Fourier map from the real normalized input coefficients to the entire complex array \(Z\) is an isometry for the ordinary sums of squared coordinate moduli. Hence \(\|\nabla Y\|^2\le C_\delta/n\) by the chain rule. A change of one real input coordinate moves its entry in each frequency with derivative of norm exactly \(1/\sqrt n\), so \(|\partial_i^2Y|\le C_\delta/n\). Both inequalities hold at every real input. Taylor's theorem for changing only the \(i\)-th coordinate to another possible value, a bounded displacement, gives
\[
                 \sum_i\sup_{x_i'}|Y(x)-Y(x^{(i)})|^2\le C_\delta/n, \tag{6}
\]
using \(\sum_i|\partial_i Y|^2\le C_\delta/n\) and the fact that there are only \(sn\) input coordinates.

For completeness, let \(U=Y-\mathbb E Y\), and let \(U^{(i)}\) denote independent resampling at \(i\). The Efron–Stein inequality and (6) give \(\mathbb E U^2\le C_\delta/(2n)\). Apply the same inequality to \(U^2\). By exchangeability of \((U,U^{(i)})\),
\[
 \begin{split}
 \operatorname{Var}(U^2)
 &\le \tfrac12\sum_i\mathbb E (U-U^{(i)})^2(U+U^{(i)})^2\\
 &\le 2\mathbb E\!\left[U^2\sum_i
                  \mathbb E((U-U^{(i)})^2\mid x)\right]
 \le (2C_\delta/n)\mathbb E U^2 .
 \end{split}
\]
Adding \((\mathbb E U^2)^2\) proves the fourth-moment estimate. This step allows all \(n\) inverse lags to be treated at once without assuming independent eigenvalues. [Steele's Efron–Stein inequality](https://doi.org/10.1214/aos/1176349952)

Use the \(n\) weight vectors \(w_j=\cos(k\arg\omega_j)\), \(0\le k<n\). Their means over \(j\) are one for \(k=0\) and zero otherwise. For fixed \(\delta\), the uniform marginal central limit theorem makes the means of the nonzero smoothed lags \(o(1)\), uniformly in \(k\), and sends the zero lag's mean to \(\mathbb E(\delta+\Lambda)^{-1}\) for \(\Lambda\) with the displayed gamma density. The fourth-moment estimate and a union bound make the maximum difference of these smoothed lags from their respective means \(o_{\mathbb P}(1)\).

To remove smoothing, write \(X_j=\min(n^2,\Lambda_j^{-1})\). By (5), for fixed \(D\ge1\),
\[
    \sup_j \mathbb E[X_j\,\mathbf1_{X_j>D}]\le C_s D^{1-s}.
\]
Indeed both \(D\Pr(X_j>D)\) and the tail integral from \(D\) to \(n^2\) have this bound. On the event all \(\Lambda_j>n^{-2}\), the true inverse equals \(X_j\). Its difference from \((\delta+\Lambda_j)^{-1}\) is at most \(\delta D^2\) if \(X_j\le D\), and at most \(X_j\) otherwise. The single **unweighted** average of these absolute errors bounds the discrepancy of every Fourier lag because \(|w_j|\le1\). First take \(D\) large, then \(\delta\) small, then \(n\) large. Markov's inequality on the average tail proves that the maximum nonzero inverse lag tends to zero in probability, while the diagonal \(d_n\) tends to \(1/(s-1)\). Together with \(T_n\to s\), this proves the trace-product assertion. Rescaling the original integer Gram has no effect on its trace product.

### Identifying the whole free-module shell

For any positive scalar negacyclic Gram write \(T,d\) for its constant primal and inverse diagonals and \(a,c\) for the respective largest absolute off-diagonal entries. The two-filter certificate from the Gaussian case applies to any numerical Gram: if \(T(d+2c)<3\) and \(2a<T\), then the only integral vectors of positive squared energy at most \(T\) are the signed coefficient axes. To verify it, put \(m=\sum x_i^2\). Cauchy–Schwarz gives
\[
 m^2\le (x^{\mathsf T}Hx)(x^{\mathsf T}H^{-1}x)
       \le T\bigl[(d-c)m+c\|x\|_1^2\bigr]\le T[(d-c)m+c m^2],
\]
where the last inequality uses integrality. Since \(d\ge c\), the first strict test gives \(Tc<1\) and then \(m<3\). The case \(m=2\) is a signed sum of two different axes of energy at least \(2(T-a)>T\). This leaves exactly \(m=1\). [Original deterministic certificate](research-audits/original-target-2026-12-05/continuation/CONVOLUTION_COHERENCE_SVP.md)

In our normalized ensemble \(T\to s,\ d\to1/(s-1),\ a,c\to0\) in probability. Because \(s/(s-1)\le2<3\), both strict tests pass with probability tending to one. The tests are invariant under common scaling and use rational arithmetic on the original integer Gram. The shell statement uses the free chart \(L=R\); the polynomial enumeration conclusion continues to apply to any supplied \(p\mathbb Z^n\subseteq L\subseteq\mathbb Z^n\) for fixed \(p\), even when \(L\) was chosen after observing the filters.

For the free module with at least two filters there is also a **hidden-chart quantum quasipolynomial** consequence. Let \(\mu,\mu^\#\) be the primal and dual squared minima and \(g=(\det H)^{1/n}\). The coordinate axes and their duals give \(\mu\mu^\#\le\chi\), independent of how the marked Gram is subsequently scrambled. Hence \(\min(\mu/g,g\mu^\#)\le\sqrt{\chi}\to\sqrt{s/(s-1)}\le\sqrt2\) as an upper bound in probability. This passes the earlier rank-one trace cutoff \(1.733458\ldots\) with fixed slack, while the product stays bounded. Applied directly to the scrambled Gram and its scalar action, the existing bounded-error quantum theorem returns both first shells in \(n^{O(\log n)}\operatorname{poly}(\text{input bits})\) time on a fraction tending to one. [Short-orbit theorem on either side of trace duality](DUAL_ORBIT_TRACE_SVP.md)

## The true dual minimum for one centered i.i.d. filter

For one centered i.i.d. bounded integer filter, normalize the eigenvalues to \(\Lambda_j=|f(\omega_j)|^2/(n\,\operatorname{Var}f_0)\), writing \(H_0\) for the resulting Gram. With probability tending to one, the squared minimum of \((\mathbb Z^n,H_0^{-1})\) lies between \(c\log n\) and \(C\log n\) for absolute \(c,C>0\). The upper bound comes from the coordinate dual vector. The lower bound applies to every nonzero integral covector, regardless of its acquisition.

In the smooth-lag proof take \(\delta=n^{-1/32}\) and use one filter. The derivative bounds can be tracked explicitly: \(\|\nabla\psi_\delta\|_\infty=O(\delta^{-3/2})\) and \(\|\nabla^2\psi_\delta\|_\infty=O(\delta^{-2})\). Thus (6) is \(O(\delta^{-4}/n)\) and its fourth-moment consequence is \(O(\delta^{-8}/n^2)\), with constants depending on the coefficient law. For the \(n\) lag choices, Markov's inequality at \(n^{-1/8}\) gives simultaneous deviations at most \(n^{-1/8}\) with failure \(O(n^{-1/4})\).

For the corresponding means use
\[
        \mathbb E(\delta+\Lambda_j)^{-1}
                      =\int_0^\infty e^{-\delta t}\mathbb E e^{-t\Lambda_j}\,dt.
\]
Uniformly in \(j\) this differs from \(\int_0^\infty e^{-\delta t}(1+t)^{-1}\,dt\) by \(O((\log n)/\sqrt n)\). On \(1\le t\le t_*\) this is the one-frequency heat-function comparison above. On \(0<t<1\) the same Fourier integral for the error in (3) has the stronger bound \(O(t^{3/2}/\sqrt n)+O(e^{-c n/t})\), by scaling the Fourier Gaussian. Beyond \(t_*\) the common bound \(\delta^{-1}e^{-\delta t_*}\) is negligible. The comparison integral equals \(\log(1/\delta)+O(1)\). Hence, with probability tending to one, \(B_\delta=(H_0+\delta I)^{-1}\) has constant diagonal \((\log n)/32+O(1)\) and all off-diagonal entries of magnitude at most \(2n^{-1/8}\).

Write \(m=\sum_i b_i^2\) for a nonzero integer vector. For \(m\le n^{1/8}\), using \(\|b\|_1\le m\) gives
\[
    b^{\mathsf T}H_0^{-1}b\ge b^{\mathsf T}B_\delta b
                    \ge [(\log n)/32-O(1)]m-2n^{-1/8}m^2
                    \ge [(\log n)/32-O(1)]m .
\]
For \(m>n^{1/8}\), Hoeffding's inequality on each centered bounded real and imaginary Fourier sum gives \(\max_j\Lambda_j=O(\log n)\) with probability tending to one, by a union bound. Consequently \(b^{\mathsf T}H_0^{-1}b\ge m/O(\log n)\gg\log n\) in this range.

The primal squared minimum stays between two absolute positive constants with probability tending to one. The coordinate axis supplies the upper bound \(1+o_{\mathbb P}(1)\). For the lower bound, for each nonzero \(x\in R\) its field norm is a nonzero integer. AM–GM gives \(x^{\mathsf T}H_0x\ge(\prod_j\Lambda_j)^{1/n}|N(x)|^{2/n}\), and the geometric mean tends in probability to \(e^{-\gamma}\), where \(\gamma\) is Euler's constant. To verify the latter, a bounded continuous truncation of \(\log\Lambda_j\) averages to its exponential-law expectation in probability. The one- and two-frequency bounded triangular-array central limit theorem gives this by the second moment: distinct nonconjugate evaluations have uncorrelated real rows, hence independent Gaussian limits, uniformly over choices of such pairs by a subsequence argument. The \(O(n)\) equal or conjugate pairs have vanishing contribution to the averaged variance. The positive omitted log tail is uniformly negligible by the bounded-summand subgaussian estimate. For the negative tail, use (1) down to squared threshold \(v_0=1/(n\log n)\) and exclude any smaller \(\Lambda_j\) with probability \(O(1/\log n)\). The expected truncated contribution from \(v_0\le\Lambda_j\le d<1\) is \(O(d(1+|\log d|))\) by integrating the small-ball bound. Thus the limiting mean log is \(\int_0^\infty e^{-x}\log x\,dx=-\gamma\).

It follows that the product of the **actual** primal and dual squared minima is \(\Theta(\log n)\) on a fraction tending to one. A certificate that asks this product to be bounded by a fixed constant therefore misses almost all these one-filter inputs. The known-chart quasipolynomial enumeration above only requires its explicit coordinate trace product to be logarithmic.

**Hidden single-filter follow-up.** The [ratio-to-sum theorem](HIDDEN_RANDOM_PRINCIPAL_IDEAL_SVP.md) now covers pure centered filters, including unmodified fair signs and centered ternary coefficients. It uses an arithmetic residue of the ratio, independent of the original coefficient residue.
