# Critical Gaussian mass and parity collisions on dyadic scalar graphs

Let \(D=2n\), with \(n\) tending to infinity through powers of two. Fix \(\delta>0\), let \(Q=2^j\ge n^\delta\), and choose \(H\) uniformly from \(1+2R\) modulo \(QR\), where \(R=\mathbb Z[X]/(X^n+1)\). Give \(\Lambda_H=\{(x,y)\in R^2:y\equiv Hx\bmod QR\}\) the ordinary squared coefficient norm. Use dimensionless inverse squared width \(\beta\), and put
\[
 Z_\beta=\sum_{z\in\Lambda_H}e^{-\pi\beta\|z\|^2/Q},\qquad
 P_\beta=\Pr[X_1-X_2\in2\Lambda_H]=(Z_{2\beta}/Z_\beta)^2 .
\]
The \(X_i\) are independent centered Gaussian samples at \(\beta\) on the same graph. The midpoint value \(P_{1/\sqrt2}=2^{-n}\) holds for every slope. The next theorem locates the transition where full parity equality becomes frequent. [Exact midpoint and fixed-difference bound](PRODUCT_THETA_MIXING.md) · [Parity duplication](PARITY_THETA_DUPLICATION_AUDIT.md)

**Theorem.** For every sequence of powers \(Q=Q(n)\) as above and every fixed real \(c\), in probability over \(H\),
\[
 Z_{1+c/n}\longrightarrow 1+e^{-c},\qquad
 P_{1+c/n}\longrightarrow (1+e^{-c})^{-2}.
\]
For fixed \(\beta>1\), \(Z_\beta\to1\). For fixed \(0<\beta<1\), \(\beta^n Z_\beta\to1\). Consequently \(P_\beta/\beta^{2n}\to1\) if \(1/2<\beta<1\), and \(P_\beta\to1\) if \(\beta>1\). At \(\beta=1\) the conditional law of \(\pi\|X\|^2/(nQ)\) given \(X\ne0\) concentrates at one. More precisely, for each fixed \(\varepsilon>0\), the conditional probability of a deviation larger than \(\varepsilon\) tends to zero in probability over \(H\).

## A uniform lower bound from duality

The covolume is \(Q^n\). The orthogonal map \((x,y)\mapsto(\bar y,-\bar x)\) identifies \(\Lambda_H\) with \(Q\Lambda_H^\#\). Indeed the latter is the integral congruence \(a+\bar H b=0\bmod QR\). Poisson summation gives \(Z_\beta=\beta^{-n}Z_{1/\beta}\). Together with duplication this gives \(P_\beta P_{1/(2\beta)}=2^{-2n}\).

On each graph draw \(X\) at \(\beta=1\) and put \(W=\pi\|X\|^2/Q\). Differentiating the duality at one gives \(\mathbb E W=n/2\). For \(0<t<1\), duality and monotonicity of \(Z\) give
\[
 \mathbb E e^{tW}=Z_{1-t}/Z_1\le(1-t)^{-n}.
\]
For any \(\eta>0\) set \(A=(1+\eta)n\) and \(t=\eta/(1+\eta)\). Integrating the exponential tail gives \(\mathbb E(W-A)_+\le t^{-1}\exp[-n(\eta-\log(1+\eta))]\). Since \(W\wedge A\le A\,1_{\{W>0\}}\), on every input
\[
 1-Z_1^{-1}\ \ge\
 \frac{1/2-(nt)^{-1}\exp[-n(\eta-\log(1+\eta))]}{1+\eta}.
\]
Taking \(\eta=n^{-1/4}\) shows \(Z_1\ge 2-O(n^{-1/4})\) uniformly.

## The mean upper bound

Let \(\pi_0=1+X\), \(h=jn\), and \(I_a=\pi_0^aR\). Total ramification gives \([R:I_a]=2^a\), \(I_n=2R\), and \(I_h=QR\). For \(x\in I_a\setminus I_{a+1}\), \(0\le a<h\), the random residue \(Hx\bmod QR\) is uniform on \(x+I_b\bmod QR\), where \(b=\min(a+n,h)\). This follows by multiplying uniformly random \(S\bmod(Q/2)R\) in \(H=1+2S\). The expected contribution of the \(y\)-sum at that \(x\) is thus \(2^b Q^{-n}\) times the affine mass of \(x+I_b\). If \(a+n>h\) this is the one residue class \(x+QR\) with probability one. If \(x\in QR\), the combined contribution from all such \(x\) equals the squared Gaussian mass of \(QR\), including the origin. [Exact finite-grade conditional formula](CONDITIONAL_SLOPE_THETA.md)

Put \(w=\sqrt{Q/\beta}\), write \(\rho_w(C)=\sum_{z\in C}e^{-\pi\|z\|^2/w^2}\), and set \(A_a=2^{a/n}/\sqrt Q\). All estimates below are uniform for \(\beta\) in any fixed compact subinterval of \((0,\infty)\).

* If \(A_a\le1/\log n\), then \(I_b\) contains \(dR\), where \(d=2^{\lceil b/n\rceil}\le4\sqrt Q/\log n\). Its dual lies in \(d^{-1}\mathbb Z^n\). By Poisson the affine mass is at most \(w^n2^{-b}(1+O(n e^{-c_0\log^2n}))\), uniformly in the translate. Indeed the one-dimensional dual theta sum on mesh \(w/d\) is \(1+O(e^{-\pi(w/d)^2})\). The expected \(y\)-mass is therefore at most \((1+o(1))w^n/Q^n\), independently of the valuation. Sum the \(x\)-mass once over the union of these disjoint strata and bound it by \(\rho_w(R)=w^n(1+O(n e^{-\pi w^2}))\). Their total is at most \((1+o(1))\beta^{-n}\).
* If \(1/\log n<A_a<\log n\), both \(I_a,I_b\) lie in \(2^{\lfloor a/n\rfloor}R\). Each centered mass bounds all its translates by Poisson, and \(\rho_v(\mathbb Z)\le1+v\) by integral comparison. The \(a\)-stratum contributes at most
\[
 2^bQ^{-n}(1+2/(\sqrt\beta A_a))^{2n}
 \ \le\ \left[\frac{2A_a}{\sqrt Q}
              (1+2/(\sqrt\beta A_a))^2\right]^n
 \ \le\ (C\log n/\sqrt Q)^n .
\]
There are \(O(n\log\log n)\) such strata independently of \(j\).
* If \(A_a\ge\log n\) and \(a<h\), the first coordinate is nonzero. Its mass is at most \(Cn e^{-c_1 A_a^2}\), by containment in \(2^{\lfloor a/n\rfloor}R\) and the product of the one-dimensional theta sums with the origin subtracted. The \(y\)-mass of the allowed coset is at most \(1+o(1)\); its prefactor \(2^b Q^{-n}\) is at most one, including when \(b=h\). In groups of \(n\) consecutive values of \(a\), \(A_a\) doubles from one group to the next. The entire tail is \(O(n^2 e^{-c_1\log^2 n})\), up to decreasing \(c_1>0\). Finally \(\rho_w(QR)^2=1+O(n e^{-\pi\beta Q})\).

Altogether
\[
   \mathbb E_H Z_\beta\le 1+(1+o(1))\beta^{-n}+o(1).
\]
At \(\beta=1\), subtract the uniform lower bound \(2-O(n^{-1/4})\) and apply Markov, giving \(Z_1\to2\) in probability. At each fixed \(\beta>1\) apply Markov to \(Z_\beta-1\); duality handles fixed \(\beta<1\). The same bounds hold uniformly in probability when \(\beta\) is in a fixed compact interval a positive distance above one.

## Width \(1/n\) of the transition

Along any sequence of graphs with \(Z_1\to2\), \(p=\Pr[W>0]\to1/2\). Conditional on \(W>0\), the mean of \(W/n\) is \(1/(2p)\to1\). The integrated upper-tail bound implies \(\mathbb E[(W/n-1)_+]\to0\), first bounding its amount beyond \(1+\eta\) for fixed \(\eta>0\) and then taking \(\eta\to0\). Dividing by \(p\) gives the same conditional statement. The conditional mean now gives \(\mathbb E[|W/n-1|\mid W>0]\to0\), implying the claimed conditional concentration in probability over graphs.

For \(c\ge0\), bounded convergence gives \(Z_{1+c/n}/Z_1=\mathbb E[e^{-cW/n}]\to(1+e^{-c})/2\). This also holds for bounded \(c_n\to c\ge0\) with \(c_n\ge0\). For \(c<0\), use duality at \(1+c/n\), whose reciprocal is \(1+(-c+O(1/n))/n\); the prefactor \((1+c/n)^{-n}\) tends to \(e^{-c}\). The numerator \(Z_{2(1+c/n)}\to1\) in probability by the uniform fixed-distance upper bound. This proves both critical limits.

## Which operations the probabilities price

Given independent exact draws at \(\beta\), direct rejection on equality for one specified pair costs \(1/P_\beta\) pairs on average. Independent energy thinning, accepting \(X\) with probability \(e^{-\pi\beta\|X\|^2/Q}\), gives one centered draw at \(2\beta\) using \(Z_\beta/Z_{2\beta}=1/\sqrt{P_\beta}\) expected source draws. These are costs in samples. Generating the source distribution has a separate cost. At the universal midpoint the thinning price is \(2^{n/2}\). On a typical graph at \(\beta=1\) the price tends to two, while the cooled sample is zero with probability \(1-o(1)\). Direct thinning from the midpoint to \(\beta=1\) still costs \((1+o(1))2^{n/2}/2\) on typical graphs, since \(Z_{1/\sqrt2}=2^{n/2}Z_{\sqrt2}\). For each fixed graph at large \(\beta\), \(1-P_\beta\sim 2K_\mu e^{-\pi\beta\mu/Q}\), where \(\mu\) is its squared minimum and \(K_\mu\) its signed multiplicity. The critical limits price thermal mass; extracting that individual short shell requires resolving the rarer events. [Discrete Gaussian combination](https://arxiv.org/pdf/1412.7994#page=19) · [Exact rejection costs on a folded ensemble](ALL_BASES_KLEIN_REJECTION.md)
