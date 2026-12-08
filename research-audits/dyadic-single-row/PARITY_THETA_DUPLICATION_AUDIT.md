# Parity theta duplication and the cost of reading its scalar term

Let \(L\) have ordinary dimension \(D\), physical squared length \(q\), and dual \(L^\#\). Write \(t=s^{-2}>0\) for **inverse squared width**. A centered sample has probability \(e^{-\pi t q(x)}/Z(t)\). The desired cooling step replaces \(t\) by \(2t\). The identities below hold for every full Euclidean lattice, including integral lattices with an arbitrary marked metric.

## Exact scalar and signed identities

For \(c\in L/2L\), let \(\Theta_c(t)\) denote the mass of \(c+2L\). Write \(a\) for a binary character, \(\chi_a(c)\) for its sign, \(F_a(t)=\sum_c\chi_a(c)\Theta_c(t)\), and \(Z=F_0\). The change \((x,y)\mapsto(x+y,x-y)\) bijects \(L^2\) with pairs in the same class modulo \(2L\). The new energy sum equals twice the old energy sum and the old sign product is \(\chi_a(x+y)\). Consequently

\[
       F_a(2t)^2=\sum_c\chi_a(c)\Theta_c(t)^2,\qquad
       Z(2t)^2=\sum_c\Theta_c(t)^2.                                      \tag{1}
\]

For a representative \(\xi_a\in\tfrac12 L^\#/L^\#\), Poisson summation gives \(F_a(t)=t^{-D/2}\operatorname{covol}(L)^{-1}\sum_{v\in L^\#+\xi_a}e^{-\pi\|v\|^2/t}>0\). Thus squaring the coset masses, applying an unnormalized Walsh transform, taking positive square roots, and applying the inverse Walsh transform gives all \(\Theta_c(2t)\) exactly from the entire input table. Explicit transforms cost \(O(D2^D)\) arithmetic operations before precision is charged. For the scalar \(Z(2t)\), (1) asks only for the Euclidean norm of the input table. An oracle for the sum \(Z(t)\) alone does not provide this norm by (1). The scalar identity and exact half-sum combination are classical discrete Gaussian combiner identities. [Aggarwal, Dadush, Regev and Stephens-Davidowitz, Lemma 3.4](https://arxiv.org/pdf/1412.7994#page=19)

## Matching all or some parity coordinates

Put \(p_c=\Theta_c(t)/Z(t)\), \(f_a=F_a(t)/Z(t)\). Let \(U\) be a \(k\)-dimensional space of binary functionals, with common kernel \(M\) in \(L\). For independent samples \(X,Y\), character orthogonality gives

\[
 p_U=\Pr[X-Y\in M]=2^{-k}\sum_{a\in U}f_a^2,\qquad
 p_{\rm full}=\sum_c p_c^2=\left(\frac{Z(2t)}{Z(t)}\right)^2.           \tag{2}
\]

Assume smoothing in the explicit sense \(\sum_{0\ne v\in(2L)^\#}e^{-\pi\|v\|^2/t}\le\varepsilon\). The dual cosets for the nontrivial \(a\) are disjoint, lie in this punctured dual, and have centered normalizer at least one. Therefore \(f_a>0\) and \(\sum_{a\ne0} f_a\le\varepsilon\). In particular

\[
 2^{-k}\le p_U\le(1+\varepsilon^2)2^{-k},\qquad
 2^{-D}\le p_{\rm full}\le(1+\varepsilon^2)2^{-D},\qquad
 \Pr[X-Y\in2L\mid X-Y\in M]\le(1+\varepsilon^2)2^{-(D-k)}.             \tag{3}
\]

The half-sum and half-difference on the coarse event lie in a common class \(L+r\), \(r\in(\tfrac12M)/L\). Conditional on \(r\), they are independent Gaussians on \(L+r\) at inverse squared width \(2t\). The class probability is proportional to \(\Theta_{L+r}(2t)^2\), by the parallelogram identity and the integral inverse of the transformation. Only \(r=0\) yields centered outputs on \(L\). For nested equality checks on one fixed pair the conditional probabilities telescope to the probability of the final check. A sequence chosen on the basis of successful equality tests still has to satisfy full equality to output integral halves. For a data-dependent subgroup, (3) applies to fresh independent pairs once the subgroup is chosen; its fixed-subgroup conditional formula does not automatically apply to pairs used to choose it. Searching all pairs in a batch of \(b\) independent inputs has full-match probability at most \(\binom b2p_{\rm full}\). This charges the tested supply while permitting different batch algorithms. [Intermediate-sublattice combiner, Lemma 5.6](https://arxiv.org/pdf/1412.7994#page=26)

For a coherent input with amplitudes \(\sqrt{e^{-\pi t q(x)}/Z(t)}\), two copies and the projector testing only parity equality give the same success probability \(p_{\rm full}\). On success the reversible half-sum/half-difference gives the product of two centered states at \(2t\). Keeping the common input parity as a measured label yields a different conditional ensemble. Repeated independent trials cost \(1/p_{\rm full}\) pairs on average. Amplitude amplification uses \(O(1/\sqrt{p_{\rm full}})\) coherent preparations and inverse preparations with the required reflections. Under (3) those costs scale as \(2^D\) and \(2^{D/2}\), respectively, for fixed \(\varepsilon\). Finite registers need tail and arithmetic budgets. A joint premeasurement trace-distance error \(O(\delta p_{\rm full})\) suffices for \(O(\delta)\) conditional trace error by contraction and normalization. For a *class-amplitude* state proportional to \(\sum_c\Theta_c(t)|c\rangle\), equal-label projection instead squares its amplitudes. Walsh gates then encode \(F_a(2t)^2\); obtaining amplitudes proportional to their square roots is an additional nonlinear readout problem.

## What fewer tests can buy

The scalar ratio itself has a cheap coarse estimate at smoothing. Equation (3) places \(Z(2t)/Z(t)\) between \(2^{-D/2}\) and \(2^{-D/2}\sqrt{1+\varepsilon^2}\). More generally, put \(E_U=\sum_{a\notin U}f_a^2\). There is an exact residual formula

\[
         2^D[Z(2t)/Z(t)]^2=2^k p_U+E_U .                              \tag{4}
\]

If a certified upper bound on \(E_U\) is at most \(\delta\le1/2\), then \(2^kp_U\ge1\) and a relative-\(\delta\) estimate of \(p_U\) prices the scalar ratio to relative \(O(\delta)\). This takes \(O(2^k\delta^{-2}\log(1/\beta))\) independent Gaussian pairs for failure probability \(\beta\), by the multiplicative Chernoff bound. Sampler calls, evaluating the \(k\) functionals, and obtaining the tail certificate all enter the cost. The smoothing estimate supplies such a certificate with \(\delta=\varepsilon^2\) even for \(k=0\). The accuracy needed to extract a small theta coefficient can be much finer.

A separate scalar calculation is possible given independent native samplers at intermediate inverse squared widths. Take at most \(D\) successive ratios \(t_{j+1}/t_j\le1+1/D\) from \(t\) to \(2t\). The expectation of \(e^{-\pi(t_{j+1}-t_j)q(X)}\) under \(D_{L,t_j}\) is exactly \(Z(t_{j+1})/Z(t_j)\), where this notation uses inverse squared width. Poisson gives a lower bound \((t_j/t_{j+1})^{D/2}\ge e^{-1/2}\) for each mean, since the dual theta sum increases with \(t_j\). Estimating each bounded mean to additive \(O(\delta/D)\) and multiplying gives relative \(O(\delta)\) on the scalar ratio using \(O(D^3\delta^{-2}\log(D/\beta))\) independent draws across the required widths. This calculation explicitly charges access to each intermediate sampler. Rejection from a single starting sampler via successive stages pays the product of the acceptance ratios.

The dyadic socle can select few functionals seeing an odd rotation of some shortest vector. That selects an affine class for subsequent work. It does not produce a centered sample at the new width. Existing exact ramified-combiner bounds already require dyadic depth \(n\) for a two-input nonsingular exact centered contraction, under their stated linear and conditioning hypotheses. Coherent all-outcome combining can keep a narrower state with its known random center. Averaging the full center distribution has its own Fourier attenuation. Equations (2)–(4) price literal parity matching and scalar readout within these distinctions. They do not bound other Gaussian preparation or SVP algorithms. [Native coset selection](../../NATIVE_GAUSSIAN_COSET_SELECTION.md) · [Ramified combination, equations (4)–(6)](../../RAMIFIED_GAUSSIAN_COMBINATION_LIMIT.md) · [Coherent all-outcome contraction](../../ALL_OUTCOME_GAUSSIAN_CONTRACTION.md) · [Random-center Fourier calculation](../cm-packet-audit/RANDOM_CENTER_COMBINERS.md) · [Centered-dual shell readout and its required precision](../../CENTERED_DUAL_SHELL_RECOVERY.md)
