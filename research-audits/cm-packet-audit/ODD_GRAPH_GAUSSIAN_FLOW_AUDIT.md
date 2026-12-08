# Local Gaussian updates on a high-distance odd graph

Let \(D=2n\), \(p=3\) or \(11\), and write the six/22 lattice in its physical numerator coordinates. Its squared norm is \(q(x)=\|x\|_2^2/(2p)\), with \(L\subset\mathbb Z^D\). The binary code lattice \(A\) gives \(N=pA\subset L\), \([L:N]=p^n\), and \(2p\mathbb Z^D\subset N\). Every \(v\in L\setminus N\) satisfies \(q(v)\ge d_p/(2p)\) by its odd-code Hamming distance. Fix the centered Gaussian law \(\pi(x)=e^{-\pi q(x)/S}/Z\) on \(L\), where \(S\) denotes **squared** width. Since \(L\) is unimodular this is also the dual Gaussian in its physical metric. These coordinates enter the proof only. [Odd-distance criterion](../../ODD_GRAPH_WEAK_WORD.md) · [Gram model](../../INDECOMPOSABLE_NORM_SIX_NEIGHBORS.md)

Suppose a Markov kernel with stationary law \(\pi\) has every displacement in a predetermined union of \(M\) real affine spaces of dimension at most \(k\). This menu may depend on the input, and the kernel may choose among its members using the current state. Let \(\rho(T)=\sum_{x\in T}\exp(-\pi q(x)/S)\). Put
\[
 \eta=2\sum_{j\ge1}e^{-\pi S j^2/(2p)},\qquad
 K_S=\left(\frac{1+\eta}{1-\eta}\right)^D
\]
when \(\eta<1\). For **every** coset \(C\) of \(N\) in \(L\), its one-step escape probability from the conditional stationary distribution obeys
\[
 \Pr_{\pi(\cdot\mid C)}(X_1\notin C)
 \ \le\ K_S M(1+4\sqrt{pS})^k
       \exp[-\pi d_p/(16pS)] . \tag{1}
\]
For \(C=N\) one can put \(K_S=1\) at every \(S>0\).

**Conditional flow.** Stationarity and the row probability bound give \(\pi(x)P(x,x+v)\le\min(\pi(x),\pi(x+v))\) individually, also for nonreversible chains. Bound the minimum by the geometric mean and complete the square. For fixed \(v\), the contribution divided by \(\pi(C)\) is at most
\[
 e^{-\pi q(v)/(4S)}\frac{\rho(C+v/2)}{\rho(C)}. \tag{2}
\]
At \(C=N\) centered Poisson summation gives \(\rho(N+t)\le\rho(N)\) for all real \(t\). For general \(C\), every real translate of \(N\) splits into the same number of translates of \(2p\mathbb Z^D\). The one-dimensional Poisson formula puts the mass of every translate of \(2p\mathbb Z\) between \(\sqrt{S/(2p)}(1-\eta)\) and \(\sqrt{S/(2p)}(1+\eta)\) in the physical metric. Multiplying coordinate bounds and summing over the same number of cubic translates bounds the ratio in (2) by \(K_S\). Thus division by the exponentially small stationary mass of \(C\) costs only a translated-theta ratio.

**Counting displacements.** On any \(k\)-dimensional affine space there are \(k\) coefficient coordinates whose joint projection is injective. The projected lattice points have integer coordinates. Through these coordinates the sum over the space of \(e^{-\pi q(v)/(8S)}\) is at most
\[
 \left(\sum_{z\in\mathbb Z}e^{-\pi z^2/(16pS)}\right)^k
 \le (1+4\sqrt{pS})^k .
\]
The final inequality compares the Gaussian tail with its integral. Every displacement exiting \(C\) also costs \(e^{-\pi q(v)/(8S)}\le e^{-\pi d_p/(16pS)}\). Summing (2) proves (1). Duplicate displacements only enlarge the upper bound.

For fixed \(p\), \(d_p\ge\delta n\), \(S\to\infty\), we have \(\log K_S=O(D e^{-\pi S/(2p)})=o(n/S)\). If \(\log M+k\log(1+4\sqrt{pS})=o(n/S)\), (1) is \(e^{-\Omega(n/S)}\). In particular \(S=\Theta(\log n)\) permits a quasipolynomial menu and \(k=o(n/(\log n\log\log n))\). This calculation does not require the constant in \(S/\log n\) to exceed a smoothing threshold. For an arbitrary state-independent mixture of **individually stationary** kernels each supported on the displacements of a single such space, average their conditional escape bounds with \(M=1\). This removes the menu-size condition for those mixtures, including random-subspace heat baths. State-dependent selection in a globally stationary chain uses the original union bound.

**Warm initial distribution.** The same theta comparison gives \(\pi(C)\le K_S/p^n\) for every coset, tending to zero exponentially for the specified \(S\). Take a union \(B\) of cosets with \(1/2\le\pi(B)\le1/2+K_S/p^n\); its conditional stationary distribution is 2-warm. If the right side of (1) is \(\varepsilon\), stationarity bounds the probability, starting conditional on \(B\), of any crossing from \(B\) to \(B^c\) by time \(t\) by \(t\varepsilon\). Indeed the corresponding event in the stationary process has probability at most \(t\sum_{x\in B}\pi(x)P(x,B^c)\); conditioning divides by \(\pi(B)\). Hence
\[
 \|\pi(\cdot\mid B)P^t-\pi\|_{\mathrm{TV}}\ge
  1-t\varepsilon-\pi(B).
\]
This gives an exponential-in-\(n/S\) lower bound for reaching variation distance \(1/4\) from this warm start, and hence for worst-start mixing. It makes no claim about the specific initial point zero. Arbitrary independent Gaussian samplers and chains using state-dependent spaces outside the menu remain possible. The bounded-cap shell theorem calls for independent samples at one width; it imposes no local Markov-chain implementation. [Centered sampling reduction](../../CENTERED_DUAL_SHELL_RECOVERY.md)

For a more specific initialization, choose a coset uniformly and then sample exactly from its conditional stationary law. The character indexed by \(2e_i\in N^\#\setminus L\) has zero initial expectation and stationary expectation at least \(e^{-2\pi S/p}\). If the stationary probability of a transition changing its coset is \(\Phi\), warm domination by \(K_S\pi\) and telescoping give variation distance at least \(e^{-2\pi S/p}/2-tK_S\Phi\) after \(t\) steps. The domination requires control of the within-coset law. The companion proof also treats unrestricted isometry moves and gives a positive independent sampler when the axes are known. [Character proof, initialization and constructive sampler](UNIFORM_COSET_GAUSSIAN_PRECISION.md)
