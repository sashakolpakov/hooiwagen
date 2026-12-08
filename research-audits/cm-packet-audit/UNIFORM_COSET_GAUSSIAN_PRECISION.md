# Gaussian precision from a uniform choice of graph coset

Let \(D=2n\), \(p\in\{3,11\}\), and \(m=2p\). Take the high-distance Construction A graphs in their physical numerator coordinates, with pairing \(\langle x,y\rangle=x\cdot y/m\). The full lattice \(L=L^\#\) lies in the binary code lattice \(A\), which is unimodular for the pairing \(p\langle\ ,\ \rangle\). Put \(N=pA=L\cap p\mathbb Z^D\) and \(Q=L/N\), of order \(p^n\). The axes can be hidden in the input Gram. Write \(\pi_S(x)\propto e^{-\pi q(x)/S}\) for the centered law on \(L\), with \(q(x)=\langle x,x\rangle\). The bounded-shell reduction uses squared width \(S=200\lceil\log_2(16(D+1)(b+1))\rceil\) at integral cap \(b\). [Graph construction](../../INDECOMPOSABLE_NORM_SIX_NEIGHBORS.md) · [Centered shell recovery](../../CENTERED_DUAL_SHELL_RECOVERY.md)

## A missing Fourier coefficient

In the physical pairing \(N^\#=A\). Each \(t=2e_i\) belongs to \(A\setminus L\), since its odd residue has Hamming weight one. Thus \(\chi_t(x)=e^{2\pi i\langle t,x\rangle}\) is a nontrivial character of \(Q\). Every distribution uniform on \(Q\) gives it expectation zero, regardless of the conditional laws within cosets. Poisson summation and \(L^\#=L\) give
\[
 \mathbb E_{\pi_S}\chi_t
 =\frac{\sum_{y\in L}e^{-\pi S q(y+t)}}{\sum_{y\in L}e^{-\pi S q(y)}}
 \ge e^{-\pi S q(t)}=e^{-2\pi S/p}=:\Delta_S.
\]
To see the inequality, pair \(y\) with \(-y\) in the numerator. After extracting \(e^{-\pi S q(t)}\), the remaining factor is a weighted mean of hyperbolic cosines. The bound holds at every positive width. The real part witnesses a total variation deficit of at least \(\Delta_S/2\) for uniform labels. At fixed \(b\), this is inverse polynomial in \(D\), larger than the direct shell estimator's \(e^{-\pi S b}\) precision scale. The bound addresses an additive sampler interface. Other shell estimators could use different observables.

## How long the deficit survives

Set \(\nu(x)=\pi_S(x)/(|Q|\pi_S(x+N))\), choosing a uniform label and then its exact stationary conditional law. This gives a specific favorable initialization for the analysis. Write
\[
 \eta=2\sum_{j\ge1}e^{-\pi S j^2/m},\qquad
 K_S=\left(\frac{1+\eta}{1-\eta}\right)^D
\]
for \(\eta<1\). Coset masses differ by at most \(K_S\), by decomposing each coset into equally many translates of \(m\mathbb Z^D\) and applying one-dimensional Poisson summation in each coordinate. Consequently \(\nu\le K_S\pi_S\), with \(K_S\le2\) at the stated width for sufficiently large \(D\). [Translated mass and local transition bounds](ODD_GRAPH_GAUSSIAN_FLOW_AUDIT.md)

For any \(\pi_S\)-stationary transition \(P\), put \(\Phi=\Pr_{\pi_S,P}(X_1+N\ne X_0+N)\). At every time \(j\), \(\nu P^j\le K_S\pi_S\). Thus one step changes the expectation of \(\operatorname{Re}\chi_t\) by at most \(2K_S\Phi\), giving
\[
 \|\nu P^k-\pi_S\|_{\rm TV}\ \ge\ \Delta_S/2-kK_S\Phi.
\]
Reaching error below \(\Delta_S/4\) requires more than \(\Delta_S/(4K_S\Phi)\) steps. With odd-code distance \(\Omega(n)\) and \(S=\Theta(\log n)\), the linked displacement theorem gives \(\Phi\le e^{-\Omega(n/S)}\) for a quasipolynomial menu of displacement spaces of rank \(o(n/(\log n\log\log n))\). This costs exponentially many steps in \(n/S\) even with exact within-coset initialization. A point chosen by an arbitrary rule after selecting the uniform label need not satisfy the domination used here.

This estimate also allows unrestricted jumps by ordinary lattice symmetries. The first shell consists exactly of the signed \(m e_i\), so every symmetry is a signed permutation preserving \(N\). For any subgroup \(H\le\operatorname{Aut}(L)\) use \(F(x)=|H|^{-1}\sum_{g\in H}\operatorname{Re}\chi_t(gx)\). Its initial and stationary expectations satisfy the same bounds. It is constant on each \(H\)-orbit in \(Q\), so the transition estimate uses only stationary probability of changing orbits. A state-independent mixture of stationary symmetry moves and the preceding local kernels still has the stated deficit. The proof requires no computation of \(H\).

## Two full-dimensional proposals with explicit costs

**Given the axes.** Sample a uniform residue \(r\in L/m\mathbb Z^D\) by finite abelian group arithmetic, and put
\[
 g(j)=\sum_{k\in\mathbb Z} e^{-\pi(j+mk)^2/(mS)}.
\]
Accept with probability \(\prod_i g(r_i)/g(0)^D\), then sample the coordinate lifts independently with the displayed one-dimensional weights. Poisson summation gives \(g(j)\le g(0)\) and \(g(j)/g(0)\ge(1-\eta)/(1+\eta)\). Acceptance is at least \(K_S^{-1}\). Multiplication of the residue mass by the conditional probabilities gives exactly \(\pi_S\). At the stated width and fixed \(p\), a finite-precision version costs polynomial time in \(D\) and \(\log(1/\epsilon)\) for TV error \(\epsilon\). Truncating coordinate magnitudes at \(O(m+\sqrt{mS\log(D/\epsilon)})\) with a sufficiently large absolute constant controls all tails, and the acceptance probability is bounded below. With unbiased random bits one can instead perform exact one-dimensional comparisons by refining certified tails and intervals until decided.

**Given any written basis.** Let \(g_i>0\) be its Gram–Schmidt lengths in the physical metric. The reverse sequential Klein proposal chooses each integer with weight \(e^{-\pi g_i^2(k-c_i)^2/S}\), where the center \(c_i\) is computed from already sampled coordinates. Write \(Z_i(c)\) for its one-dimensional normalizer. The proposal probability at \(x\) is \(e^{-\pi q(x)/S}/\prod_i Z_i(c_i)\). Accepting with probability \(\prod_i Z_i(c_i)/Z_i(0)\le1\) corrects it exactly. Since \(\prod_i g_i=1\), one-dimensional Poisson summation and unimodularity give the expected trial count
\[
 \frac{E(B,S)}{\sum_{x\in L}e^{-\pi S q(x)}}\le E(B,S),\qquad
 E(B,S)=\prod_{i=1}^D\sum_{\ell\in\mathbb Z}e^{-\pi S\ell^2/g_i^2}.
\]
This supplies an input-computable sufficient running-time certificate. The one-dimensional normalizers can be evaluated using their direct or Poisson series, choosing the faster tail. A one-dimensional discrete Gaussian of large width also admits rejection from a two-sided geometric envelope with constant acceptance, so enumerating a wide integer interval is unnecessary. For widths below one, center at a nearest integer and scale by the largest weight before computing conditional probabilities. An acceptance ratio smaller than the assigned numerical error can be discarded. With \(\log E=O(\log D)\) the trial count is polynomial; with \(\log E=\operatorname{polylog}D\) it is quasipolynomial. A native systematic basis, ordered with the \(n\) second-track \(m e_i\) first, has \(g_i^2=m\) on those columns and \(g_i^2=1/m\) on the others. No corresponding bound on an input-derived basis of an arbitrary scrambled graph follows from the graph assumptions. The explicit per-basis rate in the independent Metropolis–Hastings–Klein analysis has the same dependence on Gaussian normalizers. [Wang–Ling, Eqs. 24–25](https://seu-zheng-wang.github.io/Files/On_the_Geometric_Ergodicity_of_Metropolis-Hastings_Algorithms_for_Lattice_Gaussian_Sampling.pdf#page=5)

The known-chart sampler identifies the missing operation in quotient proposals. One needs a computable chart or equivalent conditional sampler and a correction for the coset masses. Recording a character at the center leaves the initial bias unchanged until updates transfer mass across its level sets. An independent proposal distributed as \(\pi_S\) would mix in one step and itself requires the target sampler. A hidden-basis construction with a certified small \(E(B,S)\), or a different priced full-rank proposal with the required precision, would bypass the local obstruction. On these particular promised graphs a sufficiently accurate centered sampler already yields the complete axis shell by the bounded-cap reduction with \(b=22\) and selection of the first nonempty grade. The converse known-chart construction above then applies. The transition lower bound concerns the specified kernels and initialization. [Centered shell theorem](../../CENTERED_DUAL_SHELL_RECOVERY.md) · [Conditional-fiber sampling assumptions in the repo](../../NAMED_FIBER_ANNEALING.md)
