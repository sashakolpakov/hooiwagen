# What a wide Gaussian sample reveals at the square-root dimension scale

Let \(D=2n\), where \(n\) is the degree of the dyadic cyclotomic field \(K\). A hidden quaternary rank-two graph has an orthonormal coordinate system in which
\[
                       2\mathbf Z^D\subset L\subset\tfrac12\mathbf Z^D.
\]
Assume that \(L\) is unimodular. For any fixed \(C>0\), a sample from the original-metric discrete Gaussian covered by Galactic Corollary 38.4 lands in the ball of radius \(C\sqrt n\) with ideal probability at most \(\exp(-\Omega_C(n\log n))\). The same estimate holds after testing quasipolynomially many prescribed affine combinations of samples with \(K\)-linear coefficients. Even **solving exact SVP on the entire saturated \(K\)-line of each sample** has this small probability of reaching the ball. The proof allows adaptive centers and anisotropic Gaussians.

## The sampling hypothesis

Corollary 38.4 of *Galactic quasi-polynomial quantum algorithms for integral and module lattices* takes an integral Gram form \(b\), a positive \(b\)-self-adjoint rational operator \(\Sigma\), a rational center \(c\), and \(0<\epsilon\le1/2\). With the advice from its first algorithm, its second algorithm samples on the \(b\)-dual. Conditional on the advice and past executions, the output law is within statistical distance \(\epsilon\) of \(D_{L^\#,\sqrt{\Sigma},c}\). Its sufficient width hypothesis is
\[
 \sqrt{\operatorname{Tr}(\Sigma^{-1})}
 +\sqrt{28\log(2/\epsilon)\,\|\Sigma^{-1}\|_{\rm op}}
 \le \sqrt{4\pi}.
\]
Here take the **original physical metric** for \(b\); then \(L^\#=L\), the operator trace is the ordinary real trace in \(D\) dimensions, and the mass of \(x\in L\) is proportional to
\(\exp(-\pi(x-c)^{\mathsf T}A(x-c))\), with \(A=\Sigma^{-1}\) in any physical orthonormal frame. We use only the consequence \(\operatorname{Tr}A\le 4\pi\). The trace is not divided by \(D\). The ideal estimates below hold for every covariance with this trace bound, independently of any sampling implementation. [Corollary 38.4 in the primary paper](research_sources/anthropic_lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf) · [Formal theorem statement](research_sources/formal-math/lattices/PaperDefs/P01/PartFive.lean#L445)

## A uniform bound for affine fibers

**Lemma.** Suppose \(2\mathbf Z^D\subset L\subset\tfrac12\mathbf Z^D\) in some orthonormal frame and \(\operatorname{Tr}A\le a\). Let \(X\) have the ideal discrete Gaussian above. For a real linear map \(U\) of rank \(k\ge1\) and any \(v\),
\[
             \Pr[UX=v]\le 2^{3k/2} e^{2\pi ak}(a/k)^{k/2}.              \tag{1}
\]

*Proof.* Choose \(k\) coordinate columns of \(U\) on which it is injective. Condition on every remaining coordinate of \(X\). The possible values in these \(k\) coordinates form an affine lattice containing a translate of \(2\mathbf Z^k\). Completing the square shows that their conditional law is Gaussian with precision \(B\) equal to the corresponding principal submatrix of \(A\), and some conditional center \(t\). In particular \(\operatorname{Tr}B\le a\). The event \(UX=v\) allows at most one point of this slice.

Round each \(w\in\mathbf R^k\) to a nearest coordinate point \(z\) of the translated \(2\mathbf Z^k\). Its cube has volume \(2^k\), and \(\|z-w\|_2^2\le k\). Thus
\[
              \|z-t\|_B^2\le2\|w-t\|_B^2+2k\|B\|_{\rm op}.
\]
Integrating on these cubes bounds the full slice normalizer below by
\(2^{-3k/2}e^{-2\pi ak}(\det B)^{-1/2}\). Each atomic weight is at most one, and \(\det B\le(a/k)^k\) by AM–GM. This proves (1) uniformly over the conditioned coordinates and center. ∎

Every translated ball of radius \(C\sqrt n\) contains at most \(\exp(O_C(n))\) points of \(L\). Indeed the disjoint cubes of side \(1/2\) around its half-grid points lie in the concentric ball with radius increased by \(\sqrt D/4\). The Euclidean unit-ball volume in dimension \(D\) is at most \((2\pi e/D)^{D/2}\). For any rank \(k\ge n\), (1) and a union bound over this target list now give
\[
 \Pr[b_0+UX\in L\cap B(c_0,C\sqrt n)]
       \le \exp\bigl(-\tfrac12 n\log n+O_C(n)\bigr)                    \tag{2}
\]
for fixed \(a=4\pi\), any offset \(b_0\), and any target center \(c_0\). This counts points of the **output lattice** in the ball. A low-rank real projection could have many possible small nonintegral outputs.

For a nonzero \(z\in L\cap B(0,C\sqrt n)\), the real span of \(Kz\) has dimension \(n\), hence codimension \(n\). Apply (1) to a linear map with this kernel. The event \(KX=Kz\) implies \(X\) is in the kernel. Summing over the same target list shows that (2) also bounds the probability of a nonzero target in \(L\cap KX\). This covers every fractional field rescaling of a single sample, even when the scalar is chosen by unbounded computation after observing \(X\).

## Adaptive calls and numerical error

One may choose the distribution of each new sample from earlier classical results, subject to the stated conditional Gaussian guarantee. For ideal samples, condition on this history. A trial \(b_j+U_jX_j\) satisfies (2) whenever its offset, target center and rank-\(\ge n\) map are specified before \(X_j\). This includes sums in which the latest sampled term has a nonzero \(K\)-linear coefficient, since such a map has real rank at least \(n\). A bank of \(M\) eligible trials can be searched after all samples arrive, with total probability at most \(M\exp(-\tfrac12 n\log n+O_C(n))\). Maps and offsets may be selected from the earlier history of each trial. Selecting them from a predeclared menu after the final sample is covered by charging each menu entry. The same union bound applies to lines of individual samples.

For approximate samples, sequential coupling adds at most \(\sum_{j=1}^t\epsilon_j\) for \(t\) calls to the **joint** adaptive experiment. For random budgets one may use a uniform upper bound on their sum. Sharing a sample among many trials incurs its statistical error once. The ideal bound survives as stated up to constant factors in its exponent for quasipolynomial \(t,M\) on polynomial-bit inputs if, for example, the calls meet the width condition at \(\epsilon_j=2^{-2n\lceil\log_2(2n)\rceil}/t\). Such precisions require \(O(n\log n+\log t)\) bits. Increasing the width to meet the second term of the sampling hypothesis preserves the trace inequality.

This leaves open a lattice reduction that selects unrestricted, data-dependent mixtures of two or more \(K\)-independent samples, coherent processing of quantum states, or the exploitation of a different computable integral form to obtain a narrower distribution in physical coordinates. The quantitative gap on connected hidden quaternary graphs makes acquisition of a physical vector at a sufficiently small constant times \(\sqrt n\) a concrete positive target; the Gaussian fiber estimate explains why postselection or single-line search on the published wide samples cannot supply it.
