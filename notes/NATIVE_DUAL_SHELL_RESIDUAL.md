# Certifying a shell before measuring a native word

Let \(g_{ja}\) be input-generated integral words in the target lattice, in common integer coordinates with rational Gram matrix \(G\). On the native prime input they satisfy the original prime equation. At a dual point \(t\) form a scalar entry of
\[
 U_0 D_1(t)U_1\cdots D_h(t)U_h,
 \qquad D_j(t)_{aa}=e^{2\pi i\langle g_{ja},t\rangle},
\]
with fixed contractions \(U_j\) and unit endpoint vectors. Its modulus is at most one. Bounded products and linear combinations with total absolute coefficient at most one also work. Antisymmetrizing under \(t\mapsto-t\) removes the zero frequency. Every surviving frequency is an actual lattice word. Different paths with the same word add their amplitudes before the energy test.

Put \(T=\sum_j\max_a\|g_{ja}\|_\infty\), enlarging this across all trial features. On a grid of side \(M>2T\), uniformly superpose \(t\), reversibly load the complex trial value \(u(t)\) as a heralded amplitude, erase the workspace and inverse-Fourier-transform. Centering each output gives the actual integral frequency. There is no native-prime postselection. The circuit size depends on \(\log M\), the written transfer size and numerical precision. On a dense native rank-one ideal, one short word \(a\) gives independent rotations spanning \(aR\). Size-reduce each original basis row modulo these rotations by nearest plane and retain the reduced rows together with the rotations. They still generate the full ideal. Each reduced row has squared length at most \(nq(a)/4\), since each Gram–Schmidt vector is no longer than its original rotation. This provides a short alphabet whenever an input-priced short \(a\) is available.

## A shell certificate from the dual response

Let \(D_G=-(4\pi^2)^{-1}\sum G_{ij}\partial_i\partial_j\). It multiplies the coefficient of each full word \(x\) by its original energy \(q_G(x)\). For a requested shell \(B\) separated from every other attainable energy by at least \(\Delta>0\), exact grid averaging gives
\[
 C_B(u)=\mathbb E_t\left[|u(t)|^2-
     |(D_G-B)u(t)|^2/\Delta^2\right]
 \ \le\ \sum_{q_G(x)=B}|\widehat u(x)|^2 .
\]
Integral energies permit \(\Delta=1\). The right side is the actual preherald shell probability. For a written list of features, form the polarized Hermitian matrix of this quadratic expression. A direction with \(\ell_1\) coefficient norm at most one and positive certified value gives a bounded preparation with that probability. Trying several shell values uses the same three matrices from the unmarked, first-energy and second-energy inner products. Failure of a trial to certify a lower shell does not establish emptiness.

The derivatives are obtained by differentiating the transfer. With \(L=\sum_j\max_a\sqrt{q_G(g_{ja})}\), \(|D_Gu(t)|\le L^2\). A self-derivative inserts a diagonal squared energy. For a mixed derivative separated by a contraction \(P\), its matrix entries multiply \(P_{ab}\) by \(\langle g_{ja},g_{kb}\rangle_G\). To bound this operator, map \(|a\rangle\) to \(|a\rangle\otimes G^{1/2}g_{ja}\), apply \(P\otimes I\) between the two such maps, and use their operator norms. Summation over derivative positions gives the claimed square. Rational Gram products suffice for evaluating the derivatives.

For \(s\) features and \(|B|\le B_0\), the real and imaginary parts of every polarized reward integrand are bounded in absolute value by \(H=1+(L^2+B_0)^2/\Delta^2\). For one shell, \(\lceil 8H^2\epsilon^{-2}\log(4s^2/\alpha)\rceil\) independent uniform grid points suffice for simultaneous additive error \(\epsilon\) per complex entry except with probability \(\alpha\), using sufficiently accurate evaluations. For \(b\) tested shells replace \(4s^2\) by \(4bs^2\); the grid points can be reused. For example, allocate \(\epsilon/4\) total complex error to numerical arithmetic and \(\epsilon/2\) per real or imaginary sample mean in Hoeffding's inequality. An entrywise error bound \(\epsilon\) holds also for the quadratic form of any subsequently selected \(\ell_1\)-bounded direction. Very large absolute energy or a small separation makes this bound costly even if each generator's energy is a small multiple of \(B\).

The calculation trains an endpoint already supported on the target lattice. The warm-band construction studies a separately defined oscillator and its transport to an endpoint. The graph shell cuts price independent trials with additive constraint keys. [Warm-band theorem](OSCILLATOR_WARM_BAND.md) · [Graph shell pricing](CERTIFIED_SHELL_PREPARATION.md)

## Exact native check

At \((n,p,\omega)=(8,3217,279)\) an ordinary reduced basis gave the input cap 12. For every pair \(i,j\) of its eight rows, write \(\theta_l=2\pi\langle g_l,t\rangle\). The two features are \(\sin\theta_i\cos\theta_j\) and \(\cos\theta_i\sin\theta_j\), both multiplied by \(\prod_{l\ne i,j}(63+\cos\theta_l)/64\). Every feature therefore uses every native generator. The two raw directions and their signed half-sums were fixed before fitting. The independent basis angles are jointly Haar on the continuous torus. All Gram integrands have coordinatewise trigonometric degree at most two, so four equally spaced points per angle give exact integer quadrature. Factoring each term replaced the \(4^8=65{,}536\) joint points by 45 distinct one-angle inner products and 94,332 tensor terms. The common integer score denominator took 91 bits. No stochastic estimation or floating-point sign decision was used.

The fit tried 112 directions on successive grades, totaling 1,232 scores through its first positive grade, eleven. Every raw feature had a negative margin there. A signed half-difference for rows two and five gave the exact preherald lower bound
\[
             211810789319310250484873/2417851639229258349412352
             > 0.08760 .
\]
The physical preparation grid has side 32. In the ideal circuit its chosen state contains 1,458 nonzero lattice frequencies; direct expansion after the fit gives shell mass 0.10347535, or 0.99924447 conditional on the herald. Evaluating each of the eight sine/cosine factors with absolute error at most \(2^{-60}\) and the final herald rotation with operator error at most \(2^{-50}\) costs only polynomial gate precision. For this real-valued state one may bound the coefficient-loading rotation error near \(\pm1\) by first clipping the computed coefficient to \([-1,1]\) and using the square-root modulus of continuity of its rejection amplitude. The selected ideal amplitude is in fact bounded by one half, so the rejection amplitude is Lipschitz on a neighborhood of its range.

A separate full original sphere check visited 105,153 nodes and inspected 69,233 complete words through eleven. It found all sixteen minima at eleven. Direct signed differences of the same reduced rows also find a minimum on this fixture. The replay verifies the learned probability with genuine interfering modes; it gives no bound on the best residual of these features on other inputs. [Executable training and audit](../code/experiments/native_dual_shell_residual.py)
