# Recovering the hidden minimum frame from one centered Gaussian width

Let \(L\) be an integral unimodular lattice of dimension \(D=2n\), specified by an ordinary Gram matrix. Suppose its entire shortest shell is \(\{\pm\sqrt m\,e_i:1\le i\le D\}\) for an unknown orthonormal frame and \(m\in\{6,22\}\). These are the shells of the good odd-graph examples. The following reduction only uses the stated ordinary lattice properties. Write \(N=2D+1\), assume \(n\ge16\), and take the single public width
\[
                s^2=200\lceil\log N\rceil.
\]
Logs are natural. A centered sample is an integer vector in the **input basis** with probability proportional to \(\exp(-\pi\|x\|^2/s^2)\).

**Theorem.** Given independent centered samples at this one width, the complete shortest shell can be recovered by a classical zero-error algorithm with an expected polynomial number of samples and polynomial arithmetic work in the dimension and written Gram length. The exponent is large. More generally the same procedure costs \(\exp(O(s^2))\operatorname{poly}(n,\beta,s)\) for widths satisfying \(\pi s^2\ge600\log N\), including quasipolynomial cost at polylogarithmic width. Exact samples suffice. For approximate samples it suffices for each fresh batch of size \(M\), conditionally on the history, to be within \(1/100\) total variation of the independent ideal batch. For example, per-call conditional error at most \(1/(100M)\) suffices. Sampling itself is an oracle cost in this theorem. [Benchmark shell](../../INDECOMPOSABLE_NORM_SIX_NEIGHBORS.md) · [Earlier reduction from a single short word](ODD_WEAK_WORD_ACQUISITION.md)

### The fourth moment in physical coordinates

Work in Euclidean coordinates obtained from the input Gram by Cholesky factorization. Approximate coordinates at the guarded bit precision described below. Independently choose \(u\sim N(0,I_D)\). For a sample \(X\) put \(Z=\sqrt{2\pi}X/s\), \(a=\langle Z,u\rangle\), and form the matrix
\[
 H_{ij}(Z;u)=(Z_iZ_j-\delta_{ij})(a^2-\|u\|^2)
             -2a(u_iZ_j+u_jZ_i)+2u_i u_j.
\]
This is a contraction of the fourth Gaussian Hermite polynomial. If \(P=\mathbb EH(Z;u)\), then
\[
 P=\frac{(2\pi s^2)^2}{\rho_{1/s}(L^*)}
        \sum_{w\in L^*} e^{-\pi s^2\|w\|^2}
                         ww^{\mathsf t}\langle w,u\rangle^2.                 \tag{1}
\]
Indeed, multiply the sampling Gaussian by \(\exp(\langle z,Z\rangle-\|z\|^2/2)\) for real \(z\). Completing the square translates its center by \(s z/\sqrt{2\pi}\). Poisson summation gives the normalized dual Gaussian with phase \(\exp(\pm i\sqrt{2\pi}s\langle z,w\rangle)\). Applying four derivatives in directions \(e_i,e_j,u,u\) at zero proves (1), with the two possible Fourier signs giving the same result. Here the derivative directions \(e_i,e_j\) mean the **working coordinate axes**; below the \(e_i\) again denote the hidden frame. [Related discrete-Gaussian second and fourth moment identities](https://doi.org/10.1155/2024/7777881)

Because \(L=L^*\), the first shell contributes
\[
 P_0=b\sum_i\langle e_i,u\rangle^2 e_i e_i^{\mathsf t},\qquad
 b=\frac{(2\pi s^2)^2}{\rho_{1/s}(L)}\,2m^2e^{-\pi s^2m}.
\]
The scale \(b\) is used for analysis only. Integrality implies that \(\sqrt m\langle x,e_i\rangle\) is an integer for every \(x\in L\). At squared length \(j\) these integers have squared sum \(mj\) and one-norm at most \(mj\). Thus the number at that grade is at most \(N^{mj}\), by encoding signed positions with blanks. Squared grades are integers. With \(A=\pi s^2/\log N\ge600\), the higher shells satisfy
\[
 e^{\pi s^2m}\sum_{\|w\|^2>m}\|w\|^4 e^{-\pi s^2\|w\|^2}
 \le N^{m^2}\sum_{k\ge1}(m+k)^2N^{-(A-m)k}
 \le 8(m+1)^2 N^{m^2+m-600}e^{-(\pi s^2-600\log N)}.                  \tag{2}
\]
For \(m\le22\) the power is at most \(-94\), and \(\rho_{1/s}(L)\le2\). On \(\|u\|^2\le4D\) the operator norm error \(\|P-P_0\|/b\) is at most \(\|u\|^2/(2m^2)\) times (2). This is smaller than \(N^{-85}/(1+s)^2\), including at larger widths by the last exponential factor.

### Estimation, integer recovery and certification

In the hidden orthonormal frame the coordinates of a standard Gaussian \(u\) are independent. The difference of two squared coordinates is \((u_i-u_j)(u_i+u_j)\). If its magnitude is below \(N^{-10}\), at least one factor, distributed as \(N(0,2)\), has magnitude below \(N^{-5}\). A union bound over pairs and the Gaussian norm tail therefore give, with probability at least \(0.9\), the norm bound above and all gaps at least \(N^{-10}\). A dyadic approximation to a normal draw at Euclidean error \(N^{-20}\) preserves half the gaps on this event. One may discretize and truncate independent one-dimensional draws with a further constant probability budget.

Estimate the entries of \(P\) by median of block means using the same samples for every entry. Since \(\rho_{\sqrt2 s}(L)\le 2^{D/2}\rho_s(L)\) by Poisson summation, \(\Pr(\|X\|^2\ge s^2(D\log2+2t)/\pi)\le e^{-t}\) for \(t\ge0\). Integration gives \(\mathbb E\|Z\|^8=O((D+1)^4)\). From the displayed polynomial the variance of each entry is at most \(C(D+1)^6\) on the good norm event for \(u\). With
\[
        \eta=e^{-22\pi s^2}N^{-24}(1+s)^{-2}
\]
entrywise error \(\eta\) holds simultaneously with probability at least \(0.99\) using \(O((D+1)^6\eta^{-2}\log(2D))\) samples. The operator error is then at most \(D\eta\). By (2) and \(b\ge e^{-22\pi s^2}\), the total error relative to the minimum eigenvalue gap of \(P_0\) is \(O(N^{-12}/(1+s)^2)\). For a simple eigenvalue the usual symmetric-matrix eigenvector bound gives this angular error up to a constant: project the perturbed eigenvector onto the orthogonal complement of its matching eigenspace and use the gap on that complement. Thus all the estimated directions approximate the hidden axes up to signs and relabeling. Integer raw coordinates with a pathologically large written basis do not require exponentially many samples. Numerical arithmetic uses \(O(\operatorname{poly}(\beta,n)+s^2+\log M)\) guard bits: on the norm-tail event all sample lengths are polynomially bounded in \(D,s,\log M\), while Gram eigenvalue and supplied-coordinate bit bounds follow by determinant bounds. Reject oversized observations to cap arithmetic on failed trials. The gap and requested absolute matrix accuracy have polynomial logarithmic size.

To turn directions into exact input coordinates, take an independent batch of \(O(D)\) fresh samples. For any proper real span \(V\), some signed minimum \(v\) lies outside it. The three cosets \(L\cap V\), \(v+(L\cap V)\) and \(-v+(L\cap V)\) are distinct. Pairing the elements with their negatives gives each latter coset Gaussian mass at least \(e^{-\pi m/s^2}\rho_s(L\cap V)\). Hence each fresh draw increases the rank with probability at least \(1-1/(1+2e^{-\pi m/s^2})\ge1/2\) until full rank. Use, for instance, \(8D\) draws and verify the rank and squared lengths \(\le 100s^2 D\) of a selected independent set. The preceding concentration bounds give constant success probability. Let \(x_1,\ldots,x_D\) be the selected samples. For each estimated direction \(u_i'\), try the two scales \(m'=6,22\); round \(\sqrt{m'}\langle u_i',x_j\rangle\) to the nearest integer. At the correct scale all these integers equal the true pairings with the matching signed minimum axis, since direction error times \(\sqrt m\|x_j\|\) is below \(1/4\). A rational linear system with coefficient matrix \([x_1\ \cdots\ x_D]^{\mathsf t}G\) gives that vector in the input basis. Linear independence, even at nonunit index, suffices.

For either scale retain a full independent set of verified integral vectors of that squared length. Given such a set in \(L=L^*\), the basis dual to it in reverse order has squared Gram–Schmidt lengths at least \(1/m'\). Enumerating its lattice through \(m'\) and filtering by original membership certifies the original first shell in \(D^{O((m')^2)}\operatorname{poly}(\beta)\) time. The ball is nonempty because the frame itself is in it. This gives correct output even if a wrong scale or a failed statistical trial happens to yield a valid short dual frame. Restart whenever no certificate is obtained. Consequently there is no output error, and a batch has constant probability of passing under the sample promise. [Finite search from a verified dual frame](ODD_WEAK_WORD_ACQUISITION.md#certification-on-either-branch)

### What the sampling assumption buys

Fourth moments have long been used to recover a hidden frame, for example from uniform parallelepiped samples. Approximate dual information from lattice Gaussian samples and periodic Gaussian derivatives is also classical. The point of (1)–(2) here is the quantitative isolation of the **entire orthogonal dual minimum frame** from one centered, unconditioned warm distribution, followed by exact recovery in arbitrary written coordinates. Earlier local orbit-moment work assumes moments of the already selected first shell. The present reduction assumes ordinary independent lattice samples and pays for their statistical accuracy. [Nguyen–Regev, fourth-moment frame recovery](https://doi.org/10.1007/s00145-008-9031-0) · [Earlier shell-conditioned orbit moments](../../ROOT_ORBIT_MOMENT_READOUT.md) · [Periodic-Gaussian methods and sampling requirements](../../GEOMETRIC_ISOLATION.md)

A width above smoothing can make Gaussian mass estimates accurate without furnishing a polynomial-time sampler from an arbitrary scrambled Gram. The standard Gaussian-basis sampler requires an adequate Gram–Schmidt basis. The general published sampler above smoothing has exponential worst-case complexity. An efficient supplier at the width and precision used here remains an extra hypothesis. [Aggarwal–Dadush–Regev–Stephens-Davidowitz, general DGS](https://arxiv.org/abs/1412.7994)
