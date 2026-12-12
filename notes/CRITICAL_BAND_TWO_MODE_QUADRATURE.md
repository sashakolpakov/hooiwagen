# The two-dimensional Gaussian integral on the critical band

Consider the critical quadratic form \(G=A I-B(J+J^{\mathsf T})\) with \(B=2^n\), dyadic \(n\ge8\), and \(1\le\Delta=A-2B\cos(\pi/n)<3\). Write \(g=(\det G)^{1/n}\), \(D=I-J\), and \(H=D^{-\mathsf T}GD^{-1}/g\). The difference word \(y=Dx\) lies in \(L=D\mathbb Z^n\), the integer vectors of even coordinate sum. Its normalized cost is \(y^{\mathsf T}Hy\). Let \(S\) be the ball through \(2B/g\), including zero. It has \(\exp(O(\log^2 n))\) points and contains every minimizer. [Ball count and spectral calculation](CRITICAL_BAND_BLOCK_PRICE.md)

Write \(P\) for the orthogonal projector onto the first real sine-cosine plane. Set
\[
 h=B/g,\qquad K=B(2-2\cos(\pi/n))/\Delta,\qquad H_0=H+h(1-1/K)P.
\]
The two exceptional eigenvalues of \(H\) are \(h/K\); the remaining eigenvalues lie in \([3h/4,h]\). In particular \(H_0\preceq hI\) and \(H_0\) acts by \(h\) on the plane. The bounds \(3B/16\le g\le A<2B\) give \(1/2<h\le16/3\), while \(K=\Theta(2^n/n^2)\).

Fix \(s=10(\log_2 n+2)\). The Poisson dual of the hot shifted Gaussian normalizer, divided by its value at zero, is
\[
 F(c)=\frac{\sum_{y\in L} e^{-\pi s^2 y^{\mathsf T}Hy}e^{2\pi i\langle c,y\rangle}}
 {\sum_{y\in L}e^{-\pi s^2 y^{\mathsf T}Hy}},\qquad c\in\mathbb R^n/L^*.
\]
Every \(y\in S\) has normalized Fourier coefficient at least \((2/3)e^{-(32\pi/3)s^2}\) since the centered denominator is at most \(3/2\). The following bounds concern estimating this kernel by restoring the two small eigenvalues to \(h\) and integrating over the corresponding real plane. [Reverse Minkowski theorem](https://annals.math.princeton.edu/2024/199-1/p01)

## Exact integral and the sample cost of self-normalization

Draw \(U\) on the plane with density \(b^{-2}\exp(-\pi\|u\|^2/b^2)\), where \(b^2=(K-1)/(hs^2)\). Write
\[
 v_y(u)=e^{-\pi s^2(y-u)^{\mathsf T}H_0(y-u)},\qquad Z_0(u)=\sum_{z\in L}v_z(u).
\]
Completing the two real squares gives \(\mathbb E v_y(U)=K^{-1}e^{-\pi s^2 y^{\mathsf T}Hy}\). Thus the ratio of the integrated Fourier sum and the integrated \(Z_0\) is exactly \(F\). Even an individual Fourier term has relative second moment
\[
 \frac{\mathbb E[v_y(U)^2]}{(\mathbb E v_y(U))^2}
 =\frac{K^2}{2K-1}\exp\!\left(2\pi s^2 h\|Py\|^2\left(\frac1K-\frac1{2K-1}\right)\right)\ge K/2.
\]

**Proposition.** Let \(m=\exp(o(n))\). With probability \(1-\exp(-\Omega(n))\), *every* positive weighted, self-normalized combination of the local kernels at \(m\) sampled centers has Fourier coefficient at most \(e^{-\pi s^2n/2}\) at *every* true \(y\in S\). This statement holds even when exact values of all local kernels are available. The sampling law may depend on the history if each conditional density on the plane is at most \(C/b^2\), with a fixed \(C\).

Indeed, the probability that any sampled center lies within \(\sqrt{2n}\) of any \(Py\) with \(y\in S\) is at most \(2\pi Cn m|S|/b^2=\exp(-\Omega(n))\). For every center \(u\), ordinary rounding and one parity correction give a point \(z\in L\) with \(\|z-u\|^2\le n/4+1\). Thus \(Z_0(u)\ge v_z(u)\ge e^{-\pi s^2 h(n/4+1)}\). On the complementary event, \(v_y(u)\le e^{-2\pi s^2hn}\) for every \(y\in S\), by the plane component alone. Hence \(v_y(u)/Z_0(u)\le e^{-\pi s^2n/2}\). A ratio \(\sum_i a_i v_y(u_i)/\sum_i a_iZ_0(u_i)\), with arbitrary nonnegative \(a_i\) of positive sum, is a convex combination of these local normalized values. This proves the statement. Each rounding witness lies outside \(S\) on the same event, since its plane projection is within \(\sqrt{n/4+1}\) of the center. Subtracting any prelisted collection of short modes before normalizing preserves the upper bound at every remaining short mode.

For ordinary draws from the displayed Gaussian, the conclusion also applies on the finite torus grid with modulus \(M=2^{2n}\), up to an additional \(e^{-\Omega(s^2 M^2)}\) in the upper bound. On this grid the alias class of \(y\) is \(y+ML\). Every \(y\in S\) has \(\|y\|\le\sqrt{(2B/g)K/h}=\sqrt{2K}\). With probability \(1-o(e^{-n})\) every sampled center has norm at most \(M/4\), by the two-dimensional Gaussian tail and a union bound. Then for sufficiently large \(n\) and \(0\ne z\in L\), \(\|y+Mz-u\|\ge M\|z\|/2\). Using \(H_0\succeq3hI/4\), the total extra local mass is at most \(\sum_{0\ne z\in\mathbb Z^n}e^{-(3\pi/16)s^2hM^2\|z\|^2}=e^{-\Omega(s^2M^2)}\), by the product of the one-dimensional sums. The same estimate after division by the rounding lower bound on \(Z_0(u)\) gives the claim. This extra grid statement uses control of the centers' tails, beyond the density bound in the proposition.

The result measures direct diffuse quadrature with center weights shared across frequencies. A method targeting individual peaks, a sampling procedure conditional on both plane coordinates, an oscillatory or signed estimator, or an analytic evaluation of the integral requires a separate analysis.
