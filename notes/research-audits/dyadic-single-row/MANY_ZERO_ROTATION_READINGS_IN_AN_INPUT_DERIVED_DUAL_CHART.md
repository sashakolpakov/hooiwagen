# Many zero rotation readings in an input-derived dual chart

Let \(P\) be a positive rational marked lattice of rank \(r\) over the dyadic cyclotomic integers, of ordinary rank \(d=rn\), and let \(J\) denote the standard mark. For any original shortest word \(v\) the vectors \(v,Jv,\ldots,J^{n-1}v\) are rationally independent and have the same squared length \(\mu\). A single sample \(U\) from an input-derived distribution on the actual dual gives an integral equivariant map
\[
        z\longmapsto \Phi_U(z)=\sum_{i=0}^{n-1}\langle J^iU,z\rangle X^i
                       \quad\text{in }R=\mathbb Z[X]/(X^n+1).
\]
In particular, when \(r=1\) and \(U\ne0\), this is an isomorphism from the original lattice onto a written integral ideal with its transported original metric.

There are constants at fixed \(r\) such that, for \(1\le t\le n/2\), the ideal Gaussian law below satisfies
\[
 \Pr\big(\#\{i:\langle J^iU,v\rangle=0\}\ge t\big)
                       \ \ge\ \exp[-C_r t\log(2t)] .                     \tag{1}
\]
Thus a polynomial number of acquired nonzero charts can, with probability at least 0.99, cover every original shortest word with \(\Omega(\log n/\log\log n)\) zero coefficient positions in some chart. Within \(2^{O_r(\log^2(2n))}\operatorname{poly}(\beta)\) time one can obtain \(\Omega(\log^2 n/\log\log n)\) such positions. Use \(n\) sufficiently large and fixed-dimensional exact optimization in the bounded exceptions. The zero indices can vary with the word and the chart. The condition is invariant under the full original mark.

## Probabilities for prescribed subsets

Let \(\alpha\) be the smallest canonical slope of \(P\) in ordinary length units. Then \(\alpha\le\sqrt\mu\le\sqrt d\,\alpha\), and the largest canonical slope of \(P^\#\) is \(1/\alpha\). For the lower bound, the orbit of a shortest word spans a rank-one marked sublattice of normalized covolume at most its length, by Hadamard. For the upper bound use Minkowski on the first canonical term, which has normalized covolume \(\alpha\). Take \(U\sim D_{P^\#,s}\), with \(s\alpha\) between two sufficiently large absolute constant multiples of \(\sqrt d\). A constant-relative approximation to the first slope suffices. The finite marked Gaussian algorithm supplies this law to vector error \(e^{-\Omega(d)}\), also for rational Gram data at fixed native rank. [Canonical slope and Gaussian preparation contracts](https://github.com/sashakolpakov/hooiwagen/blob/e45389c00f78b72794ecc8ba93b115d9eb1d142a/manuscript/advent-2026-working/MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md)

Fix \(h\) specified indices and let \(W\) be the real span of their rotated words (use \(J^{-i}v\) for the displayed reading). Put \(A=P\cap W\) and \(K=P^\#\cap W^\perp\). These are primitive, \(K^\#=\operatorname{pr}_{W^\perp}P\), and \(\det K=\det(P^\#)\det A\), using ordinary covolumes. Indeed integer functionals on a primitive subgroup extend using a basis extension, so projection of a dual lattice onto the span of the subgroup is its full dual. Apply this once to \(K\subset P^\#\) and once to \(A\subset P\), then use kernel times projected covolume. The \(h\) chosen rotations give the upper bound in
\[
       (\sqrt\mu/\sqrt h)^h\le\det A\le(\sqrt\mu)^h.
\]
For the lower bound, the open ball in \(W\) of radius \(\sqrt\mu/2\) embeds modulo \(A\); it contains a cube of the claimed volume up to boundary.

Write \(\theta_s(D)=\sum_{x\in D}\exp(-\pi s^2\|x\|^2)\). We have \(1\le\theta_s(P)\le2\) by packing at separation \(\sqrt\mu\), since \(s\sqrt\mu\ge 300\sqrt d\) with an appropriate width constant. We claim \(\theta_s(K^\#)\le 2(4h)^h\). For every projected point choose one lift to \(P\) whose longitudinal part has coefficients in \([0,1)\) in the basis of the chosen rotations. This reduction uses the subgroup those rotations generate, whether or not it is all of \(A\). Divide each coefficient interval into \(4h\) equal bins. Lifts above points in one bin tuple have longitudinal differences in norm at most \(\sqrt\mu/4\). Distinct lifts differ by at least \(\sqrt\mu\); hence the projected points in one bin tuple have separation at least \(\sqrt{15\mu}/4\). A separated subset at this spacing in dimension at most \(d\) contributes at most 2 to \(\theta_s\), even if it is translated relative to the origin. The open ball of radius half the spacing contains at most one point. In the annulus from \(j/2\) to \((j+1)/2\) times the spacing for \(j\ge1\), packing gives at most \((j+2)^d\) points. Summing the Gaussian bounds proves the assertion at the chosen \(s\). This covers the zero-dimensional projection as well.

All the chosen readings vanish exactly when \(U\in K\). Poisson summation gives their joint probability as
\[
   \frac{1}{s^h\det A}\frac{\theta_s(K^\#)}{\theta_s(P)}.
\]
Writing \(a=s\sqrt\mu\), it lies between \(\tfrac12a^{-h}\) and \(2(4h^{3/2})^h a^{-h}\), uniformly over the actual intersections and all integral indices. In particular the estimate does not require independence of rotated readings.

## Counting the unspecified positions

Let \(X\) be the number of zeros and \(Y=\binom Xt\). Then \(\mathbb E Y\ge\binom nt a^{-t}/2\). For the second moment, draw two independent uniform \(t\)-subsets \(S,T\) of the \(n\) indices. With \(j=|S\cap T|\) and \(h=2t-j\), the upper bound on the joint event is at most \(\exp[O(t\log(2t))]a^{-2t+j}\). For fixed \(S\),
\[
  \mathbb E a^{|S\cap T|}
     =\sum_{I\subseteq S}(a-1)^{|I|}\Pr(I\subseteq T)
     \le (1+(a-1)t/n)^t\le\exp[O_r(t\log(2t))],
\]
since \(a\le C d\) and the without-replacement inclusion probability is at most \((t/n)^{|I|}\). Hence \(\mathbb E Y^2/(\mathbb E Y)^2\le \exp[O_r(t\log(2t))]\). Cauchy–Schwarz for \(Y1_{Y>0}\) proves (1).

For the algorithms above, the probability of \(U=0\) is at most \((s\alpha)^{-d}\) since \(\det P\ge\alpha^d\), by the slope product. Gaussian tails for \(\|U\|>2s\sqrt d\) and the physical sampling error are also exponentially small in \(d\), negligible in the stated logarithmic ranges. One measured row gives all its rotated integer readings with exact arithmetic on the input. All shortest-word reading magnitudes on a retained row are at most \(2s\sqrt{d\mu}=O_r(d^{3/2})\). Repeat \(\exp[O_r(t\log(2t))](d+1)\) times and union bound over at most \(3^d\) shortest vectors to obtain the claimed simultaneous coverage.

For a nonzero row the equivariant map has field rank one, hence ordinary image dimension \(n\). Its image ideal and the original inverse in the unary case are acquired by integer and rational linear algebra. The condition of at least \(t\) zeros cuts out a union of ordinary subspaces of codimension \(t\), recognized directly by counting the nonzero coefficients. Equivalently the product of \(T+\langle J^iU,z\rangle\) modulo \(T^t\) vanishes, computable with \(O(nt)\) arithmetic operations at a written word. Earlier algorithms charged the number of nonzero coordinates or the dimension of the remaining plane. The present estimate controls the number of zero coordinates. It leaves open how to optimize over their unlabelled intersection with the original lattice and metric.
