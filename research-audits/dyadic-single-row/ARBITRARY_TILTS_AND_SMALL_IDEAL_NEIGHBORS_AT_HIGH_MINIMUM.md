# Arbitrary scalar metrics and small ideal neighbors at high minimum

Let \(K=\mathbb Q(\zeta_{2n})\), with dyadic degree \(n\), \(R=O_K\), and \(\mathcal H=(1-\mathrm{conj})\operatorname{Cl}(K)\). Fix \(C\ge0\). For all sufficiently large \(n\), outside a fraction at most \(e^{-2n}\) of the classes in \(\mathcal H\), the following holds simultaneously. Choose **any** representative \(I\) of the class, any two integral ideals \(A,B\) with \(NA,NB\le e^{Cn}\), and any positive scalar metric on the full field. For \(Y=IAB^{-1}\) write \(\mu(Y)\) for its minimum squared length in that metric, \(g(Y)=\operatorname{covol}(Y)^{2/n}\), and \(Y^\#\) for its physical dual. Then
\[
 \frac{\mu(Y)}{g(Y)}>c_C\sqrt n,\qquad
 \frac{\mu(Y^\#)}{g(Y^\#)}>c_C\sqrt n
\]
for a constant \(c_C>0\). The metric and the neighbors can depend on the original class, each other, or an unknown shortest word. The same conclusion holds after Galois conjugation. In particular, one can start at a polynomial-bit canonical integral unimodular representative \(I\bar I=R\).

The earlier all-metric cofactor argument gave a lower bound of order \(\sqrt n/(\log n)^2\) on most original classes. A separate theorem gives order \(n\) for a specified bank of exponentially many ideal and metric changes, with arbitrary heights. Here an ideal count uniform in the conductor removes the logarithmic loss, and the estimate covers every positive scalar metric at each allowed neighbor. [Earlier all-metric estimate](PROJECTIVE_BRACKETS_ON_EVERY_COMPONENT.md) · [Simultaneous bounds for a prescribed weighted bank](SIMULTANEOUS_NORMALIZED_MINIMA_AFTER_IDEAL_AND_METRIC_CHANGES.md) · [Canonical class size and representative heights](../../IDEAL_CLASS_MINIMUM.md)

## Counting integral ideals uniformly

For \(X\ge1\), let \(Z_K(X)=\#\{\mathfrak a\subseteq R:0\ne\mathfrak a,\ N\mathfrak a\le X\}\). There is one prime above two, of norm two. Every odd prime ideal has a residue field containing a primitive \(2n\)-th root of unity, so its norm is \(1\bmod 2n\). At most \(n\) prime ideals have any specified numerical norm, since the norm determines the rational prime below them. For \(\delta>0\), summing the Euler product and using \(-\log(1-z)\le2z\) at the odd factors gives
\[
 \log\zeta_K(1+\delta)
 \le \log 2+2n\sum_{j\ge1}(1+2nj)^{-1-\delta}
 \le \log 2+(2n)^{-\delta}(1+1/\delta).
\]
Now \(Z_K(X)\le X^{1+\delta}\zeta_K(1+\delta)\). Taking \(\delta=(\log(2X))^{-1/2}\) proves
\[
                      Z_K(X)\le X\exp\!\bigl(O(1+\sqrt{\log(2X)})\bigr)
                                                        \tag{1}
\]
with an absolute implied constant independent of \(n\) and \(X\). In particular at most \(\exp(2Cn+O_C(\sqrt n+1))\) ordered pairs \(A,B\) meet the budgets.

## Cofactors, simultaneous choices and the dual

Use the normalized coefficient pairing \(\operatorname{Tr}(x\bar y)/n\), under which \(R\) is selfdual. Give real positive weights \(\alpha_\sigma\) to the \(n/2\) conjugate embedding pairs and let \(\mathrm{GM}(\alpha)\) be their geometric mean. For any fractional ideal \(J\), \(g(J)=\mathrm{GM}(\alpha)(NJ)^{2/n}\). A nonzero \(x\in J\) gives the integral ideal \(D=(x)J^{-1}\), in class \([J]^{-1}\), and the arithmetic-geometric mean inequality gives
\[
         q_\alpha(x)/g(J)\ \ge\ (ND)^{2/n}.
\]
This is also the optimal lower bound over all choices of the metric and a nonzero word on \(J\). For a given \(x\) take weights \(\alpha_\sigma=|\sigma x|^{-2}\), giving equality. Thus a class admitting any failure at a threshold \(M^{2/n}\) has its inverse class represented by an integral ideal of norm at most \(M\).

Use the established \(|\mathcal H|\ge n^{n/4}e^{-H_0 n}\) for some absolute \(H_0\). Its proof uses the relative class number formula and the kernel bound for \(1-\mathrm{conj}\). For fixed \(A,B\), each possible cofactor \(D\) of \(J=IAB^{-1}\) determines exactly one ordinary class \([I]\); this remains an upper count when restricted to \(\mathcal H\). Take
\[
           M=n^{n/4}\exp(-(H_0+2C+4)n).
\]
For sufficiently large \(n\), (1) gives \(\log Z_K(M)\le\log M+O(\sqrt{n\log n})\). Multiplying by the bound for ordered pairs and dividing by \(|\mathcal H|\) gives an exceptional fraction at most \(e^{-2n}\). Thus \(c_C=\exp(-2(H_0+2C+4))\) works. The exceptional condition itself is stable under Galois conjugation because ideal norms, \(\mathcal H\) and the allowed neighbor bank are stable. [Relative class-number estimate and power-of-two conductor details](../../IDEAL_CLASS_MINIMUM.md#relative-class-number-to-exponential-precision) · [Louboutin, Corollary 26](https://www.impan.pl/shop/en/publication/transaction/download/product/82761#page=16)

In the physical dual, multiplication by the positive weight vector identifies \(Y^\#\) isometrically with the coefficient-trace-dual ideal \((\bar Y)^{-1}\) carrying reciprocal weights. This statement uses the real embedding-space multiplication map and still holds for nonalgebraic weights. Since \([I]\in\mathcal H\), one has \([\bar I]^{-1}=[I]\). The neighbor ratio in the dual is \(\bar B/\bar A\), subject to precisely the same budgets. The first class conclusion therefore supplies the dual estimate on the same good set.

For a chain of fractional ideals \(J_0,\ldots,J_k\), reduce each consecutive ratio to coprime integral numerator \(A_i\) and denominator \(B_i\). Then \([J_{i-1}:J_{i-1}\cap J_i]=NA_i\) and \([J_i:J_{i-1}\cap J_i]=NB_i\), by the local valuation formula. If the two respective cumulative products are each at most \(e^{Cn}\), all intermediate ratios and the final one satisfy the prescribed bounds. Galois conjugation may be interleaved, since it permutes the numerator and denominator ideals without changing their norms. Arbitrarily many scalar tilts may be interleaved since their product is another admissible positive weight.

## Projected hulls and full residue trees

In Euclidean physical coordinates put \(\Delta(Y)=\lambda_1(Y)\lambda_1(Y^\#)\), where both minima are lengths. The two squared bounds and \(g(Y)g(Y^\#)=1\) give \(\Delta(Y)>c_C\sqrt n\). Let \(P\) be the discrete image of \(Y\) under any rank-\(h\) rational linear reading, endowed with the squared norm of its least-cost real lift. It is isometric to projection on the orthogonal complement of the reading kernel. Its intrinsic dual is the corresponding pure section of \(Y^\#\), so has minimum length at least \(\lambda_1(Y^\#)\). This formulation also allows irrational metric weights: the reading has a rational kernel, which ensures discreteness of its quotient lattice.

Euclidean transference gives \(2\rho(P)\lambda_1(P^\#)\le h\), with \(\rho\) the covering radius. For \(h\le c_C\sqrt n\), any closed ball in the projected space of radius \(\sqrt{\mu(Y)}\) thus meets every parity class in every affine translate of \(P\). The closest representatives of all parity classes in a translate generate its whole integer affine hull: use strict descent to the midpoint of another word and its chosen closest representative, then subtract the representative from twice the midpoint. Consequently taking affordable projected integer affine hulls through the homogeneous first grade or above imposes no restriction on the current full affine translate. The projection here precedes the cap test. [Parity generators and transference](PARITY_CVP_FOR_AFFORDABLE_AFFINE_HULLS.md#what-a-proper-projected-integer-affine-hull-reveals) · [Banaszczyk's transference theorem](https://doi.org/10.1007/BF01445125) · [Iteration on overlapping readings](ITERATED_LOW_RANK_READING_HULLS_AT_BINARY_HEIGHT.md)

For any rational orthogonal binary tree on \(Y\) with leaf dimension bound \(b\) and maximum **full** edge residue order \(W\), the determinant descent gives \(\mu(Y)/g(Y)\le e\max\{b,2\max(1,\lceil2\log W\rceil)\}\). Thus for large \(n\) the measured pair \(b,\log(2W)\) cannot both be \(O(\log^2 n)\), even after the indicated ideal and metric changes. This conclusion concerns full edge groups and the indicated low-rank projected-hull operation. It gives no lower bound for solving SVP by other information in the marked Gram. The good-class result is an existence and counting statement. It does not require enumerating the neighbor ideal bank or recognizing that a sampled class is good. [Determinant descent on a rational orthogonal tree](DETERMINANT_BOUNDS_FOR_ORTHOGONAL_TRELLISES_AND_PACKET_NEIGHBORS.md#a-dense-sublattice-of-any-rank)
