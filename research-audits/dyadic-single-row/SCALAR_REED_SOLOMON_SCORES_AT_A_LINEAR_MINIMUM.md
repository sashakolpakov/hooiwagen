# Scalar Reed–Solomon scores at a linear minimum

Let \(M\) be a Euclidean lattice of ordinary dimension \(D\), and put \(\nu=\lambda_1(M^\#)^2\). Use \(N\) distinct scalar reading directions lying on a real rational normal curve of degree \(D-1\). Absorb each image lattice's scale into its energy weight to give actual integer readings \(\langle u_i,x\rangle\) with \(u_i\in M^\#\). Suppose \(\sum_iw_i\langle u_i,x\rangle^2\le\|x\|^2\), with positive \(w_i\). A lower score certificate \(S\) checks all integer tuples with \(\sum_iw_i z_i^2\le B\). Symbols outside the finite score tables have score zero, and \(W=\sum_{i,z}a_{i,z}^2\) for the nonnegative scores.

If \(\nu\ge cD,\ B\ge cD\), and \(\log(2+N)=O(\log^2 D)\), then \(S^2<(D-1)W\) for \(W>0\) and all sufficiently large \(D\). This is uniform in the frame, weights, symbol tables and row heights, even when selected from the full Gram. It concerns the independent-symbol energy certificate in the soft interpolation decoder. Additional joint arithmetic conditions on the compared tuples change the premise. High-minimum selfdual unitary ideals supply inputs at their first shell. [Physical interpolation and scores](RECOGNIZING_PHYSICAL_REED_SOLOMON_READINGS.md) · [Dual trace for linear readings](CAPS_FOR_INTEGRAL_LINEAR_READINGS.md) · [High-minimum unitary ideals](../../IDEAL_CLASS_MINIMUM.md)

## An independent interval at every row

Write \(R_i=\|u_i\|\). Taking traces gives \(\sum_iw_iR_i^2\le D\). All independent choices \(z_i\in A_i=\mathbb Z\cap[-R_i\sqrt{B/D},R_i\sqrt{B/D}]\) fit the budget. The certified \(S\) is at most the expected total score for independent uniform choices from those sets. Cauchy–Schwarz gives
\[
              S^2\le W\sum_i |A_i|^{-1}
                    \le W\sqrt{D/B}\sum_i R_i^{-1}.
\]
If each comparison tuple must be nonzero, remove zero from every interval. The same bound holds with an absolute constant, since the interval radii grow under the hypotheses.

## Short directions on a curve

On the real projective parameter line, use \((\cos t,\sin t)\) for \(0\le t\le\pi\). A linear image of its Veronese parametrization normalized to unit length gives a continuous lift over this interval. The lift has length at most \(\pi(D-1)\). For any partition, the probability a random central hyperplane separates consecutive endpoints is their spherical angle divided by \(\pi\). Each separation entails a zero of the corresponding nonzero homogeneous polynomial of degree \(D-1\), with at most \(D-1\) such zeros almost surely. Sum over the partition and take its supremum.

Any \(h\le D\) distinct directions are linearly independent by interpolation. If \(h\ge2\) rows with norms at most \(R\) occupy an arc of length \(\theta\), their exterior product has norm at most \(R^h\theta^{h-1}\). Subtract the first lifted unit direction from the others before applying the product bound. Their integer span has minimum squared length at least \(\nu\), so its covolume is at least \((\nu/h)^{h/2}\) by the elementary Hermite bound \(\gamma_h\le h\). Disjoint consecutive groups of \(h\) therefore each use arc length at least \((\sqrt{\nu/h}/R)^{h/(h-1)}\). The number of rows in a shell \(R/2<R_i\le R\) is at most
\[
                  h+\pi Dh\,(R\sqrt{h/\nu})^{h/(h-1)} .
\]
Rows longer than \(ND\) contribute at most \(1/D\) to the reciprocal sum. Take \(h=2+\lceil\log(2ND)\rceil\le D\) for large \(D\). For \(R\le2ND\) the factor \((R\sqrt{h/\nu})^{1/(h-1)}\) is bounded by an absolute constant for sufficiently large \(D\), since \(\nu\ge cD\). The shortest length is at least \(\sqrt\nu\). Summing \(O(\log(2ND))\) shells gives
\[
               \sum_iR_i^{-1}\ll_c 1+D(\log(2ND))^{5/2}/\sqrt\nu .
\]
This is \(o(D)\) for the stated number of readings. The independent score bound now proves the claim.

## Scalar readings over a fixed CM field

Let \(E\) be a fixed CM field of degree \(d=2b\). Write \(D=dk\) for the ordinary dimension, with positive Hermitian forms at the complex places of \(E\). Take \(E\)-linear unary readings between \(O_E\)-modules with distinct projective directions on a rational normal curve over \(E\) of degree \(k-1\). Each child grade is invariant. Under the same hypotheses on \(B,\nu,N\), the energy-only score satisfies \(S^2<(k-1)W\) for all sufficiently large \(D\).

Multiply each row, transferring its metric, to put its image in a fixed finite list of ideal-class representatives \(J\). At place \(\sigma\), let \(R_{i,\sigma}\) be its complex functional norm in physical orthonormal coordinates. By Dirichlet's unit theorem one can multiply the row by a unit so all \(R_{i,\sigma}\) are within a fixed factor \(C_E\) of their geometric mean \(R_i\). This preserves \(J\). The choices only enter an existence argument.

With \(w_{i,\sigma}\) the transferred scalar weights, real trace gives \(\sum_{i,\sigma}2w_{i,\sigma}R_{i,\sigma}^2\le D\). All combinations of symbols in \(J\) with every \(|\sigma z|\le R_i\sqrt{B/D}/C_E\) fit the budget. Each such set contains \(\gg_E(R_i\sqrt{B/D})^d\) symbols for a sufficiently large radius, by taking integer boxes in a fixed basis of \(J\). Composing the row with a nonzero member of the trace-dual of \(J\) gives a nonzero member of \(M^\#\) of length \(\ll_E R_i\), so \(R_i\gg_E\sqrt\nu\). The radii therefore grow. It suffices to bound \(\sum_iR_i^{-d}\).

At each complex place the row directions lie on a transformed holomorphic rational normal curve. For Fubini–Study distance \(\arccos|\langle v,w\rangle|\) on unit directions, its area is \(\pi(k-1)\). In an affine parameter the area form is \((i/2)\partial\bar\partial\log\sum_j|p_j(t)|^2\); integration on expanding circles gives this area by the degree \(k-1\) and lack of common zeros. Each centered projective ball of small radius \(\theta\) on the curve contains curve area \(\gg\theta^2\). In a unitary affine chart centered at the point the ball has Euclidean radius \(\tan\theta\), and the metric area form there dominates \((1+\tan^2\theta)^{-2}\) times the Euclidean one. To see the Euclidean-area bound, integrate the subharmonic \(\log\|z\|^2\) along the analytic curve within radius \(r\). The center contributes a zero of multiplicity at least one. At regular radii the boundary integral in Stokes' formula for \(\|z\|^2\) is \(r^2\) times that for \(\log\|z\|^2\), giving Euclidean area at least \(\pi r^2\). Approximation handles other radii. A maximal separated set thus covers the curve with \(O(k/\theta^2)\) balls.

If \(h\le k\) shell rows with \(R/2<R_i\le R\) fall within one product of such balls, they are independent over \(E\) by interpolation. From each row take a fixed basis of the trace-dual of its image ideal to produce \(d\) ordinary dual vectors. The combined \(dh\) vectors belong to \(M^\#\), are independent, and have lengths \(O_E(R)\). The first group spans the real direct sum of its complex lines at the \(b\) places. Each later vector has norm \(O_E(R\theta)\) after projection to the orthogonal complement of this whole space, since projective distance controls distance to each line, independently of phase. Hence
\[
             (\nu/(dh))^{dh/2}\ \le\ \operatorname{vol}_{dh}
                           \ \le\ (C_E R)^{dh}\theta^{d(h-1)} .
\]
Take \(h=2+\lceil\log(2ND)\rceil\le k\). Up to \(R=2ND\), choose \(\theta\) a sufficiently small fixed factor times \((\sqrt{\nu/(dh)}/(C_E R))^{h/(h-1)}\), clipped to a small constant if necessary. Each product cell contains fewer than \(h\) rows, and there are \(O_E((k/\theta^2)^b)\) cells. Since \(2b=d\), the shell count divided by \(R^d\) is \(O_E(h^{1+d/2}k^b/\nu^{d/2})\). Here \(R\gg_E\sqrt\nu\) and the extra exponent \(d/(h-1)\) costs only a bounded factor. Summing \(O_E(\log(2ND))\) shells and bounding lengths above \(ND\) trivially gives \(\sum_iR_i^{-d}=O_{E,c}(1+(\log(2ND))^{2+d/2})=o(k)\). As over the reals, the independent symbol sets upper-bound the score. This includes the Gaussian field. Constants or exponents vary with the field, and the covering calculation changes for real places.

### Cancellation of the field constants

There is a version uniform in the written CM field and in its image ideals. Use standard Euclidean coordinates on each complex scalar output and define
\[
             H_i^d=\frac{\prod_{\sigma} R_{i,\sigma}^2}
                            {\operatorname{covol}_{\mathbb R}(J_i)} ,
\]
where \(J_i\) is its actual image. This number is exactly the covolume of the embedded ordinary \(d\)-dimensional dual row lattice: the ordinary dual of \(J_i\) has reciprocal covolume and the real adjoint has singular values \(R_{i,\sigma}\), each repeated twice. Hence \(H_i\ge\sqrt{\nu/d}\) by Hermite. No balancing or ideal-class representatives are required.

Use the product of disks of radii \(R_{i,\sigma}\sqrt{B/D}\) as the independent symbol set, intersected with \(J_i\). Independent choices fit the budget by the real trace bound. For any centrally symmetric convex body \(K\) and full lattice \(J\), some translate of \(K/2\) contains at least \(\operatorname{vol}(K/2)/\operatorname{covol}(J)\) points, by averaging over translations. Subtracting one of them puts the whole set inside \(J\cap K\). Thus the number of available symbols is at least \((\pi/4)^{d/2}(B/D)^{d/2}H_i^d\), irrespective of the aspect ratios. The same estimate up to a factor two handles deletion of zero once this lower bound exceeds two.

For \(h\) rows in the same product cell, the combined dual volume is at most \(\prod_i H_i^d (C\theta)^{d(h-1)}\) with an absolute \(C\). In fact it is the product of the individual row covolumes multiplied by the normalized exterior volume of their combined orthonormal bases. Take those bases independently in each of the complex line summands. Every direction after the first whole row has projection length at most \(C\theta\) to that row's orthogonal complement. Hermite bounds the combined volume below by \((\nu/(dh))^{dh/2}\). In a shell \(R/2<H_i\le R\), use \(\theta=c_1(\sqrt{\nu/(dh)}/R)^{h/(h-1)}\) with sufficiently small absolute \(c_1\); the ratio in parentheses is at most \(1/\sqrt h\). Each cell has fewer than \(h\) rows. Its number of possible positions is at most \((Ck/\theta^2)^{d/2}\), with absolute covering constant.

As before take \(h=2+\lceil\log(2ND)\rceil\le k\), and treat \(H_i>ND\) separately. In summing the reciprocal shell bounds, the extra power \((R\sqrt{dh/\nu})^{d/(h-1)}\) is at most \(C^d\) for \(R\le2ND,\ \nu\ge cD,\ h\le k\), with \(C\) depending only on \(c\). Using \(D=dk\) and \(B,\nu\ge cD\), all shells and the tail together give
\[
                       S^2/W\ \le\ O\big(h^2(C_c\sqrt h)^d\big).
\]
Therefore \(S^2/W=o(k)\) uniformly for \(\log(2+N)=O(\log^2 D)\) and
\(d\le (1-\varepsilon)\log D/\log\log D\), for any fixed \(\varepsilon>0\). This rules out the same score certificate on a growing range of CM subfields, including all the small dyadic complex subfields in that range. It uses the actual image ideal in both the count and the exterior volume. Larger fields, real quadratic readings, and constraints obtained from joint symbol compatibility remain separate cases. [Acquiring an exact positive reading frame](AFFINE_QUADRATURE_FRAMES_FROM_A_HERMITIAN_GRAM.md)
