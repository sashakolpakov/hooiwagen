# Exact integer projections and numerical SVP thresholds

Suppose a lower-bound method retains the complete set of joint integer levels of \(k\) chosen linear forms, and may use every valid convex inequality for that relaxation. Two limitations hold on polynomial-bit, integral, rank-one dyadic ideal lattices. Even intersecting the cuts from **all** such projections, \(t\) rounds on vector coordinates require \(tk=\Omega(n)\) to refute some false thresholds. In the quadratic lift \((x,xx^\mathsf T)\), one round with all rank-\(k\) projections can have objective \(O(k^2)\) when the actual squared minimum is \(\Omega(n)\). An explicit indecomposable example has quadratic relaxation value at most 36 and squared minimum 54.

## The closure on vector coordinates

Work in Euclidean coordinates for the input metric. For a lattice \(\Lambda\) of full rank \(D\) and a coset \(C=a+\Lambda\), take a subspace \(U\) spanned by dual-lattice vectors and write \(P_U\) for orthogonal projection. Retaining a system of integer forms spanning \(U\), with their full attainable affine image, is equivalent to requiring \(P_Ux\in P_UC\). For compact convex \(E\) define
\[
 {\cal S}_k(E)=\bigcap_{\dim U\le k}
       \operatorname{conv}\{x\in E:P_Ux\in P_UC\},
\]
where the intersection is over these rational subspaces. Each convex hull contains the convex hull of \(E\cap C\).

Let \(m=\lambda_1(\Lambda^*)\) denote a length. For \(j=\dim U>0\), the projected lattice \(\Gamma=P_U\Lambda\) satisfies \(\Gamma^*=\Lambda^*\cap U\). Its covering radius \(\rho\) is at most \(j/(2m)\) by Euclidean transference. Every \(y\in U\) belongs to the convex hull of the sites of \(P_UC\) within distance \(2\rho\) of \(y\). Indeed, for every unit vector \(u\), a nearest coset site to \(y+\rho u\) lies in this ball and has nonnegative scalar product with \(u\) relative to \(y\). Strict separation of a point from the convex hull of the finite set proves the assertion. [Banaszczyk, Theorem 2.2](https://doi.org/10.1007/BF01445125)

Consequently, if the ball of radius \(R\) is contained in \(E\), the concentric ball of radius \(R-k/m\) is contained in \({\cal S}_k(E)\) whenever this radius is nonnegative. Use the convex decomposition just proved for the projected component and keep the orthogonal component fixed. All lifted sites lie within \(2\rho\le k/m\) of their barycenter. By monotonicity, \(t\) rounds retain the ball of radius \(R-tk/m\) whenever \(tk\le Rm\). Different ranks in successive rounds cost their sum.

## A common quadratic moment

Assume \(2a\in\Lambda\), so the coset and its projections are centrally symmetric. In each projected relaxation allow arbitrary linear inequalities in **all** the coordinates of \((x,xx^\mathsf T)\) valid on its feasible real points. The strongest intersection at radius \(R\) is
\[
 {\cal M}_k(R)=\bigcap_{\dim U\le k}
 \operatorname{conv}\{(x,xx^\mathsf T):\|x\|\le R,\ P_Ux\in P_UC\}.
\]
The following proof even uses witnesses on a single sphere.

For a projected coset of covering radius \(\rho\), any \(\sigma\ge2\rho\) admits a probability distribution on its sites \(s\) with mean zero, covariance \(\sigma^2 I_U\), and \(\|s\|\le\sigma\sqrt j+2\rho\). To prove covariance feasibility, test a symmetric matrix \(H=H_+-H_-\) against the proposed moment. Draw \(v\) with covariance \(\sigma^2P_+(H)\) and norm at most \(\sigma\sqrt j\), for example from the scaled signed axes of the positive eigenspace. Use \(v=0\) if that space is empty. Round each \(v\) to the sites in its \(2\rho\)-ball with conditional mean \(v\) using the convex decomposition above. Conditional error covariance lies between zero and \(4\rho^2 I_U\). Hence
\[
       \mathbb E[s^\mathsf T Hs]\ \ge\
       \sigma^2\operatorname{tr}H_+-4\rho^2\operatorname{tr}H_-
       \ \ge\ \sigma^2\operatorname{tr}H.
\]
The finite convex hull of the site outer products therefore contains \(\sigma^2 I_U\). Symmetrizing preserves the moment and makes the mean zero.

Choose \(\sigma\ge k/m\), \(k<D\), and \(\sqrt{k}+1\le\sqrt D\). For each \(U\), complete the random site in \(U^\perp\) with an independent direction uniformly distributed on its unit sphere and conditional radius \(\sqrt{D\sigma^2-\|s\|^2}\). The completed point has norm exactly \(\sqrt D\,\sigma\). Its cross moments vanish and its complementary covariance is \(\sigma^2 I_{U^\perp}\), since \(\mathbb E\|s\|^2=j\sigma^2\). Thus the **same** moment \((0,\sigma^2 I_D)\) belongs to every lifted hull for \(R\ge\sqrt D\,\sigma\). Compactness permits probability distributions in this convex-hull argument. At \(\sigma=R/\sqrt D\), every witness obeys the exact energy equation \(\|x\|^2=R^2\) as well.

## Rank-one ideals and a sharp threshold

In every sufficiently large dyadic degree \(n\), take a polynomial-bit canonical ideal \(I=\bar I^{-1}\) of squared first minimum \(\mu\ge c n\). These integral unimodular lattices have \(I^*=I\) in the coefficient metric. Choose a minimizing \(w\), the nonzero class \(C=w+2I\), and \(B=\mu-8>0\). The ball \(q\le B\) contains no nonzero word of \(I\). The threshold also has the right exact affine energy progression on \(C\). The gcd of energy differences on \(C\) divides every second difference \(8\langle u,v\rangle\), \(u,v\in I\). The gcd of all these unimodular integral pairings is one, so the progression modulus divides eight. The word \(w\) has polynomial bit length from the inverse input Gram and \(\mu\le n\). [Existence, self-duality, and input height](IDEAL_CLASS_MINIMUM.md)

Here \(D=n\), \(R=\sqrt B\), and \(m=\sqrt\mu/2\). The vector closure needs \(tk>\sqrt{\mu(\mu-8)}/2=\Omega(n)\) to become empty. For \(k/\sqrt n\) sufficiently small the lifted closure has a feasible moment of cost \(n(k/m)^2=4nk^2/\mu\) through this threshold. The true coset minimum is \(\mu\), giving a gap of at least \(\mu^2/(4nk^2)=\Omega(n/k^2)\) between the true minimum and this relaxed cost bound. The second-moment construction at \(\sigma=\sqrt{B/n}\) also keeps a common moment on the exact false shell \(q=B\). The projection arguments apply separately to every translate of \(2I\), so splitting a numerical SVP test into primitive parity classes still leaves these false thresholds to certify. Analogous radius bounds apply to the unique nonzero class of \((1-\zeta)I\) since its translation lattice contains \(2I\).

## An explicit one-form calculation

Use the degree-\(32d\) construction with \(d\ge4\) dyadic and its notation \(L,G,J\). Its input Gram is \(H=18G-GJ-J^\mathsf TG\). In \(G\)-orthonormal coordinates its positive operator relative to \(G\) has trace \(18D\), \(D=32d\), and is bounded above by \(20I_D\). The true squared \(H\)-minimum is 54 in the nonzero coset of \(\Lambda=(1-J)L\). The affine energy modulus is two. The \(G\)-dual of \(L\) has minimum squared length three, and every integral covector odd on this coset has squared length at least \(16d\). These facts have exact certificates in the construction. [Construction and exact replay](TENSOR_PRODUCT_TRACE_BOUND.md)

Put \(\sigma=1/(4\sqrt d)\). Along any rational line choose its primitive generator \(\ell\in\Lambda^*\). If \(\ell\in L^*\), the attainable levels are \(\|\ell\|^{-1}\mathbb Z\) in unit coordinates. Otherwise \(2\ell\) is odd on the coset and the levels are \(\|\ell\|^{-1}(\mathbb Z+1/2)\). In the first case the least absolute level is zero. In the second it is \(1/(2\|\ell\|)\le\sigma\). In both cases the spacing is at most \(1/\sqrt3\). Therefore two attainable absolute levels bracket \(\sigma\) and are at most \(\sigma+1/\sqrt3<\sqrt2\). Mix their squared values to obtain variance \(\sigma^2\) and symmetrize. Complete with the conditional complementary sphere as above since \(D\sigma^2=2\).

Every sample has \(q_G=2\) and hence \(q_H\le40<52\). The same moment in the written lattice coordinates is \((0,G^{-1}/(16d))\), whose \(H\)-cost is exactly 36. This verifies the gap against **all** exact one-form quadratic hulls at the negative threshold 52. The independently computed first threshold and affine progression are 54 and \(54+2\mathbb Z\). [Exact Gram trace and parity data](../code/experiments/tensor_product_trace_bound.json)

For \(d=4\), two endpoint checks use the stored norm-three vector and norm-sixteen characteristic vector. Applying \(G\) to the former in one block gives a covector of squared dual norm three. Giving its labels \(+1,-1\) combined probability \(3/64\) and the remainder to zero yields projected variance \(1/64\). Repeating the latter characteristic covector in the four blocks gives squared dual norm 64. Equiprobable labels \(+1,-1\) also yield variance \(1/64\). In both cases the complementary variance is \((2-1/64)/127=1/64\), so the full moment agrees. [Base and characteristic witnesses](../code/experiments/odd_dual_obstruction.json)

The vector result counts rounds of the displayed global convex closure. The moment result concerns a single intersection after quadratic lifting. The distributions establishing its common moment may vary with \(U\). Higher-degree simultaneous moments, additional arithmetic constraints, adaptive branching trees with separately strengthened children, and running-time lower bounds require separate arguments.
