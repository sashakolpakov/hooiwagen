# Exterior readings on occupied affine minimum shells

On an explicitly normalized affine stratum of a free rank-three dyadic cyclotomic module, the residue modulo three of an exterior reading on **any returned affine minimizer** can decide an NP-hard problem. The stratum has a public word inside the cutoff in every instance. A separate rank-four construction keeps both the affine minimum value and a minimizing word public in every instance; deciding whether an additional minimizer has nonzero exterior reading is NP-hard. Both use the unweighted power-coefficient metric and literal physical arms. The low-cost word in the homogeneous partner is exhibited below. The strict affine comparison used for homogeneous SVP requires the opposite inequality.

Let \(R=\mathbb Z[\zeta_{2n}]\), \(n\ge2\) dyadic, and let \(\|\cdot\|\) be the Euclidean norm of its power coefficients. Use the deterministic X3C construction of Liu, Feng and Pan, which supplies \(0\ne g\in R,T\in R,\Delta\in\mathbb Z_{\ge0}\). The closest squared distance from \(T\) to \(gR\) equals \(\Delta\) in a YES instance and is at least \(\Delta+4\) in a NO instance. The public affine word and the two-way choice described below are additional to the previous order-two CVP reduction. [Source theorem and exact gap](https://arxiv.org/html/2608.23828v2#S1.SS1) · [Earlier ramified affine reduction](RAMIFIED_AFFINE_CVP_COMPLEXITY.md) · [Rotation representatives](ONE_AFFINE_REPRESENTATIVE_PER_ROOT_ORBIT.md) · [Capped exterior test](CAPPED_EXTERIOR_DIVISIBILITY_AT_THREE.md)

## A strict bit with a feasible public word

Define integers
\[
 M=12(\Delta+2),\qquad D=M^2(\Delta+1/2),\qquad A=D/4,
 \qquad C=3(2+A+M(\|g\|_1+\|T\|_1))+1 .
\]
Take the image of \(R^3\) under the map with physical arms
\[
   (x,z,u)\longmapsto
   \big(M(gx-Tz)+\zeta z,\ 2Az-(A+1)u,\ Cu\big).
\]
It has full rank because its triangular determinant is nonzero. In the written module basis take the \(u\) coordinate first, require it to be a unit at the ramified prime, and prescribe the all-zero rotation digits of \((u-1)/(1-\zeta)\). This is the valuation-zero first-pivot affine stratum. Give the public cutoff \(B=C^2+(A+1)^2\). The word with \((x,z,u)=(0,0,1)\) attains it.

The last arm implies \(0<\|u\|^2<2\) through the cutoff. The signed monomials are the only words of coefficient grade one and the prescribed digits select \(u=1\). Unless \(z=0,1\), the integral word \(2z-1\) has squared norm at least five. The second arm then has length at least \(A\sqrt5-1>A+1\). At \(z=0\) the only affordable word is the public one. At \(z=1\) the change in squared cost from that word is
\[
                \|M(gx-T)+\zeta\|^2-D .
\]
The two strict inequalities
\[
 (M\sqrt\Delta+1)^2<D<(M\sqrt{\Delta+1}-1)^2
\]
follow from the chosen \(M\). By the triangle and reverse triangle inequalities, the change is strictly negative if \(\|gx-T\|^2\le\Delta\) and strictly positive if \(\|gx-T\|^2\ge\Delta+1\).

The reading is the ordinary exterior product of the first and third physical arms in the power basis. At the public word it vanishes. At any affordable \(z=1\) word it reduces to \(\zeta\wedge 1\) up to a nonzero scalar over \(\mathbb F_3\), since \(3\mid M\) and \(3\nmid C\). The common projection ideal of these arms also equals the full local ring at three, so changing to its integral basis preserves the divisibility bit. On YES, all affine minimizers have nonzero reading modulo three. On NO, the public word is the unique affine minimizer and its reading is zero. This proves hardness with the choice of minimizer left to the solver. The orientation of the bit is nondivisibility for YES.

## The same known affine minimum in both cases

Take \(A=3(\Delta+2)+1\), \(\tau=(\Delta+1)/(4A)\), \(C=3(2+A+\|g\|_1+\|T\|_1)+1\) and \(K=4C+1\). Use the four physical coordinates
\[
    (gx-Tz,\ 2Az-(A+\tau)u,\ Cu,\ \zeta z+K t)\qquad(x,z,u,t\in R).
\]
Clear these coordinates by the common integer \(4A\), which is a unit at three, to obtain a full-rank integral module. All costs in the following calculation are before this uniform scaling. Use the same first local coordinate \(u\) and its zero rotation digits. Put \(B=C^2+(A+\tau)^2\), multiplying it by \((4A)^2\) for the actual integral instance.

Again \(u=1\) through \(B\), since \(C>A+\tau\). If \(z\ne0,1\) the second coordinate has length at least \(A\sqrt5-\tau>A+\tau\). For \(z=0,1\), the last coordinate at \(t\ne0\) has length at least \(K-1>\sqrt B\), so \(t=0\). The public \(x=z=t=0,u=1\) word has cost \(B\). At \(z=1\), the excess over \(B\) is exactly
\[
                 \|gx-T\|^2 +1-4A\tau=\|gx-T\|^2-\Delta .
\]
Thus the supplied word is an affine minimizer and the supplied value is the correct minimum in both YES and NO instances. In YES, at least one additional minimizer has \(z=1\). In NO, there are none. The exterior reading of the third and fourth actual arms vanishes at the public word and is nonzero modulo three at every \(z=1\) minimizing word. This proves the existential assertion for the known first shell, or equivalently coNP-hardness of universal divisibility there. An algorithm returning an arbitrary minimizer of this variant can always return the public word.

All parameter heights, module bases, marks and cutoffs have polynomial encoding length in the reduction input. A word through the written cap, its parameters by triangular inversion, its normalization digits and its exterior coordinates can all be verified in polynomial bit time. The homogeneous partner contains the horizontal word with \(x=1-\zeta\) and every other parameter zero. In the first construction its norm is at most \(2M\|g\|<C\), and in the second it is at most \(2\|g\|<C\) before uniform scaling. It is in \((1-\zeta)L\). Consequently the hardness concerns occupied affine caps, including an affine shell of known value. It does not establish hardness of homogeneous shortest-vector search or of the strict comparison on which the affine shell must beat its homogeneous partner.

For a finite check take the Gaussian field, scalar generator 4 and threshold 1. The target coordinates (1,0) and (2,2) have exact closest squared distances 1 and 8 by coordinate rounding. The competing branch in the three-arm construction lies 647 below the public word in the first case and 8,281 above it in the second. In the four-arm construction its excess before scaling is respectively 0 and 7.
