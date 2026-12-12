# Complete pure identities and the size of a forced root block

Alexander Kolpakov — Advent 2026

Companion to [Forced root blocks and reference-free integral Gram completion](FORCED_ROOT_BLOCKS_AND_REFERENCE_FREE_INTEGRAL_GRAM_COMPLETION.md). This note records the applicability test for the complete pure-polynomial identity system. It does not change that processor or claim a new family of protected original minima.

## 1. The dimension test

Let f=(f_1,...,f_P) be a written rational polynomial feature map in an actual lattice basis, and let

    T:Sym_P(Q)->Q[x],    T(H)=f(x)^T H f(x).

Use the entire coefficient map on the declared source, with no additional metric restrictions. Write Q=rank(T). Fix a feasible pure polynomial p and an invertible rational change of feature coordinates V. Suppose that the leading r by r block of V^T H V is the same for every solution of T(H)=p. Then

    r(r+1)/2 <= Q.                                      (1)

Indeed the surjective linear map R(H)=(V^T H V)_[1,r] vanishes on ker(T), because any two solutions differ by an arbitrary element of that kernel. It consequently factors through im(T). Its rank is r(r+1)/2, proving (1). In particular the condition does not depend on the chosen actual evaluation basis, and changing the right-hand side p cannot change this rank bound. If the affine system is empty, there is no completion to which the test applies.

The same conclusion holds if constancy is asserted only on the positive definite solutions and at least one such solution exists: that solution has an open neighborhood in the affine solution space. A sufficiently small perturbation in each kernel direction remains positive definite, so the same kernel-vanishing argument applies. No corresponding assertion about constancy on a discrete set of integral solutions is made here.

Thus, putting k=P-r, every completely forced block leaves

    k >= P-floor((sqrt(1+8Q)-1)/2).                       (2)

The tail budget in the root-block processor is D=sum_j d_j with positive integer d_j; hence D>=k. Inequality (2) is already enough to test whether its small-tail regime can occur on a specified full identity map. This argument does not use root classification or the values of the forced block.

## 2. Full quadratic features

For f=Phi_2(x)=(x_i x_j)_(i<=j), the actual whole-source value lattice is Z^P, with

    P=binom(N+1,2),    Q=binom(N+3,4).                    (3)

The first assertion follows from the values at e_i and e_i+e_j. The second follows because every monomial of degree four is a product of two degree-two monomials, while distinct monomials are linearly independent. Substitution in (2) gives the exact finite-dimensional bound, and asymptotically

    k >= (1-1/sqrt(3)-o(1)) P.                          (4)

In particular, the complete quadratic pure-identity system cannot force a root block with only O(log P) remaining coordinates when N grows. This conclusion includes every unimodular actual-evaluation change of feature basis.

## 3. The odd row bank

For odd h>=3 let Psi_h(x)_(ij)=x_i^(h-1)x_j. Its actual whole-source lattice is the transpose-parity lattice, with basis E_ii and E_ij+/-E_ji. It has P=N^2. The resulting rational coordinate change preserves the rank of the pure-value map.

Group raw products by their exact variable support. The image ranks per support of sizes one, two, three and four are respectively

    (1,5,10,6) for h=3;    (1,7,12,6) for odd h>=5.

For two variables the relevant pair sums of the exponents 0,1,h-1,h, excluding the two support-one squares, are {1,2,h-1,h,h+1,2h-2,2h-1}. For three variables the exponent patterns are permutations of (h,h-1,1), (2h-2,1,1), and (2,h-1,h-1); only the last three coalesce when h=3. For four variables choose the two positions with exponent h-1, leaving exponent one at the others. These descriptions prove the ranks directly. Therefore

    Q=N+5 binom(N,2)+10 binom(N,3)+6 binom(N,4), h=3;
    Q=N+7 binom(N,2)+12 binom(N,3)+6 binom(N,4), h>=5.   (5)

Equations (2) and (5) imply

    k >= (1-1/sqrt(2)-o(1)) P.                          (6)

The bound is uniform in the numerical odd degree within each displayed case. A large degree does not remove this particular complete-identity rank constraint.

## 4. Source restrictions and normalization

A source containing a full congruence grid a+D Z^N is Zariski dense. A polynomial vanishing on such a grid vanishes identically, by induction on N using the one-variable fact that a nonzero polynomial has finitely many roots. Thus replacing the whole source by a nonempty union of full congruence grids does not change the pure-polynomial identity rank. The actual value lattice may change; an invertible actual basis change still cannot change Q.

For a more restrictive source the identity-map image can only decrease in dimension. If the actual feature rank remains P, (1) still applies with that smaller dimension. If the actual rank itself decreases, it must instead be acquired and the bound reapplied in that actual smaller space. A quotient-only decrease cannot silently substitute for an original-word reader.

There is also a separate elementary normalization test. If the pure value has the form

    p(x)=(q(x)/c)^h,    h>=2,

with rational q(x) and nonzero rational c, then no rational source word has p(x)=2. Otherwise a rational number would have h-th power two, impossible by the exponent of the prime two in a reduced numerator and denominator. Such a radial value cannot supply even a single actual norm-two evaluation required by the forced-root-block processor. This includes normalized quadratic powers and the cubic value q(x)^3/8. It does not concern a general shifted harmonic polynomial or another nonradial pure value.

## 5. Exact retained scope

These are restrictions on the complete pure-identity system and on the stated radial normalization only. Additional input-derived metric equations can force a larger block by replacing that affine system with a smaller family. Such a family is useful only after its integral positive feasibility and original-minimum retention have been independently proved. A genuinely smaller acquired feature space is another possible route. Neither route is excluded here, and neither is supplied by the dimension count.

The [forced-block predecessor](FORCED_ROOT_BLOCKS_AND_REFERENCE_FREE_INTEGRAL_GRAM_COMPLETION.md) supplies the completion processor. The exact odd-row support ranks and actual basis are proved in [Classical support blocks and exact integral Gram-correction lists](CLASSICAL_SUPPORT_BLOCKS_AND_EXACT_INTEGRAL_GRAM_CORRECTION_LISTS.md).
