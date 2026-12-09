# Split-prime quadratic/tag products on exact coarse-score fibers

Analytical continuation, 2026-12-09. Root proposed using the norm of the actual coarse-score covector to make every split-coordinate score coefficient a unit; Socratic peer checked the exact hyperplane elimination and global density. Root, proof auditor, Socratic peer and results auditor completed all four FULL private saved-copy reviews: PASS. All four FULL final repository-copy reviews also PASS. No mathematical execution is used.

## 1. Hypotheses and the covector unit test

Let K=Q(zeta_(2n)) have dyadic degree n>=16, R=O_K, and let I be an actual fractional ideal with I bar(I)=R. Put q(x)=Tr(x bar(x))/n and use its real inner product. The ordinary lattice is integral and selfdual: normalized traces of R are integral and N(I)=1. Supply a nonzero v in I and the integer score S(x)=<v,x>. Let p be an odd rational prime completely split in K, and assume

    p>q(v)^(n/2).                                         (1)

The special twist I=P0/bar(P0), with P0 over this p, is included; the proof uses only the stated unitary hypotheses. Supply rational Delta,c,epsilon with Delta a p-adic unit, c in Z_p and epsilon/Delta in Z_p, and a rational additive reading ell integral on I tensor Z_p. Define Q_iso=q+epsilon(c+ell)^2, T=Q_iso/Delta, tau=sigma_(-3), W=x^3 tau(x), and J=I^3 tau(I).

The integral ideal D_v=(v)/I has positive integer norm N(D_v)=N_K/Q(v), because N(I)=1. Arithmetic-geometric mean gives N_K/Q(v)<=q(v)^(n/2). Thus (1) implies p does not divide N(D_v). At the split place choose a semilocal generator b of I with b bar(b)=1; in split coordinates b_P'=p^(v_P'(I)) works. Write v=b d and x=b a. Every d_P' is in Z_p, and N(D_v) being a p-unit forces EVERY d_P' to be a unit. Consequently

    S(b a)=(1/n) sum_(P'|p) d_bar(P') a_P'               (2)

has unit coefficient on every split coordinate. This uses the coarse integer score, not the fine-code covector, which need not belong to I.

## 2. Exact score plus one tag has a full product image

Fix P over p and normalize Y=W(x)_P/W(b)_P. For every exact s in Z_p,

    {(T(x),Y(x)):x in I tensor Z_p, S(x)=s}=Z_p^2.        (3)

Indeed Y=a_P^3 a_(tau^(-1)P). The two positions are distinct and nonconjugate for n>=16. Fix a_P=1 and a_(tau^(-1)P)=y for an ARBITRARY exact y in Z_p. In the remaining n-2 variables the quadratic part of q/Delta has rank n-4 modulo p: the two affected hyperbolic partners become only linear terms. At least one remaining score coefficient is a unit by (2). Solve S=s EXACTLY for that coordinate over Z_p, retaining the affine constant and every linear term. Restricting a quadratic form to a hyperplane lowers its rank by at most two: after an invertible linear change, deleting one row and its column has that bound. The restricted q/Delta therefore has rank at least n-6. The remaining isolation term (epsilon/Delta)(c+ell)^2 changes the quadratic matrix by rank at most one, leaving rank at least n-7>=3, uniformly in s,y and ell.

Every affine quadratic of rank at least three over odd F_p has a smooth point on every level. If its radical has a nonzero linear term, that coordinate supplies the level with unit derivative. Otherwise complete the square on the nondegenerate part. A diagonal ternary subform represents every nonzero target by the intersection of two sets of square multiples of size (p+1)/2, with the third coordinate zero. It represents zero nonsingularly by setting the third coordinate to one and solving the resulting binary target. These vectors are nonzero in the nondegenerate part, so their derivative is nonzero. This argument also covers any translated target after completing the square.

For any desired exact T-value, choose such a smooth residue point and lift one free coordinate by Hensel while keeping all other free coordinates fixed. The eliminated coordinate follows the exact score equation throughout. The fixed tag coordinates remain fixed, so the lift attains the desired T and y simultaneously. All values are integral, proving (3). This is a local existence proof, not a claimed finite global witness for arbitrary p-adic targets.

## 3. All-degree Newton module and global exact fibers

For finite nonnegative degrees d,D, (3) gives the exact local rectangular module

    {F in Q_p[T,Y]:deg_T F<=d,deg_Y F<=D,
       F(T(x),Y(x)) in Z_p for every x with S(x)=s}
       =sum_(i=0)^d sum_(j=0)^D Z_p binom(T,i)binom(Y,j). (4)

Repeated finite differences on integer Cartesian nodes prove necessity of the Newton coefficients. Their sufficiency follows because binomial polynomials are integer-valued on Z_p, by continuity from nonnegative integers. In particular d,D<p gives the ordinary monomial coefficient module. This is an all-degree equality for one tag; it is not a denominator bound for some chosen rows.

Now let s be an integer with nonempty ORIGINAL fiber I_s={x in I:S(x)=s}. Ordinary integer normal forms acquire an actual point a_s and the full kernel lattice Lambda=I intersect ker S, so I_s=a_s+Lambda. Tensoring its exact ordinary linear equation with Z_p shows Lambda tensor Z_p=ker(S:I tensor Z_p->Z_p). Thus I_s is dense in the entire local exact-score fiber, not merely in a finite-index local subspace.

More generally impose finitely many congruence conditions at rational primes DIFFERENT from p, and suppose the resulting global source A is nonempty. Fix an admissible original point a*. There is an integer m prime to p such that a*+m Lambda is contained in A. Its p-adic closure is a*+Lambda tensor Z_p, the full exact-score fiber. Therefore (4) also describes coefficient integrality at P on A. Closedness of Z_p and continuity give this assertion directly; finite-bank value/coefficient duality identifies it with the localization of the complete global coefficient module. A same-prime condition, exact energy equality or real cap is NOT covered by this density argument.

Restoring W scales its j-th value column by W(b)_P^j and the corresponding coefficient column by the inverse. This retains the actual ideal J and its local valuations. A selected noncoordinate span must still use its actual value projection and coefficient dual; the rectangular statement does not identify its first filtration scale or metric.

## 4. Sparse unit tag targets after the exact score

Take k>=1 distinct conjugate tag readings, normalized at P by their values on b, and assume n>=4k+6. Their edges are Y_g=a_g^3 a_(tau^(-1)g). Each tau-cycle has length n/2 and k<n/2, so the chosen edges form disjoint paths. For arbitrary UNIT tag targets, assign a unit at the first vertex of each path and solve in the edge direction by a_next=Y_g/a_g^3. This fixes at most2k coordinates, all units. No cube-root choice is required.

The remaining q/Delta matrix has rank at least n-4k. A remaining score coefficient is a unit, so exact elimination of S=s lowers rank by at most two, and the isolation update lowers it by at most one more. The bound n-4k-3>=3 gives the same smooth-point/Hensel argument, hence

    image(T,Y_1,...,Y_k on S=s)
                  contains Z_p times (Z_p^*)^k.          (5)

For T-degree d<p and individual tag degrees D_i<p-1, use scalar nodes0,...,d and unit nodes1,...,D_i+1. Every tuple is attained by (5); the coordinate Vandermonde determinants are units. Thus the complete local coefficient module in this rectangle is exactly the ordinary monomial module, with the explicit tag-ideal scalings restored. The full written rectangle is charged. No all-degree multitag product description, complete tau-cycle claim, or same-prime/capped-source claim is made.

## 5. Uniform coarse-score threshold, cost and scope

For the acquired canonical-unitary chart, let v_1,...,v_n be its full ordinary dual basis, with ||v_i||<=R0/sqrt(C0), and choose coarse weights1<=w_i<=K0=4nR0. Then v=sum_i w_i v_i is nonzero and

    q(v)<=(K0 nR0)^2/C0=:Vmax.                           (6)

Any split p>Vmax^(n/2) therefore makes the preceding conclusions simultaneous for EVERY coarse draw and EVERY nonempty exact score fiber. In the established canonical chart R0=8192n^4 and C0>=mu>=1, so log(1+Vmax^(n/2))=O(n log n). The threshold has polynomial written size even though its numerical value can be large. A selectable large-prime twist family may impose this threshold; any acquisition of such a prime retains its own prime-supply cost. This note does not charge a numerical scan through that threshold as polynomial bit time.

The norm/unit test uses exact ideal and rational arithmetic; the comparison in (1) can be made by integer/rational powers with numerical n charged. Under the inherited factorization/local-chart contract, local split charts, normal forms, coefficient transformations and Newton matrices have polynomial bit cost in the written field/ideal/score data and the numerical degrees/full rectangle size, with a fixed exponent on ORIGINAL height. There is no p-sized residue table, enumeration to precision p^T, or algorithmic demand for the arbitrary p-adic witnesses used in the proof. The ordinary exact-score kernel and all nonempty-source premises are retained; nonemptiness of arbitrary extra congruence conditions is not decided here for free.

The baseline [SPLIT_PRIME_QUADRATIC_TAG_PRODUCT](SPLIT_PRIME_QUADRATIC_TAG_PRODUCT.md) supplies the unconditioned product/rank argument. [EXACT_COARSE_SCORE_AFFINE_SOURCE_VALUE_ACQUISITION](EXACT_COARSE_SCORE_AFFINE_SOURCE_VALUE_ACQUISITION.md) supplies actual ordinary fibers and their complete arithmetic acquisition. The added step is the norm-based ALL-coordinate unit test, allowing an exact score hyperplane without a new defect-prime mixed division in the stated bank. It does not exclude useful projection geometry, other-prime divisions, larger tag degrees, exact-energy/cap arithmetic or a passing certificate. No arbitrary-input capture or exact-SVP theorem follows.

Review record: all four FULL private saved-copy reviews through (6), Sections 1–5 PASS. All four FULL final repository-copy reviews also PASS. Mathematical body and citations are frozen after all four final reviews; no mathematical execution is used.
