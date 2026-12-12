# High-precision semilinear cuts give small original sections

Analytical note, 2026-12-09. Root proposed the Moore-minor extension of the separately reviewed product-matrix reader. Socratic peer checked the rank, precision, affine slice and prior overlap. All four FULL private saved-copy reviews through (5), Sections 1–5: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.

## 1. Written source, local integrality and cap

Let n>=8 be dyadic, K=Q(zeta_(2n)), R=O_K, tau(zeta)=zeta^5, gamma=tau^2, E=Fix(gamma)=Q(zeta_8), and m=[K:E]=n/4. Fix a prime Q above5, of norm 5^(n/2). Gamma preserves Q and acts exactly on O_a=O_(K,Q)/Q^a. The source L is a full ordinary Z-lattice of dimension D=nr in a written K^r chart, with an arbitrary positive rational quadratic form q. Neither R-stability of L nor invariance of q under the mark is required. Write xi(x) for its field coordinates and H for q's positive rational Gram in the standard cyclotomic power-basis coordinates on K^r.

The local interface requires xi(L) contained in O_(K,Q)^r. This is checked on the ordinary generators. One can always obtain such a chart by globally clearing their denominators and transporting the metric, then supplying the local cut IN THAT CHART. A cut previously supplied on fractional coordinates cannot silently be reinterpreted at the same precision after this change. Given a Q-integral chart, choose a rational integer d>=1 with d xi(L) contained in R^r, and put eta=1/Tr(H^(-1))>0. The integer d may be divisible by5; local integrality is a separate premise.

Supply an UNSHIFTED rational cap B>0. If B<eta/d^2, no nonzero source word is affordable: a nonzero coordinate of d xi(x) is integral, its absolute field norm is at least1, and normalized trace/AM--GM gives q(x)>=eta/d^2. Otherwise put t=r+1 and choose an integer a>=1 satisfying

    5^a > [d^2 t n 2^D B/eta]^t.                          (1)

The least such positive a is found by rational integer-power comparisons. Its numerical size is polynomial in n,r and the ORIGINAL written source, metric and cap heights. Supply A in Mat_r(O_a). A need not be invertible and no cocycle identity is assumed. More highly precise supplied data may be reduced; lower-precision data are not assumed to admit a freely chosen valid lift.

The named homogeneous cut is the actual ordinary lattice

    Lambda_A={x in L: gamma(xi(x))=A xi(x) mod Q^a}.          (2)

It contains 5^aL. Reduction in the stated local chart and ordinary integer kernels/HNF acquire it exactly, with the original metric and coordinate lifts. The result below returns its least nonzero word if that minimum is <=B, and otherwise certifies that no nonzero word of this named cut lies through B. It does not assert that a supplied A captures an original minimum.

## 2. Modular Moore minors and exact E-rank

For s words x_1,...,x_s in Lambda_A form the rm-by-s matrix M whose row (i,j), 1<=i<=r and 0<=j<m, has entries gamma^j(xi_i(x_l)). Iterating (2) gives gamma^j(xi)=A_j xi modulo Q^a, where A_0=1 and A_(j+1)=gamma(A_j)A. Thus every row block of M modulo Q^a is an O_a-linear combination of its first r rows. Every t-by-t minor, t=r+1, therefore belongs to Q^a O_(K,Q). The integrality premise in Section1 is essential for this determinant assertion; fractional uncontrolled rows would lose valuation.

Over K the rank of M equals the E-linear rank of x_1,...,x_s in K^r. Indeed the E-linear map E^s -> K^r with these columns preserves rank under the faithfully flat extension E -> K. The Galois isomorphism K tensor_E K = product_(j=0)^(m-1) K sends its extended map to exactly the displayed matrix of all gamma-conjugates. Consequently vanishing of all t-minors proves E-rank <=r, without an R-module condition on the source or an isometry condition on gamma.

Suppose every x_l has q(x_l)<=2^D B. Since H>=eta I, its field-coordinate power-basis coefficients have squared sum <=2^D B/eta. Cauchy--Schwarz at ANY embedding therefore gives

    |sigma gamma^j(xi_i(x_l))| <= sqrt(n 2^D B/eta).         (3)

For any t-minor Delta, the algebraic number d^t Delta is integral. It also lies in Q^a, by the modular determinant assertion and d integral. If nonzero, its field norm has absolute value at least (NQ)^a. Hadamard applied to its t rows at every embedding gives the contradictory bounds

    5^a <= |Norm(d^t Delta)|^(2/n)
         <= [d^2 t n 2^D B/eta]^t < 5^a.                   (4)

Thus all these minors vanish exactly. Formula(3) bounds conjugate COORDINATES using the original positive Gram; it does not assume q(gamma x)=q(x). No minors, tensor bases or Galois-row matrices have to be enumerated by the algorithm: they prove the rank bound.

## 3. LAST-pivot LLL and exact homogeneous readout

Run exact size-reduced 3/4-LLL on Lambda_A in its original rational Gram. If d_i are its squared Gram--Schmidt pivots, keep the prefix through the LAST k with d_k<=B; use the empty prefix when none exists. A vector whose last nonzero integral basis coefficient has index i>k has energy at least d_i>B. Every through-B vector is therefore an INTEGER combination of this retained prefix, not merely a point of its rational span.

Adjacent LLL inequalities imply d_i<=2^(k-i)B for i<=k. Size reduction gives q(b_i)<=2^(D-1)B, and hence the weaker 2^D B used in(3). Apply Section2 to all retained basis vectors. Their E-span has dimension <=r, so their ordinary rational rank k is at most [E:Q]r=4r. The actual prefix lattice contains every affordable word and remains a sublattice of Lambda_A.

Solve exact ordinary SVP on this prefix in the original metric. Return a least nonzero word only if q<=B. If the prefix is empty, or its minimum exceeds B, the named cut has no nonzero through-B word. If it contains a through-B word, a global minimum of Lambda_A is through B and lies in the prefix, so the returned minimum is exact for Lambda_A. Arbitrary supplied matrices, inconsistent intended interpretations, large index and empty caps obey the same proof; no genuine-signal promise is used for this operation.

## 4. Affine cuts retain the ACTUAL slice

For a supplied b in O_a^r consider gamma(xi(x))=A xi(x)+b modulo Q^a on x in L. Introduce an ORDINARY integer h, the source L direct-sum Z, and the matrix A_tilde=[[A,b],[0,1]] on field coordinates (xi,h). The homogeneous constraint gamma(xi)=A xi+b h, gamma(h)=h defines an actual full ordinary-rank D'=D+1 lattice. Its last equality is automatic for integer h. This source is not asserted to be an R-lattice or to have ordinary rank n(r+1).

Use q_tilde(x,h)=q(x)+B h^2, cutoff B'=2B, and the positive field-coordinate extension with Gram H_tilde=diag(H,B I_n). Take eta'=1/Tr(H_tilde^(-1)), r'=r+1, t'=r+2, the same denominator d, and choose the supplied precision using

    5^a > [d^2 t' n 2^(D+1) (2B)/eta']^t',  a>=1.         (5)

The preceding Moore and LLL arguments use D' as the ordinary source dimension and r' as the field-coordinate count. They remain valid for this lower-dimensional ordinary source because H_tilde is a positive extension of its actual metric and all source coordinates are Q-integral. The retained prefix has ordinary rank <=4(r+1), and contains every (x,1) with q(x)<=B satisfying the original affine congruence.

By integer normal forms slice the ACTUAL retained prefix lattice at h=1, preserving every congruence and the original source membership. An empty slice certifies no capped affine word. Otherwise minimize q on this affine lattice by ordinary exact CVP, in dimension at most 4(r+1)-1, and compare with B. If zero exclusion is desired and the slice contains x=0, its projected x-lattice is homogeneous and exact SVP handles that case. All returned points satisfy the named affine cut. One must NOT replace this slice by an unconstrained original section and claim affine feasibility; any enlargement must reimpose the original congruence and h=1.

## 5. Cost, prior credit and remaining acquisition

All computations before the final solver are deterministic polynomial bit operations in n,r, a and the original written data. The local ring at FIXED5 is acquired by finite-field factorization and coprime Hensel lifting. Reducing a Q-integral coordinate written with a nonunit denominator uses its known denominator valuation as guard precision; that valuation is polynomial in its original height. The resulting congruence maps are ordinary Z-linear maps on finite rings. HNF stores indices with O(a n r) bits rather than enumerating their cosets. LLL, kernels and the affine slice have polynomial original-coordinate heights. There is no iteration of height-dependent source recursion.

The final SVP/CVP cost is 2^O(r) times a polynomial in the ORIGINAL written heights, using the existing exact rational-Gram ordinary lattice interface. Thus fixed r gives a deterministic classical polynomial algorithm; growing r is explicitly charged. All comparisons, empty slices and false matrices are included. The high-precision threshold is a bit-cost bound, not a loop through 5^a. The local matrix still must be supplied or acquired at that precision within a separately stated budget.

The LAST-pivot operation is inherited from [GRAM_LLL_ORBIT_CHART_NORMALIZATION.md](GRAM_LLL_ORBIT_CHART_NORMALIZATION.md), [NORMALIZATION_AND_RIGIDITY_CONTINUATION.md](NORMALIZATION_AND_RIGIDITY_CONTINUATION.md) and [ISOLATED_AFFINE_RENEWAL.md](../../ISOLATED_AFFINE_RENEWAL.md). The concurrent, unpublished and unbundled `research-audits/dyadic-single-row/SMALL_ADDITIVE_RESIDUE_FAMILIES_IN_ANY_MARKED_LATTICE.md` (SHA256 `ec7dd7c610d6ffa23e478c91f805f44b75d49a0e3393d65752bedcd8b2cc1a3d`) already prices good-prime semilinear fibers, including affine right sides, through bounded residue-family size and an affordable affine hull. This is prior attribution, not an operative dependency of the proof above. Its stated marked invariant-metric, near-first-scale algorithm acquires a short dual frame using the fixed-rank quantum interface; it also discovers primes of a supplied global integral map. The present composition credits that semilinear-fiber interface and pays a larger polynomial-bit precision for a direct ordinary-LLL argument, with arbitrary positive rational metric and a named integral local matrix. The unpublished, unbundled `research-audits/dyadic-single-row/AFFINE_SEMILINEAR_MAPS_IN_DENSE_TOWERS.md` (SHA256 `c19b3918e998d8c4bc05f2c2f740f5c3ef93212f381576b6bef77b764f092e91`) is a distinct global isometry/field-frame antecedent, not an operative input or this local high-precision decoder.

The published [product-matrix reader](HIGH_PRECISION_GALOIS_PRODUCT_MATRIX_READOUT.md) reduces a supplied product matrix to at most eight particular scalar semilinear branches and returns original competitors. Here no projective residue vector is supplied; the matrix semilinear equation itself gives the small E-rank. Standard Galois base change, Hadamard, the algebraic norm divisibility and the inherited LLL bound supply the entire new proof above. The ordinary leaf interface is the one used in tracked [PROJECTIVE_RESIDUE_DESCENT.md](../../PROJECTIVE_RESIDUE_DESCENT.md), based on [exact SVP/CVP of Micciancio--Voulgaris](https://doi.org/10.1137/100811970). The unpublished, unbundled `research-audits/dyadic-single-row/RATIONAL_PROGRESSIONS_OF_CHILD_SYNDROMES.md` (SHA256 `fb69695ecd8ed11247416fb1a01dcd2c51f5582f7184de8d7ed7903c17d3f767`) is a related prior application, not an additional dependency. No global matrix supplier, minimum coverage, phase equidistribution or tensor adequacy theorem follows.

All four FULL private saved-copy reviews through (5), Sections 1–5: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.
