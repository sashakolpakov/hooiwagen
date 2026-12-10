# A fixed-arithmetic real-parameter search for simultaneous offset equations

Constructive companion, 10 December 2026. Root proposed varying only the penalty readings in the already acquired joint-offset construction. The feature maps and their complete coefficient lattices remain fixed, while EVERY parameter value retains all original cap words through a common integer lift. This gives a complete classical search for a specified sufficient determinant gate, followed by the previously priced quantum equation selector and original reader. It does not assert feasibility of that gate.

## 1. The fixed data and the variable reference

Retain the data of the fixed-rank diagonal joint-offset companion: original full R-lattice L in K^r, ordinary dimension rn, original positive rational Gram G, rational cap B>0, k integer auxiliary variables, fixed positive rational M, and fixed field readings

    X_j(x,t)=x_j,
    Y_j(x,t)=gamma_j sigma(x_j)+sum_i b_ji t_i,

where gamma_j!=0. For each coordinate j retain a selected homogeneous binary bank of numerical degree h_j and actual projective R-rank p_j, with its COMPLETE acquired coefficient lattice Gamma_j. Its ordinary rank is d_j=n p_j. Acquisition is performed once on L direct-sum Z^k, using the actual two-reading value projection and duality in the parent. None of these data depends on the parameters below.

Supply a k-by-rn matrix E(theta) of rational polynomials in a real parameter vector theta in R^a. The total degree of each entry is at most e, and the complete written polynomial coefficients, their bit heights and their number W are charged. Define

    Q_theta(x,t)=q(x)+M||t-E(theta)x||_2^2,
    C=B+Mk/4,  N=rn+k.                                      (1)

For EVERY real theta, this is positive definite and has determinant M^k det G. For every original x with q(x)<=B, rounding the real coordinates of E(theta)x to nearest integers gives a t in Z^k with Q_theta(x,t)<=C. Thus the common reference retains every original minimum for all parameter values, without enumerating t. This existence statement is meaningful even at a real theta; the algorithm ultimately returns a rational theta and uses only exact rational data.

All r equations must use the SAME theta and the SAME reference (1). Optimizing each coordinate separately would not establish a common lift. The source arithmetic remains fixed because E occurs only in Q_theta, not in X_j,Y_j or L direct-sum Z^k. In particular, no coefficient integrality at a real-algebraic or new rational feature offset is inferred from integrality at a different offset. Varying gamma_j or b_ji is outside this fixed-lattice statement.

## 2. Polynomial moment Grams with constant denominators

In the original ordinary source basis, exact inversion of the block matrix gives

    Ghat(theta)^(-1)=
      [[G^(-1),G^(-1)E(theta)^t],
       [E(theta)G^(-1),M^(-1)I_k+E(theta)G^(-1)E(theta)^t]].   (2)

Every entry is a rational polynomial of degree at most2e. Its denominators are constant rational input denominators; no theta-dependent inverse determinant appears. The formula follows by the triangular coordinate change (x,t)->(x,t-E(theta)x), not by an approximation.

Let H_j(theta) be the normalized spherical mean of q0(F_c(X_j,Y_j)) on Q_theta=C, in an ACTUAL ordinary basis of Gamma_j. The parent four-form Wick computation and radial factor give

    H_j(theta)=C^(h_j) E[q0(F_c(Z_theta))]
                    /[N(N+2)...(N+2h_j-2)],                 (3)

where Z_theta has covariance (2). A degree-2h_j Gaussian moment is a polynomial of degree h_j in pair covariances. Consequently EVERY entry of the ordinary Gram H_j(theta) is a rational polynomial of degree at most2e h_j. Compute these polynomials explicitly using the four linear forms X_j,Y_j,bar(X_j),bar(Y_j), polynomial arithmetic in theta and a four-index Wick recurrence. Field trace and the fixed actual coefficient-basis transport preserve this degree bound. A division-free determinant algorithm then acquires det H_j(theta), of degree at most2e h_j d_j, without expanding a list of permutations or dividing by a symbolic pivot.

These metrics are positive for every real theta. The parent proves that the selected homogeneous binary functions have no global source identity; a homogeneous polynomial vanishing on a full positive ellipsoid sphere would vanish everywhere. Output multiplication by zeta preserves q0 pointwise, so every H_j(theta) is compatible with its coefficient marking. No input scalar invariance of Q_theta is required.

Put h_max=max_j h_j, d_max=max_j d_j, and

    D_*=max(2,2e h_max d_max),
    Omega=binomial(D_*+a,a).

All polynomial arrays used above have at most Omega monomials. Their acquisition costs a fixed polynomial in rn+k,n,W,a,e,h_max,d_max,Omega and the charged input height. After positive constant denominator clearing, their coefficient bit length tau is bounded by poly(rn+k,n,W,a,e,h_max,d_max)*(beta+1), for an absolute polynomial. Here beta includes the written source, original Gram, B,M, all fixed readings and the supplied polynomial family. The already acquired Gamma_j bases have polynomial height in these data by the parent theorem. Inversion of G uses determinant/minor bounds; Wick products have h_j factors and determinants d_j factors. Thus the dependence on ORIGINAL beta has a fixed exponent. Numerical degrees and the logarithms of all written rational values, including B, remain charged. No inverse geometric margin or numerical parameter grid is introduced.

## 3. Complete search for one joint sufficient gate

For each j set kappa_j=binomial(N+h_j-1,h_j), the fixed full-sphere evaluation bound from the parent, and form the rational polynomial

    f_j(theta)=1-kappa_j^(d_j) det H_j(theta).                (4)

On the everywhere-positive reference family, f_j>0 is exactly kappa_j det H_j(theta)^(1/d_j)<1. Clear its CONSTANT rational denominators by a positive integer. The resulting integral polynomial has degree at most D_* and coefficient height included in tau. All arithmetic uses integer powers; no normalized-determinant root is introduced as an extra variable.

Decide the simultaneous strict system

    f_j(theta)>0 for every j=1,...,r.                        (5)

Use the inherited open-semialgebraic rational-point contract: for s integral polynomials of degree at most D and coefficient bit length tau in a variables, a strict-inequality formula can be decided in tau^O(1) s^(a+1) D^O(a) bit operations; if nonempty, it has an acquired rational witness with coordinate bit lengths at most tau D^O(a). Thus (5) costs tau^O(1) r^(a+1) D_*^O(a), including a rational witness whenever ANY real witness exists. There is no convexity assumption. Unbounded domains and arbitrarily narrow open feasible sets are included in this imported contract. If a=0 or E is constant, simply test the resulting fixed rational inequalities. Any optional additional parameter restrictions would need their own written strict-polynomial description and charged degree/height; none is silently imposed here.

Substitute the returned rational theta_* into E and all H_j, and verify (5) exactly. The resulting coefficient-metric input bits are at most a quasipolynomial factor times a fixed polynomial in original beta in the regime below. An infeasible result excludes only this simultaneous WHOLE-DETERMINANT sufficient gate in the declared family. It does not exclude a smaller first slope at some parameters, a different bank, or another equation method. Equality is not a passing test. In particular this procedure does not describe varying canonical-filtration strata, optimize rational Gram content, or decide arithmetic unit-shell existence.

## 4. Equation extraction, shared capture and total cost

At theta_*, the first canonical normalized covolume nu_(j,1) satisfies nu_(j,1)^2<=det H_j(theta_*)^(1/d_j). Therefore (5) implies kappa_j nu_(j,1)^2<1. The published canonical zero-prefix theorem acquires its nonzero first term, and EVERY coefficient in that term evaluates to zero as an element of R on every actual joint source point in (1). This uses the integral-image/semistable quotient argument, with no short-basis, coefficient norm or lift-CVP premise. Select one nonzero coefficient for each j. Global nonidentity is already proved in the fixed-rank parent.

All resulting equations hold on the SAME joint reference. The parent therefore factors all F_j(1,Z), uses enlarged zero-coordinate branches and their actual integer projection images of rank at most2r+k, and minimizes the ORIGINAL q there. Every original minimum has one nearest-integer lift satisfying all equations. Taking the least grade among all branches recovers an original minimum with no root-hit probability. All false roots, zero images and original reader costs are included. The auxiliary cap is dropped after actual projection exactly as in the parent.

For clarity, the primary Corollary9.9 cost for coefficient R-rank p_j is exp(O(p_j^4 log^2(2n)+p_j^8)) times a fixed power of the evaluated input bits, under its discharged sampler contract. Definition9.8 permits recognized failure with probability at most one half; O(log(r/epsilon)) retries per coordinate give total failure at most epsilon, or use expected Las Vegas retries. The deterministic rational search contributes no error. Any separately randomized reader is assigned its own error budget. If a stronger conservative short-row gate is desired, replace kappa_j in (4) by kappa_j(16d_j)^2 and use the corresponding B(b) contract; this variant is unnecessary for the zero-prefix conclusion.

For fixed r, k=O(log n), a=O(log n), quasipolynomial numerical e,h_max and written polynomial-family size, and bounded or polylogarithmic processed p_j, the displayed search, witness height and primary calls have general quasipolynomial dimension cost with a fixed original-bit exponent. The original reader additionally costs product_j(h_j+1) times 2^O((2r+k)^2) and a fixed polynomial in its input height. If the numerical degrees and written data dimensions are polynomial and the p_j are bounded, the displayed dimension costs have the strict exp(O(log^2 n)) regime. Superpolynomial numerical degree or growing polylogarithmic coefficient rank need not preserve that strict exponent. Merely writing a small parameter vector does not make a large arbitrary marked rank affordable.

The construction does not cure an empty feasible set. In particular the parent's auxiliary-only obstruction remains: when some b_ji!=0, M<=C and an occupied word has x_j!=0, the endpoint-only bank cannot have the required nonzero universal equation. The bank {X_j^h,X_jY_j^(h-1)} removes that particular obstruction, but feasibility of (5) is still an actual test. What is obtained here is a full search for a passing reference within an input-written family whose arithmetic is fixed and whose minimum retention is unconditional for every parameter value.

## 5. Attribution and review scope

The direct new parent is [fixed rank diagonal joint offsets and original word readout](FIXED_RANK_DIAGONAL_JOINT_OFFSETS_AND_ORIGINAL_WORD_READOUT.md), SHA256 `30eb01489eda857ac267ae5e09f2cdf4cbbe0081297307be7a1aab4b1b9d8955`, including its shared-reference, actual-image, zero-coordinate and auxiliary-only guards. Its unary precursor is SHA256 `fe26016f1a70830db8927da9825a4f602abe8128816e57d9310d52b9d88c8e43`. Both complete saved bodies were read during this derivation.

The entire frozen [real algebraic quadratic reference optimization and determinant equations](REAL_ALGEBRAIC_QUADRATIC_REFERENCE_OPTIMIZATION_AND_DETERMINANT_EQUATIONS.md), SHA256 `88f95ceb8abea6f1643de802fb8ac48e8de14a977f1fdc07a3c31d836d0164ed`, was freshly reread. Its strict rational-point contract is Safey El Din--Zhi, Proposition2.5 and Corollary2.6, [arXiv:0910.2973v1](https://arxiv.org/pdf/0910.2973v1); the operative statements and the primary canonical-filtration contracts retain the earlier direct-source FULL reviews. No new proof of that imported algorithm is claimed here. The published [CANONICAL_LOW_SLOPE_PREFIXES_AND_AFFINE_LABEL_DECODING](CANONICAL_LOW_SLOPE_PREFIXES_AND_AFFINE_LABEL_DECODING.md) and [ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION](ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION.md) supply the extraction and actual arithmetic, respectively. The fixed common-parameter arithmetic note SHA256 `d6056184ea3db6b7e32d39a46490cff7858dde62570522266db32a9068b5e13b` was freshly reviewed in full, but it is not needed to vary E here: the features themselves remain fixed.

Real-algebraic search, auxiliary-variable lifting and integer-value acquisition are inherited operations. The present composition is the fixed-arithmetic family (1), its polynomial inverse (2), and simultaneous strict tests (5) on one universally retaining reference. No unrestricted exact-SVP conclusion is asserted.

Related bundled sources: [joint integer offsets and perturbed binary equation readout](JOINT_INTEGER_OFFSETS_AND_PERTURBED_BINARY_EQUATION_READOUT.md), [common integral coefficients for offset families and integer boxes](COMMON_INTEGRAL_COEFFICIENTS_FOR_OFFSET_FAMILIES_AND_INTEGER_BOXES.md).

Provenance: the reviewed private precursor has SHA256 `2131d9c2ecd312f3acc171c13094fbe32eea02f1ed38bd5adb8a213a0ce521dd`. This repository copy changes only publication metadata and citations. Hashes attached to private predecessors identify those reviewed snapshots; linked repository copies may include their recorded metadata or scope clarifications.
