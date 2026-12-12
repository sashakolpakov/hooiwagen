# Gaussian small-support search for unary affine norm jets

Analytical proof, 2026-12-09. All four full final-copy reviews through (6), Sections 1--4, by author/Socratic peer, root, proof auditor and results auditor: PASS. Author full frozen-copy readback: PASS. This prices measured Gaussian certificates on declared supports, not coverage of an original minimum or a useful equation decoder. No mathematical execution is used.

## 1. Actual source and complete coefficient lattices

Use K=Q(zeta), zeta^e=i, e>=4 dyadic, and A_0=Z[i]. Retain the [unary affine normalization](UNARY_AFFINE_NORM_JET_VALUE_CLOSURE.md) J=b^(-1)I and alpha'=alpha b bar(b), so J_(pi)=O_(pi) and q_J(z)=av_K(alpha' z bar(z))=q_I(bz). Every odd ideal condition and original-word map remains exact. Define

    Norm_(K/Q(i))(1+Tz)=sum_(j=0)^e d_j C_j(z)T^j,
    d_j=e/gcd(e,j), C_0=1.

The complete degree-at-most-k value lattice V_k(J) is acquired in (e+k+2)^O(k log^2(e+2)) beta^O(1), where k>=1 is numerical and beta is original written height. It has rank N=binom(e+k,k).

Fix numerical 1<=u<=N-1. For a nonempty support S of at most u NONCONSTANT C-monomials of total C-degree at most k, project V_k(J) to S and take its bilinear Gaussian coefficient dual L_S. This is exactly the lattice of supported polynomials integer-valued on actual J, with ordinary rank 2|S|. The unary Jacobian proves physical independence. Every selected monomial has physical degree

    w(nu)=sum_(j=1)^e j nu_j, 1<=w(nu)<=ek,              (1)

and vanishes at zero. The constant column is excluded, not silently subtracted from an integer-valued polynomial.

## 2. Exact compact Gram and the correct mixed-degree bound

For rational rho>0, at each embedding sigma fixing i use the local degree-at-most-k Fock line metric

    ||Z^j||_sigma^2=j! (rho/sigma(alpha'))^j,
    <Z^j,Z^l>=0 for j!=l.                              (2)

The product reference over the e embeddings has evaluation kernel

    product_sigma sum_(j=0)^k
      [sigma(alpha')|sigma(z)|^2/rho]^j/j!
       <=exp(e q_J(z)/rho).                            (3)

All selected polynomials lie in this space: each C_j is elementary multilinear in the embedding variables, so a product of at most k features has degree at most k in each embedding block.

Interpolate C_j from the e+1 norms Norm(1+t z),0<=t<=e. Expanding the bank requires (e+2)^O(k) raw products Norm(F(z)), deg F<=k. Their local pairings use only k+1 coefficients with weights (2); global raw pairings are relative norms of those pairings. Apply the exact Gaussian-rational interpolation matrices on both sides, retaining every denominator. This acquires the positive definite Gram Gamma_S(rho) in (e+k+2)^O(k) times a fixed polynomial in original and rho bit heights. No full physical array or algebraic Cholesky field is used.

Physical degrees are orthogonal, and a degree-w block scales by rho^w. Thus, for every real c>=1,

    c Gamma_S(rho)<=Gamma_S(c rho)<=c^(ek) Gamma_S(rho). (4)

These inequalities survive arbitrary exact coefficient-lattice basis changes. A squared norm kappa yields |P(z)|^2<=kappa exp(e q_J(z)/rho); an unsupported homogeneous B^(ek) bound is not used.

## 3. Measured radius and an affordable rational parameter grid

Let lambda_S(rho)>0 be the exact minimum nonzero squared norm in L_S. Exact ordinary dimension-2|S| SVP acquires it at rational rho, with conservative cost 2^O(u^2) times a fixed polynomial in written Gram/basis heights. Equation (4) gives

    c lambda_S(rho)<=lambda_S(c rho)<=c^(ek)lambda_S(rho).

Define b_S(rho)=-(rho/e)log lambda_S(rho). Every rational 0<B<b_S(rho) is certified: the minimizing coefficient vector is Gaussian-integer-valued, so (3) forces its polynomial to vanish on the ENTIRE original B-ball.

The proof of [Gaussian parameter search](ACTUAL_SLOPE_GAUSSIAN_PARAMETER_SEARCH.md) applies with D_0=ek, S=e and t=1, and with exact coefficient SVP replacing canonical filtration. The proof uses only the scaling inequalities and a polynomial-bit bound 2^(-L)<=lambda_S(1)<=2^L. Here the ordinary positive rational Gram supplies that bound: its least eigenvalue bounds every nonzero integer vector below, and a basis vector bounds the minimum above.

For specificity set H=L+D_0+10. The maximum b_S^*>0 occurs in [2^(-4H),2^L]; the same small-rho estimate as in that source gives b_S(rho)->0, while rho_0=2^(-L-2) has lambda_S(rho_0)<=1/4. At a maximizer -log lambda_S>=log2, since otherwise replacing rho by rho/2 improves b_S.

For rational 0<epsilon<=1/2, use a multiplicative rational grid of ratio 1+epsilon/(8D_0), covering those cutoffs. It has O(D_0 H/epsilon) points. At each point compute lambda_S exactly, approximate a=-log lambda_S from below with additive error at most delta=epsilon/16, and retain

    B_rho=(rho/e) max(0,a_- -delta).                    (5)

Every positive label has strict logarithmic slack at least delta. The scaling estimate at the first grid point above a maximizer gives max B_rho >=(1-epsilon)b_S^*. No exact transcendental equality test is assumed. Return its minimizing nonzero supported polynomial and original cap label.

The cutoffs and grid heights are polynomial in original bits, e,k,u and numerical 1/epsilon, with an absolute exponent on original height. Metric formation has degree at most ek in rho. Repeated SVP and normal forms preserve that fixed exponent, rather than introducing beta^u or beta^k. Every unsuccessful parameter test is charged. No failed or unfinished arithmetic call certifies absence of original words.

## 4. Support enumeration and exact scope

Enumerate all nonempty supports of at most u among the N-1 nonconstant columns. There are at most N^u. Construct each coefficient lattice directly from the same complete actual value module. For fixed epsilon, a conservative structural cost is

    (e+k+u+2)^O(k log^2(e+2)+ku) * 2^O(u^2)
       *poly(beta,1/epsilon),                           (6)

where polynomial exponents on ORIGINAL beta are absolute. The polynomial parameter-grid count and all output heights are included. This is quasipolynomial for numerical k,u polylogarithmic in e. It acquires a label at least (1-epsilon) times the largest b_S^* over the declared supports.

This is exact value normalization followed by a complete measured small-support search. It does not require an HN computation at the potentially quasipolynomial native rank. It also does not guarantee an adequate label, a passing support at a separately specified B, or a useful zero locus. The original invariant unary metric and all ideal conditions are preserved. A supplied full C-vector would allow characteristic-polynomial root recovery, but acquiring that vector or forcing a finite locus from these equations is a separate problem.

Dependencies are the [unary affine norm-jet closure](UNARY_AFFINE_NORM_JET_VALUE_CLOSURE.md), [Gaussian parameter search](ACTUAL_SLOPE_GAUSSIAN_PARAMETER_SEARCH.md), [compact product-reference Gram interface](HOLOMORPHIC_MIXED_PRODUCT_CAPTURE.md), and [exact coefficient-SVP processor](SPARSE_HOMOGENEOUS_NORM_JET_CERTIFICATE_SEARCH.md). The new composition uses the exponential mixed-degree bound (3), not the homogeneous norm-pencil bound. All four full final saved-copy reviews through (6), Sections 1--4, by author/Socratic peer, root, proof auditor and results auditor: PASS. Factual review metadata frozen; mathematics and citations unchanged.
