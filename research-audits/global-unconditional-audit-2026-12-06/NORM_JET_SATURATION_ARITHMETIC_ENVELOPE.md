# A scalar envelope and prefilter for complete norm-jet saturation

Analytical proof, 2026-12-09. All four full final-copy reviews through (10), Sections 1--5, by author/Socratic peer, root, proof auditor and results auditor: PASS. Author full frozen-copy readback: PASS. This bounds extra arithmetic normalization relative to an acquired coefficient module and gives a support prefilter. It does not bound the underlying geometric norm, the original minimum or every norm-based architecture. No mathematical program is run.

## 1. The actual source and coefficient comparison

Use A_0=Z[i], K=Q(zeta), zeta^e=i, e>=4 dyadic, O=Z[zeta], and rho=1-i. The acquired full O-module M in K^2 may be nonfree. Retain its original word map and use the inherited local chart M_(pi)=B^2, B=O_(pi). Write G_j=A_j/d_j for the coefficients of Norm(x+Ty), with d_j=e/gcd(e,j) and endpoint divisors one.

Fix numerical k>=1 and the homogeneous degree-k G-monomial bank, or any written coordinate subset with P columns. Every column has physical holomorphic degree m=ek. Let V be the Gaussian span of its actual value vectors. Let C be its ordinary physical coefficient-row module in an ordinary integer basis of M. Let C' be its ACQUIRED ideal-weighted independent-embedding coefficient module. Scalar-slope interpolation into a raw norm-product bank and exact rational column projection acquire C' without writing the physical coefficient array. The inherited Fourier comparison gives

    V subset C subset C', and C_P=C'_P at every odd Gaussian prime P.
                                                               (1)

All nonfree source ideals and global indices are retained in C'. The change between independent embedding and physical coordinates has denominator supported only over two.

## 2. An explicit scalar sandwich

At odd rational p>k the complete odd norm-product theorem gives equality of raw value and coefficient modules. Exact rational projection preserves it, so V_P=C'_P above p>k.

For the remaining odd p<=k use the factorial sandwich in actual physical source coordinates. For any polynomial bank of total degree at most D_0, D_0! C subset V. Indeed, multivariate Newton coefficients are integer finite differences of actual evaluations. Each binomial basis coefficient has denominator dividing D_0!, since the sum of coordinate degrees is at most D_0. This applies also to vector-valued polynomials with fractional Gaussian coefficients. The safe physical degree D_0=2ek suffices, so

    (2ek)! C'_P subset V_P subset C'_P                 (odd p<=k).   (2)

At rho the full-G stopping-depth theorem, followed by coordinate projection, gives

    rho^L A^P subset V_(rho), A=(A_0)_(rho),
    L=(4 log_2(e)+1)k+w_2(k),
    w_2(k)=sum_(j>=1)floor(k/2^j).                       (3)

In the B^2 chart the numerator A_j has integral independent-embedding coefficients. A degree-k G monomial has denominator dividing product d_j^(nu_j), which divides e^k. Therefore

    C'_(rho) subset e^(-k) A^P.                         (4)

Only containment is asserted; overlapping coefficient rows need not give equality. At this place any pseudo-basis change to the B^2 basis and its inverse are integral. Their conjugates are integral invertible changes in the independent embedding blocks, preserving the ideal-weighted coefficient module. Thus (4) makes no global freeness assumption.

Set a=L+2k log_2(e) and form the explicit Gaussian scalar

    Q=rho^a product_(odd rational primes p<=k) p^(v_p((2ek)!)).      (5)

Primewise localization of (2)--(4) and the p>k equality proves

    Q C' subset V subset C'.                            (6)

Q is independent of original coefficient/ideal height. Small-prime enumeration and Legendre sums acquire it in polynomial cost in numerical e,k and its output size. No input determinant factorization is used.

## 3. Its normalized arithmetic price

Write T=Norm_(Q(i)/Q)(Q)=|Q|^2. By Legendre's formula,

    log T=a log2+2 sum_(odd p<=k)v_p((2ek)!) log p
          <=a log2+4ek sum_(p<=k)log p/(p-1)
          =O(k log(e+2)+ek log(k+2)).                    (7)

For completeness the last elementary prime estimate needs no asymptotic prime theorem. Every prime between an integer r and 2r divides binom(2r,r), so the logarithmic prime sum on that interval is at most 2r log2. Summing dyadic intervals bounds theta(x)=sum_(p<=x)log p by O(x). Summation by parts then gives sum_(p<=k)log p/p=O(log(k+2)); replacing p by p-1 changes the bound by only a constant, since sum_(m>=2)log m/[m(m-1)] converges. This proves the estimate used in (7).

Dualizing (6) with the bilinear evaluation pairing gives

    (C')^# subset V^# subset Q^(-1)(C')^#.               (8)

For any c in V^#, the row Qc is coefficient-integral for the independent-embedding module and represents the SAME polynomial multiplied by Q. For any fixed positive Gaussian-Hermitian coefficient reference, its squared norm satisfies kappa(Qc)=T kappa(c). Its energy threshold at homogeneous physical degree ek is consequently smaller by exactly T^(1/(ek)). By (7), the maximum scalar improvement licensed by (8) is bounded by

    T^(1/(ek)) <= exp(O(log(k+2)+log(e+2)/e)).             (9)

The exponent in this polynomial-in-k bound is absolute; in particular it is polylogarithmic in e when k is. Every degree and multiplicity is counted in the SAME homogeneous k. A lower-degree row must not be assigned the degree of a larger ambient truncated bank to obtain a false normalized estimate.

This is not a bound on the geometric quality of the coefficient-integral numerator Qc. It says that complete arithmetic saturation improves the fixed-numerator threshold, or the optimum of the same fixed coefficient norm, by at most (9) relative to this acquired baseline. Changing the source chart, the feature representation, the metric or the target-dependent evaluation bound calls for its own comparison.

## 4. An acquired support prefilter

For a selected homogeneous support S project C' and V onto S and let lambda_C,lambda_V be the minimum nonzero SQUARED product-reference norms in their respective coefficient duals. Both minima exist because the feature Gram is positive definite. Projection preserves (6). Hence

    lambda_C/T <= lambda_V <= lambda_C.                 (10)

The baseline lattice (C'_S)^# is acquired without full value saturation. Exact coefficient SVP in ordinary dimension 2|S| computes lambda_C, with the fixed original-height cost of the reviewed sparse processor. For cap B, the rational tests are:

    lambda_C B^(ek)<1: a baseline strict certificate already exists;
    lambda_C B^(ek)>=T: no fully saturated strict certificate exists.

Only the intermediate window requires computing V or another stronger reference. All comparisons are exact rational comparisons; no root of T or a logarithmic equality test is needed. Rejecting a support certifies absence of a passing vector in that norm family, not emptiness of the original B-ball. Acquiring C', the compact exact Gram and Q, then applying these tests to every support of size at most u, costs at most (e+k+2)^O(k+ku) 2^O(u^2) beta^O(1), with an absolute exponent on original written height beta. This charges all support choices and all negative tests without invoking the higher-precision value acquisition.

The same sandwich applies to the powered convex search. If F_d(c)=||P_c^d||^2 for numerical d>=1, then F_d(Qc)=T^d F_d(c), so the corresponding minima differ by at most T^d. The powered threshold exponent is ekd; d cancels in the scalar radius ratio. This does not say that powering cannot improve the underlying pointwise reference. Its additional numerical-degree and integer-convex-search costs remain those of the existing powered theorem.

## 5. Exact limitations and dependencies

The construction applies to the declared ACTUAL nonfree module and keeps its ideal weights in C'. It bounds ALL further arithmetic resaturation of this fixed degree-k norm-jet bank, because V is already its complete value module. Repeating products or enlarging numerical degree changes k and its charged bank size. Neither a large original minimum nor an arbitrarily repeated normalization step changes the proved scalar comparison at fixed k.

For a fixed chart this is an unconditional, acquired comparison and prefilter. It is not a uniform lower bound against all tensor methods, a proof that every sparse support fails, or a substitute for original-word readout. An adequate coefficient-integral polynomial may already have excellent geometric norm. A stronger arithmetic-sensitive evaluation or a different bank can be outside the comparison. The unitary-ideal capture audit and other readout constraints are separate claims.

Dependencies: [complete norm-jet value closure](FULL_NORM_JET_POLYNOMIAL_VALUE_CLOSURE.md) supplies (3); [odd norm-value saturation](ODD_NONHOLOMORPHIC_NORM_VALUE_SATURATION.md) supplies the acquired ideal-weighted C', odd Fourier comparison and p>k equality; the elementary factorial and prime estimates are given above. The [sparse-support](SPARSE_HOMOGENEOUS_NORM_JET_CERTIFICATE_SEARCH.md) and [powered-convex](POWERED_CONVEX_COEFFICIENT_ACQUISITION.md) processors supply the separately priced optimization in Section4. All four full final saved-copy reviews through (10), Sections 1--5, by author/Socratic peer, root, proof auditor and results auditor: PASS. Factual review metadata frozen; mathematics and citations unchanged.
