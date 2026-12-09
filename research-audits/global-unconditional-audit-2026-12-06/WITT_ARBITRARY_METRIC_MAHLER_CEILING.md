# Arbitrary polynomial metrics and the proved Witt coefficient envelope

Analytical audit, 2026-12-09. Full final repository-copy analytical reviews by root, proof auditor, Socratic peer and results auditor: all PASS. Within the PROVED Witt coefficient envelope and tap weight D<n, no positive K-Hermitian coefficient metric can certify H>=D^2 g using a uniform evaluation bound on the CONTINUOUS original energy ball. The bound may use the exact truncated evaluation kernel. This does not cover arithmetic-restricted evaluation or a larger integer-valued module. No mathematical program was run.

## 1. Precise contract

Let K=Q(zeta_(2n)), n>=4 dyadic, R=O_K. Let I be a nonzero fractional ideal, q(x)=av_K(alpha x bar(x)), alpha in K^+ totally positive, and g=(NI)^(2/n) GM_K(alpha). Choose distinct positive odd taps a in A contained in [1,D], where 1<=D<n. Let V_D be the K-space of polynomials in X_a of tap weight at most D. For a monomial j set

    k(j)=sum_a j_a, w(j)=sum_a a j_a,
    C_j=product_a (sigma_a I)^(-j_a),
    z_j=product_a a^(j_a) j_a!,
    E_D(I)=direct_sum_(w(j)<=D) z_j^(-1) C_j X^j.          (1)

The [Witt coefficient-envelope proof](WITT_GAUSSIAN_RADIUS_CEILING.md) shows that the actual shared-Witt module lies in E_D(I), using integral symmetric functions and coherent local ideal normalization. This containment is metric-independent. It is NOT asserted for every integer-valued polynomial space.

Let M be any nonzero projective R-submodule of E_D(I), with any positive K-Hermitian metric on its K-span. Cross terms may mix monomials, ordinary degrees and tap weights. Let U be its semistable first canonical term and lambda its squared normalized determinant scale. At each embedding sigma let K_sigma(x) be the squared operator norm of evaluation on U_sigma at (sigma(sigma_a x))_a. For H>0 put

    E_H(U)=max_(x in K tensor_Q R, q(x)<=H) GM_sigma K_sigma(x).   (2)

The real tensor product imposes the usual conjugate-coordinate compatibility. A larger ambient evaluation kernel only increases (2). We prove

    lambda E_H(U)<1  ==>  H<D^2 g.                         (3)

No computation of E_H is assumed. The lower bound holds even if that exact continuous maximum is available. Integral-valuedness is needed by the usual annihilator application, but the lower bound itself needs only (1).

## 2. Semistability and a coefficient functional

Choose j with nonzero coefficient functional ell_j:U_K->K, and let k=k(j). Write kappa_(j,sigma)>0 for its squared operator norm. The image ideal J=ell_j(U) lies in z_j^(-1) C_j. Its exact quotient metric is |y|^2/kappa_(j,sigma). Semistability puts this rank-one quotient scale at most lambda: if U has rank r>1, its saturated kernel has scale at least lambda and lambda^r=g(kernel)^(r-1)g(quotient); rank one is immediate. Thus

    lambda GM_sigma kappa_(j,sigma)
       >= g(J) >= (NI)^(-2k/n)/z_j^2.                     (4)

For j=0, evaluation at x=0 is the coefficient functional, so E_H(U)>=GM kappa_0 and (4) gives lambda E_H(U)>=1. Hence only k>=1 remains.

## 3. Coefficients and Mahler measure

For a complex polynomial f of individual degrees at most d_a and coefficient c_j,

    |c_j|<=B_j M(f), B_j=product_a binom(d_a,j_a),
    M(f)=exp(integral_(unit torus) log|f|).                 (5)

For one variable, the root factorization bounds each elementary-symmetric coefficient by the appropriate binomial coefficient times the leading coefficient times product max(1,|root|). Jensen's formula identifies the latter with M(f). Apply that inequality one variable at a time, integrating logarithms of the coefficient polynomials in the remaining variables, to obtain (5). Nonzero polynomial logarithms are integrable on the tori.

Primary independently opened: [K. Mahler, On some inequalities for polynomials in several variables (1962)](https://ems.press/content/book-chapter-files/27423), Section 2, formula (3), printed page 342 (PDF page 3). It gives exactly (5); the argument above records the needed special case without a new algorithmic dependency.

## 4. Balanced phases inside the actual continuous ball

Take the physical phase torus with

    |tau(x)|^2=H/tau(alpha) for every tau:K->C.             (6)

Choose one independent uniform phase per complex-conjugate pair and impose the conjugate phases. Every such point lies in K tensor_Q R and has q(x)=H. These are continuous test points, not asserted to belong to I or even to K itself.

For each fixed sigma, the taps sigma sigma_a are pairwise distinct modulo complex conjugation. Indeed a!=b and a+b<2n because a,b<=D<n. Consequently their marginal phases are independent circles. Write r_(sigma,a)^2=H/sigma(sigma_a alpha) and d_a=floor(D/a).

At sigma choose a unit polynomial f_sigma in U_sigma attaining the norm of ell_j. Its j coefficient has modulus sqrt(kappa_(j,sigma)). Apply (5) to f_sigma((r_(sigma,a)Z_a)_a). Since |f_sigma(z)|^2<=K_sigma(z), integration over the phase torus gives

    integral log K_sigma(x)
      >= log kappa_(j,sigma)
         +sum_a j_a log(r_(sigma,a)^2)-2 log B_j.          (7)

The logarithm is integrable: it is bounded above on the compact torus and bounded below by the integrable logarithm of a nonzero scalar polynomial. Correlations between DIFFERENT places do not cause a problem; averaging the logarithm of a geometric mean adds the place integrals. The maximum in (2) is at least this geometric phase average. Since sigma->sigma sigma_a permutes embeddings, (7) yields

    E_H(U)>=GM_sigma kappa_(j,sigma)
                (H/GM_K(alpha))^k /B_j^2.                (8)

Together with (4),

    lambda E_H(U)>=(H/g)^k /(z_j B_j)^2.                  (9)

Finally,

    z_j B_j=product_a a^(j_a) j_a! binom(d_a,j_a)
           =product_a a^(j_a) (d_a)_(j_a)
           <=product_a (a d_a)^(j_a)<=D^k.                (10)

Here (d)_j is the falling factorial, including (d)_0=1. Thus lambda E_H(U)>=(H/(D^2 g))^k for k>=1. This proves (3), including strictness at the endpoint. The j=0 case was already stronger.

## 5. Scope and usable escape conditions

This applies to every metric on the same honest polynomial coefficient module: off-diagonal Gaussian covariance, cross-degree Gram corrections, or exact optimization of the continuous evaluation kernel cannot evade (3). No Gaussian exponential upper bound, chosen rho, damping inequality, diagonal first-slope estimate or field-point density argument is used. The D<n condition ensures the required independent local tap phases; it should not silently be replaced by D<2n.

The conclusion also applies to any submodule within (1), to intersections with written supports, and to tensor products whose resulting total tap weight is at most D and whose coefficient module still lies in (1). It does not prove that a saturated joint-value module remains within that envelope. An arbitrary integer-valued polynomial of ordinary degree at most D need not have its degree-k coefficient cleared by k!: binom(T,3) has a degree-one coefficient 1/3.

Three substantive possibilities remain outside this control: a larger acquired integral-valued module with coefficients beyond (1); source-arithmetic information allowing evaluation to be bounded only on a smaller valid set than the continuous ball; or a different feature/readout family. A Schur quotient using certified equations is not automatically a space of honest polynomials controlled on the original continuous ball, so it requires its own evaluation and cap-preservation argument. This is not a complexity lower bound or a claim that any of these possibilities is unavailable.

The [diagonal Gaussian proof](WITT_GAUSSIAN_RADIUS_CEILING.md) retains its sharper D^2 g/e bound in its stated exponential-evaluation setting. The present argument gives D^2 g for arbitrary metrics and exact continuous kernels. Both are design constraints on a supplied certificate architecture, not new negative claims about global quantum SVP.

Review record: the complete working proof through (10), Sections 1–5 has full saved-copy reviews from root, proof auditor, Socratic peer and results auditor: all PASS. The primary coefficient inequality was independently checked. Full final repository-copy analytical reviews by root, proof auditor, Socratic peer and results auditor: all PASS. Mathematics and links are frozen.
