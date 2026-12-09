# Complete value acquisition for a unary affine characteristic-norm pencil

Analytical research note, 2026-12-09. All four full working-copy reviews through (9), Sections 1--6, by author/results auditor, root, proof auditor and Socratic peer: PASS. All four full final-copy reviews: PASS; mathematics and citations frozen. This acquires the complete joint integer-valued coefficient lattice of a declared unary affine norm-jet bank. It keeps the actual ideal and original metric; no passing geometric certificate, original-word decoder, or uniform minimum coverage is asserted. No mathematical program or experiment was run.

## 1. Normalize the source before defining the affine features

Let K=Q(zeta), zeta^e=i, with e>=4 dyadic; let O=Z[zeta], A_0=Z[i], rho=1-i, and pi=1-zeta. Write A and B for the corresponding dyadic completions. Supply a fractional O-ideal I with its ordinary rational basis and original unary metric

    q_I(x)=av_K(alpha x bar(x)), alpha in K^+ totally positive.

The ordinary Gram is rational and all its heights are included in the original bit parameter beta. No principal global generator of I is supplied or required.

Acquire its dyadic valuation v and choose b=pi^v, so I_(pi)=bB. Set

    J=b^(-1) I,   z=b^(-1)x,   alpha'=alpha b bar(b),
    J_(pi)=B,     q_J(z)=av_K(alpha' z bar(z))=q_I(x).       (1)

Valuation, ideal multiplication and the coordinate transports have polynomial written-bit cost. The possibly large written scalar b is retained exactly. ALL odd fractional-ideal conditions remain in J. This is only a local normalization, not a free global O-basis.

Define the features AFTER this chart change:

    Norm_(K/Q(i))(1+Tz)=sum_(j=0)^e A_j(z)T^j,
    d_j=e/gcd(e,j), C_j(z)=A_j(z)/d_j (1<=j<=e), C_0=1.
                                                               (2)

In particular d_e=1 and C_1(z)=tau(z)=Tr_(K/Q(i))(z)/e. It is false in general that replacing z by bz in (2) merely multiplies the polynomial by a scalar. We do not use that identity or retain the old metric after changing coordinates.

For numerical k>=1 put

    m_k(C)=(product_(j=1)^e C_j^nu_j : sum_j nu_j<=k),
    N=binom(e+k,k),
    V_k(J)=span_(A_0){m_k(C(z)):z in J}.                  (3)

The output is this exact Gaussian fractional lattice, together with its coefficient dual. A vector c is in the dual precisely when c m_k(C(z)) lies in A_0 for every actual z in J. The output includes every joint division within the declared bank. The k=0 output is A_0.

## 2. A unary Jacobian with common inverse denominator e

The published arbitrary-parameter norm-jet theorem permits integral AFFINE B-linear coefficient forms. Applied to F(T,z)=1+Tz, its derivative/Bezout proof shows that every C_j in (2) is an integral polynomial in the e ordinary Gaussian coordinates of B. The constants in that statement are allowed; there is only ONE variable source coordinate over B.

Write z=sum_(l=0)^(e-1) z_l zeta^l. At the local point z=zeta,

    Norm(1+Tzeta)=1-iT^e,
    adj_B(1+Tzeta)=sum_(h=0)^(e-1) (-T)^h zeta^h.

Differentiate the multiplication determinant before extracting coefficients. The power-basis trace gives

    partial_(z_0) Norm(1+Tz)=eT,
    partial_(z_l) Norm(1+Tz)=e i (-1)^(e-l)T^(e-l+1)
                                      for 1<=l<e.        (4)

Thus the e-square Jacobian Q of (C_1,...,C_e) is

    Q=diag(gcd(e,1),...,gcd(e,e)) U,
    U in GL_e(A_0) a unit-permutation matrix,
    e Q^(-1) in Mat_e(A_0).                             (5)

For row1 the pivot is1 in column0; every other row j has its sole pivot a Gaussian unit times gcd(e,j) in column e-j+1. The endpoint row has factor e. Hence the inverse bound is the largest row divisor, not their product. This also proves algebraic independence of the e functions C_j and physical independence of the N columns in (3).

## 3. A finite stopping depth for the entire value module

Use the inverse-denominator Hensel lemma proved in [full norm-jet closure](FULL_NORM_JET_POLYNOMIAL_VALUE_CLOSURE.md), Section3: for an integral polynomial map f, rho^t J_f(a)^(-1) integral implies that its local image contains f(a)+rho^(2t+1) A^m. The contraction proof is dimension-independent and does not enumerate output points. From (5), take

    t=v_rho(e)=2log_2(e), s=4log_2(e)+1,
    C(B) contains C(zeta)+rho^s A^e.                   (6)

The center is integral: C_j(zeta)=0 for j<e and C_e(zeta)=-i. Let w_2(k)=sum_(r>=1) floor(k/2^r). The product Gaussian q-ordering theorem, integral translation, and the common output scaling in (6) give

    rho^L A^N subset V_k(B) subset A^N,
    L=sk+w_2(k)=O(k log(e+2)).                          (7)

Indeed, the product Newton basis costs sum_j w_2(nu_j)<=w_2(k); translating the center is an integral triangular basis change, and scaling all coordinates by rho^s costs at most rho^(sk). The image ball supplies a conductor, not a replacement for the actual image in the acquisition algorithm.

## 4. Exact dyadic acquisition at structural precision

Put a=ceil(L/2). In [higher-precision norm jets](HIGHER_PRECISION_POLYNOMIAL_NORM_JETS.md), equations(1),(13)--(14), use source rank R=1, F(T,z)=1+Tz, parameter degree1, and at most k jet factors per column. The Boolean support and cost are

    d=2+[2(a-1)+k](log_2(e)+1),
    N(1+2ae)^O(d) poly(2^a e(k+1),a,original written bits).
                                                               (8)

It acquires the COMPLETE correlated value module modulo2^a. Lift its residue rows to Gaussian-integer representatives and adjoin2^a A_0^N. Since2a>=L, the resulting lattice Lambda_2 has exactly the required dyadic localization V_k(B), and is the standard coordinate lattice at every odd Gaussian prime.

The actual J is dense in B and all required finite residues can also be lifted to actual global words by modular normal forms. Neither this density statement nor the algorithm requires zeta to belong to the global fractional ideal J. The algorithm evaluates the integral affine jets directly, retaining normalized coefficient division as in the inherited derivative branch.

Crucially, a is structural in e,k. The original valuation v, original chart denominator heights, and odd fractional ideals do not enter the exponent in (8). With N<=(e+k+1)^k and a=O(k log(e+2)), this cost is

    (e+k+2)^O(k log^2(e+2)) beta^O(1),                  (9)

with an absolute exponent on ORIGINAL beta. This is quasipolynomial for numerical k polylogarithmic in e, and includes writing all N columns. It is not polynomial in log(k).

## 5. Complete odd-place acquisition and original global gluing

Vandermonde interpolation at T=0,...,e expresses every C_j as a known Gaussian-rational linear combination of the e+1 scalar affine norms Norm(1+t z). Retain every interpolation denominator and the d_j. A monomial through degree k is a known linear image of at most (e+2)^O(k) raw products. Each is

    Norm(F(z)),  F(z)=product_r (1+t_r z), deg F<=k.

Apply [odd-prime value saturation](ODD_NONHOLOMORPHIC_NORM_VALUE_SATURATION.md) in its holomorphic specialization to the ACTUAL rank-one fractional ideal J. That theorem allows polynomial local factors with constants and retains their natural ideal weights. The charged local degree is k, not the physical degree ek. It supplies the complete raw value module at every odd place. Project by the exact interpolation map to obtain a full-rank Gaussian fractional lattice W containing V_k(J), equal to it at every odd localization.

Impose only the dyadic condition on W, using Lambda_2. Express W in its basis, clear the rho-parts of transition denominators, invert odd denominators modulo the needed rho power, and compute the Gaussian congruence kernel. Its rho-localization is V_k(B); other localizations remain those of W. Equality at all primes proves that the result is precisely V_k(J).

This is the published full-G global patch, applied to the new unary source. Large written transition valuations are paid by polynomial-bit modular arithmetic; (8) is NOT rerun at that precision. Thus (9) covers all odd conditions, output coordinates and original transports. No enumeration of a global residue quotient, principal generator, or input determinant factorization is introduced.

## 6. What changes, and what remains unproved

The feature source is genuinely affine in the original scalar. Scaling its argument by a local ideal generator multiplies its different conjugate elementary-symmetric coefficients differently. The identity G_j(bx,by)=Norm(b)G_j(x,y) for the homogeneous two-coordinate bank does not apply to C_j(z)=G_j(1,z). Restricting the old FULL value module to a physical slice with first source coordinate1 is NOT ordinary output projection; the separate Jacobian and actual-source acquisition above are necessary.

A direct ideal-sensitive control is C_1=tau(z). For a unitary ideal I with I bar(I)=O, its dyadic valuation is zero, so choose b=1. If tau(I) were contained in A_0, then tau(zeta^a x) in A_0 for every x in I and every a would recover all Gaussian power coefficients of x; hence I subset O. Since its absolute ideal norm is1, this would force I=O. Thus nontrivial canonical unitary ideals already have a different first-coordinate value ideal from the free source. This is a separation of the arithmetic modules, not a geometric gain.

The earlier arbitrary-parameter and higher-precision theorems already include this pencil at supplied finite precision. The added operation is the explicit unary common-inverse Jacobian, which proves a structural stopping depth and thereby completes ALL-precision acquisition of the declared bank, with the published odd/global patch. It is not a new generic norm-jet extraction algorithm.

The C_j have physical degrees j, not a common physical degree e. Their monomials have physical weighted degrees sum_j j nu_j. Mixing those degrees does NOT inherit the homogeneous B^(ek) powered test. Any affine/shared-homogenizer metric, exact Gram, powered norm test, and original-word readout must be acquired and priced separately. Even a quasipolynomial coefficient rank does not make a full-rank HN call quasipolynomial. No useful certificate at an original minimum or uniform shortest-word supplier is proved here.

Dependencies: published [full norm-jet closure](FULL_NORM_JET_POLYNOMIAL_VALUE_CLOSURE.md), [higher-precision norm jets](HIGHER_PRECISION_POLYNOMIAL_NORM_JETS.md), [arbitrary-parameter extraction](ARBITRARY_PARAMETER_NORM_JET_DRAFT.md), [joint q-ordering value modules](Q_ORDERING_JOINT_E_VALUE_MODULES.md), and [odd-prime value saturation](ODD_NONHOLOMORPHIC_NORM_VALUE_SATURATION.md). All four full working-copy reviews PASS. All four full final-copy reviews PASS; mathematics and citations frozen. Promotion changes links and review metadata only; all calculations are analytical.
