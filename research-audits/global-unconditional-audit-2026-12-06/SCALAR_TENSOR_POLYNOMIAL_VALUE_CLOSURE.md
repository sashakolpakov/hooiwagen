# Complete polynomial value closure of the four scalar-tensor coordinates

Analytical research note, 2026-12-09. All four full working-copy and final repository-copy reviews through (11), Sections 1--6: PASS. Mathematics and citations are frozen. This is a complete value-module acquisition operation, not a geometric certificate at the original minimum. No mathematical program, benchmark or replay was used.

## 1. Input, actual coordinate image, and output

Let A_0=Z[i], rho=1-i, K=Q(zeta), zeta^e=i, with e>=4 a power of two, O=Z[zeta], and pi=1-zeta. Write A and B for the completions at rho and pi. Thus [K:Q(i)]=e, v_rho(2)=2, and Norm_(K/Q(i))(pi)=rho. The Gaussian base is essential to the logarithmic valuation bound below.

The input is an acquired full O-module M in K^2, given by its ordinary lattice basis and coordinate map. It may be nonfree and may be the exact image of a larger original module, in which case its original-word lifts are retained. Acquire an actual dyadic-local basis and change the two K-coordinates so that

    M_(pi)=B^2.                                               (1)

This is the local-chart operation of [GLOBAL_SCALAR_SLOPE_NORM_VALUE_MODULES](GLOBAL_SCALAR_SLOPE_NORM_VALUE_MODULES.md): no global principal generator or free global O-basis is required. All other localizations and global finite-index conditions remain in M. For a higher-rank module, a supplied/acquired surjective coordinate pair is first replaced by its exact ordinary image using integer normal forms; the theorem concerns that pair, not acquisition of a minimum-bearing line.

Define the coefficient-integral normalized norm jets

    Norm(x+Ty)=sum_(j=0)^e A_j(x,y)T^j,
    d_j=e/gcd(e,j),  G_j=A_j/d_j,  d_0=d_e=1,
    r=e/4,
    U=(G_0 G_(3r), G_e G_r, G_0 G_(2r), G_e G_(2r)).          (2)

These are the four coordinates in [TENSOR_CORRECTION_OF_SCALAR_SLOPE_MODULES](TENSOR_CORRECTION_OF_SCALAR_SLOPE_MODULES.md). They are integral polynomials in the ordinary Gaussian coordinates of B^2. Their global values on M can be fractional away from rho; the algorithm retains those denominators.

For a numerical k>=1 let m_k(U) be the complete vector of monomials U^nu with |nu|<=k, including 1, and N=binom(k+4,4). We acquire exactly

    V_k(M)=span_(A_0){m_k(U(x,y)):(x,y) in M}.               (3)

The output is a full-rank Gaussian fractional lattice with its exact basis. Any subsequently written Gaussian-rational polynomial bank of degree at most k is a linear image of (3), so its complete value module and integer-valued coefficient dual follow by exact normal forms. Written transformations and output heights are charged separately. For k=0 the output is A_0.

## 2. An explicit logarithmic-depth Jacobian witness

At the local point a=(1,pi),

    Norm(1+T pi)=(1+T)^e-iT^e,
    (G_0,G_r,G_(2r),G_(3r),G_e)(a)=(1,b,c,b,rho),
    b=binom(e,r)/4, c=binom(e,2r)/2.                        (4)

Both b and c are odd rational integers: binom(e,j)=(e/j)binom(e-1,j-1), and every coefficient of (1+T)^(e-1) is odd for dyadic e.

Use Gaussian source coordinates x=sum x_j zeta^j, y=sum y_j zeta^j. At a, put s_0=1+T. The multiplication-algebra adjugate gives

    partial_(x_0) Norm(x+Ty)=e s_0^(e-1),
    partial_(x_j) Norm(x+Ty)=e i s_0^(j-1)T^(e-j) (0<j<e),
    partial_(y_0) Norm(x+Ty)=e T s_0^(e-1).                 (5)

Indeed adj(s_0-Tzeta)=sum_(h=0)^(e-1) s_0^(e-1-h)T^h zeta^h, and Tr(zeta^(h+j)) vanishes unless h+j=0 or e. This proves (5) before coefficient extraction or normalization.

Let J be the 5 by 5 Jacobian of (G_0,G_r,G_(2r),G_(3r),G_e) in directions x_0,x_(3r),x_(2r),x_r,y_0. Its endpoint rows have pivots e,e. The middle three columns are triangular with pivots ri,2ri,ri. Consequently

    det J=unit * 32 r^5,
    t_0=v_rho(det J)=10 log_2(e)-10.                       (6)

Let C be the 4 by 5 Jacobian of the monomial map (2) in these five G-coordinates. Its minor omitting G_0 is, up to sign, G_0^2 G_e G_(2r), with valuation one at (4). The actual four-output Jacobian in the five source directions is C J. In C=(C J)J^(-1), every four-minor of J^(-1) is an entry of J divided by det J, up to sign. Cauchy--Binet implies that one of the five four-minors of C J has valuation at most

    t_bar=t_0+1=10 log_2(e)-9.                            (7)

All candidates are explicitly acquired by five fixed-size determinant computations in the written field. This is stronger than generic dominance. In particular U is algebraically independent and m_k(U) has N independent physical columns.

## 3. From the witness to a complete saturation depth

For an integral four-variable polynomial map f with v_rho(det J_f(a))=t, Taylor expansion gives

    f(a+rho^(t+1)z)=f(a)+rho^(t+1)J_f(a)z+rho^(2t+2)R(z),

where R is integral. The target f(a)+rho^(2t+1)b, b in A^4, is equivalent to

    z=J_f(a)^(-1)rho^t b-rho^(t+1)J_f(a)^(-1)R(z).

The adjugate is integral, so this is an A^4-valued contraction modulo rho. Completeness proves existence. Fixing the unused source direction in Section 2 and using (7) proves

    U(B^2) contains U(a)+rho^s A^4,
    s=2 t_bar+1=20 log_2(e)-17.                           (8)

The algorithm enumerates neither inverse points nor this open-ball grid.

Write w_2(k)=sum_(j>=1) floor(k/2^j). The [joint q-ordering theorem](Q_ORDERING_JOINT_E_VALUE_MODULES.md) implies that degree-at-most-k polynomial values on A^4 contain rho^w_2(k) times their coefficient module. Translation by integral U(a) and scaling by rho^s produce a coefficient module containing rho^(sk) A^N, since the inverse affine substitution has denominator at most rho^(sk). Applying q-ordering on the ball (8) gives

    rho^L A^N subset V_k(B^2) subset A^N,
    L=sk+w_2(k)=O(k log(e+2)).                            (9)

This bounds the entire degree-k closure, including newly discovered correlated divisions, not merely the four linear columns or products of already known divisors.

## 4. Exact dyadic acquisition in the inherited structural budget

Put a_0=ceil(L/2), so 2^a_0 is a unit times rho^(2a_0) and 2a_0>=L. A degree-at-most-k monomial in U is a product of at most v=2k normalized jets (2), all on the same two original B-coordinates. The complete acquisition theorem [HIGHER_PRECISION_POLYNOMIAL_NORM_JETS](HIGHER_PRECISION_POLYNOMIAL_NORM_JETS.md), equations (1), (13)--(14), applies with source rank R=2 and parameter polynomial x+Ty. Its support bound and cost specialize to

    d=4+[2(a_0-1)+2k](log_2(e)+1),
    N(1+4a_0 e)^O(d) * poly(2^a_0 e(k+1),a_0,written bits).
                                                                 (10)

The theorem evaluates normalized jets by its derivative/parity branch, not by dividing a finite-precision zero. It acquires the COMPLETE value module modulo 2^a_0 from low-support physical inputs. By (9), lifting those rows and adjoining 2^a_0 A_0^N gives a lattice Lambda_2 with (Lambda_2)_(rho)=V_k(B^2) and (Lambda_2)_P=(A_0)_P^N at every odd Gaussian prime P.

Chart (1) allows every required input residue to be lifted to an actual global word of M by modular normal forms. The lifts have polynomial bit height in the original input and precision. Alternatively the canonical local calculation and (1) directly identify the localization of (3). No source residue set of cardinality 2^Theta(e a_0) is enumerated.

Crucially, a_0 depends only on e and k. An arbitrary original-chart denominator or later coefficient mixture is NOT added to a_0; its exact linear transport is postponed to Section 5. The cost (10) is bounded by

    (e+k+2)^O(k log^2(e+2)) * beta^O(1),                (11)

with an absolute exponent on original written bit height beta. Thus polylogarithmic numerical k gives a quasipolynomial operation in the conductor. There is no polynomial-in-log(k) assertion.

## 5. Odd-prime completion and global gluing without a height-depth leak

Each G_j is a known Gaussian-rational linear combination of the e+1 scalar norms Norm(x+t y), 0<=t<=e; include Norm(y) directly if convenient. This is Vandermonde interpolation in T, retaining every denominator. The matrices have polynomial bit height in e. Products give a known linear map from at most P_0=(e+2)^O(k) raw columns to m_k(U). Each raw column is Norm(F(x,y)), where F is a product of at most 2k supplied linear forms, hence has LOCAL polynomial degree at most 2k. Its two-variable expansion, numerical degree, coefficient heights and all raw columns are charged.

Apply [complete odd norm-value saturation](ODD_NONHOLOMORPHIC_NORM_VALUE_SATURATION.md), in its holomorphic specialization on the actual nonfree image M. It acquires the complete raw module at every odd Gaussian prime, with quasipolynomial cost for polylogarithmic k and a fixed polynomial in original height. The cutoff comes from LOCAL norm-factor degree 2k, not global physical degree 2ek. Known rational mixtures retain all interpolation denominators; those affect polynomial arithmetic precision, not a Boolean support exponent. Project the standard odd-saturated lattice containing the actual raw value module. This produces a full-rank Gaussian fractional lattice W containing (3), whose localization equals (3) at every odd prime.

Finally impose the acquired dyadic condition on w in W by Gaussian modular linear algebra. In the coordinate transition from a basis of W to a basis of Lambda_2, clear the rho-part of the denominators, invert every odd denominator modulo the required rho power, and compute the resulting congruence kernel by normal forms. This gives exactly those w in W lying in V_k(B^2) at rho. The operation has index supported only at rho and leaves W unchanged at all odd localizations. Its modulus bit length is bounded by the written matrix heights, and its cost is polynomial in that length; it does not call (10) at the larger precision.

Because W contains (3), its dyadic localization contains V_k(B^2). The intersection therefore has the actual value module at rho as well as at every odd prime. Equality of fractional Gaussian lattices at all localizations proves that the output is exactly (3). No input determinant factorization or enumeration of residue classes is needed. Restore all coordinate and coefficient normalizations exactly. The global structural bound remains (11), with larger absolute constants covering P_0, interpolation and normal forms.

## 6. Scope and relation to preceding operations

The earlier four-column theorem gives its exact first module by four calibration words. A subsequent two-column correction gives a further exact rho-division. The present operation acquires EVERY integer-valued combination in the complete degree-k polynomial closure of the four actual correlated U-coordinates, at all precisions, within (11). It uses the existing higher-precision norm-jet and odd-prime algorithms; its new precision supplier is the explicit Jacobian calculation (4)--(9).

This does not prove that an acquired metric, first slope or exact evaluation bound improves with the conductor, that an arbitrary original minimum is reached, or that a resulting zero set has a complete affordable decoder. Those geometric and original-word obligations remain separate. A local open image alone supplies no ideal-class-sensitive archimedean gain. The result prices all products within the specified closure; unrestricted k, growing-base ramification and arbitrary recursive changes of source are not free consequences of (11). At fixed relative block degree over a growing base, the earlier ordinary q-ordering/small-block theorem already provides a different complete acquisition route.

Review record: root, proof auditor, Socratic peer and results auditor each fully read both the saved working proof and final repository copy through (11), Sections 1--6 and returned PASS. Source inputs, inherited normalized-jet operations and numerical precision costs are explicit. Only this factual review metadata changed after final review. Mathematics and citations are frozen; no mathematical execution or global coverage is inferred.
