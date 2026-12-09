# Complete polynomial value closure of all normalized norm jets

Analytical research note, 2026-12-09. All four full working-copy and final repository-copy reviews through (10), Sections 1--6, by author/Socratic peer, root, proof auditor and results auditor PASS. This acquires the complete value module of a written polynomial bank in all normalized norm jets. It does not supply a passing geometric certificate or an original shortest word. No mathematical program or experiment was run.

## 1. Actual source, bank and exact output

Let A_0=Z[i], rho=1-i, K=Q(zeta), zeta^e=i, with e>=4 a power of two, O=Z[zeta], and pi=1-zeta. Let A and B be the completions at rho and pi. Thus [K:Q(i)]=e, v_rho(2)=2, and Norm_(K/Q(i))(pi)=rho. The valuation and complexity statements below use this Gaussian base.

Supply an acquired full O-module M in K^2 with its ordinary basis and coordinate map. It may be nonfree or the exact coordinate image of a larger original module; retain its original-word lifts. Use the local-chart operation of [global scalar-slope normalization](GLOBAL_SCALAR_SLOPE_NORM_VALUE_MODULES.md) to obtain

    M_(pi)=B^2.                                           (1)

No free global O-basis or principal generator is assumed. All odd localizations and global finite-index conditions remain in M. This operation requires the stated full coordinate pair; it does not acquire a minimum-bearing line in a higher-rank module.

Write

    Norm_(K/Q(i))(x+Ty)=sum_(j=0)^e A_j(x,y)T^j,
    d_j=e/gcd(e,j), G_j=A_j/d_j, d_0=d_e=1.                (2)

The [scalar all-precision theorem](SCALAR_SLOPE_ALL_PRECISION_VALUE_MODULES.md) proves that each G_j is an integral polynomial in the ordinary Gaussian coordinates of B^2. Its global values on M can be fractional away from rho, and those denominators are retained.

For numerical k>=1, let m_k(G) be the full vector of monomials in G_0,...,G_e of total degree at most k, including1, and put

    N=binom(k+e+1,k),
    V_k(M)=span_(A_0){m_k(G(x,y)):(x,y) in M}.             (3)

We acquire V_k(M) exactly as a full-rank Gaussian fractional lattice. Its coefficient dual gives every integer-valued combination in this bank. Any later written Gaussian-rational polynomial bank of degree at most k is an exact linear image of (3), with its transformation and output heights charged. For k=0 the answer is A_0.

## 2. The entire Jacobian has a common inverse denominator e

At the local point a=(x,y)=(1,pi),

    Norm(1+T pi)=(1+T)^e-iT^e.

Use source coordinates x=sum_(j<e) x_j zeta^j and y=sum_(j<e) y_j zeta^j. Write s_0=1+T. The multiplication-algebra adjugate is

    adj(s_0-Tzeta)=sum_(h=0)^(e-1) s_0^(e-1-h)T^h zeta^h.

Differentiating the determinant and using the trace of powers of zeta gives exact polynomial identities at a:

    partial_(x_0) Norm(x+Ty)=e s_0^(e-1),
    partial_(x_(e-j)) Norm(x+Ty)=e i s_0^(e-j-1)T^j
                                     (1<=j<e),
    partial_(y_0) Norm(x+Ty)=e T s_0^(e-1).               (4)

This is differentiation before coefficient extraction. The G_j already have integral physical coefficients, so their formal derivatives are integral as well; the calculation does not divide a finite-precision zero.

Take the (e+1)-square Jacobian J of (G_0,G_1,...,G_e) in the source directions x_0,x_(e-1),x_(e-2),...,x_1,y_0, fixing every other coordinate. Put c_l=gcd(e,l) for1<=l<e. Its endpoint rows have respective pivots e,e and all other entries zero. Its interior row l has entries

    c_l binom(e-1,l)                         in column x_0,
    i c_l binom(e-j-1,l-j)                   in column x_(e-j),
    c_l binom(e-1,l-1)                       in column y_0,       (5)

with the middle expression zero for l<j. Therefore

    J=diag(e,c_1,...,c_(e-1),e) T_0,
    T_0 belongs to GL_(e+1)(A_0),
    e J^(-1) has entries in A_0.                         (6)

To verify the middle assertion, subtract integral multiples of the first and last endpoint rows from the interior rows of T_0. The remaining interior matrix is lower triangular with diagonal i. Thus its determinant is a Gaussian unit and its inverse is integral. Every c_l divides e, proving the final assertion. This uses the COMMON inverse denominator e, not the product of row divisors or the valuation of det J. In particular all G_j are algebraically independent, and the N physical columns in (3) are independent.

## 3. A full output ball and a finite saturation conductor

Here is the inverse-denominator form of Hensel's argument. Let f:A^m->A^m be an integral polynomial map, and suppose rho^tau J_f(a)^(-1) is integral. Taylor expansion on a+rho^(tau+1)z gives an integral remainder R(z) such that the target f(a)+rho^(2tau+1)b is equivalent to

    z=J_f(a)^(-1)rho^tau b
             -rho^(tau+1)J_f(a)^(-1)R(z).

This is an A^m-valued strict contraction: the second matrix has entries divisible by rho, and an integral polynomial map is1-Lipschitz in the rho-adic maximum norm. Completeness proves that every such target is attained. Apply this to the source slice in Section2. With

    tau=v_rho(e)=2 log_2 e, s=2tau+1=4 log_2 e+1,

we obtain

    G(B^2) contains G(a)+rho^s A^(e+1).                  (7)

Neither an output grid nor inverse source points are enumerated in this proof.

Let w_2(k)=sum_(j>=1) floor(k/2^j). The [joint q-ordering theorem](Q_ORDERING_JOINT_E_VALUE_MODULES.md) bounds the value/coefficient gap for degree-at-most-k polynomials on independent A-coordinates by rho^w_2(k), irrespective of their number. In the product Newton basis, sum_i w_2(nu_i)<=w_2(k) whenever sum_i nu_i<=k. Translating by integral G(a) and scaling by rho^s costs at most rho^(sk) on the full degree-k coefficient module. Equation(7) therefore implies

    rho^L A^N subset V_k(B^2) subset A^N,
    L=sk+w_2(k)=O(k log(e+2)).                           (8)

This is a conductor for the ENTIRE degree-k value module, including every newly acquired joint division. It supplies an explicit stopping depth for complete saturation, not only a lower bound on a particular divisor.

The ball in (7) is used ONLY to prove that stopping depth. The algorithm below acquires values on the ACTUAL correlated image G(B^2); it does not replace that image by the ball or by independent A^(e+1) coordinates. Thus the answer can be strictly stronger than independent-coordinate integer-valued closure.

## 4. Complete dyadic acquisition and its written-rank cost

Put a_0=ceil(L/2), so2^a_0 is a unit times rho^(2a_0) and2a_0>=L. Every column in (3) is a product of at most v=k normalized jets, all on the SAME two original B-coordinates. Apply [higher-precision polynomial norm jets](HIGHER_PRECISION_POLYNOMIAL_NORM_JETS.md), equations(1),(13)--(14), with source rank2 and the parameter polynomial x+Ty. Its support bound and complete modular acquisition cost become

    d=4+[2(a_0-1)+k](log_2(e)+1),
    N(1+4a_0 e)^O(d)
        *poly(2^a_0 e(k+1),a_0,original written bits).       (9)

The inherited derivative/parity branches compute the normalized jets modulo2^a_0 correctly. They do not compute an unnormalized zero and divide it. Low-support physical input values generate the COMPLETE joint module modulo2^a_0. By (8), lifting these residue rows and adjoining2^a_0 A_0^N produces a Gaussian lattice Lambda_2 whose rho-localization is exactly V_k(B^2); at every odd Gaussian prime it is the standard coordinate lattice.

The chart(1) permits each required local residue to be lifted to an actual global word of M by modular normal forms, with polynomial bit height. Equivalently, the canonical B^2 computation identifies the localization directly. The full source residue set of size2^Theta(e a_0) is never enumerated. Arbitrary original-chart denominators are NOT inserted into a_0: they stay in exact global coefficient transports below. The precision in (9) is structural in e,k only.

Since N=binom(k+e+1,k)<=(e+k+2)^k and a_0=O(k log(e+2)), the displayed cost is bounded by

    (e+k+2)^O(k log^2(e+2)) beta^O(1),                    (10)

with an absolute exponent on ORIGINAL written height beta. This includes the construction and output of all N columns. Numerical k is charged; no polynomial-in-log(k) claim is made. For k=polylog(e), (10) is quasipolynomial in the conductor, while N itself can be quasipolynomial rather than polylogarithmic.

## 5. Odd-prime completion and exact global gluing

This step uses the same explicit global interface as the independently reviewed [four-coordinate closure](SCALAR_TENSOR_POLYNOMIAL_VALUE_CLOSURE.md). We state it here so the global answer is not replaced by a dyadic approximation.

Each G_j is a known Gaussian-rational linear combination of the e+1 scalar norms Norm(x+t y),0<=t<=e; include Norm(y) directly if convenient. Vandermonde interpolation acquires all coefficients and divisors at polynomial bit height in e. Every degree-at-most-k jet monomial is consequently a known linear image of a bank with at most P_0=(e+2)^O(k) raw columns. Each raw column is Norm(F(x,y)), with F a product of at most k supplied linear forms. Its LOCAL polynomial degree is at most k, and its two-variable expansion and written heights are charged.

Apply [complete odd norm-value saturation](ODD_NONHOLOMORPHIC_NORM_VALUE_SATURATION.md), in its holomorphic specialization on the actual nonfree image M. It acquires the full raw value module at every odd Gaussian prime, in quasipolynomial cost for polylogarithmic k and fixed polynomial original-height dependence. The cutoff uses local degree k, not physical degree ek. Project its standard odd-saturated overmodule by the acquired rational interpolation map. The result is a full-rank Gaussian fractional lattice W containing V_k(M), with equality at every odd localization. Rational projection retains every interpolation denominator; it does not move those heights into the Boolean support exponent.

Impose the acquired dyadic condition on w in W by ordinary Gaussian modular linear algebra. Express w in a basis of Lambda_2, clear only the rho-parts of the transition denominators, invert every odd denominator modulo the required rho power, and acquire the congruence kernel. This changes W only at rho and gives exactly W_(rho) intersect V_k(B^2)=V_k(B^2). The modulus bit length is bounded by the written transition heights, and arithmetic is polynomial in that bit length; (9) is NOT rerun at this larger precision.

Equality at every prime proves that the final lattice is precisely V_k(M). The global cost remains (10), after enlarging absolute constants to cover P_0, interpolation and normal forms. Known coordinate and coefficient scalings are restored exactly. No input determinant factorization or enumeration of a global residue set is introduced. This argument retains all original odd-prime and finite-index glue, not merely the local free model.

## 6. Selected jets, prior comparison and exact limitations

The inverse-denominator calculation also specializes to any subset of interior indices, with either endpoint optionally present. Use the matching source directions. The normalized interior matrix remains unit lower triangular. Its common row divisor is the largest gcd(e,j), or e if an endpoint is retained, since all these numbers are powers of two. For a set of ONLY odd interior indices the Jacobian is a unit, s=1 suffices, and the conductor is k+w_2(k). Adding even indices changes the bound by their MAXIMUM valuation, not the sum of valuations. The full set is covered by (6)--(10).

The earlier scalar theorem acquires the degree-one bank by O(e) calibration words. The [four-U tensor theorem](TENSOR_CORRECTION_OF_SCALAR_SLOPE_MODULES.md) and the [two-column correction](SECOND_SCALAR_TENSOR_CORRECTION.md) acquire particular further divisions. Here every polynomial combination of all G_j of degree at most k is included, with a proved finite stopping depth. The arithmetic acquisition engines are the existing higher-precision norm-jet and odd-prime algorithms; the new precision supplier is the explicit row-scaled inverse-Jacobian argument. Generic q-ordering on all2e source coordinates alone would have a different, potentially much larger source-coordinate cost.

Explicitly, with r=e/4 and U=(G_0G_(3r),G_eG_r,G_0G_(2r),G_eG_(2r)), the dyadic coefficient dual automatically contains T_1/rho at degree2, where T_1=sum U_i, and Q/rho at degree4, where Q=U_1U_4+U_2U_3. Those are integral on the actual correlated source. For the free global pair they are globally integer-valued; on a nonfree image, Section5 retains the required original odd-prime conditions and coefficient transports as well. No independent-coordinate substitution is used to discard these correlations.

There is an actual unary application to the next quadratic dyadic field K'/K. Restricting a unary O_(K')-ideal to O_K gives a full, possibly nonfree rank-two module in K^2, with its acquired ordinary word map and original metric retained. The present value acquisition applies to that source, with e=[K:Q(i)]. This supplies no minimum-bearing line, geometric threshold or original-word decoder. In contrast, a merely K-linear correlated pair (x,cx) from a unary K-ideal has rank one and is NOT the full B^2 source required in (1); the Jacobian theorem must not be applied to it.

The theorem supplies a value module. It does not prove a conductor-dependent archimedean gain, a useful sparse coefficient vector, a passing exact evaluation threshold, or a complete affordable original-word decoder. In particular the canonical-filtration cost is exponential in powers of its ring rank. Since N may be quasipolynomial, (10) does NOT make a first-slope or HN call on the entire acquired module quasipolynomial. A compact coefficient search or another geometric operation must be separately priced.

All-precision means exact saturation of the DECLARED finite degree-k bank. It does not permit uncharged recursive changes of source, unlimited degree, or iteration at the original rank/precision. The logarithmic valuation argument and cost are stated over the Gaussian base; growing-base ramification requires its own accounting, even though the algebraic row-factor identities persist. No uniform original minimum coverage or higher-rank line acquisition follows.

Review record: all four full working-copy and final repository-copy analytical readbacks through (10), Sections 1--6 PASS, including the common inverse denominator, finite conductor, all written columns and structural precision, global denominator transport, unary restriction-of-scalars application and HN-rank limitation. Promotion changed only links and review metadata; this factual final-review update changes no mathematical body or citation. Publication is separately controlled.
