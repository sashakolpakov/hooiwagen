# Ratio interpolation and a finite primal-content threshold for the dense binary bank

Analytical continuation, 10 December 2026. Root proposed comparing a common factorial in the natural Gram with low-degree interpolation in the binary ratio. Socratic peer gives the direct local evaluation proof; proof auditor independently checks every prime case. This concerns exactly the dense binary family below and its natural full-sphere metric.

## 1. Exact family and finite conclusion

Use n>=8 dyadic, m=n/2, K=Q(zeta_(2n)), E=Q(i), R=Z[zeta], tau(zeta)=zeta^5, A=sum_(r<m)(r+1)tau^r, L=m(m+1)/2 and Y=chi_A. Let I bar(I)=R be canonical unitary. Fix h>=1 with

    h < (5^m-1)/(4m),  T=hL.                                   (1)

Let Gamma be the COMPLETE R-valued coefficient lattice of F_a=sum_(j=0)^h a_j Y^(h-j)(tau Y)^j on the whole ideal I. The same lattice is obtained on the previously acquired source excluding(2+i)I and(2-i)I with any one energy residue q0=t modulo5, as proved in the frozen natural-Gram companion. No other affine or residue restriction is included. Write e_j=hA+j(tau-1)A, J_j=product_sigma sigma(I)^(e_(j,sigma)), and C_nat=directsum_j J_j^(-1). These are actual fractional column ideals; every J_j is unitary.

Set

    nu=h(log_2 m+2)+v_2(h!),  D=2^nu ((2h)!)^2,
    C_h=h! product_(r=1)^(m-1)(hr)!,
    M_j=product_(r<m)e_(j,r)!,  s_B=(mB)^T/(m)_T.               (2)

The square on(2h)! is harmless slack; the proof below gives only one odd factorial factor. For a written rational B>0 (in particular an integer grade) and the natural sphere form H_B(a)=E_(q0=B) q0(F_a), let a0 be its exact bilinear content in an ordinary basis of Gamma. Let kappa be ANY valid full field-output evaluation bound on that sphere. Then

    Gamma subset D^(-1) C_nat,
    a0 >= s_B C_h/D^2,
    kappa*a0 >= B^(hL)/[(hm)^(h(m-1)) D^2].                    (3)

Consequently, whenever B>=1 and B^(hL)>=(hm)^(h(m-1))D^2, NO nonzero actual coefficient vector has H_B<1/kappa. In particular, for every fixed polynomial bound h<=n^c, all sufficiently large n and every B>=2 satisfy this finite inequality. This statement is not obtained from the complete joint-label count and makes no assertion that every equation vanishing on an actual first shell must pass a continuous norm test.

## 2. Local coefficient normalization and the two odd-prime cases

Fix a rational prime p and a local norm-one generator b of I_p. Substitute x=bz, and put a'_j=a_j chi_(e_j)(b). The coefficient lattice assumption makes sum_j a'_j Y(z)^(h-j)(tau Y(z))^j integral at every target place whenever z is a local unit. Divide by the unit Y(z)^h. Thus the degree-at-most-h polynomial P(Z)=sum_j a'_j Z^j is integral at every attained

    rho(z)=tau(Y(z))/Y(z)=z^m/N_(K/E)(z).                       (4)

This uses actual evaluations and continuity of the original source, not an assumed closure under a coefficient-substitution operator. At the end, integrality of D a'_j says exactly D a_j in J_j^(-1) at that target place.

Let p be odd and fix a place v of E over p. If K has at least two places over v, keep the target component of z equal to1 and vary a different component through its units. The relative norm from that unramified extension is onto O_(E_v)^*: the residue-field norm is onto, and the principal-unit norm lifts successively using the surjective residue trace. Hence rho in the target component ranges over all base units, in particular every element of Z_p^*.

For a direct coefficient bound, take the first h+1 positive integers a_0,...,a_h not divisible by p. In each modulus p^k this sequence cycles through all phi(p^k) unit residues. Therefore, for any chosen node a_i, at most floor(h/phi(p^k)) other nodes agree with it modulo p^k. Its Lagrange denominator has valuation at most w_p(h)=sum_(k>=1)floor(h/((p-1)p^(k-1))). Since phi(p^k)>=p^k/2, termwise w_p(h)<=v_p((2h)!). Every numerator polynomial is integral and every P(a_i) is integral in the target coefficient field. Thus p^(v_p((2h)!)) clears every coefficient a'_j. This argument works over the extension coefficient ring without replacing its coefficients by scalar traces.

If there is only ONE place of K over v, the rational decomposition group contains H0=Gal(K/E), which is cyclic of order m. Every cyclic subgroup of Gal(K/Q)=C_2 times C_m has order at most m. Thus the rational decomposition group equals H0: p splits in E, the residue degree over Q_p is m, and p>=5. On Teichmuller units the ratio (4) is the character with exponent m-(p^m-1)/(p-1). Its order is at least

    (p^m-1)/(m(p-1)) >= (5^m-1)/(4m) > h.                      (5)

Indeed the gcd of p^m-1 with that exponent divides m(p-1). There are h+1 ratio values with distinct residues, so their Vandermonde determinant is a unit; ordinary Lagrange interpolation makes every a'_j integral without a p denominator. The chosen Teichmuller points are an existence proof of this bound, not an exponentially enumerated algorithm. These two cases treat EVERY odd target prime.

## 3. The dyadic coefficient bound

At2 take local source units z_t=exp(4t zeta), t=0,...,h. This exponential converges in R_2; Tr_(K/E)(zeta)=0, so N_(K/E)(z_t)=1 and rho_t=exp(4mt zeta). The exponential has the usual exact valuation property on this sufficiently deep ideal. With the valuation normalized by v_2(2)=1,

    v_2(rho_i-rho_j)=log_2 m+2+v_2(i-j),  i!=j.

The denominator of the Lagrange polynomial at node i therefore has valuation h(log_2 m+2)+v_2(i!(h-i)!)<=nu. Its numerator has integral coefficients, since every rho_j is a unit. Each P(rho_i) is integral by the local source argument. Thus2^nu clears all a'_j. The inputs z_t need not be global algebraic words: the proved local integrality follows from density, and the exponential is used only to prove a denominator bound, not as a hidden numerical oracle. Combining all primes gives the first inclusion of(3), with the explicitly written integer D. The set of possible odd denominator primes is contained in p<=2h and all denominator exponents are bounded in terms of h and m.

## 4. From coefficient denominators to actual primal content

The natural Gram was computed exactly in the frozen companion: H_B=sum_j s_B M_j q0(a_j), where e_(j,0)=h+j(m-1) and e_(j,r)=h(r+1)-j for1<=r<m. The baseline exponents (h,h,2h,...,(m-1)h) are coordinatewise no larger than any e_j, and their sum is T-h(m-1). Consequently

    C_h divides M_j,  M_j/C_h <= (hm)^(h(m-1)).                  (6)

The second bound counts exactly h(m-1) extra factorial factors, each at most hm. Every unitary ideal J_j^(-1) has integral normalized-trace bilinear Gram. Hence H_B/(s_B C_h) is an integral form on C_nat. Since Gamma is a sublattice of D^(-1) C_nat, all its bilinear H_B values lie in(s_B C_h/D^2)Z. Their gcd a0 is therefore a positive integer multiple of s_B C_h/D^2, proving its lower bound in(3). This step uses actual Gram content, not determinant or diagonal-norm content.

At the flat real reference point x=sqrt(B), each character column has absolute value B^(T/2). Testing any single coefficient column yields kappa>=B^T/(s_B M_j). Combining this with(6) proves the final inequality of(3). Because H_B/a0 is positive integral on Gamma, every nonzero vector has H_B>=a0; the finite threshold therefore excludes all coefficients short enough for the stated strict field-valued norm test, not merely the unit-shell search.

For the stated asymptotic conclusion, log D=O(h log(hm)) with an absolute constant. If h<=n^c for fixed c, the logarithm of the denominator in(3) is O_c(hm log m), while hL log B>=h m(m+1)log2/2 for B>=2. The positive quadratic term dominates. The degree condition(1) also holds eventually for every such polynomial h. These are asymptotic consequences of the explicit finite thresholds; no assertion is made for small n failing them, for arbitrary exponential h, or for B=1 beyond the separate exact h=1 result.

## 5. Cost, credit and limits

The complete Gamma, its actual Gram, a0 and unit shell have the acquisition/search costs already recorded in the [DENSE_BINARY_NATURAL_GRAM_AND_EXACT_FIRST_PRIMAL_CONTENT](DENSE_BINARY_NATURAL_GRAM_AND_EXACT_FIRST_PRIMAL_CONTENT.md) companion (reviewed private precursor SHA256 3b1bf5bae2641f1c739b85ae790d2a9381c0e87164e7e4d6ae7295f37e4b7491; its current version also includes the written-rational-grade clarification). That note supplies the selected5 equality under(1), the natural Gram, and the exact h=1 control. The present interpolation proof does not assume that an unacquired lattice basis or source point is free. Its denominator D has polynomial bit length in h,n; finite local ideal/value acquisition remains the credited deterministic character operation. The primary absolute-radius-one theorem is not extended to radius polylog(n) here.

This is an exact, growing-nonradial-degree calculation for ONE specified dense homogeneous binary family under its NATURAL FULL-SPHERE metric and whole-source or stated selected5 integrality. It does not cover arbitrary dense exponent banks, other finite energy primes, extra dyadic/affine source cuts, an input-dependent metric, a smaller occupied reference or an equation supplied by a method that does not use this norm criterion. It supplies no quantum lower bound and no unrestricted exact-SVP conclusion. The separately proved finite Gaussian-line reader remains valid for any nonzero equation that another method does acquire.
