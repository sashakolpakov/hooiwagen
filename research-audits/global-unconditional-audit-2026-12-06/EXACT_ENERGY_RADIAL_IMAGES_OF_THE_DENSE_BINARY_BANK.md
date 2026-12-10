# Exact-energy local curves and radial images of the dense binary bank

Analytical extension, 10 December 2026. Root proposed norm-one interpolation on exact local energy fibers; Socratic peer independently checks and writes the prime-by-prime argument. The conclusion bounds the ACTUAL image of a finite unbounded-source coefficient lattice; it is not an assertion about integer-valued functions on a finite global shell.

## 1. Source, radial image and finite statement

Let n>=8 be a power of two, m=n/2, K=Q(zeta_(2n)), E=Q(i), R=Z[zeta], tau(zeta)=zeta^5, A=sum_(r=0)^(m-1)(r+1)tau^r, L=m(m+1)/2 and Y=chi_A. Let I be canonical unitary: I bar(I)=R. Write q0(x)=Tr_(K/Q)(x bar(x))/n. Fix an INTEGER B>=1 and h>=1 satisfying

    h < (3^m-1)/(8m),   T=hL.                                  (1)

Put f_j=Y^(h-j)(tau Y)^j, e_j=hA+j(tau-1)A, J_j=product_sigma sigma(I)^(e_(j,sigma)), and C_nat=directsum_(j=0)^h J_j^(-1). Every J_j is unitary. Fix finitely many energy congruences q0(x)=t_a mod M_a, with positive integer M_a and B=t_a mod M_a for each a. Let S be the resulting UNBOUNDED source in I. One may additionally impose the previously used two-unit condition x notin ((2+i)I union (2-i)I), so x lies in neither ideal. No other word-dependent restriction is included.

Choose any finite radial polynomial space over Q containing constants, with written basis r_l(q). The written mixed coefficient bank consists of F(x)=sum_(j,l) a_(j,l) r_l(q0(x)) f_j(x), with coefficients in K, integral in R on every x in S. Let Gamma_lift be its complete R-valued coefficient lattice and let Gamma_B be its ACTUAL specialization image under

    a_(j,l) -> c_j=sum_l a_(j,l) r_l(B).

Do not saturate this image. The constants among the radial polynomials ensure C_nat subset Gamma_B, and the proof below gives a finite denominator envelope, so Gamma_B is a full lattice in K^(h+1). Different finite radial bases or degrees are permitted; this is a mathematical bound, not a free acquisition algorithm for every such bank. The f_j have distinct phase characters on the real sphere q0=B, so the resulting function space has no additional coefficient identities.

Define

    nu'=h(log_2 m+2)+v_2(h!)+ceil(2h/n)+ceil(T/n),
    D'=2^(nu') ((2h)!)^2,
    C_h=h! product_(r=1)^(m-1)(hr)!,
    M_j=product_(r=0)^(m-1)e_(j,r)!,   s_B=(mB)^T/(m)_T.         (2)

For the natural full-sphere form H_B(c)=E_(q0=B) q0(sum_j c_j f_j), let a0 be its exact BILINEAR content in an ordinary basis of Gamma_B. For any valid full field-output bound q0(F(x))<=kappa H_B(c) on the entire real sphere q0=B,

    Gamma_B subset (D')^(-1) C_nat,
    a0 >= s_B C_h/(D')^2,
    kappa a0 >= B^(hL)/[(hm)^(h(m-1)) (D')^2].                 (3)

Thus if B^(hL)>=(hm)^(h(m-1))(D')^2, no nonzero c in Gamma_B satisfies H_B(c)<1/kappa. For each fixed polynomial bound h<=n^c and all sufficiently large n, this condition holds for every integer B>=2. This only excludes the specified continuous strict-norm certificate on this binary function space and natural metric; it does not exclude equations obtained by another method.

## 2. Local source closure and exact-energy basepoints

At every rational prime p choose a local generator b of I_p with b bar(b)=1, as in the canonical-unitary local-chart antecedent. Then x=bz preserves q0. At2 take b=1, since I_2=R_2. Every local point x=bz with q0(z)=B used below lies in the local closure of S: at every other prime dividing the finite congruence moduli choose a corresponding exact-energy local point, and apply CRT in the ordinary I-basis. If the optional two-unit condition is imposed, also include5 among the CRT primes; all points used at5 are units at both places. A fixed rational polynomial integral on S remains integral at all these local limits, including with fractional written coefficients.

For odd p there is an exact-energy z0 which is a unit at EVERY component of K_p. To prove this, first find a unit h0 at every component of K^+_p with Tr_(K^+/Q)(h0)=mB. The algebra is unramified and its total degree is m. If some residue component has degree at least2, its trace takes every F_p value on nonzero elements: even the zero trace fiber has nonzero elements. Fix nonzero elements in all other components and use this one to achieve the desired sum. If all components have degree1, there are m>=4 of them; two nonzero F_p summands can have any prescribed sum when p is odd, so again choose all components nonzero with the desired trace. Lift the trace exactly by a p-divisible correction using the surjective unramified trace, preserving all units. The norm from K_p to K^+_p is onto units componentwise, either by split multiplication or by the unramified quadratic norm. This follows from the residue norm and successive principal-unit trace lifting. Choose z0 with z0 bar(z0)=h0. Then q0(z0)=B and every component is a unit.

At2, use the power-basis identity q0(sum_(j<n) c_j zeta^j)=sum_j c_j^2 for c_j in Z_2. For odd B choose one or three coefficients equal to1, and, if needed, a different coefficient equal to2, giving q0=B mod8. For even B choose odd-coefficient support {0,1} for B=2 or6 mod8, or {0,1,2,4} for B=0 or4 mod8; add a coefficient2 outside the support when needed. Replace one coefficient1 by a square root of 1+B-q0(z_base), which exists in Z_2 because its argument is1 mod8. This gives exact q0(z0)=B without changing any coefficient parity. For odd B, z0 is a dyadic unit. For even B, the sum of the odd support indices is odd, whereas the coefficient sum is even. Expansion zeta^j=(1-pi)^j mod pi^2, pi=1-zeta, therefore gives v_pi(z0)=1. In all cases v_pi(z0)<=1. These are local existence arguments; no global shell point is presumed.

Fix a target place of K_p and write c'_j=c_j chi_(e_j)(b). For a norm-one unit u, z=z0 u has exactly the same full profile as z0 and hence energy B. Every radial factor has now become r_l(B). Dividing the resulting integral value by the unit Y(u)^h gives integrality at every available node rho(u) of

    P(Z)=sum_j c'_j chi_(e_j)(z0) Z^j,
    rho(u)=tau(Y(u))/Y(u)=u^m/N_(K/E)(u).                       (4)

The last identity follows from (tau-1)A=m-N_H. At odd p all factors chi_(e_j)(z0) are units. At2 each has valuation at most T/n in the normalization v_2(2)=1. It remains to interpolate P using norm-one u; this is where exact-energy preservation enters.

## 3. Four odd-prime configurations

Write H=Gal(K/E), and let D_p=<p> be the rational decomposition group in Gal(K/Q)=<bar> times H. All odd completions are unramified. The following four configurations exhaust the possibilities, with a subcase in the first.

**E splits at p.** Conjugation pairs the places over the two Gaussian primes. If there are at least two K-places over the selected E-place, keep the target component of u equal to1, vary a remote component through its units, and set the conjugate components to the inverses of their conjugates. The remote relative norm is onto Z_p^*, so rho(u) at the target ranges over Z_p^*. If instead there is only one K-place over this E-place, D_p contains H and is cyclic; every cyclic subgroup of <bar> times H has order at most m. Hence D_p=H, p>=5 and the target residue field has p^m elements. Vary an arbitrary Teichmuller unit in that component and use the conjugate inverse in the other. The ratio character has exponent m-(p^m-1)/(p-1), so its residue image has order at least (p^m-1)/(m(p-1))>h under(1). This gives h+1 distinct-residue nodes and a unit Vandermonde determinant.

**E is inert and conjugation fixes the K-places.** Here bar lies in the cyclic D_p. A cyclic subgroup of <bar> times H that contains bar must be exactly <bar>: in every cyclic subgroup of order at least4 the unique involution lies in H. Thus the absolute residue degree is2 and there are m>=4 K-places, each identified with E_p. Keep the target component1 and vary one remote component through norm-one E_p-units. It follows that rho at the target covers all norm-one E_p-units.

**E is inert, conjugation pairs the places, and there are at least four places.** Choose a remote conjugate pair disjoint from the target pair. Put u=v at the first remote place and u=bar(v)^(-1) at its partner, leaving the target pair equal to1. If w is the relative norm of v to E_p, its contribution to N_(K/E)(u) is w/bar(w). The relative unramified norm is onto E_p-units. Consequently rho at the target again covers the norm-one E_p-units. Concretely, the needed values (a+i)/(a-i), a in Z_p, can be realized by choosing w=a+i (or its reciprocal to account for the inverse in rho).

**E is inert, conjugation pairs the places, and there are exactly two places.** The absolute residue degree is m. In the target component let u=v be a Teichmuller unit; set its conjugate partner to bar(v)^(-1). With Q=p^m-1 and S=Q/(p^2-1), the relative norm is v^S/bar(v^S), so the residue exponent of rho is m+(p-1)S. Its gcd with Q divides m(p^2-1). Its image order is therefore at least

    (p^m-1)/(m(p^2-1)) >= (3^m-1)/(8m) > h.                   (5)

Again there are h+1 nodes with distinct residues, and no p denominator is required. This calculation uses the conjugation on the Gaussian base, not an incorrect independent choice of the two components.

For the first configuration with remote norm, interpolate on the first h+1 positive integers not divisible by p. Modulo p^k they cycle through the phi(p^k) unit residues, so a node's denominator valuation is at most sum_(k>=1) floor(h/phi(p^k))<=v_p((2h)!). For the second and third configurations use a=0,...,h in r(a)=(a+i)/(a-i). Since p=3 mod4, both a+i and a-i are units, and r(a)-r(b) has valuation v_p(a-b). Thus each denominator valuation is at most v_p(h!). In every case the numerator polynomials are integral. These bounds apply over the actual target coefficient ring, with no scalar-trace substitution. The odd part of ((2h)!)^2 safely clears every coefficient of P, and hence every c'_j. The selected nodes prove a denominator envelope; no enumeration of an exponential residue field is invoked.

## 4. Dyadic exact-energy interpolation

Use the basepoint from Section2 and norm-one units

    u_t=exp(4t(zeta-bar(zeta))),  t=0,...,h.

The exponential converges deeply in R_2, u_t bar(u_t)=1, and Tr_(K/E)(zeta-bar(zeta))=0. Hence N_(K/E)(u_t)=1 and rho_t=exp(4mt(zeta-bar(zeta))). Since v_pi(zeta-bar(zeta))=2, exact exponential valuations give, for i!=j,

    v_2(rho_i-rho_j)=log_2 m+2+2/n+v_2(i-j).

The Lagrange denominator at node i has valuation at most h(log_2 m+2)+2h/n+v_2(h!). Its numerator is integral. Multiplication by 2^[h(log_2 m+2)+v_2(h!)+ceil(2h/n)] therefore makes every c'_j chi_(e_j)(z0) integral. For even B the latter monomial has valuation exactly T/n; for odd B it is a unit. The further uniform factor 2^ceil(T/n) makes every c'_j integral. Thus2^(nu') clears the dyadic coefficients in both parities. The local exponentials are used only to prove integrality bounds by density, not supplied as a global source or an algorithmic exponential oracle.

Together with the odd cases this proves Gamma_B subset (D')^(-1)C_nat. The finite radial degree never entered the interpolation: its value had already specialized at exact energy B. This does not say that the radial lift can be acquired or represented for free.

## 5. Natural content, cost and limits

The natural-Gram companion gives H_B=sum_j s_B M_j q0(c_j), with e_(j,0)=h+j(m-1) and e_(j,r)=h(r+1)-j for1<=r<m. The baseline exponents (h,h,2h,...,(m-1)h) are coordinatewise smaller, so C_h divides M_j and M_j/C_h<=(hm)^(h(m-1)). The normalized-trace bilinear form is integral on each unitary ideal J_j^(-1). Consequently H_B/(s_B C_h) is integral on C_nat. The proved inclusion makes every bilinear value on Gamma_B an integer multiple of s_B C_h/(D')^2. Its positive rational gcd a0 is at least that number. At the flat real point x=sqrt(B), testing one coefficient column gives kappa>=B^T/(s_B M_j). These facts prove(3).

The logarithm of D' is O(h log(hm)+T/n)=O(h log(hm)+hm). For polynomial h, the logarithm of the denominator in(3) is O_c(hm log m), whereas hL log B is at least h m(m+1)log2/2 for B>=2. This proves the stated eventual finite-threshold consequence. The integer B, condition(1) and explicit finite inequality must all be retained; no conclusion is asserted for small parameters that fail them.

All written scalar bounds have polynomial bit length in n, numerical h and the written bit length of B. Once an actual finite radial bank and its image have been acquired, rational specialization, an ordinary image basis, the natural Gram and its bilinear content are exact finite arithmetic operations, with their written dimensions, radial degrees, moduli and coefficient heights charged. This note does NOT furnish a new acquisition algorithm for arbitrary finite energy-conditioned radial banks. It bounds their actual images if supplied or acquired, even when B is not globally represented.

The direct antecedent is [dense binary ratio interpolation and natural primal content threshold](DENSE_BINARY_RATIO_INTERPOLATION_AND_NATURAL_PRIMAL_CONTENT_THRESHOLD.md), reviewed private-precursor SHA256 08db0516b597329d3b0d856ad70cecaa5a04e272845e5be1a8cbe82176b0f9b3, and the natural Gram is in [dense binary natural gram and exact first primal content](DENSE_BINARY_NATURAL_GRAM_AND_EXACT_FIRST_PRIMAL_CONTENT.md), reviewed private-precursor SHA256 5e9fb3d3dd872535f8d05e7813de6911bd1eb02186339c68b706537ad1a30925. The canonical local charts and CRT source discipline are inherited from the published [normalized dense norm and full profile local value equality](NORMALIZED_DENSE_NORM_AND_FULL_PROFILE_LOCAL_VALUE_EQUALITY.md), SHA256 74682ee80e397d24b2cde9b6079e983b917374ad646e95ce4f2b3889e9b24ff9. The new ingredient proved here is exact-energy norm-one interpolation, including inert odd configurations and the dyadic valuation-one basepoint; the natural-metric comparison is explicitly inherited and composed.

The source is unbounded with finitely many energy congruences, and the image is obtained by rational specialization q0=B. It is NOT the full integer-valued lattice on the finite set of actual global words of energy B. Additional word-dependent cuts, capped-source arithmetic, a different nonradial function space, an input-dependent coefficient metric or a smaller occupied reference can change the problem and are outside this theorem. No general quantum lower bound, no failure of every single-equation method and no unrestricted exact-SVP conclusion is claimed.

Reviewed private precursor of this note: SHA256 `857c03dd0d837c10ff2c691e03034306ef18cc06949a79d2fe4a600d4d80fce2`. Precursor hashes identify the frozen analytical versions; linked repository copies may have only the declared portable-citation and provenance changes.
