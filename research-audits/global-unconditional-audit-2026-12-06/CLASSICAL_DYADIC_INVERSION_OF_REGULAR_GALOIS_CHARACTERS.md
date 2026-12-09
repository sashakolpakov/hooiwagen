# Classical capped inversion of regular Galois characters at the dyadic prime

Analytical note, 9 December 2026. Root proposed and authored this construction after the user's challenge to the quantum dependency. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical program, experiment or formal proof verification is claimed.

## 1. Statement and charged input

Let K=Q(zeta_(2n)), n>=2 dyadic, R=Z[zeta], Gamma=Gal(K/Q), and pi=1-zeta. Supply a nonzero fractional ideal I by a rational basis, a positive rational Gram q on K (invariance is not required here), a rational cap B>=0, a nonzero b in K, and a signed group-ring element A=sum_gamma a_gamma gamma in Z[Gamma]. Suppose multiplication by A on Q[Gamma] is invertible, a condition checked by rational linear algebra. Write chi_A(x)=product_gamma gamma(x)^(a_gamma), defined for x!=0, and S=1+sum_gamma |a_gamma|.

There is a deterministic CLASSICAL algorithm returning ALL nonzero x in I with q(x)<=B and chi_A(x)=b, in poly(n,S,beta+1) bit operations, with an absolute exponent on written input height beta. There are at most 2n such words. The bound charges numerical S in the final exact forward checks; it does not assert polynomial cost in log S alone. Thus quasipolynomial numerical character degree and polynomial source height give a strict quasipolynomial classical reader. No integer factorization, local discrete-log oracle, prescribed-generator algorithm, lattice-decoding oracle or quantum routine is used. This is a supplied-equation reader, not a minimum-equation supplier.

The proof applies equally to a written rational affine lattice and rational shifted ellipsoid after replacing the denominator and coefficient bounds below and the final source filters. A shifted ellipsoid of radius zero is handled by testing its sole center directly; the later zero-cap empty test concerns the origin-centered statement. A zero right side is outside the multiplicative equation on nonzero words; zero in an original polynomial is handled separately.

Let a=aug(A). Regular invertibility forces a!=0. Compute m>=1 and C in Z[Gamma] with CA=AC=m, by clearing the rational denominators of A^(-1). Their bit lengths are polynomial in n and log S by matrix adjugates. Only v_2(m), computed by removing powers of two, will affect the precision.

## 2. Original cap bounds and valuation normalization

Acquire integers d,H>=1 such that dI subset R and every capped x has all power-basis coefficients of y=dx bounded by H. If G0 is the original Gram in the power basis, choose H^2>=d^2 B max_j (G0^(-1))_(jj). Integer square comparisons and common denominators give such bounds with polynomial bit length, without scanning numerical H or B. The case B=0 is empty for nonzero words.

Normalize v_pi(pi)=1, so v_pi(2)=n. For a nonzero genuine word y, its multiplication matrix has entries bounded by H. Hence |N(y)|<=(sqrt(n)H)^n, and

    0<=t=v_pi(y)<=ceil(n log_2(nH)).                       (1)

The norm bound may be replaced by any explicit integer power-of-two upper bound of this size. Computing v_pi(b) uses exact division at the one known prime pi, after clearing rational denominators; no integer norm is factored. Since every gamma preserves this prime, the equation forces

    v_pi(b)=a v_pi(x),
    t=v_pi(b)/a+d_v,   d_v=n v_2(d).                       (2)

Reject if t is not an integer in the interval (1). Put epsilon_gamma=gamma(pi)/pi, d_0=d/pi^(d_v), and b_0=b/pi^(v_pi(b)). These are units at pi. In particular epsilon_gamma is a written cyclotomic unit. With y=pi^t u and u a local unit, the exact normalized equation is

    chi_A(u)=B_unit,
    B_unit=b_0 d_0^a product_gamma epsilon_gamma^(-t a_gamma).
                                                               (3)

The factors in (3) are evaluated modulo the precision ideal below by signed binary powers. Their bit representations and the known valuations have polynomial size. Local unit parts with odd rational denominators are reduced by ordinary modular inverses. The gamma(pi)/pi factors are essential; replacing chi_A(pi) by pi^a would be incorrect.

Choose an integer L>=2 with 2^L>2H and L=O(log(H+1)). Set

    M=nL>n,   N=M+n v_2(m).                               (4)

The precision N is polynomial in the binary input. As ideals, pi^M R=2^L R. All ring computations below are in explicit quotients of R by powers of the known pi, using their integer normal forms.

## 3. An explicit finite unit-group presentation

Write U_i=1+pi^i R_pi in the dyadic completion. Its residue field is F_2, so the entire local unit group is U_1 and |U_1/U_N|=2^(N-1). For 1<=i<N let g_i=1+pi^i. Every unit modulo pi^N has a unique binary digit decomposition product_i g_i^(c_i), c_i in {0,1}: at step i, remove its leading residue in U_i/U_(i+1)=F_2 by multiplying by g_i^(-c_i). This is a finite greedy operation on explicit residues, not a discrete-log oracle or an enumeration of units.

Since g_i^2 lies in U_(i+1), decompose it into the later g_j by the same procedure. If e_i denotes the formal generator, record the relation 2e_i-sum_(j>i)c_ij e_j. The resulting triangular integer relation matrix has diagonal 2 and determinant 2^(N-1). Its generators surject onto U_1/U_N by the digit decomposition, and its order equals that of the actual unit group. It is therefore an EXACT abelian-group presentation, not merely a list of valid relations.

Decompose each gamma(g_i) by the same procedure to obtain the action of gamma on the presentation. Their signed integer linear combination gives the endomorphism chi_A. Decompose B_unit modulo pi^N, and solve the resulting integer congruence by HNF or SNF. All presentation dimensions are N-1 and all entries have polynomial bit size. There are polynomially many ring and integer operations in n,N,log S and beta, even though the unit group itself has exponential order. A failed congruence certifies that no genuine word exists. Otherwise retain ONE particular solution u_0 modulo pi^N. There is no need to enumerate its kernel.

## 4. Precision collapses the remaining ambiguity to roots of unity

For every local unit v with chi_A(v) in U_N, the integral identity CA=m implies v^m=chi_C(chi_A(v)) in U_N. The dyadic logarithm is a homomorphism on U_1. On U_j for j>n, logarithm and exponential are inverse maps between U_j and pi^j R_pi. Consequently

    m log(v) in pi^N R_pi,
    log(v) in pi^(N-n v_2(m)) R_pi=pi^M R_pi.             (5)

It follows that v/exp(log(v)) lies in the kernel of logarithm, and exp(log(v)) lies in U_M. That logarithmic kernel is precisely the roots of unity mu_(2n) in K_pi. Thus

    chi_A(v) in U_N  implies  v in mu_(2n) U_M.           (6)

For completeness, these local facts require no algorithmic logarithm computation. The series for log(1+z) converges for v_pi(z)>0, since the valuations of its terms tend to infinity. The exponential and inverse-series identities hold for v_pi(z)>n, using v_pi(k!)<=n(k-1). Successive squaring sends any element of U_1 into U_(n+1): each step raises the valuation of u-1 at least by one, since v_pi(u^2-1)>=min(2v_pi(u-1),n+v_pi(u-1)). If log(u)=0, a sufficiently high power of two therefore gives u^(2^j)=1 by the deep logarithm isomorphism. Conversely torsion has zero logarithm. The only roots of unity in this local field have 2-power order because the residue field is F_2; a primitive root of order 2^j has local degree 2^(j-1), so its order is at most 2n. All mu_(2n) are already present. This proves the exact kernel used in (6).

If an actual normalized solution u exists, its quotient by any lift of u_0 satisfies the premise of (6). Therefore u modulo pi^M is one of the at most 2n explicit residues u_0 zeta^j, 0<=j<2n. It is safe to try all phases, even when some do not satisfy the original congruence. This replaces an exponentially large finite-precision kernel search by a bounded list, with the precision loss fully charged.

## 5. Reconstruct, filter, and account for every branch

For each j form pi^t u_0 zeta^j modulo 2^L R, using pi^M R=2^L R and t>=0. Center each of its n power-basis coefficients in the usual interval modulo 2^L. Reject if any centered coefficient exceeds H in absolute value. Call the resulting integer field element y_j and put x_j=y_j/d. Test x_j!=0, actual original lattice membership, the exact original cap, and the exact equation chi_A(x_j)=b. Deduplicate all passing words.

Every genuine word is included: its normalized unit is one of the phases modulo pi^M, multiplication by pi^t preserves the precision, and its bounded coefficients are uniquely recovered because 2^L>2H. Every returned word passes all original tests. Every false modular solution, phase, height violation and source failure costs the same bounded work. No claimed equality of approximate local roots with global field elements is used.

The forward test charges numerical S. A passed candidate has polynomial-bit coordinates by construction; exact multiplication and inversion of its conjugates through total signed degree at most S have poly(n,S,beta) bit cost. The residue solver and all preceding steps need only polynomial binary precision, and there are at most 2n final trials. This proves the stated bound, including empty equations and arbitrary binary cap height. The same proof also shows the global fiber has at most 2n elements: a quotient of two genuine solutions has valuation zero, zero logarithm by regular invertibility, and hence is one of these roots of unity.

## 6. Scope and prior comparison

The existing external [BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md), at immutable b38bf819e05c667348b3c0bf98699c979a5eb679, SHA256 2f3aeddf32d88309397012e830d38a27fca463eac0fa418a22cd95d9df1d9eda, reads the same regular-invertible character equation by ideal factorization, archimedean reconstruction and a prescribed generator. It allows binary exponents and charges quantum integer factorization. The present proof avoids that factorization at the price of explicitly charging numerical S for final verification. It therefore replaces that reader classically in the quasipolynomial numerical-degree regime, without claiming its stronger binary-exponent contract. That operative predecessor was read in full; no novelty claim about general local-unit algorithms is made.

The tracked [NORM_PADDED_GROUP_RING_UNIT_TAGS_AND_SOURCE_IMAGE.md](NORM_PADDED_GROUP_RING_UNIT_TAGS_AND_SOURCE_IMAGE.md), SHA256 dc89b1fb450ba51734ade6c3f14051eef83d65b231d53f9a1b0e34a5ff385854, already gives a deterministic capped modular inverse for the special character C+M sum Gamma with C an integral group-ring unit. The present finite dyadic presentation handles a general regular-invertible A, whose rational inverse need not be integral and whose augmentation need not be one. The separate [homogeneous-binary ratio reader](CLASSICAL_HOMOGENEOUS_BINARY_UNIT_TAG_READOUT.md) handles the singular operator (sigma-1)C by actual small-field lines; regular invertibility here does not cover that case.

The standard logarithm homomorphism and deep logarithm/exponential identities are also stated in [Keith Conrad, Infinite series in p-adic fields](https://kconrad.math.uconn.edu/blurbs/gradnumthy/infseriespadic.pdf), Section 8, Theorems 8.5, 8.7 and 8.13, whose statements were directly read. The precision threshold is v_pi>n in this field. The kernel and finite presentation arguments needed here are given explicitly above; the algorithm does not numerically evaluate logarithms or exponentials.

This theorem does not acquire a vanishing binomial on an unknown first shell, invert arbitrary nonlinear multi-tap relations, or prove a classical or quantum general exact-SVP bound. It identifies and removes an inherited quantum factorization dependency for a concrete class of supplied tensor equations. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS.
