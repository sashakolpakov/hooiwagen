# Joint unit-source modules of norm-padded tags: exact scope and a unit-grid repair

Analytical audit, 9 December 2026. The results auditor authored the unit-grid repair, independently challenged by the Socratic peer. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. The archimedean consequence is treated in the [continuous full-ball companion](NORM_PADDED_UNIT_TAG_CONTINUOUS_FULL_BALL_CEILING.md). No mathematical program, experiment or formal proof verification is claimed.

## 1. Exact normalized unit image, and the distinctions it requires

Let K=Q(zeta_(2n)), n>=2 dyadic, Gamma=Gal(K/Q), N=sum Gamma, C in Z[Gamma]^times with augmentation1, V=C^(-1), and A=C+MN>=0 for an integer M>=0, of degree D=1+Mn. Fix a rational prime p, put R_p=R tensor Z_p, U=R_p^times, and S=N_(K/Q)(U) subset Z_p^times. All norms and Galois operations below are on the entire semilocal product, not one source component in isolation. Then

    chi_A(U)={y in U:N(y) in S^D}.                         (1)

Indeed its norm is N(x)^D. Conversely if N(y)=s^D with s in S, then x=chi_V(y)s^(-M) is a unit, N(x)=s, and chi_A(x)=y. Augmentation one and commutativity justify both equalities. On U^1=ker N the map is chi_C, an automorphism. This proves equality of the actual unit image, hence of the joint value module of ANY fixed list of observables in y and its conjugates. At fixed D that normalized module is independent of C, not merely isomorphic by an unspecified permutation of columns.

For a fractional original ideal I, choose a coherent semilocal generator c of I_p. Divide the character columns by their values at c. Formula(1) applies to the relative-unit source cU. This is a LOCAL diagonal normalization in the correct fractional column ideals; a global principal generator or a common global lattice identification across C is not implied. At odd p the unramified product norm is onto Z_p^times, so the unit image has index gcd(D,p-1)p^v_p(D). At2, D is odd and the units are pro-2, so chi_A maps U onto U. Since there is one dyadic prime and all automorphisms preserve its valuation, the whole local tag image there is {0} union union_(j>=0) pi^(Dj)U, independently of C at fixed D.

At split odd primes, the whole-ring image also includes nonunit strata whose valuation vector is transformed by A; the unit calculation alone does not identify these strata or the complete joint module. The full nonnegative-character theorem expressly adjoins partial uniformizers for that reason. Even for the identity tag, (y^(p^f-1)-1)/p is integral on local units but not at y=0; unit-source and whole-ring duals must not be equated. Norm-one restriction is narrower still: N(y)-1 vanishes there, so arbitrary multiples have unrestricted coefficient denominators before quotienting identities. A cap is not invariant under chi_V or arbitrary local-unit substitutions. None of these equalities computes capped values or supplies a minimum relation.

## 2. Exact inherited theorem and the missing premise

The [complete nonnegative-character acquisition theorem](NONNEGATIVE_MULTIPLICATIVE_CHARACTER_VALUE_ACQUISITION.md), Sections3--5, normalizes I_p=cR_p and acquires the FULL multiplicative monoid, using units AND partial uniformizers; it returns the actual joint R-value module and its dual. It does not assert that the units already span that joint module. Its source SHA256 is 135d9f291241cd83a6ca5fe00b159a39425b86212c818f41571402e4b5538a68, tracked at publication91ddd05.

The external [SPARSE_GALOIS_MONOMIAL_LOCAL_DENOMINATORS.md](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/SPARSE_GALOIS_MONOMIAL_LOCAL_DENOMINATORS.md), SHA256 ec72d3e0a00912eca188210653724db3a6329781dfbc6551433113bfaed759b7, has two different arguments: pairwise multiplicative unit-separation gives a P-1 factor; equation(5), under “A second bound from ordinary finite differences,” gives m! product_i delta_i^(a_i) F_a I_a subset R, with normalized log denominator at most log(m!)+|a|log t. This latter bound is independent of P but uses an ADDITIVE whole-ring grid. [PHYSICAL_TAPS_AND_CONTINUOUS_COEFFICIENT_METRICS.md](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/PHYSICAL_TAPS_AND_CONTINUOUS_COEFFICIENT_METRICS.md), SHA256 cd8166198148c9bc69b663f95b24678b9364e05e0a5cbe91819f5a60b14801d9, combines that factorial step at the exceptional primes with multiplicative separation elsewhere in its final section, equations(7)--(8). Both exact sources match immutable external b38bf819e05c667348b3c0bf98699c979a5eb679; the latter is not tracked in our publication checkout. Their proofs were fully read in this audit. Direct invocation of their whole-ring factorial step on norm-one units would omit a premise.

## 3. Unit-only interpolation at an odd prime

Here is a replacement for that missing step. For an odd prime p, enumerate positive integers prime to p increasingly as b_0,b_1,... . There are q_a=(p-1)p^(a-1) unit classes modulo p^a, and the sequence cycles through them once per q_a terms. Thus

    w_p(j)=v_p(product_(i<j)(b_j-b_i))
          =sum_(a>=1) floor(j/((p-1)p^(a-1)))
          <= j p/(p-1)^2 <= 2j/(p-1).                    (2)

For every z in Z_p^times, the numerator product_(i<j)(z-b_i) has at least that valuation, by counting earlier entries in its class modulo every p^a. The normalized Newton polynomial is therefore integer-valued on Z_p^times and equals1 at b_j. On Z_p use the ordinary binomial Newton polynomials instead, whose factorial exponents are no larger than w_p(j).

Write the unramified algebra R_p as the product of its DVR factors and choose a Z_p basis lifting a residue-field basis in each factor. Restrict the FIRST coordinate in each factor to Z_p^times and leave all other coordinates arbitrary in Z_p. Every such element is a unit in every factor. A polynomial G, of total degree L, integral on all units is integral on this Cartesian subgrid. Triangular multivariate Newton interpolation gives integral Newton coefficients. For a multi-index d of total degree at most L, sum_i w_p(d_i)<=w_p(L), since sums of floors are at most the floor of the sum at every level. Hence p^w_p(L) clears every ordinary coordinate coefficient of G.

At a target above p, the matrix of all embeddings of this unramified integral basis has determinant a unit: its squared determinant is the discriminant of a finite etale Z_p algebra. Its inverse is therefore integral in the common unramified splitting field K_P. Changing from ordinary variables to the n Galois coordinates preserves coefficient integrality. Consequently a degree-L polynomial integral on the FULL semilocal unit source has each Galois-monomial coefficient integral after multiplication by p^w_p(L). This is independent of the number of monomials and does not claim full-ring integer-valuedness before that multiplication.

## 4. Phase pullback for a conjugate-disjoint tap bank

Let T={gamma_1,...,gamma_s} be distinct taps with T disjoint from bar(T); a tau_5 prefix of length s<=n/2 qualifies. Let F(Y)=sum_a F_a product_i gamma_i(Y)^(a_i), with nonnegative a, total degree at most h>=1, and distinct exponent vectors. Suppose F(chi_A(x)) is integral for every original x in I (the same argument needs only relative-unit integrality at each prime). Density of I in I_p and continuity extend the original integrality condition to this semilocal source. Normalize at any semilocal generator c of I_p. For any v in U, take

    x=c chi_V(v/bar(v)),
    chi_A(x)=chi_A(c) v/bar(v).                           (3)

The ratio has absolute norm one, and chi_V of it is a unit. No condition c bar(c)=1 and no canonical-unitary hypothesis is required for this local substitution. All coefficients retain their natural local ideal scaling F_a product_i gamma_i(chi_A(c))^(a_i).

Put d_i=max_a a_i and L=sum_i d_i, so h<=L<=s h when h is the maximum active degree. Multiply the phase-pulled expression by product_i bar(gamma_i(v))^(d_i). This is a unit on U. The result is an integral-on-units homogeneous polynomial G(v), with distinct monomials

    product_i gamma_i(v)^(a_i) bar(gamma_i(v))^(d_i-a_i),
    total degree L.                                      (4)

Conjugate-disjointness makes the exponent map injective. Differences have support on at most2s positions and coefficient 1-norm at most4h, regardless of C,D or L. Without this tap condition one must first quotient actual phase identities; for example a conjugate pair has Y bar(Y)=1 on the chosen phase source. No unrestricted coefficientwise conclusion is stated in that case.

For odd p, (2) bounds each normalized coefficient by w_p(L). Outside primes where some two characters in (4) collide on residue units, the inherited multiplicative separation operators instead give integrality with no loss. The exceptional-prime criterion in the physical-tap note applies to the differences with degree parameter2h and positions T union bar(T). At2, apply ordinary finite differences to G(1+2 sum_(j<2s)t_j zeta^j). This entire additive grid consists of units. Its inverse affine substitution adds at most L to the dyadic valuation; the factorial adds v_2(L!), and the 2s-row cyclotomic Vandermonde gives normalized log loss at most L log(2s). Thus the normalized dyadic loss is at most 2L log2+L log(2s).

Let H=floor(log_2(4h+1)) and let J be the number of classes in the inherited exceptional-prime union; J<=min(n,(2s)^2 H(H+1)). The same prime-weight summation as its equation(8), now using w_p(L)<=2L/(p-1), gives an integral denominator ideal Delta_a with

    F_a J_a Delta_a subset R,
    (log N Delta_a)/n
      = O(L[1+log(2s)+log(J+2)+J log^2(4h+2)/n]),
    J_a=product_i gamma_i(chi_A(I))^(a_i).                 (5)

The implied constant is absolute. This is independent of P and the coefficients of C, with L<=s h charged; replacing L by2h without additional support information would be incorrect. The exceptional primes lie below4h+1 and in the stated finite class union. The proof is a denominator estimate, not an algorithm requiring evaluation of p-adic exponentials or unknown capped words. Its interpolation proof is new to this audit; the exceptional-prime and prime-weight arguments are explicitly inherited.

## 5. What this does and does not close

The direct answer to the audit is twofold. The normalized FULL UNIT joint module really is C-independent at fixed D by(1), and norm-one units give a C,D-independent test subset. The previously published P-independent ceiling cannot simply be invoked on that subset, because its factorial proof used the whole ring. Equations(2)--(5) repair this precise arithmetic step for conjugate-disjoint taps, at the cost L<=s h. The archimedean passage to a uniform continuous-original-ball certificate must separately retain its physical degree Dh, correct coefficient ideals and evaluation convention; the [continuous full-ball companion](NORM_PADDED_UNIT_TAG_CONTINUOUS_FULL_BALL_CEILING.md) supplies that passage. This note does not infer a bound for cap-only integer-valuedness, actual capped value modules, arbitrary phase-identity quotients, or input-dependent cuts. None of these arithmetic statements supplies a vanishing minimum relation or excludes a different selection architecture.

Prior coverage is bounded to the exact complete-acquisition, local-denominator and physical-tap sources identified above, plus the already-reviewed [norm-padded tag identities](NORM_PADDED_GROUP_RING_UNIT_TAGS_AND_SOURCE_IMAGE.md). [Deterministic complete acquisition](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES.md), SHA256 b28d085f83fcb669c3e14dc1079b8e57b46e989be55c978aaa9821c874746c1b at the same immutable b38 commit, was also fully read: its residue-character algebra and partial uniformizers reinforce the distinction between units and whole-ring values. No claim of exhaustive novelty or inherited formal-proof certification is made. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS.
