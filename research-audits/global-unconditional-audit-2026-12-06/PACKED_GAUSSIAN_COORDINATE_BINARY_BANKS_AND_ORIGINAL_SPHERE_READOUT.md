# Packed Gaussian-coordinate binary banks: exact arithmetic, sphere metric and reader

Analytical composition, 10 December 2026. Root proposed packing an acquired Gaussian basis into a cyclotomic field so that a physically dense dictionary has only two formal readings. The Socratic peer records its actual coefficient acquisition, exact input-dependent metric and original-word reader. Root and the proof auditor supplied and independently checked the elementary symmetric-tensor/local-denominator comparison in Sections 5–6. This is a composition of existing acquisition and readout operations, not a new passing family.

## 1. Actual Gaussian chart and original-height cost

Let n=2m>=8 be a power of two, K=Q(zeta_(2n)), R=Z[zeta], E=Q(i), and sigma(zeta)=zeta^5, with fixed field E. Supply an ordinary integral unimodular lattice L of rank n, its original positive rational bilinear form b, and an integral orthogonal complex structure i on L. A supplied cyclotomic mark gives this structure by its n/2-th power. All original matrices, word maps and written rational B>0 are included in height beta. This statement does not manufacture a complex structure on an arbitrary unmarked lattice.

The Gaussian PID makes L free over Z[i]. Exact Gaussian normal forms acquire an actual Gaussian basis u_0,...,u_(m-1), with original-coordinate maps and polynomial bit heights. In its coordinates z in Z[i]^m, put

    y=sum_j z_j zeta^j,       q(x)=z* H z,       H in Herm_m(Z[i]), det H=1.       (1)

Here H_(ij)=b(u_i,u_j)-i b(u_i,i u_j). Its associated ordinary determinant is (det H)^2=1; positivity fixes det H=1. The packing x -> y=P x is an E-linear bijection of the actual lattice with R. It generally is NOT K-linear and need not intertwine the full original cyclotomic mark. The original metric and the inverse word map P^-1 are retained exactly.

If a numerically short Gaussian basis is desired, primary Theorem 1.4(a) first gives n independent dual vectors of length <=12n; unimodularity makes them primal. Choose m E-independent members v_i. For the saturated prefixes L_i=L intersect span_E(v_1,...,v_i), the coefficient ideal on v_i contains Z[i], so it has a generator alpha_i with |alpha_i|<=1. A lift alpha_i v_i+sum_(j<i)c_j v_j can be centered by subtracting Gaussian integer multiples of the ORIGINAL v_j, making each real and imaginary part of c_j at most1/2. These lifts form a true Gaussian basis, of length <=12n(1+(m-1)/sqrt(2))<=12nm. Gaussian normal forms, rational kernels and this centering have polynomial original-coordinate heights. This is the Gaussian version of the already reviewed saturated-prefix preprocessing; it does not repeatedly center in an enlarged new frame. Only this optional first stage is a Las Vegas quantum operation, with the primary fixed exponent on original beta. The rest below accepts either acquired Gaussian basis and charges its written height.

## 2. Whole-source coefficient lattice, identities and paid rank

For numerical h>=1 use the homogeneous bank

    f_j(y)=y^(h-j)(sigma y)^j, 0<=j<=h,
    Gamma_h={c in K^(h+1): F_c(y)=sum_j c_j f_j(y) belongs to R for every y in R}. (2)

This complete R-valued coefficient lattice depends on n,h and the chosen formal packing, but NOT on H. Apply the published ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION theorem to the ACTUAL source R and the two additive K-valued readings y,sigma y. The downward closure has exactly binom(h+2,2) columns. Acquire the ordinary integer value module, project to total degree h, take its actual R-span, and compute the R-valued coefficient dual by ordinary normal forms. Every column scaling is reversed exactly. Cost and all basis/section heights are polynomial in n, numerical h and original beta, with an absolute beta exponent; no physical monomial table of size binom(n+h,h) is required.

There are no nonzero K-coefficient identities in (2). Indeed F_c(y)=0 for all y would place every nonzero y in one of at most h solution spaces sigma y=lambda y; each such space is an E-line, and finitely many proper rational subspaces cannot cover R. Thus Gamma_h is a full projective R-lattice of rank h+1 and ordinary rank d=n(h+1). The acquisition theorem pays its COMPLETE arithmetic, including coefficient denominators and ordinary basis heights; replacing it by R^(h+1), independent embedding lattices, or a saturation is not justified.

For quasipolynomial numerical h the acquisition is general quasipolynomial in n, with fixed original-height exponent. A generic module-rank-h+1 filtration is not automatically cheap. An ordinary integral-lattice algorithm must instead use its actual dimension d and an explicitly integral Gram. Adding radial powers or restricting the actual source changes the arithmetic problem: ONE-quadratic acquisition and its actual specialization/image operation may be used separately, but are not included in Gamma_h or the bound below.

## 3. Exact original-sphere metric and common evaluation constant

Enumerate embeddings a=0,...,m-1 fixing i by sigma^a. Let F_(a,j)=sigma^a(zeta^j) and K_H=F H^-1 F*. For each a take its adjacent cyclic 2-by-2 principal block C_a on rows a,a+1. These blocks are positive, and are the conjugates of one Hermitian matrix C over R: H^-1 is Gaussian integral. Define the proper centered complex Gaussian U=(U_1,U_2) with covariance E[U U*]=C_a, and the ordinary coefficient Gram

    G_a[j,l]=E[ conjugate(U_1^(h-j) U_2^j) U_1^(h-l) U_2^l ].

This convention avoids transposing the coefficient Gram. Explicitly set A=h-l, B'=l, C'=h-j, D'=j. Then G_a[j,l] is the sum over integers r for which all four factorial arguments are nonnegative of

    A! B'! C'! D'! / [r!(A-r)!(C'-r)!(B'-C'+r)!]
       * (C_a11)^r (C_a12)^(A-r) (C_a21)^(C'-r) (C_a22)^(B'-C'+r).             (3)

Let (m)_h=m(m+1)...(m+h-1), and write c_a for the embedding-a coefficient vector. With q0(w)=Tr_(K/Q)(w conjugate(w))/n, the exact mean on the ORIGINAL q=B sphere is

    H_B(c)= E_(q=B) q0(F_c(Px))
           = B^h/(m)_h * (1/m) sum_a c_a* G_a c_a,
    q0(F_c(Px)) <= kappa_h H_B(c),       kappa_h=(m)_h/h!.                    (4)

This is the full field-output metric, not one embedding alone. Proper Gaussian radial conversion gives the displayed factor. The homogeneous binary reproducing kernel is (v* C_a^-1 v)^h/h!, and the projection of z*Hz<=B onto its two readings is exactly v* C_a^-1v<=B. The real coefficient space K^(h+1) tensor R has independent complex embedding blocks; the operator norm is the maximum block kernel ratio. Concentrating in one block and taking a boundary point proves that kappa_h is the EXACT common constant. This use of real blocks computes the analytic norm; it does not split Gamma_h arithmetically.

Formula (3) uses O(h) terms per entry. Exact K-arithmetic, conjugation, traces and transport to the acquired ordinary basis of Gamma_h give a positive rational Gram in polynomial(n,h,beta) work and bit height. Factorials, powers of B and all rational inverses have polynomial height in numerical h and written log B. The form is positive since no nonzero homogeneous polynomial vanishes on the projected open ellipsoid. Its bilinear content a_B is acquired on the ACTUAL ordinary lattice. Only H_B/a_B is asserted integral and primitive; one may not silently treat H_B as integral. Ordinary primary unit processing on rank d is separately paid, and a unit gives a useful strict field equation only if kappa_h a_B<1. No unit existence follows merely from acquisition.

## 4. Complete original-word reader and the h=1 control

For a written nonzero F(X,Y)=sum c_j X^(h-j)Y^j, factor P(T)=F(1,T) over K and retain all K-roots lambda, at most h. Every nonzero y with F(y,sigma y)=0 has sigma y=lambda y. The lambda=0 branch has only zero and is discarded. Any nonzero solution y_0 makes the full solution space y_0 E, of ordinary dimension two. Exact rational kernels and integer intersections acquire its actual sublattice in R; apply P^-1 and minimize the ORIGINAL positive quadratic on that rank-at-most-two lattice. Every failed root, nonzero condition, original cap and all tied minima are included. Numerical-degree field factorization and exact low-rank SVP have polynomial bit cost in n,h and written coefficient/input height. No guessed root, root-hit probability, native invariant metric, or supplied shortest vector is used. If equation formation captures an original minimum, the least verified word from this reader is an original minimum.

At h=1 every c in Gamma_1 defines a Gaussian-INTEGER matrix T_c on the coordinates Z[i]^m. Consequently

    H_B(c,d)= (B/m) Re tr(T_c H^-1 T_d*).

The trace form on the actual coefficient lattice is integral and positive, so a_B=(B/m)c_H with c_H a positive integer. As kappa_1=m, kappa_1 a_B=B c_H>=B. Thus at every integer B>=1 the strict primitive-unit gate already fails in degree one, for EVERY acquired Gaussian chart. This does not assume that the original sphere is cyclotomic-invariant.

## 5. An actual coefficient denominator envelope at every prime

For the rest assume h<5^(m-1). Set ell=2 ceil(log_2(h+1))-1, v=h(ell+3), pi=1-zeta, and w_q(h)=sum_(a>=1) floor(h/q^a). There is the explicit ideal envelope

    D_h=pi^v R * product_(P odd, NP<=h) P^(w_(NP)(h)),
    Gamma_h subset D_h^-1 R^(h+1),
    log N D_h <= h(ell+3)log 2
          + (h/2)log(max(2,h)) H_floor((h-1)/(2n)),                           (5)

where H_0=0 and H_s=sum_(j=1)^s 1/j. The proof is local, but does not suppose supplied local source points.

At pi choose h+1 distinct units x_epsilon=1+sum_(odd a<=ell) epsilon_a pi^a, epsilon_a in{0,1}. For two choices, their ratio r has r-1=pi^a u with a odd and u a unit. The identity sigma(pi)/pi-1=zeta(1+zeta)(1+zeta^2) has pi-valuation3, whereas sigma(u)-u has valuation at least4 for every integral unit u. Hence sigma(r)/r-1 has valuation a+3. The ratios sigma(x_epsilon)/x_epsilon therefore have pairwise differences of valuation at most ell+3. Homogeneity and whole-source integrality give integral values of P_c(T)=F_c(1,T) at those nodes. Lagrange interpolation bounds every coefficient pole by v. This construction does not require ell<n: the first differing pi-adic digit still determines the valuation.

At an odd prime ideal P moved by sigma, CRT and continuity make the two local values y_P,(sigma y)_P independent arbitrary integral variables. Fix the first to1. In the residue-size-q DVR choose the first h+1 q-adic digit nodes. Among the other h nodes at most floor(h/q^a) share a given node's residue modulo P^a. Lagrange denominators therefore have valuation at most w_q(h); their numerators are integral. At an odd prime fixed by sigma, its decomposition group is Gal(K/E), its residue degree is m and its rational prime is 5 modulo8. On residue units the ratio sigma y/y has (p^m-1)/(p-1)>=5^(m-1)>h values. A normalized nonzero coefficient reduction of degree at most h cannot vanish at all those ratios, excluding all coefficient poles there. Including such fixed primes in (5) only enlarges the envelope.

Every odd residue norm q is 1 modulo2n, and at most n prime ideals have any one norm q. Since w_q(h)<=h/(q-1), summing over q=1+2nj<=h proves (5). This bound is used analytically; if the ideal is explicitly constructed, trial division and finite-field factorization through numerical h are charged. It is not a polynomial-log(h) prime oracle. Whole-source Gamma_h itself was already acquired factor-free in Section 2.

## 6. Elementary symmetric-tensor floor and exact scope

Put L_h=lcm_(0<=j<=h) binom(h,j). Inside (K^2) tensor h, let t_j be one tensor word with j second factors and S_j its orthogonal symmetrization, the sum of its distinct tensor words divided by binom(h,j). For the positive Hermitian tensor metric conjugate(C) tensor h (the conjugate-first coefficient convention of Section 3), permutation symmetry gives

    <S_j,S_l>=<t_j,S_l>.

Thus L_h, not L_h^2, clears the entire quotient symmetric-power Gram over R. This quotient Gram Q_h is the proper Gaussian Gram divided by h!, with the coefficient-conjugation convention in Section 3. In particular kappa_h H_B(c)=B^h av(Q_h(c)), where av is normalized field trace of the totally positive real value Q_h(c).

For nonzero c in Gamma_h set A={a in R: a c belongs to R^(h+1)}. This integral ideal contains D_h. Integral tensor pairings give L_h Q_h(c) A conjugate(A) subset R. Taking ideal norms and then AM–GM over all embeddings yields

    kappa_h H_B(c) >= B^h/[L_h (N A)^(2/n)]
                         >= B^h/[L_h (N D_h)^(2/n)].                         (6)

The tensor space is used only in the proof; no 2^h-dimensional lattice is constructed or given to a quantum algorithm. There is no assertion of symmetric-power semistability. For completeness, v_p binom(h,j)<=floor(log_p h) by the factorial-floor formula, so L_h divides lcm(1,...,h). The elementary bound lcm(1,...,h)<=4^h follows by recursively bounding the primes/powers in (ceil(h/2),h] by the central binomial coefficient: its logarithm is at most h log2 for even h and (h-1)log2 for odd h, and induction gives 2h log2. Combining with (5), define

    epsilon_(n,h)=2(ell+3)log2/n
                   +log(max(2,h)) H_floor((h-1)/(2n))/n.
    kappa_h H_B(c) >= [B exp(-epsilon_(n,h))/4]^h  for every nonzero c.        (7)

Therefore B>=4 exp(epsilon_(n,h)) excludes every nonzero member with the SPECIFIED strict common certificate kappa_h H_B(c)<1, uniformly over the acquired Gaussian-unimodular chart H. For quasipolynomial numerical h, epsilon_(n,h)=o(1) and h<5^(m-1) eventually. In particular this concrete whole-source packed homogeneous binary bank does not supply that certificate at B comparable to n. This is an actual coefficient-lattice comparison, not a substituted natural sublattice, a scalar trace-zero equation, or an assumption that the chart is K-linear.

The SAME bound holds for the first normalized determinant slope, not just individual members. For any projective R-submodule S of Gamma_h, D_h S is contained in the raw coefficient module. The ordinary trace Gram of L_h Q_h on D_h S is positive integral, so its determinant is at least1. If S has R-rank r, its ordinary rank is nr and [S:D_h S]=(N D_h)^r. Dividing determinants by this exact squared index proves

    kappa_h detGram_(H_B)(S)^(1/(nr)) >= B^h/[L_h (N D_h)^(2/n)].

Multiplication of the FIELD output by zeta preserves Gamma_h and H_B. Hence the canonical first determinant-minimizing term is R-stable, and its squared normalized covolume satisfies the same inequality. This excludes the stated first-slope strict gate when the right side is at least1. It uses integral determinants on actual submodules, not a claim of monotonicity of gcd content or a general symmetric-power slope theorem.

The conclusion concerns the whole-source homogeneous bank (2), its full ORIGINAL sphere and the common constant (4). It does not cover actual radial-specialization images, exact reading/cap sources, a different restricted reference, a coefficient-specific sharper supremum, an enlarged many-reading bank, or arbitrary coherent processing. The reader and arithmetic acquisition remain useful exact interfaces, but no higher-degree passing example or new high-minimum family is proved here.

## 7. Two separate exact checks: whole determinant and original-mark closure

The results auditor supplied a useful independent WHOLE determinant comparison. The Fourier matrix satisfies F F*=m I, so det K_H=m^m. As m is even, the even and odd edges of the cyclic adjacent-pair graph each form a perfect matching. Block Hadamard--Fischer applied to each matching gives product_a det C_a>=m^(2m). The complex degree-h moment determinant satisfies det G_h(C)=det G_h(I) det(C)^(h(h+1)/2), by the determinant of the symmetric-power linear substitution. For H=I, every C_a=mI. The ordinary real Gram determinant ratio, on the SAME actual Gamma_h, is therefore

    detGram H_B(H) / detGram H_B(I)
          = product_a [det C_a/m^2]^(h(h+1)) >=1.

The arithmetic basis covolume cancels because Gamma_h is unchanged. This comparison alone concerns the whole determinant, and does not imply a first-slope comparison; Section 6 supplies the separate actual-submodule argument.

If the original full cyclotomic mark J is supplied, one can also close the physical binary space U under F(x)->F(Jx). The resulting space V has K-dimension at most n(h+1). Its actual source arithmetic is acquired by the same translation theorem: use the union of the n separate two-reading downward closures, at most n binom(h+2,2) columns, with identities and actual representatives retained. Cross moments involve at most four complex linear forms per output, so their fixed-variable Wick calculation is polynomial in numerical h and original height. This is a separately acquired ENLARGED bank, not Gamma_h.

Homogeneity gives T^n=(-1)^h on this space, so its n possible K-weights have w congruent to h modulo2, idempotents e_w=(1/n)sum_(t=0)^(n-1) zeta^(-wt)T^t, and dimensions at most h+1. For the acquired coefficient lattice Gamma_V, one has n e_w Gamma_V subset Gamma_V intersect V_w. The projected lattice e_w Gamma_V need not be integral. A separately priced low-ring-rank selector must use the ACTUAL intersections Gamma_V intersect V_w and the transported metric; it cannot discard or freely enumerate the idempotent glue. Each weight equation can be a many-tap sum and need not retain the binary ratio reader.

A safe recovery operation is to collect spaces E_w of VERIFIED equations vanishing on the same original reference, form E=direct-sum E_w, and test E intersect U by exact K-linear algebra. A nonzero member recovers the binary reader of Section 4, with all written coefficient and denominator heights charged. For example sum_w codim_(V_w)(E_w)<=h is a sufficient dimension test since dim U=h+1. Neither that inequality nor a passing weight is asserted. Actual rank, numerical degree, enlarged acquisition and every failed block remain paid. Section 6 is not silently applied to this enlarged arithmetic.

## 8. Prior credit and exact source pins

The directly used acquisition theorem is [ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION](ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION.md), SHA256 1a5e2c5077ecf398fe552067ff15f17c2377adc7e68ec3b6b49ecee2112d3811, freshly read in full. Optional radial acquisition is [FACTOR_FREE_ONE_QUADRATIC_VALUE_MODULE_ACQUISITION](FACTOR_FREE_ONE_QUADRATIC_VALUE_MODULE_ACQUISITION.md), 03ce0a26658cafa36b9b9c129a32ec9cdac0838978b86567f60c18ff4b17f303, also freshly read in full; it is not silently imported into (2). The binary root/original-section composition was already recorded in the complete [AFFINE_READING_SLICES_AND_PERTURBED_SEMILINEAR_BINARY_BANKS](AFFINE_READING_SLICES_AND_PERTURBED_SEMILINEAR_BINARY_BANKS.md), reviewed private precursor SHA256 d804fb9599a123b1bf382330a096f78bb21cf4b9ea37ce7d55871644079e962a, freshly reread in full.

The optional preprocessing uses [primary Theorem 1.4(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), reviewed text snapshot bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729, with its actual length and fixed-original-height contract freshly checked. The ordinary prefix construction is credited to [ordinary unimodular preprocessing](ORDINARY_UNIMODULAR_PREPROCESSING_AND_EXACT_LARGE_SHELL_MODULES.md), reviewed private precursor SHA256 004398c569927bf127bb65ba0f44c1f48ef8e98190342bcc8f87f251a9364192. [DENSE_CHARACTER_BANKS_AND_CLASS_INDEPENDENT_SPHERICAL_CONTENT](DENSE_CHARACTER_BANKS_AND_CLASS_INDEPENDENT_SPHERICAL_CONTENT.md), publication SHA256 42f7b8c3f8fe7e18b775d472e6de865a00723a5de441ef5e8e510dd5a942ec9e, supplies a contextual standard-sphere/local-chart comparison; its native invariant metric is not substituted for arbitrary H here. Sections 5–6 give their own elementary local and symmetric-tensor proofs, rather than importing a general tensor-slope theorem. This note claims the exact packed-chart composition and its stated concrete gate bound, not priority for polynomial value acquisition, Gaussian moments, interpolation or semilinear readout.

Reviewed private precursor: SHA256 `1bcf7298070ce631fe5917d9d1e238224758bf9f59f167fbdaea547199ebb112`. This repository copy changes only publication metadata and citations. Historical private hashes identify the reviewed precursors; the linked published versions retain their recorded proof scope.
