# A continuous full-ball ceiling for norm-padded unit tags

Analytical note, 9 December 2026. Root requested this standalone composition; the Socratic peer is its author. The local unit-grid repair is due to the results auditor and was independently challenged by the Socratic peer. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical program, experiment or formal proof verification is claimed.

## 1. Original source and exact bound

Let K=Q(zeta_(2n)), n>=2 dyadic, R=Z[zeta], Gamma=Gal(K/Q), and let bar denote complex conjugation. Give ANY nonzero fractional ideal I, any totally positive alpha in K^+, and the original invariant metric q(x)=Tr(alpha x bar(x))/n. Put g=(N I)^(2/n) GM(alpha), with the geometric mean counting all n embeddings. No unitary-ideal, integral-metric or principal-generator premise is needed. Let C be a unit of Z[Gamma] of augmentation1, V=C^(-1), N_Gamma=sum Gamma, and A=C+M N_Gamma>=0 for an integer M>=0. Write D=1+Mn and Y=chi_A(x).

Choose s distinct taps S={gamma_1,...,gamma_s} with S disjoint from bar(S); hence 1<=s<=n/2. Consecutive taps in Gal(K/Q(i)) qualify. Consider an honest finite K-space of polynomials F(Y_1,...,Y_s), with distinct nonnegative exponent vectors combined and Y_i=gamma_i(Y). Let M_coef be a nonzero projective R-lattice in this space, every member of which evaluates into R on EVERY original x in I. Give it any positive compatible K-Hermitian coefficient metric. Let U be its first semistable term and lambda its SQUARED normalized determinant scale. Let h>=1 be the maximum total degree among the monomials active on U. For each tap put d_i=max a_i over the active support and L=sum d_i; thus h<=L<=s h. No bound on the number of active monomials is assumed.

Put T=S union bar(S), X=4h+1, H=floor(log_2 X), and define

    Omega={u in Gamma: u^j in T T^(-1) for some 1<=j<=H},
    J=|Omega|<=min(n,(2s)^2 H(H+1)),
    W=sum_(odd rational primes p<=X, p mod2n in Omega)
           log(p)/(p-1),
    A_loc=2 log2+log(2s)+2W.                               (1)

The kernel of the j-th power map on the dyadic Galois group has at most2j elements, which gives the displayed bound on J. W is an exact finite sum; it is not an unpriced prime-distribution hypothesis. At embedding eta let K_(eta,U)(x) be the squared operator norm of evaluation on U_eta, and put E_B(U)=max_(q(x)<=B) GM_eta K_(eta,U)(x), where the maximum is over the ENTIRE real source K tensor_Q R. Then

    lambda E_B(U)>=(B/g)^(Dh) exp(-2L A_loc),
    lambda E_B(U)<1  implies
       log(B/g)<(2L/(Dh)) A_loc <=(2s/D) A_loc.            (2)

This is a necessary condition on the declared continuous certificate, even if its exact evaluation maximum is available. It is not a runtime lower bound or a statement about estimates restricted to affordable integral words. If only constants are active, a nonzero integral constant has field norm at least1 and the strict certificate is impossible directly.

## 2. The local coefficient ideal: phase pullback and unit interpolation

The exact local input is [Joint unit-source modules and denominators](NORM_PADDED_JOINT_UNIT_MODULES_AND_DENOMINATORS.md), through(5), Sections1--5. Its exact whole-unit image, distinctions from nonunit/capped sources, explicit unit-grid proof and inherited exceptional-prime criterion were fully read. Here we retain the exact prime sum, rather than its big-O simplification.

For a monomial a put J_a=product_i gamma_i(chi_A(I))^(a_i). At a rational prime p choose ANY semilocal generator c of I_p. For every semilocal unit v set x=c chi_V(v/bar(v)). The ratio has absolute norm1, and therefore chi_A(x)=chi_A(c) v/bar(v). Density and continuity extend whole-I integrality to these local tests. The normalized coefficient is F_a product_i gamma_i(chi_A(c))^(a_i), with precisely the local generator of J_a; c need not have norm1.

Multiply the pulled-back expression by product_i bar(gamma_i(v))^(d_i), a unit on this source. The resulting polynomial G in v has distinct monomials

    product_i gamma_i(v)^(a_i) bar(gamma_i(v))^(d_i-a_i),
    each of total degree L.                               (3)

Distinctness uses conjugate-disjointness. A difference of two exponent vectors in (3) has coefficient 1-norm at most4h and support in T. The inherited multiplicative unit-separation argument gives coefficient integrality with zero loss unless two residue characters collide. Its circular-gap criterion says a collision at odd p requires p^j<=4h+1 and p^j mod2n in T T^(-1) for some j>=1. Thus every possible exceptional odd prime is included in W. This statement applies simultaneously to arbitrary support size: at a nonexceptional prime, each competitor is removed by its own commuting unit-translation operator with a unit coefficient difference.

At an exceptional odd p, R_p is a product of unramified DVRs. In a Z_p basis lifting a residue-field basis of each factor, require its first coordinate to be a unit and allow all remaining coordinates freely in Z_p. This Cartesian set consists of semilocal units. The increasing positive integers prime to p give normalized Newton polynomials on Z_p^times with denominator valuation

    w_p(j)=sum_(a>=0) floor(j/((p-1)p^a))
           <=j p/(p-1)^2<=2j/(p-1).                      (4)

Their residue classes modulo each p^a are balanced, proving both this valuation and integer-valuedness of the normalized Newton polynomials. Ordinary coordinates use the usual binomial Newton basis. Triangular multivariate interpolation has integral Newton coefficients, and sum_i w_p(j_i)<=w_p(L) for total degree at most L. Consequently p^w_p(L) clears all ordinary coefficients of G. The complete unramified embedding matrix has unit determinant and integral inverse, so it also clears each Galois-monomial coefficient. This is the unit-grid repair: the older whole-ring finite-difference theorem cannot simply be applied to units without it.

At2, the grid v=1+2 sum_(j<2s)t_j zeta^j consists entirely of units. Ordinary degree-L finite differences, inverse affine substitution and the 2s-row cyclotomic Vandermonde give normalized log denominator at most L(2 log2+log(2s)). The factorial contributes v_2(L!)<=L, the affine scale contributes L in normalized v_2, and the Vandermonde contributes at most L log(2s). Combining all primes therefore gives integral ideals Delta_a such that

    F_a J_a Delta_a subset R,
    ell_a=(log N Delta_a)/n <= L A_loc.                    (5)

Here Delta_a is uniform for the whole active coefficient space. All fractional source valuations remain in J_a. The local interpolation is an analytical envelope, not a proposed enumeration of its potentially large Cartesian grid. Numerical D, written coefficient size and original-height costs in any separate acquisition algorithm retain their own contracts.

## 3. Semistable quotient and the original flat torus

Choose a vertex a of the convex hull of the maximum-degree active exponent vectors, so |a|=h. It is also a vertex of the convex hull of the entire active support, since total degree exposes that face. Let B_a be the nonzero fractional ideal obtained by applying this coefficient functional to U, and let kappa_eta be its squared operator norm. Equation(5) gives B_a subset J_a^(-1) Delta_a^(-1), while N J_a=(N I)^(Dh). The exact rank-one quotient metric is |y|^2/kappa_eta. Semistability puts its squared determinant scale at most lambda. For rank greater than one this follows from the saturated kernel having scale at least lambda and the covolume product formula; rank one is immediate. Therefore

    lambda GM_eta kappa_eta
       >=(N B_a)^(2/n)
       >=(N I)^(-2Dh/n) exp(-2ell_a).                    (6)

Now use the genuine continuous flat torus |sigma(x)|^2=B/sigma(alpha), with one independent circle phase per conjugate pair. Every point lies on q=B. The integer group-ring unit C acts bijectively on the relative phase torus u bar(u)=1, because V is its inverse and both commute with conjugation. Norm padding has no phase on that torus. Thus, at any fixed embedding eta, the phases of the s selected Y-taps are independent uniform circles, and their squared amplitudes are B^D/eta(gamma_i(chi_A(alpha))). This uses all embeddings for the physical point, not independently chosen incompatible source points.

At each eta choose a unit coefficient vector in U_eta attaining the coefficient-functional norm sqrt(kappa_eta). An integer linear functional strictly exposing a exists. Apply endpoint Jensen to that polynomial after multiplying its phase variables by a common circle variable raised to the exposing weights. The average log squared absolute value is at least the log squared modulus of the a coefficient with its amplitudes. Nonzero polynomial logarithms are integrable. Evaluation norm dominates that test-vector value; averaging over the common physical torus and then over embeddings yields

    E_B(U)>=GM_eta kappa_eta
               (B/GM(alpha))^(Dh).                      (7)

Each conjugated alpha factor has the same geometric mean, and augmentation A=D accounts for the exponent Dh. Different embeddings may use different maximizing coefficient vectors and exposing weights: their logarithmic inequalities are separately integrated against the same Haar law before summing. There is no 4^Dh loss, since C permutes the flat phase torus and the chosen taps contain no conjugate pair. Equations(5)--(7) prove(2).

## 4. Asymptotics, individual polynomials, and strict scope

An elementary bound suffices for W. There are at most J possible primes in the first conductor interval [1,2n]. Since log t/(t-1) decreases for t>=3, their total weight is O(log^2(J+2)), by comparison with the first J positive integers. In each later interval (2nb,2n(b+1)] there are at most J candidates, of weight at most log X/(2nb). Summing b through X/(2n) gives

    W=O(log^2(J+2)+J log^2(eX)/n).                        (8)

The constant is absolute and no prime-density result is required. If s and log(2+h) are bounded by fixed powers of log n, then J and the numerator in(2) are polylogarithmic. If M>=1, D>=n+1, so the necessary radius bound is B/g<=exp(o(1))=1+o(1). This covers arbitrary support size at quasipolynomial numerical h. Every nonmonomial augmentation-one group-ring unit has a negative coefficient, hence any nonnegative norm padding of it has M>=1. A monomial unit with M=0 is outside this asymptotic deduction, although the exact inequality(2) still applies.

For a single nonzero whole-I integral-valued F, the same conclusion holds for the strict test sup_(q(x)<=B) GM_eta |eta F(x)|<1. Use its exposed highest-degree coefficient directly in(5); its nonzero integral ideal norm gives the analogue of(6), and Jensen gives(7) for that fixed polynomial. Squaring the strict test gives exactly the exponent and denominator comparison in(2). Thus the obstruction does not depend on selecting a particular coefficient metric or using an a priori reduction guarantee.

The premises are essential. The proof tests integrality on the whole original ideal and maximizes over the full continuous original ball. It does not control a coefficient lattice integral only on capped words, an original arithmetic shell, an acquired proper cut, an adaptive disjunction, or a quotient by already certified equations. Conjugate-paired taps or additional radial variables require their actual phase identities and a new argument. No conclusion is drawn about general tensor selection, unrestricted SVP, or the existence of useful relations acquired from a discrete input-derived covering family.

## 5. Provenance and review boundary

The [local companion and its explicit source citations](NORM_PADDED_JOINT_UNIT_MODULES_AND_DENOMINATORS.md) pin the complete character-value theorem, the external local-denominator proof and the physical-tap exceptional-prime argument. The two external denominator sources match immutable commit b38bf819e05c667348b3c0bf98699c979a5eb679: [SPARSE_GALOIS_MONOMIAL_LOCAL_DENOMINATORS.md](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/SPARSE_GALOIS_MONOMIAL_LOCAL_DENOMINATORS.md) SHA256 ec72d3e0a00912eca188210653724db3a6329781dfbc6551433113bfaed759b7 and [PHYSICAL_TAPS_AND_CONTINUOUS_COEFFICIENT_METRICS.md](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/PHYSICAL_TAPS_AND_CONTINUOUS_COEFFICIENT_METRICS.md) SHA256 cd8166198148c9bc69b663f95b24678b9364e05e0a5cbe91819f5a60b14801d9. All operative coefficient arguments needed for this composition are described above; their source-scope distinction is retained.

The coefficient-quotient method and compatible phase/Jensen averaging are inherited from the fully read tracked [WITT_ARBITRARY_METRIC_MAHLER_CEILING.md](WITT_ARBITRARY_METRIC_MAHLER_CEILING.md), SHA256 f3b4d35188a3cd3758919a1a68e0eb7d40f804d22edac11816fe34cd2876c82c. The present composition uses the repaired unit-grid bound after an invertible dense phase substitution, retaining the padded physical exponent Dh. It claims neither a new general Mahler inequality nor a new minimum-coverage theorem.

All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS.
