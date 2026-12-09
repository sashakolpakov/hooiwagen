# Classical capped inversion of rectangular group-ring character systems

Analytical companion, 9 December 2026. Root proposed the fixed-rank extension of the dyadic regular-character reader; the Socratic peer supplies this complete proof and source/interface audit. All four FULL private saved-copy analytical reviews PASS. All four FULL final repository-copy and exact README reviews PASS. No mathematical program, numerical experiment or formal verification is claimed.

## 1. Exact input, multiplicative domain, and output

Let K=Q(zeta_(2n)), n>=2 dyadic, R=Z[zeta], Gamma=Gal(K/Q), and pi=1-zeta. Supply a full ordinary rational lattice L in K^r by a rational basis, a positive rational Gram G in the concatenated power basis, and a rational cap B>=0. No R-stability or invariance of G is assumed. Supply a matrix A=(A_ji) in Mat_(s by r)(Z[Gamma]), with all signed coefficients written in binary, and nonzero targets b_1,...,b_s in K. For T=sum_gamma t_gamma gamma, put chi_T(x)=product_gamma gamma(x)^(t_gamma). The domain is explicitly (K^times)^r: EVERY coordinate x_i must be nonzero. The equations are

    product_(i=1)^r chi_(A_ji)(x_i)=b_j,  1<=j<=s.       (1)

Assume the rational regular matrix of A has column rank nr. This is an input-computed rank test. A failed test leaves that system unresolved by this theorem. A zero b_j gives no solution on the declared multiplicative domain. The zero cap is empty on this domain because the cap is origin-centered and G is positive.

There is a deterministic CLASSICAL algorithm returning ALL x in L with x_i!=0 for every i, x^T G x<=B, and (1). Its bit cost is

    (2n)^r poly(n,r,s,beta+1),                           (2)

with an absolute polynomial exponent on the total written binary input height beta, including A, targets, lattice, Gram and cap. The list has at most (2n)^r elements. The operative binary-verification input for (2) is explicitly identified in Section 6; using ordinary expanded forward checks instead gives the weaker bound polynomial also in S=1+sum_(j,i,gamma)|a_(ji,gamma)|. Neither version factors rational integers or ideals, calls a prescribed-generator algorithm, or uses a quantum routine. Fixed r gives polynomial time; r=O(log n) gives strict exp(O(log^2 n)) times a fixed polynomial in the remaining input size. This is a reader for supplied equations, with no claim that a useful full-column-rank system is automatically acquired.

## 2. An integral left inverse and a unique valuation vector

Full regular column rank implies that there is C_0 in Mat_(r by s)(Q[Gamma]) with C_0 A=I_r. Indeed take an ordinary rational left inverse W and average rho_dom(gamma)^(-1) W rho_cod(gamma) over Gamma. Equivariance of A preserves the left-inverse identity, while the average commutes with Gamma. Endomorphisms between sums of regular modules are group-ring matrices; Gamma is abelian, so no opposite-ring convention changes their multiplication. Alternatively acquire C_0 directly by rational linear equations in its convolution coefficients. Clearing its denominators gives

    C A=m I_r,  C in Mat_(r by s)(Z[Gamma]),  m>=1.       (3)

Rational elimination and determinant bounds price the dimensions and binary heights of C,m by a fixed polynomial in n,r,s and the binary height of A. Neither their numerical coefficients nor m are enumerated. Only v_2(m) enters the local precision. The augmentation matrix a=(aug A_ji) has column rank r: a vector in its kernel, multiplied coordinatewise by sum Gamma, would be a nonzero vector in the regular kernel. This also follows by applying augmentation to (3).

Acquire integers d_i,H_i>=1 such that the i-th coordinate of d_i L lies in R and every capped x has all coefficients of y_i=d_i x_i bounded by H_i. In the displayed source coordinates it suffices to take H_i^2>=d_i^2 B max_j (G^(-1))_((i,j),(i,j)), rounding upward by integer square comparisons. Common denominators of the supplied basis give the d_i. These quantities have polynomial binary height; there is no numerical cap or coefficient scan.

Normalize v_pi(pi)=1, so v_pi(2)=n. A genuine y_i is a nonzero algebraic integer and its multiplication matrix has entries bounded by H_i. Hence |Norm(y_i)|<=(sqrt(n)H_i)^n, and 0<=t_i=v_pi(y_i)<=T_i, where T_i=n ceil(log_2(nH_i)) is a valid integer bound. Write d_vi=n v_2(d_i) and v_j=v_pi(b_j). All these known-prime valuations are computed by exact pi-divisibility after clearing rational denominators, without factoring a norm. Since every gamma fixes this prime, (1) requires

    a (t-d_v)=v.                                       (4)

The full-column-rank matrix a gives at most one rational t. Solve the overdetermined system and reject inconsistency, nonintegral coordinates, or any t_i outside [0,T_i]. This costs polynomial binary time even on false inputs. Thus there is no valuation-vector search.

## 3. Normalize the simultaneous local unit equations

Put epsilon_gamma=gamma(pi)/pi, d_i0=d_i/pi^(d_vi), and b_j0=b_j/pi^(v_j). These are units at the unique dyadic prime. Write y_i=pi^(t_i) u_i. The exact unit equations obtained from (1) and (4) are

    product_i chi_(A_ji)(u_i)=B_j,
    B_j=b_j0 product_i d_i0^(a_ji)
               product_(i,gamma) epsilon_gamma^(-t_i a_(ji,gamma)).   (5)

The signs in (5) follow from x_i=pi^(t_i)u_i/d_i; the epsilon factors account for the Galois action on pi and cannot be dropped. The exponents are kept in binary. Each individual unit part has polynomial-height rational power-basis coordinates and odd denominators: the completion is R tensor Z_2, so local integrality means exactly 2-integral power-basis coefficients. Their residues and signed powers are therefore computable by ordinary inverses and binary powers in the explicit quotient ring. The potentially enormous field elements B_j are never expanded.

Choose an integer l>=2 with 2^l>2 max_i H_i and l=O(log(2+max_i H_i)). Set M=n l>n and N=M+n v_2(m). These are polynomial-size precisions, with pi^M R=2^l R as ideals. Let U_k=1+pi^k R_pi. The residue field is F_2, so all local units lie in U_1. The regular-reader construction gives an explicit exact presentation of U_1/U_N using g_k=1+pi^k, 1<=k<N: greedy removal of the residue in U_k/U_(k+1) gives unique binary digits; expressing g_k^2 in later generators gives a triangular relation matrix with diagonal 2. Its determinant 2^(N-1) equals the actual group order, proving exactness. This is a polynomial finite-ring operation, not a unit enumeration or an assumed discrete-log oracle.

Decompose gamma(g_k) in these generators to acquire every Galois action. The coefficient matrix A then defines an explicitly presented homomorphism

    (U_1/U_N)^r --> (U_1/U_N)^s.

Decompose the residues B_j and solve the simultaneous integer congruence by HNF/SNF. The ordinary dimensions are r(N-1) and s(N-1), with polynomial-bit entries; all construction, kernel and solution operations have fixed-polynomial binary cost. A failed congruence certifies no capped solution. Otherwise retain ONE particular solution u_0=(u_01,...,u_0r) modulo pi^N. Do not enumerate its finite-precision kernel.

## 4. Kernel precision leaves only independent root phases

If u is any genuine normalized solution, choose local-unit lifts of u_0 and put v_i=u_i/u_0i. Then each component of chi_A(v) lies in U_N. Integral group-ring combinations preserve U_N, so (3) implies v_i^m in U_N for every i. The dyadic logarithm is a homomorphism on U_1, and it is inverse to the exponential on U_j for j>n. Consequently log(v_i) lies in pi^(N-n v_2(m))R_pi=pi^M R_pi. Its exponential is in U_M, and the quotient is in the logarithmic kernel mu_(2n). Therefore

    u_i mod pi^M is among u_0i zeta^(h_i), 0<=h_i<2n,
    simultaneously for all i.                           (6)

These local identities are exactly those established in the regular-reader proof. Briefly, the convergent logarithm and deep inverse series need no numerical evaluation here. Repeated squaring sends U_1 into U_(n+1), so an element in the logarithmic kernel has 2-power order. A primitive root of order 2^j has local degree 2^(j-1); the degree-n local field therefore contains no roots beyond mu_(2n), and all of those are present. We do not assert that log(U_1) is integral; integrality at depth M follows from the displayed divisibility by m.

Thus at most (2n)^r explicit phase tuples cover every possible original solution. Some phases can fail even the original modular equations; they are simply retained as a bounded candidate pool for exact filtering. Full regular rank also gives the global list bound directly: the coordinatewise quotient v of two exact solutions satisfies chi_A(v)=1, hence v_i^m=1 by (3), and every such field root lies in mu_(2n).

## 5. Original reconstruction, exact binary checks, and all costs

For each phase tuple form pi^(t_i)u_0i zeta^(h_i) modulo 2^l R. Center each power-basis coefficient; reject a coordinate outside [-H_i,H_i]. Set x_i=y_i/d_i for the centered integral y_i, and reject if any x_i=0. Check membership in the ACTUAL supplied L and the original rational cap. Every genuine coordinate is recovered uniquely: its unit agrees modulo pi^M, t_i>=0 preserves that precision, and 2^l>2H_i separates the bounded integer coefficients.

For every remaining candidate, test row j of (1) with the binary power-product verifier, using the explicit nonzero factors gamma(x_i), exponents a_(ji,gamma), and factor b_j with exponent -1. This test is deterministic polynomial in their total binary input, including every false candidate. Its factor-free ideal balance first proves that the compact product is a global unit; fixed-accuracy conjugate-log bounds reduce an accepted unit to a root of unity; unit-part reduction modulo 4R then decides equality to one exactly. No expanded character value, numerical exponent loop or integer factorization is needed. Keep and deduplicate precisely the candidates passing all rows and source tests.

All returned vectors satisfy the original equations and cap, and every original capped solution survives. Rational elimination, finite quotient arithmetic, unit presentations and exact source/Gram tests have dimensions and bit lengths bounded by a fixed polynomial in n,r,s,beta+1. Multiplication by t_i, v_2(m), and the acquired precisions only multiplies such polynomial bounds. The sole explicit nonpolynomial count is the (2n)^r phase pool, proving (2), including empty systems and inconsistent targets. In particular no lattice solver is invoked on a quasipolynomial-dimensional tensor space.

The argument also applies to a written rational affine lattice and a shifted rational ellipsoid after deriving bounds for its actual coordinate values and applying its exact final membership/energy tests. A radius-zero ellipsoid is handled by testing its sole center directly. These extensions do not include points with zero coordinates in (1). Processing zero-coordinate supports of an original polynomial system requires separately justified equations on each support and separately charged branches; negative characters cannot be evaluated at zero.

## 6. Operative dependencies and precise scope

The published [CLASSICAL_DYADIC_INVERSION_OF_REGULAR_GALOIS_CHARACTERS.md](CLASSICAL_DYADIC_INVERSION_OF_REGULAR_GALOIS_CHARACTERS.md), SHA256 c2e2fbdf9896c669fe6ba0de2a9fb18b1e623d79ab8cfb5c28e51b34b7a34bbe, supplies the exact finite-unit presentation, logarithmic precision lemma and original-cap centering, all reproduced above in their simultaneous form. Its full saved text was reread. Its local logarithm source is [Keith Conrad, Infinite series in p-adic fields](https://kconrad.math.uconn.edu/blurbs/gradnumthy/infseriespadic.pdf), Section 8, Theorems 8.5, 8.7 and 8.13, directly checked during the preceding audit.

The fixed-binary-height forward-check contract is the separately reviewed [CLASSICAL_BINARY_POWER_PRODUCT_VERIFICATION](CLASSICAL_BINARY_POWER_PRODUCT_VERIFICATION.md), whose analytical precursor SHA256 8d3947d43bbaeb5d83ffa8f3650b68a985629ec0479a10a561fde3c33cebdfe0 was read in full. It credits the tracked factor-free ideal-coordinate predecessor and reproduces the log/mod-4 tests. This companion is operative for the stronger bound (2); the numerical-S variant already follows from the published regular reader without that upgrade.

The external [BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md), immutable b38bf819e05c667348b3c0bf98699c979a5eb679, SHA256 2f3aeddf32d88309397012e830d38a27fca463eac0fa418a22cd95d9df1d9eda, already states the full-column-rank matrix-character and projective-ratio interface in its section “Projective lines from several relations.” That section was freshly read, with the earlier full-text review retained. Its recovery uses ideal factorization and prescribed generators. The present proof replaces that completion, for supplied absolute coordinate/cap bounds, by one dyadic simultaneous unit solve and a bounded phase list. No new claim is made about the existence of matrix relations or the general projective interface.

A projective application without known common denominators of the ratios needs its own bounded rational reconstruction step; it is not silently identified with the known-denominator original-coordinate theorem here. Rank-deficient systems, zero-coordinate strata, and acquisition of first-word equations remain separate. The result removes a quantum dependency for a concrete supplied full-column-rank character system; it does not solve unrestricted exact SVP. Review record: all four FULL private analytical reviews through (6), Sections1--6 PASS. All four FULL final repository-copy and exact README reviews PASS. No mathematical execution or formal verification is claimed.
