# Direct factorization prices complete odd-moment readout by tap count

Source audit, 2026-12-09. All four full working-copy and final repository-copy reviews (author/results auditor, root, proof auditor and Socratic peer) PASS. Mathematics and citations are frozen. This improves the acquisition cost in the published odd-moment hypersurface decoder; it does not acquire a certified equation or improve its energy radius. No mathematical program or experiment was run.

## 1. Exact inherited contract and improved bound

Use the hypotheses of [the published odd-moment hypersurface decoder](ODD_MOMENT_HYPERSURFACE_READOUT.md), Sections 1--4 and 6. Explicitly, n>=2 is dyadic, K=Q(zeta_(2n)), R=O_K, I is a nonzero fractional R-ideal, and q(x)=av_K(alpha x bar(x)) is the supplied positive invariant rational metric. The ideal need not have an acquired principal generator. The written rational cap is B>=0.

Supply distinct positive odd taps 1<=a_1<...<a_l<2n and a NONZERO polynomial P in K[X_1,...,X_l], of weighted degree at most D for wt(X_j)=a_j. Delete unused variables. For l>=2 put d=l-1 and h=2^ceil(log_2 d), and assume

    D<2n/h,
    P((sigma_(a_j)x)_j)=0 for EVERY x in I with q(x)<=dB.       (1)

The certification is on the entire inflated original ball, not merely a specified residue class. The complete nonzero original B-ball can be listed in

    (n+D+2)^{O(l)} beta^{O(1)},                              (2)

where beta includes the ORIGINAL written ideal, metric, cap, taps and polynomial coefficients. The constants in the exponent of beta are absolute. Factorization and rational linear algebra are deterministic. The inherited arithmetic reconstruction has zero-error expected quantum cost, or its previously stated bounded-failure truncation. Every false factor/arithmetic trial is included in (2).

For l=1 require certification through B and D<2n. A nonzero B-word would supply 2n distinct phase roots of a nonzero polynomial of ordinary degree <2n, which is impossible. B=0 and nonzero constant P are immediate. Thus the inflated-cap convention remains max(1,l-1)B. Zero is handled separately; desired original congruences are imposed by exact final filtering of the full list.

For l=polylog(n) and D<2n/h, (2) is quasipolynomial in n times a fixed polynomial in the original bit length. The FULL monomial dictionary may now have quasipolynomial size; it need not have polylogarithmic size. Full dense expansions are charged, not merely a polynomial circuit description.

## 2. Acquire the absolutely irreducible atom relation

Let Phi_d(Z)=(sum_(i=1)^d Z_i^(a_j))_(j=1)^l. Its Jacobian has rank d over Q and over an algebraic closure, by nonzero generalized Vandermonde minors. Its substitution kernel is a graded prime ideal of height one: weighted degree in X becomes ordinary degree in Z.

For v=1,...,D, expand all monomials of weight v under Phi_d and compute the rational kernel of the resulting integer matrix. Across all weights, the X dictionary has at most (D+1)^l entries and the Z dictionary at most (D+1)^d entries. Each column's coefficient sum is at most d^D; its entries have O(D log(d+1)) bits. Expansion and rational kernel calculations cost (D+2)^{O(l)} bit operations, with polynomial structural coefficient heights.

If all these kernels are zero, (1) excludes nonzero B-words: finite multiplier-grid transfer would turn any such word into an invertible diagonal scaling of a nonzero relation through weight D. Otherwise let w be the first nonzero kernel weight and choose its rational generator Q. This generator is absolutely irreducible. A factorization over an algebraic closure would have positive-weight homogeneous factors; primeness would put a smaller-weight factor in the kernel. A nonzero kernel of an integer matrix over an extension field implies a nonzero rational kernel, contradicting minimality. The first kernel is consequently one-dimensional. This is the published proof, with expansion costs explicit here.

Fix mu in S=supp(Q) with q_mu!=0. Every nonzero B-word x supplies the absolutely irreducible factor

    F_x(X)=(s^mu/q_mu) Q(X_1/s_1,...,X_l/s_l),
    s_j=sigma_(a_j)(x),                                  (3)

of P OVER K. It is homogeneous of weight w, has exact support S and coefficient one at mu. Invertible diagonal scaling preserves absolute irreducibility. Hence F_x occurs among the irreducible factors of P over the ORIGINAL field K; no factor field extension or reducible-divisor enumeration is needed.

## 3. Deterministic monic preparation

Let delta be the ordinary total degree of P, so delta<=D. Constants and delta=1 are direct cases. For delta>=2 let H_top be its nonzero degree-delta homogeneous part.

Greedily choose independent columns v_1,...,v_l in {0,...,delta+1}^l with H_top(v_j)!=0. At a later step choose a nonzero rational linear form L_j annihilating the previous column span. H_top L_j is nonzero of total degree delta+1, so it cannot vanish on a Cartesian grid of delta+2 distinct values per coordinate. A grid scan therefore gives H_top(v_j)L_j(v_j)!=0. At the first step use H_top alone. All tests are exact over the supplied K; no random generic-coordinate assumption is used.

Let T have these columns. Its entries have O(log(delta+2)) bits; minors, rational annihilators and T^(-1) have O(l log(l(delta+2))) bit heights. The l grid scans and dense substitution cost (n+D+2)^{O(l)} beta^{O(1)}. Set

    f(Y)=P(TY)/H_top(v_1).                                (4)

The coefficient of Y_j^delta is H_top(v_j)/H_top(v_1), nonzero for every j, so every individual degree is delta. The Y_1 leading coefficient is the constant one because total degree is delta; f is monic in Y_1 and its Y_1-content is one. This verifies the primary theorem's monic and degree hypotheses. Substitution and inversion of H_top(v_1) increase coefficient bits polynomially in structural parameters and ORIGINAL beta.

After factoring f, invert T on every factor. Invertible linear substitution and multiplication by a field scalar preserve irreducibility and divisibility. Tap weights need not be preserved during this temporary conversion; check them after returning to X.

## 4. Primary factorization theorem and bit model

The primary is A. K. Lenstra, *Factoring multivariate polynomials over algebraic number fields*, Theorem (3.26), printed page 396, with Section 2's definitions and factor-height bounds:

[Lenstra, Theorem (3.26)](https://ir.cwi.nl/pub/2521/2521D.pdf#page=7)

It factors over the specified Q(alpha). To separate notation, let m be the field degree, t the variable count, d_i the individual degrees, u a common coefficient denominator, Phi the monic integer field polynomial and N_box=product_i(d_i+1). With

    L=m N_box + log(2+u f_max) + m log(2+m ||Phi||),

its integer-operation bound and integer binary-length bound are, respectively,

    O(d_1^(t-1) (m N_box)^5 L),
    O(d_1^(t-1) (m N_box)^2 L).                            (5)

The harmless 2's only enlarge the bounds. The last paragraph handles repeated factors via a derivative gcd; distinct irreducible factors suffice here. Section 2 bounds monic factor denominators by u times the field discriminant and logarithmic coefficient heights linearly in input logarithmic height, with polynomial structural terms. The proof uses deterministic bounded-prime selection and finite-field factoring, not an assumed specialization/recombination oracle.

Apply this with m=n, t=l, Phi(Z)=Z^n+1, d_i=delta and N_box=(delta+1)^l. Elementary polynomial-cost integer arithmetic in (5) gives

    (n+D+2)^{O(l)} beta^{O(1)}.                            (6)

The beta exponent is absolute because the height enters L linearly and integer arithmetic has an absolute polynomial exponent. The field discriminant has O(n log(2n)) bits. Common denominators, monic normalization and inverse coordinate substitution retain a structural factor times a fixed polynomial in ORIGINAL beta. No compositum or extension-sample membership step is needed. This is an expanded-input bound, not a sparse-factorization theorem.

## 5. Factor filters and unchanged complete arithmetic readout

Return to the original X coordinates. Retain a distinct irreducible factor of P only if it is homogeneous of weight w and has EXACT support S. Reject a zero pivot coefficient; otherwise divide by it. Before these tests there are at most delta distinct irreducible factors, and afterwards at most floor(D/w): their product divides P and maximum weighted degrees add. This latter bound applies even before testing whether the retained factor is a scaled Q. Multiplicities do not enlarge the distinct list. Every F_x from (3) is retained.

For each retained F and nu in S other than mu form

    Theta_nu=sum_j(mu_j-nu_j) sigma_(a_j),
    b_nu=(q_mu/q_nu) F_nu.                               (7)

The published odd-parity tangent determinant proves that the exponent differences span the tap-weight hyperplane. Hence the Theta_nu have no common character zero. Acquire their joint rational inverse sum_nu r_nu Theta_nu=1 in the regular representation. This system has n equations and at most n(|S|-1) unknowns, with entries bounded by 2D. Elimination, output heights and log(1+sum ||r_nu||_1) are polynomial in n,|S|,D and the written data, and |S|<=(D+1)^l.

The inherited all-proposal arithmetic interface is retained explicitly. Choose M_0 clearing I and a power-of-two U_0>=1 bounding every conjugate absolute value of a B-word; their logarithms have polynomial original height. Factor tag numerator/denominator ideals and M_0 with verified quantum routines, complete prime orbits and apply the inverse to their valuations. Reject noninteger valuations or values outside the target bound BEFORE constructing powers. Apply the same inverse to embedding logarithms, with preliminary error <=1/4 and the fixed 1/2 guard outside the genuine target interval; reject certified distant proposals before exponentiation. The derivative bound 2 exp(2) U_0^2 and inverse Fourier rounding reconstruct the unique candidate eta=x bar(x) with polynomial precision. No exact transcendental boundary comparison or enormous rational field-power product is used.

Check eta's reality, total positivity and J bar(J)=(eta). Lenstra--Silverberg's prescribed-generator algorithm acquires a candidate scale or rejects; clear fractional denominators for its integral interface. Enumerate the 2n root phases. Verify EVERY binomial (7), the FULL equality F=F_x, and original P evaluation, I-membership, nonzeroness, B-cap and requested congruences. Distinct simultaneous solutions differ by a root of unity because the joint inverse kills their finite valuations and embedding logarithms.

Every operation and rejection branch has polynomial cost in n,D,|S| and the computed coefficient heights. Factor tags satisfy Sections 2--4's height bounds; the interval gates bound invalid arithmetic outputs before powers or exponentiation. The published correct-or-failure repetition contract is unchanged. Completeness follows because every original target contributes an irreducible F_x and survives its genuine bounds. Soundness follows from exact original filters. At most 2n floor(D/w) scale candidates survive factor verification. Under (1), exhaustion of completed branches certifies absence of a nonzero B-word; an incomplete probabilistic call never certifies absence.

Combining these polynomial postprocessing costs with (6) and dictionary construction proves (2). No original SVP or CVP is invoked. Factorization changes neither original membership nor cap normalization.

## 6. Scope and prior comparison

This replaces ONLY finite normalized-divisor/Basu acquisition in the published decoder. That earlier method correctly priced reducible divisor products by a real-algebraic system with O(N) variables. Here every genuine word's factor is already absolutely irreducible, so established exact factorization acquires all relevant factors directly. The hypersurface, full Newton-rank, joint inversion, arithmetic guards and output contract remain the published results.

The guaranteed radius is still H/max(1,l-1) from an equation certified through H. A relation supplier's large ring rank is not reduced. The shared-Witt radius need not reach an arbitrary original minimum, and input-dependent parameter optimization or smaller active arity is not asserted to remedy this. Both procedures are unary ideal readouts; no minimum-bearing unary line is acquired inside a higher-rank module.

The distinct punctured-grid control D<2n-2(l-1) from the published theorem is unchanged. No uniform complete radius beyond that control, new exact global SVP algorithm, or practical implementation follows. The improvement removes N=polylog(n) as a requirement for this PARTICULAR decoder: l=polylog(n), D<2n/h and charged full expansions suffice for quasipolynomial cost.

A repository search found univariate number-field factorization uses and the two recent explicit "without multivariate factorization" parameter constructions, but no earlier application of Lenstra Theorem (3.26) to this irreducible odd-moment family. This is a scoped search finding, not a claim that the general factorization algorithm is new.

Dependencies: the published odd-moment note supplies finite-grid factor containment, parity/full-Newton-rank and the fully guarded joint readout. The factorization theorem and elementary deterministic monic conversion give the new cost composition. The prescribed-generator primary remains [Lenstra--Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373). No additional unpublished manuscript theorem is assumed.

Review record: all four full working-copy and final repository-copy reviews through (7), Sections 1--6 PASS. The final header/footer change records completed reviews only; mathematics and citations are unchanged. Publication remains subject to the separate source/diff and staged-byte gates.
