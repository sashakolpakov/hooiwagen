# Cap-valid dyadic character congruences and the measured kernel gate

Analytical note, 9 December 2026. Root requested an effective precision audit directed at minimum coverage. The proof auditor is the author. No mathematical program, numerical experiment or formal verification is used. This note prices a supplied modular row and identifies the exact loss in universal-unit powering; it does not acquire a cap-valid row on an unrestricted source. All-four FULL private saved-copy analytical reviews: PASS. All-four FULL final repository-copy and exact README reviews: PASS.

## 1. Original coefficient bounds and normalized branches

Let K=Q(zeta_(2n)), n>=2 dyadic, R=Z[zeta], pi=1-zeta and Gamma=Gal(K/Q). Supply a full ordinary rational lattice L in K, a positive rational original Gram G, and cap B>=0. The origin-centered zero cap has no nonzero word. Acquire positive integers d,H with dL subset R and every word x with q(x)<=B satisfying |coeff_j(dx)|<=H; the diagonal entries of G^(-1) give such a polynomial-bit H. Choose L_0>=2 with 2^(L_0)>2H and L_0=O(log(H+1)). Write y=dx. Every nonzero capped word has

    0<=t=v_pi(y)<n L_0,
    u=pi^(-t)y in R_pi^times=U_1,
    M_t=n L_0-t>=1.                                    (1)

Indeed, t>=nL_0 would put y in pi^(nL_0)R=2^(L_0)R, forcing every bounded coefficient to be zero. This is a numerical polynomial bound on the number of valuation branches. It avoids an unknown valuation or minimum oracle. Actual source membership is retained in every final test; R-stability and metric invariance are unnecessary.

On any branch t, supply A=sum a_gamma gamma in Z[Gamma], a positive precision N, and a unit residue b_t modulo pi^N. Its modular condition is explicitly

    chi_A(u)=product_gamma gamma(u)^(a_gamma)
                  =b_t modulo pi^N.                    (2)

The coefficients a_gamma are binary. The numerical precision N is charged, not merely log N. A unit residue has a written finite-ring representation or a polynomial-size signed-power description whose individual factors are written local units; its evaluation at N is charged. A branch may fail, and (2) need not hold for any capped word. To use a bank as a minimum supplier, its cap-validity or minimum-covering property must be established separately. We do NOT deduce t from v_pi(b)/aug(A) for a general modular equation. Such a deduction is valid only when the unnormalized congruence actually fixes that valuation, for example because its known right side has valuation strictly below its congruence precision. The normalized branch interface (2) needs no such assumption.

## 2. An exactly measured finite ambiguity

Put T=max(N,M_t). The finite unit group U_1/U_T has the exact triangular presentation from the regular-reader proof: g_j=1+pi^j for 1<=j<T, unique greedy binary digits, and relations obtained by expressing g_j^2 in later generators. The triangular diagonal is 2 and its determinant equals the group order 2^(T-1), proving completeness. The case T=1 is the trivial group. All Galois actions, projections to smaller precision, signed character actions and residue decompositions are acquired by polynomial finite-ring operations.

Use HNF/SNF to solve the homomorphism phi_A:U_1/U_T -> U_1/U_N at b_t. If inconsistent, this branch is empty. Otherwise acquire one particular solution u_0 and generators for its kernel K_A. Project that kernel to U_1/U_(M_t), and compute the invariant factors of its image H_t. Define

    kappa_t=|H_t|,
    projected solution set = (u_0 mod pi^(M_t)) H_t.      (3)

Both kappa_t in binary and an independent finite-group parametrization are acquired in poly(n,N,beta+1) bit operations, where beta is total written original/row data. This is a measured cardinality, not an assumed kernel bound or an enumeration of the ambient exponential unit group. The dimensions of the presentations are polynomial in N and M_t, and M_t is polynomial in original height. Image computation uses ordinary integer normal forms on the presented finite abelian groups; no discrete-log oracle is used.

Enumerate the kappa_t projected residues with their independent invariant-factor digits. For each lift u form pi^t u modulo 2^(L_0)R and center every power-basis coefficient. This result is independent of the chosen lift because t+M_t=nL_0. Reject if the result y has a coefficient outside [-H,H], if y=0, or if v_pi(y)!=t. Set x=y/d and test actual membership in L, the original cap, and the original modular condition (2) at precision N. When N>M_t a projected residue need not itself preserve (2) under arbitrary lifting; that is exactly why the reconstructed original word is retested.

Every original capped word in this modular fiber appears, by (1)--(3) and unique bounded coefficient centering. Every returned word passes the exact original tests. The number of returned words is at most kappa_t, and the total branch cost is (1+kappa_t) poly(n,N,beta+1), including inconsistent systems, failed residues and all rejected original candidates. Sum this cost over all supplied rows/RHS choices and all attempted t. A supplied work budget may stop a branch after computing a too-large kappa_t, but that branch is then unresolved, not certified empty. If every relevant kappa_t and the total bank/precision cost are strict quasipolynomial, this is a strict quasipolynomial classical complete reader for that bank, with a fixed original-height exponent.

## 3. The denominator-loss criterion and its valuation correction

Suppose A is regular-invertible and an acquired integral C satisfies CA=m with m>=1. Let M=N-n v_2(m). If M>n, the logarithm argument gives

    chi_A(v) in U_N  implies  v in mu_(2n) U_M.
    M>n and M+t>=nL_0  imply  kappa_t<=2n.              (4)

The first assertion follows from v^m in U_N, log(v) in pi^M R_pi, and the deep logarithm/exponential isomorphism with kernel mu_(2n). For the second, M>=M_t, so the projection of every kernel element to U_1/U_(M_t) is one of the at most 2n roots. All finite quotient kernel elements may be lifted to local units, so the same argument applies to the projected group in (3). This is a sufficient bound, not a claim that denominator clearing gives the smallest possible ambiguity. The directly computed kappa_t can be smaller.

A convenient sufficient formulation, choosing the coefficient modulus from the available precision, is M>n and 2^floor((M+t)/n)>2H. The +t is essential: multiplying the normalized unit by pi^t gains t digits before reconstructing the original y. A claim that universal powering fails on every rescaled source merely because M is small would omit this correction. Rational scalar normalization is fully priced through d,H,t; it is not silently removed.

For a supplied ratio identity TA=m(sigma-1), the analogous sufficient precision uses the original rational ratio bound J=(nH)^n and M>=nL_1 with 2^(L_1)>2J^2. It yields small-field lines rather than uniquely centered original coefficients, as proved in the separate singular-character cover. The ratio has valuation zero, so there is no extra +t in its rational reconstruction. The original-word minimum-retention contract of that cover does not permit discarding a shorter original word solely because it fails an exact binomial equation.

## 4. Universal unit congruences do not create effective precision

Suppose (2) is valid for EVERY local unit u in U_1. Evaluating at u=1 gives b_t=1, and phi_A is the zero homomorphism on U_1/U_T. Therefore the measured projected kernel is the full group:

    kappa_t=2^(M_t-1).                                  (5)

This exact equality applies to any character row, not only scalar powers. It does not assert that (5) is always large after normalization; its size must be compared with the actual M_t. It says that powering or rewriting a universal congruence has not acquired a selector for the possible bounded original words. For a full ideal whose normalized local unit source is U_1, the same statement applies to whole-source congruences by local density. A restriction to an original cap or an exact energy shell is a different source and cannot be replaced by that density argument.

For regular A and CA=m there is also a direct sharp-enough precision ceiling. If N<=n it is automatic; otherwise apply the logarithm to u=exp(z) for every z in pi^(n+1)R_pi. Universality gives A z in pi^N R_pi. Integral C preserves pi^N, so m pi^(n+1)R_pi subset pi^N R_pi. Hence

    N-n v_2(m)<=n+1.                                    (6)

In particular for A=2^k, take the explicit local unit u=1+2pi=3-2zeta. It has v_pi(u-1)=n+1, and repeated squaring gives v_pi(u^(2^k)-1)=n+1+nk exactly: above depth n, v_pi(v+1)=n. Thus any universal u^(2^k)=1 modulo pi^N has N-nk<=n+1. The same witness has q_0(u)=13; a constant congruence valid on the ENTIRE coefficient cap B>=13, which also contains1, obeys this bound. This is not an assertion about relations required to cover only minima.

The source-sensitive positive control is equally explicit: for the coefficient lattice R, q_0(x)<2 and x!=0 force x=+/-zeta^j. Thus the original-metric restriction supplies x^(2n)=1 exactly and at arbitrarily high precision. Recovering that already-known root shell is elementary. Its role is to distinguish a genuine geometric support restriction from increasing the formal exponent of a whole-unit identity, not to claim new general minimum coverage.

## 5. Dependencies, the source oracle, and the remaining task

The complete finite presentation and deep-kernel proof are inherited from the fully read [CLASSICAL_DYADIC_INVERSION_OF_REGULAR_GALOIS_CHARACTERS.md](CLASSICAL_DYADIC_INVERSION_OF_REGULAR_GALOIS_CHARACTERS.md), frozen SHA256 c2e2fbdf9896c669fe6ba0de2a9fb18b1e623d79ab8cfb5c28e51b34b7a34bbe. The exact projected-kernel reader here uses only its finite-group arithmetic, so it does not require regular invertibility. The separately reviewed published [singular ratio cover](CLASSICAL_DYADIC_RATIO_COVERS_FOR_SINGULAR_CHARACTERS.md), frozen SHA256 c94f10df978742046662aa31c75f8a02c570d99044f63bdc4b27250ad8ba8c72, is operative only for the ratio comparison in Section3. Neither frozen source is edited.

The canonical-filtration sampling oracle is a different operation. A fresh direct reading of the [original paper](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), pp43--46, Definition9.5, the hypothesis (Sampler), TheoremA and Corollary9.9, gives an integral Gram matrix b, a positive rational form S, a rational dual center c and the gate Tr(S^(-1)b)<=1/(4 ln(2/epsilon)); the output is an approximate discrete-Gaussian word in the dual lattice. Here b is a GRAM MATRIX, not an acquired field value chi_A(x). The paper's pp8--9 explain its class-state hidden-isometry, integral-reflection decoding and Regev sampling construction. These statements do not by themselves supply a cap-valid scalar character row or its RHS. The locally read primary PDF has SHA256 7b71950d47bea41760b3e32908c7f90f470074d2d8e289c5daec01c139559b22; this is an interface audit, not a reproof of that sampler or a claim that it cannot be dequantized.

What remains constructive is to derive, from the actual source and metric, a small bank of modular conditions with both a proved minimum hit and a small computed kappa_t, or small ratio sections, at their charged precision. Exact energy branches, cap-sensitive arithmetic and other jointly acquired rows are not excluded by (5)--(6). No new global supplier, canonical-filtration algorithm or unrestricted exact-SVP algorithm is claimed. All-four FULL private saved-copy analytical reviews: PASS. All-four FULL final repository-copy and exact README reviews: PASS.
