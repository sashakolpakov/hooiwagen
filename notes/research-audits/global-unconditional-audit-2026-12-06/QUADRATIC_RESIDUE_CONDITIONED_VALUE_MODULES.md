# Complete ordinary value modules on one quadratic residue class

Research audit, 2026-12-09. Socratic peer proposed a residue-state version of the acquired ONE-quadratic block computation; root requested a complete theorem including empty branches, actual calibration, global patching and paid class coverage. All four full private and final repository-copy reviews by author/Socratic peer, root, proof auditor and results auditor PASS, including the original-energy specialization. Mathematical body and citations are frozen after all four final reviews. No mathematical execution is used.

## 1. Input and exact output

Use the actual affine source A=a+Lambda, with an ordinary basis u_1,...,u_s of Lambda, in a rational K-coordinate space. K is the given dyadic cyclotomic field of degree n with its integral basis. Write x(z)=a+sum_i z_i u_i for z in Z^s. Supply one positive rational affine quadratic Q and a positive rational Delta. Assume that

    S(z)=Q(x(z))/Delta belongs to Z[1/2] for every z in Z^s.   (1)

The [dyadically rounded coarse/fine isolation construction](DYADIC_COARSE_FINE_QUADRATIC_ISOLATION.md) proves this premise on its original source. It is not inferred merely from the bit height of Q. Supply ell additive rational K-valued readings and a downward-closed set of M monomials of total feature degree at most D>=1 in Q and these readings, including the constant. Numerical D and the full downward closure are charged. Original ideal sources are included without assuming a free ring basis. The case s=0 is the single written point and is handled directly.

Choose an odd rational prime p, with primality verified. Numerical p is charged. For every t in F_p define the UNBOUNDED original source

    A_t={x(z): z in Z^s, S(z)=t modulo p},
    V_t=span_Z{v(z):x(z) in A_t}.                            (2)

Here v is the scaled integral feature vector defined below. Output every V_t as an ordinary integer lattice basis, including the zero module for an empty branch, and an actual original residue witness for every nonempty branch. Restore column scalings and any supplied rational output projection exactly. This is an ordinary Z-span, not just an O_K-span. It is not the value module of a real energy cap.

Premise(1) makes all coefficients of S(z) dyadic rational. Indeed S(0), the first differences, the second same-coordinate differences divided by2, and the mixed second differences recover its constant, linear and quadratic coefficients. Thus select a power of two N such that

    Q_0=N S=q_*+l^T z+z^T G z,
    G=G^T integral,                                         (3)

with every written coefficient integral. Scale each reading by a positive integer c_j to obtain a polynomial R_j(z) with coefficients in O_K. The feature coordinates are Q_0^nu_0 product_j R_j^nu_j; realify them in Z^(nM). These scalings have polynomial original bit height and are reversed using Q=(Delta/N)Q_0. The physical source degree is at most2D. There is no loop of numerical length N.

## 2. Acquire all nonempty residue branches and witnesses

Apply the published exact rational Z_(p) symmetric elimination to G. It gives U in GL_s(Z_(p)) such that U^T G U is block diagonal with blocks of size at most two. Its entries and inverse have denominators prime to p and polynomial bit height. The original affine linear term is retained. Writing z=U w, one has

    Q_0(Uw)=q_*+sum_b Q_b(w_b),
    R_j(Uw)=R_j(0)+sum_b R_(j,b)(w_b),                       (4)

where each block has h_b<=2 coordinates, Q_b is a degree-at-most-two polynomial with zero constant term, and each R_(j,b) is linear. The transformation covers the FULL p-adic source, not a finite-index sublattice. Exact rational elimination before reduction prevents precision loss; no algebraic diagonalization is used.

For each block enumerate u_b in F_p^(h_b) and record the residue r_b=N^(-1)Q_b(u_b) in F_p. A Boolean dynamic program with p states starts at N^(-1)q_* and adds these block residues. There are at most p^2 local choices per block. Store one predecessor for each reachable state. Thus every empty branch is detected, and for each nonempty t backtracking supplies a tuple u in F_p^s. Reduce U modulo p and choose z_t in {0,...,p-1}^s representing Uu. Then x_t=x(z_t) is an actual original word in A_t; verify the residue exactly. No witness was supplied or found by an unpriced search.

All coefficients in(3) are p-integral, so x(z_t+pZ^s) is contained in A_t. The existence of this full-rank affine coset also proves that every nonempty A_t has the same polynomial identity space as the entire source. The dynamic program and witness heights are polynomial in numerical p,s and the original height. They do not assert that a witness is short or nonzero.

## 3. Actual calibration and a sufficient conductor

Acquire the whole-source ordinary value module V by [QUADRATIC_AND_READING_VALUE_MODULES](QUADRATIC_AND_READING_VALUE_MODULES.md), and put W=span_Q V and C=W intersect Z^(nM). C is saturated in the ambient integer lattice. For every nonempty t acquire an actual calibration module E_t inside V_t as follows. Rational LDL with denominator clearing supplies an integral nonsingular matrix B such that B^T G B is diagonal. Use source points

    z=z_t+p B h,       h in Z^s.                             (5)

They lie in z_t+pZ^s. The quadratic in h is a sum of one-coordinate quadratic and linear contributions; the readings are affine sums. The inherited integer finite-graph/Newton joins on h_i=0,...,2D compute exactly the value span E_t of this calibration sublattice. The product grid is not enumerated. This is the calibration portion of the ONE-quadratic proof, so no new factorization is needed for E_t.

Because B is nonsingular, repeated polynomial interpolation proves span_Q E_t=W. Let m_t=[C:E_t]. All actual calibration-grid points and feature values have polynomial bit height in n,s,M,D,log p and ORIGINAL beta. A nonzero maximal minor bounds log m_t by log(r! H^r), where r=rank C and H bounds those entries. HNF and saturation therefore have fixed polynomial original-height cost. If there is at least one nonempty branch, set

    T=1+max_(nonempty t) v_p(m_t).
    p^(T-1) C_p subset E_(t,p) subset V_(t,p).                (6)

Only valuations at the supplied p are needed; repeated exact division computes them. The precision bit length T log p is polynomial in the declared parameters and ORIGINAL beta. The constant feature makes r nonzero. Empty branches require no calibration.

## 4. Exact p-local feature joins with residue states

Use(4) modulo p^T. For each block and each u_b in {0,...,p-1}^(h_b), substitute w_b=u_b+p h_b'. The residue r_b is independent of h_b'. List local feature rows for h_b' in {0,...,2D}^(h_b), and place them in state r_b. Thus at most p^2(2D+1)^2 rows occur per block before ordinary module compression. Each local feature is a polynomial of degree at most2D in every new coordinate. Integer Newton interpolation expresses all its values at h_b' in Z_p^(h_b) as Z_p-linear combinations of these grid rows: binomial(h,j) is p-adically integral. Conversely all grid rows are local values.

Initialize the feature vector of the constant arguments (q_*,R_1(0),...,R_ell(0)) in residue state N^(-1)q_*. At a block, join every current state i with every local state j, using the integral binomial feature map, and add the resulting row spans to state i+j. Reduce each state by ordinary module normal forms over Z/p^T. Downward closure makes the join well defined. Multiplication of K-coordinates uses the written integral multiplication table; there is no replacement by an O_K-span.

Inductively a state module is exactly the ordinary span of the values of all partial source choices having that accumulated residue. Bilinearity of the join proves both inclusions even when normal-form rows are combinations of actual values. Since there are only p states and at most nM module generators per state, every layer has polynomial cost in p,n,M,D and the modulus height. No product of residue choices or source grid paths is enumerated.

The final state t is exactly V_(t,p) modulo p^T Z_p^(nM). Integer source points with the required residue are dense in the corresponding p-adic source, and the value span is a closed finitely generated Z_p-module. As in ONE-quadratic acquisition, use an integral retraction from Z^(nM) onto saturated C to get the result modulo p^T C_p. By(6), its inverse image in C_p is exactly V_(t,p), including when W is a proper rational subspace. No denominator-bearing rational retraction is used.

## 5. Global patch, costs and coefficient processing

For any rational prime l different from p, every nonempty A_t is dense in the FULL original l-adic source: impose z=z_t modulo p and any requested z modulo l^a by the ordinary Chinese remainder theorem. Hence V_(t,l)=V_l. The exact global output is therefore obtained by replacing only V's p-local component with the component acquired in Section4, or equivalently imposing that component inside V by integer HNF. This proves(2) for all branches.

The whole operation has zero-error expected quantum bit cost polynomial in n,s,ell,M,D+1,p and ORIGINAL beta, with an absolute original-height exponent. The expected quantum part is the already-priced whole-source value acquisition. Branch witnesses, calibration joins, p-valuations, exact rational Jordan elimination, every local state/row and global patch are explicitly included. A very large binary-written p is not free. The output can be a module basis without an original source witness for every basis row.

For a supplied mixed tensor span, project V_t first, take its O_K-span, then acquire the R-valued coefficient dual. If the [K-span is proper](ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION.md), output its identity K-space plus the finite dual on the quotient with an exact section. This gives all coefficient combinations integral on A_t, not necessarily on the whole source. The existing [affine-Q Gram and first-filtration test](PROJECTED_MIXED_QUADRATIC_QUARTIC_GRAM_INDEX.md) may be applied using that conditional integrality: a passing strict evaluation bound forces the polynomial to vanish on A_t intersected with the declared real cap. The reader must retain the residue condition and original membership/cap checks. Declined branches remain unresolved; no guarantee that the branch of the first word passes is made.

An elementary acquired mixed division illustrates the different bank. If Y is any globally integral-valued K-reading polynomial, let a_t be the integer in {0,...,p-1} representing Nt. Then (Q_0-a_t)Y/p is integral on A_t and is a divided combination of Q_0Y and Y. It does not require a known short word or a known eigenline. Its factorization gives no automatic hit: unless Q_0 equals the proposed a_t at a target or Y vanishes there, it is nonzero. The full projected dual, rather than only this one product, is the prospective joint-cancellation bank. No arithmetic index is asserted to force a continuous margin.

## 6. Paid class coverage and an original-energy specialization

The p sources A_t partition the entire original source. Acquiring all p modules is therefore a paid cover containing every minimum; choosing a uniform class hits any fixed target word's class with probability exactly1/p. Neither statement is a probability that the conditional coefficient test passes. An empty branch detected in Section2 is an empty UNBOUNDED residue source, not a decision that a nonempty branch contains no word under a cap.

In the unary dyadic setting n>=4, put tau=sigma_(-3). One may instead condition the ORIGINAL invariant energy q/Delta modulo p, while outputting mixed features of the isolated quadratic Q_iso=q+epsilon(c+ell(x))^2 and W=x^3 tau(x). Assume q takes values in Delta Z on the original source. Apply the theorem with its ONE quadratic equal to q, and additive readings ell(x),x,tau(x); the constant c is included in the output substitution. For supplied polynomials F_i(T,Y) of total degree at most D, use

    F_i(Q_iso,W)=F_i(q+epsilon(c+ell(x))^2,x^3 tau(x)).        (7)

The ACTUAL downward closure in q,ell,x,tau(x) has O((D+1)^4) monomials. Every requested monomial and each of its downward predecessors has weighted physical degree at most4D, using weights2,1,1,1 respectively. Feature total degree is at most4D, so the theorem's degree parameter increases by at most a constant factor. Constants and the original fine-code denominators enter written coefficients and their bit heights, not a numerical inverse-gap loop. This does not invoke simultaneous block diagonalization of two quadratics: Q_iso is an output polynomial in the one quadratic q and an affine reading. The existing [isolated-Q-ball Gram](PROJECTED_MIXED_QUADRATIC_QUARTIC_GRAM_INDEX.md) can still be used afterward; its metric is separate from the quadratic used to define the residue states. The selected span's native-rank search cost is still charged.

There is an automatic positive scalar certificate in this specialization. If the supplied odd prime satisfies p>C0/Delta for a declared original real cap q<=C0, then on the class q/Delta=t modulo p, with 0<=t<p,

    f_t=(q/Delta-t)/p is integer-valued,
    sup_(q<=C0) |f_t| <= max(t,|C0/Delta-t|)/p < 1.           (8)

Thus every original capped word in that class has q=Delta t. The inequality is a direct interval proof; it need not be detected by the more restrictive generic L2/Christoffel test. It remains valid if the capped class is empty. Enumerating the paid classes and acquiring(8) does not decide which energy grade is occupied. This equation uses q, not just Q_iso and W. Substituting q=Q_iso-epsilon(c+ell)^2 retains the extra reading ell; it does not turn(8) into an acquired finite isolated-Q/W relation or a finite word list. A further useful joint relation or occupied-shell procedure is still required. If C0/Delta is polynomial in n, as in the [established canonical-unitary cap/grade bounds](COARSE_SCORE_FINE_CODE_QUADRATIC_ISOLATION.md), an odd prime in the same polynomial range can be acquired by scanning with exact primality tests and Bertrand's postulate. For an arbitrary binary-written C0/Delta, this choice can cost numerical C0/Delta; a bit-length bound alone is insufficient. Numerical p and all p classes remain charged.

## 7. Prior credit and exact boundary

[QUADRATIC_AND_READING_VALUE_MODULES](QUADRATIC_AND_READING_VALUE_MODULES.md) supplies actual calibration, exact local Jordan blocks, Newton feature joins, saturated retractions and the fixed original-height analysis. [INTEGRAL_OVERFLOW_SECTIONS](../../INTEGRAL_OVERFLOW_SECTIONS.md) and [WHOLE_PRECISION_RATIONAL_READOUT](../../WHOLE_PRECISION_RATIONAL_READOUT.md) supply the inherited integer finite-graph transfer. The new composition is the p-state quadratic-residue condition, its acquired original witness, and the single-prime global patch. The [dyadic coarse/fine lemma](DYADIC_COARSE_FINE_QUADRATIC_ISOLATION.md) supplies(1); it does not supply cap occupancy. This is distinct from the [affine IDEAL-coset character theorem](AFFINE_IDEAL_COSET_CHARACTER_VALUE_ACQUISITION.md): A_t need not be one ideal coset, although it contains a calibration coset.

Every source in(2) is unbounded. Finite residue conditioning is not a cap-preserving word operation, and taking p larger than a proposed real cap does not remove the unbounded words in the same class. Invariant-energy congruences can retain a complete monomial value ideal, as the [energy-congruence lemma](ENERGY_CONGRUENCES_PRESERVE_ANNULAR_MONOMIAL_VALUES.md) shows. No analogous useful conditional index, input-sensitive passing relation, minimum-bearing support or global SVP result is proved here. No multiple-quadratic simultaneous block decomposition is assumed.

Review record: all four full private and final repository-copy reviews through (8), Sections1--7 PASS, including paid class coverage, the ONE-quadratic output substitution and the direct grade-certificate boundary. Mathematical body and citations are frozen after all four final reviews. Promotion changes only portable links and review metadata; no mathematical execution or uniformly passing relation is asserted.
