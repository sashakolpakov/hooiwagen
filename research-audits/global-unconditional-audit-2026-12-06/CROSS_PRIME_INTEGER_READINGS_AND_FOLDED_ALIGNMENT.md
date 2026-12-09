# Cross-prime integer readings and exact folded alignment

Analytical note, 2026-12-09. Root requested a concrete test of prime presentations with nontransported integer readings. The conclusions below use only VERIFIED sampler outputs; no distribution of accepted phases is assumed. All four FULL private saved-copy reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.

## 1. Actual original integer maps

Let n>=8 be dyadic, K=Q(zeta_(2n)), R=O_K, and I=A/bar(A), with canonical energy q(z)=Tr(z bar(z))/n. Thus I bar(I)=R, NI=1, and I is selfdual for the real coefficient inner product. Supply verified presentations

    P_i=x_i A=(p_i,zeta-a_i),  u_i=x_i/bar(x_i),
    U_i=u_i I=P_i/bar(P_i),  u_i bar(u_i)=1.               (1)

Retain a NONEMPTY subset with distinct odd rational primes p_i. A fixed number of sampler calls can be charged and duplicates discarded; no new bound on calls needed to obtain a prescribed number of distinct primes is asserted. The input is the verified arithmetic/isometry interface, not a claim that accepted u_i have independent Haar phases.

The NONtransported zeroth coefficient in presentation i, with its exact integer scaling, pulls back to

    lambda_i(z)=p_i (u_i z)_0=<v_i,z>,
    v_i=p_i bar(u_i) in I,  q(v_i)=p_i^2.                 (2)

Indeed p_i U_i subset R, so the reading is integral on I; selfduality places v_i in I. Directly, (v_i)I^(-1)=p_i U_i^(-1)=p_i bar(P_i)/P_i is integral. For a general written presentation T_i and row ell_i, the actual original map is likewise d_i ell_i T_i after denominator clearing. Congruences on different rows are not repeated observations of one scalar merely because both output coordinates are called 'zeroth coefficient'.

The map lambda_i:I->Z is surjective. In U_i the integral sublattice is P_i. Its constant coefficients generate Z, since p_i and zeta-a_i have coprime constant coefficients. Thus lambda_i(u_i^(-1)P_i)=p_i Z. The quotient U_i/P_i has order p_i. For y in U_i, the vector p_i y modulo p_i R is supported only at bar(P_i); its coefficient vector is b(1,a_i,...,a_i^(n-1)) for some b in F_(p_i). A nonzero quotient class has b!=0. Hence lambda_i has a value prime to p_i and

    ker(lambda_i mod p_i)=u_i^(-1)P_i=bar(P_i)I,
    [I:ker]=p_i.                                          (3)

Any individual coefficient in presentation i has this same kernel: its residue differs by a nonzero power of a_i. These facts and the named-coset decoder are inherited split-prime line-code facts.

## 2. Exact CRT alignment and its necessary scale

Put N=product_i p_i. Fix nonzero a_i' in F_(p_i). CRT in a written Z-basis of I constructs v in I with v=a_i' v_i modulo p_i I for every i. All CRT data and the written v have polynomial bit cost in n, the total presentation height and log N. Its ordinary integer content is coprime to N, since v is nonzero modulo every p_i I. Divide out that content if desired; this preserves all kernels, changes only the nonzero scalars a_i', and makes lambda(z)=<v,z> globally primitive. Then lambda(z)=a_i' lambda_i(z) modulo p_i for ALL z in I.

Every such v, before or after primitive normalization, satisfies

    (v)I^(-1) is divisible by product_i (p_i R/P_i),
    |N_K(v)| >= N^(n-1),  q(v)>=N^(2-2/n).                (4)

At Q over p_i other than P_i, the cofactor (v_i)I^(-1)=p_i bar(P_i)/P_i has valuation at least one; adding p_i I preserves it. At P_i the relative valuation is zero and a_i' is a unit, so it remains exactly zero. Thus the cofactor (v)I^(-1) is divisible by p_i R/P_i. This identifies the annihilator: the source label in (3) is supported at bar(P_i), while conjugation in the coefficient pairing places the dual vector's surviving component at P_i and forces divisibility at all other primes. Distinct rational p_i give coprime factors, whose product has norm N^(n-1). The cofactor is integral and NI=1, so its norm equals |N_K(v)|. AM--GM on |sigma(v)|^2 proves (4).

The same conclusion holds if only the SAME nonzero kernel modulo each p_i is required. The coefficient pairing on I/p_i I is perfect by selfduality. Nonzero F_(p_i)-linear functionals with the same kernel are scalar multiples, giving exactly the congruences above. Arbitrary nonzero scalar changes of each prime label therefore do not evade (4).

For B>=0, on the FULL real original ball q(z)<=B, the common primitive reading has exact range [-sqrt(B q(v)),sqrt(B q(v))], of half-width at least sqrt(B)N^(1-1/n). The individual readings have half-width exactly p_i sqrt(B), independently of u_i. Dividing lambda by N also divides its integer step by N; it does not reduce the number of candidate slots in that continuous interval. This says nothing about how many slots contain an actual capped word. A short linear combination that abandons these congruences changes the label problem and remains available. The statement is separate from the convex-hull tensor-sector obstruction.

The existing scalar integer-node argument gives one precise corollary. If a NONZERO F in K[T] is R-valued on every lambda(z), z in I, and its joint field norm is strictly below one on the full real q<=B ball, then

    deg F >= 2 floor(sqrt(B) N^(1-1/n))+1.                 (5)

Primitivity gives lambda(I)=Z, so every integer in the real interval is an integral-value node. Strict field norm forces F to vanish at each such node, even if the corresponding real point is not an actual capped word. Count the distinct roots and use (4). This reuses [SIGNED_CODE_STRIPS_AND_INPUT_ONLY_CAP.md](SIGNED_CODE_STRIPS_AND_INPUT_ONLY_CAP.md)'s scalar interval proof. It excludes neither proper strips nor cap-only arithmetic nor mixed readings.

## 3. A common small auxiliary prime gives exact positive alignment

The completely split p_i are distinct from an auxiliary prime ell congruent to5 modulo2n. Let tau(zeta)=zeta^5 and let Q be a prime above ell of residue degree f=n/2; tau preserves Q and induces Frobenius t->t^ell on k=R/Q. Choose a local generator b of I at Q and use xi=z/b modulo Q as the original unary residue coordinate. This coordinate and its local changes are computable by exact ideal/finite-module arithmetic; division by b is interpreted in the local rank-one module.

Since U_i is a unit ideal at ell, c_i=u_i b modulo Q is a known nonzero element of k. The source residue and its Galois fold obey

    xi_i=c_i xi,  w_i=xi_i^(ell+1)=kappa_i w,
    w=xi^(ell+1),  kappa_i=c_i^(ell+1)!=0.                (6)

Thus w_i/kappa_i is exactly the SAME finite scalar for every presentation. If I is locally R and b=1, this is the simpler factor u_i^(ell+1). All normalization work is polynomial in n, log ell and the written heights. A named w gives at most ell+1 possible xi, followed by the [tracked original QI-coset completion and its explicit threshold/error accounting](LOCAL_ENERGY_SHELL_AND_GALOIS_PRODUCT_PRECISION.md#3-filter-versus-energy-selection) when ell is chosen above its cap/scale threshold. This is the unary folded-scalar reader; it needs no norm allocation.

For a supplied univariate F_i on w_i, substitution F_i(kappa_i T) preserves nonzeroness and degree and gives its exact pullback on w. For a written Frobenius bank F_i(Y_0,...,Y_j), multiply each coefficient of product_h Y_h^(a_h) by product_h kappa_i^(a_h ell^h), then specialize Y_h=T^(ell^h). A nonzero specialized polynomial stays nonzero and its numerical degree does not change. All numerical-degree/root costs remain charged. Only unary scalar charts are asserted: arbitrary fixed-rank basis changes do not automatically act by one scalar on a fold.

If regions are transported as B_i=kappa_i B, their tests all say w in B, so repetitions create no coverage gain. NONtransported B_i pull back to kappa_i^(-1)B_i and can yield genuinely different regions. Their generation, size or symbolic decoding cost, all empty branches, and a proof that their union hits a first-word value remain to be supplied. Equation (6) gives no distribution or success probability. A named tuple of binary-prime labels similarly gives an exact original coset intersection by HNF using (3), not a way to acquire a good tuple.

## 4. Prior overlap, costs and the next constructive assertion

The concurrent, unpublished and unbundled `research-audits/dyadic-single-row/CLASS_PRESCRIBED_SPLIT_PRIME_TWISTS.md` was read at SHA256 `96405c36e9bdff9b7fc3f8775e4893b39c94c075744174aef8f8dc45ea0e961c`. It supplies historical sampler/isometry attribution; this theorem takes verified presentations (1) as input and invokes no sampler performance result. That manuscript reports inverse-polynomial PRIME success from a full-angle volume argument, not accepted-phase equidistribution or short-reading anti-concentration. No probability bound on winner labels is claimed here, even for independent sampler calls.

The unpublished, unbundled `research-audits/dyadic-single-row/DECODING_ONE_RESIDUE_ON_A_BINARY_LARGE_PRIME_TWIST.md`, read at SHA256 `de4fc2406ec31347e2c7863eb9b2cb26bb75ad284afd14b21e62f0ee196eb952`, already gives the line-code label, tall-prime uniqueness and short-progression algorithms. The needed line-code proof is reproduced in Section 1; equation (4) applies its divisor/norm principle simultaneously to the ORIGINAL pulled-back dual rows. Repository search found no exact prior statement of this simultaneous alignment bound. Equation (6) is elementary transport of the unary folded reader in the unpublished, unbundled `research-audits/dyadic-single-row/GALOIS_TENSOR_READOUT_WITHOUT_NORM_ALLOCATIONS.md`, read at SHA256 `04ebea28fd26693128672312747277d997f848f88a8e63f8016f22577cf35063`; its fold algebra is reproduced here and the operative completion is the tracked interface linked in Section 3. These manuscripts are attribution only. The separate unpublished, unbundled `research-audits/dyadic-single-row/CONTINUOUS_TENSOR_SECTORS_ON_UNITARY_IDEALS.md` was read to keep its convex-hull obstruction distinct; no result from it is used.

All constructions here have a fixed polynomial exponent on original height and total written presentation size. Numerical ell, finite-field root degrees and supplied-region enumeration retain their own costs. No loop through p_i or N, sampler simulation, or mathematical replay is used. Exact pullback, CRT assembly, original coset intersection and common-prime fold normalization are positive operations. The missing assertion is a paid input-derived hitting bank AFTER normalization. Nontransported coefficient banks could acquire better relations; arbitrary nonlinear readings, joint divided tensors, correlated prediction rules and cap-specific arithmetic are not excluded by (4).

All four FULL private saved-copy reviews through (6), Sections 1–4: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.
