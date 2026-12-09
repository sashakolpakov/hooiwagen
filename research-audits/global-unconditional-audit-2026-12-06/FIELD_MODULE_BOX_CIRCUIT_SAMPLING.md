# Independent field-module boxes remain unlikely to supply a vanishing circuit

Research audit, 2026-12-09. Socratic peer derived the basis-independent evaluation bound; root proposed the independent-leaf polynomial extension. The earlier projective RANSAC audit already contains a concrete exponential box-sampling example and its product union bound. All four full private and final repository-copy reviews by author/Socratic peer, root, proof auditor and results auditor PASS. Mathematical body and citations are frozen after all four final reviews. No mathematical execution is used.

## 1. The exact sampler and its evaluation rank

Let K have degree n over Q, let R be its ring of integers, and fix an actual source word x. A leaf space U is a finite-dimensional K-space of K-valued polynomial readings on that source. Quotient physical identities first. Give a full ordinary Z-lattice L in U which is stable under R, with an arbitrary acquired ordinary basis f_1,...,f_N. A full integer-valued coefficient module, or its intersection with a supplied K-linear tensor span, has this property. No principal ideal or free R-basis is assumed.

Assume evaluation on L at x is NOT identically zero. If f(x)!=0 for some f in L, all R f(x) belong to the evaluation image. Multiplication by f(x) is an invertible Q-linear map on K. Therefore

    rank_Q span_Q{f_i(x):1<=i<=N}=n.                     (1)

Draw the ordinary coefficients independently and uniformly from {-A,...,A}, A>=1, and put F=sum_i c_i f_i. Choose n evaluation-independent columns in(1), only for the proof, and condition on every other coefficient. The equation F(x)=z has at most one rational solution for those n coefficients, for any fixed z in K. Consequently every atom of Y=F(x) satisfies

    Pr[Y=z] <= (2A+1)^(-n).                              (2)

This bound holds for EVERY ordinary basis, including an input-derived basis chosen by geometry or normal forms before these independent box coefficients are drawn. It also holds after adding any fixed offset to F. It does not say that an acquired short-vector sampler, a sparse dictionary sampler, or correlated coefficient selection obeys this distribution. If the entire leaf space already vanishes at x, hypothesis(1) fails and that is a separate previously supplied zero-space situation.

## 2. Independent polynomial circuits

Let Y_1,...,Y_s be independent field-valued leaf evaluations, each satisfying max_z Pr[Y_i=z]<=p. Fix, before drawing the leaves, a polynomial P_x in K[T_1,...,T_s] of total NUMERICAL degree d. Its coefficients may be evaluations at the fixed x of previously acquired coefficient functions. If P_x is nonzero, then

    Pr[P_x(Y_1,...,Y_s)=0] <= min(1,d p).                (3)

Proof: write its degree in T_s as t, with nonzero leading coefficient P_t of total degree at most d-t. By induction, P_t(Y_1,...,Y_(s-1)) vanishes with probability at most(d-t)p. Outside that event the last-variable polynomial has at most t roots, each of probability at most p by independence. Summing proves(3); a nonzero constant gives probability zero. This is the elementary nonuniform-atom version of the Schwartz--Zippel argument, reproduced here rather than taken as a new general probability theorem.

Combine(2)--(3), using the smallest leaf interval size. For QP many independent-box leaves, products, tensor sums and powers combined by a circuit whose total numerical degree is QP in n, a nonzero specialization at x has zero probability at most

    d (2A+1)^(-n) = exp(-Omega(n)+polylog(n)).            (4)

Circuit size alone is insufficient: repeated squaring can give exponential numerical degree. The circuit and its acquired coefficients must be fixed independently of the leaf draws in that trial. Adaptive coefficient selection after observing those leaves is not covered. The same per-trial bound can be union-bounded over QP many trials when its hypotheses hold conditional on previous history. Conditioning a sampler on acceptance is not free: the rejected draws remain charged.

The polynomial hypothesis is specifically a K-polynomial in the INDEPENDENT scalar variables Y_i. Conjugates of the SAME leaf are not new independent leaves. A contraction such as Tr_(K/Q)(Y) is not generally such a K-polynomial and is outside(3). For example, in the dyadic power-basis box Y=sum_(j=0)^(n-1)c_j zeta^j, Tr(Y)=n c_0, so its zero probability is1/(2A+1), not exponential in n. Thus same-leaf Galois conjugation, traces and their mixtures require a separate analysis. Norm(Y)=0 still implies Y=0, so taking that single norm does not change its zero event. Signed mixtures of norms or trace-valued equations can have different zero events, but no automatic single-F field-zero readout is inherited for them.

## 3. What this says about strict moment proposals

For this application specialize to the dyadic field K containing Q(i), with the published quartic tag W=x^3 tau(x), tau=sigma_(-3), and an acquired affine Q. Suppose the final nonzero polynomial F is R-integer-valued on the original source and its declared cap contains x. Any valid strict norm certificate for that cap forces F(x)=0, since the Gaussian relative norm of a nonzero integral field value is a nonzero Gaussian integer. In particular the exact affine-Q powered-moment gate

    M_(hL) E_(Q<=C) |Norm_(K/Q(i)) F(Q,W)|^(2h) < 1       (5)

implies that zero event, with L the actual physical degree of the norm polynomial and the published all-point factor M_(hL). Thus(4) bounds the chance of this sufficient gate passing for the declared independent-box circuit proposal. It does not bound all possible certificate suppliers. If P_x is the zero polynomial, (3) is inapplicable: the fixed coefficient functions already impose a zero at x, or the circuit is a physical identity. Physical identities are discarded separately. No assertion that an algorithm can recognize the nonidentity specialization exception without x is needed for the conditional bound.

A nonzero scalar normalization, even one acquired after the draw, does not change the zero event. For a product of sampled factors a zero requires at least one factor zero, giving the earlier simpler union bound. Pure powers likewise do not create a zero. Exact same-variable contraction can nevertheless improve a loose inherited norm: this argument does not contradict the published six-factor and tensor-power repairs. For the exact moment score, replacing F by F^r and testing at order h gives exactly the score for F at order rh, with the same M_(rhL).

## 4. The constructive change of bank remains available

The failed sampler should not be confused with full acquisition on a selected tensor span. For total Q/W degree at most D, put W=x^3 tau(x) and use the ONE-quadratic arithmetic theorem with readings x,tau(x). The requested monomial Q^a W^b becomes Q^a x^(3b) tau(x)^b. Its downward closure has O((D+1)^3) columns and physical degree at most4D. The exact ordinary value module is acquired in expected quantum polynomial(n,D,ORIGINAL beta), with a fixed original-height exponent.

For any supplied u tensor numerators of that degree, apply their exact rational output map to the value module. Take its R-valued coefficient dual AFTER projection, quotienting identities if necessary. This supplies every joint integer-valued linear combination and division on that K-span, not only the polynomial algebra generated by low-degree integral seeds. It is a genuinely larger candidate bank when new value denominators occur. Once a valid Hermitian coefficient metric is acquired, native u=polylog(n) keeps the inherited canonical-filtration rank cost quasipolynomial; this is rank pricing, not an additional metric theorem, and does not make filtration on the full polynomial-rank bank affordable. Exact supplied-F norm-cycle testing retains its independently priced degree/power cost.

Coefficient selection in this revised bank must use its geometry, exact low-dimensional search where available, or another proved correlated proposal. Resampling its entire ordinary coefficient basis independently from a box merely restores(2). No uniform passing determinant, coefficient-support coverage, or nonnegligible successful-circuit probability is proved here. The minimal missing assertion remains a passing element in an explicitly QP acquired family, or a QP inverse hit probability; a favorable mean score is only a stronger sufficient route and may fail because of bad tails.

## 5. Prior credit and boundaries

[PROJECTIVE_NORM_RANSAC_AUDIT](PROJECTIVE_NORM_RANSAC_AUDIT.md) already proves an exponentially small success mass for a ternary box of two field covectors, and a union bound for norm products. [SPARSE_TENSOR_RANSAC_CONTINUATION](SPARSE_TENSOR_RANSAC_CONTINUATION.md) explicitly separates proposal mass from exact verification and supplies structured sparse-support alternatives. The present composition gives the arbitrary R-module/ordinary-basis rank argument and its independent polynomial-circuit extension; it is not a new general objection to RANSAC or tensor methods.

[QUADRATIC_AND_READING_VALUE_MODULES](QUADRATIC_AND_READING_VALUE_MODULES.md) supplies the exact full-source arithmetic used in Section4. [AFFINE_ISOLATED_QUADRATIC_NORM_CYCLE_MOMENTS](AFFINE_ISOLATED_QUADRATIC_NORM_CYCLE_MOMENTS.md) supplies(5), and [HOLOMORPHIC_TENSOR_POWER_AMPLIFICATION](HOLOMORPHIC_TENSOR_POWER_AMPLIFICATION.md) supplies the precise distinction between same-variable reacquisition and inheriting an old tensor norm. All paths in this paragraph are in the same audit directory. No capped-value module, occupied slice, uniformly adequate joint division, or unconditional SVP solver is acquired by this note.

Review record: all four full private and final repository-copy reviews through (5), Sections1--5 PASS, including the same-leaf trace/conjugation scope. Mathematical body and citations are frozen after all four final reviews. Promotion changes only portable links and review metadata; no mathematical execution or uniformly adequate sampler is asserted.
