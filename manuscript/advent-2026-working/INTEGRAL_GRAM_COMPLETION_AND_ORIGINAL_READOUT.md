# Acquiring integral Gram completions and recovering original words

**Alexander Kolpakov — Advent 2026**

**WORKING MANUSCRIPT CHAPTER.** We search a complete affine lattice of integral tensor metrics near a rational reference, then recover every protected original word. The closed-ball quantum algorithm is proved in the preceding chapter. The search radius is determined by the actual correction-lattice content; a nearby protecting completion remains an explicit premise.

The construction has three steps: acquire the integer Gram-identity lattice, list its points in the correctly scaled neighborhood, and apply the original-word reader to the units of every admitted positive metric. The full proof and two concrete passing calibrations follow.

## 1. Actual values and an exact linear identity map

Let S be a specified original source, let Phi:S->Q^P be a written tag, and suppose its ACTUAL value lattice Gamma=span_Z Phi(S) of full rational rank P has been acquired. Its acquisition cost and basis height are part of the input price. In a written basis of Gamma put f(x)=U^-1 Phi(x), so f(S) is integral and spans Z^P. A Gram matrix H is integral on the actual values precisely when H belongs to Sym_P(Z). No free coefficient overmodule or saturation replaces Gamma.

Supply a written desired pure function p:S->Q and an acquired exact rational linear system

    T(H)=b  iff  f(x)^t H f(x)=p(x) for every x in S.       (1)

The off-diagonal entry H_ij has coefficient 2f_i f_j in this system. Its complete construction cost is charged. Two concrete interfaces suffice. For explicitly written polynomial tags on an affine integer source, compare all coefficients after the required identity quotient. Alternatively acquire the actual rational span of the joint same-variable values ((f_i f_j)_(i<=j),p). Evaluating the linear functional (H_ii,2H_ij,-1) on a spanning basis gives (1). This second interface requires the actual joint span, not products of independently acquired value spans. A whole congruence-source value algorithm may supply it; an unknown finite-shell moment is not an input for free.

For example, the [large odd row bank](../../research-audits/global-unconditional-audit-2026-12-06/LARGE_ODD_ROW_TAGS_EXACT_PARITY_VALUES_AND_INTEGRAL_PRODUCT_METRICS.md) is Psi_h(z)_(i,j)=z_i^(h-1)z_j for odd h>=3. It has P=N^2 original monomials, so at most P^2 different products occur before collecting equal exponents. The high numerical degree does not require a full Veronese expansion for (1); exponent vectors and coefficients are written and charged. A compact circuit bank with an unproved identity algorithm does not meet this interface. For an implicit dictionary, a separately proved identity-computation procedure must supply this complete system, with every auxiliary variable, degree, coordinate and coefficient height included in its cost.

Clear denominators in (1) and use integer Smith/Hermite methods. Either there is no integral solution, in which case no integral Gram in the prescribed family exists, or acquire

    H_* + K,    K=ker_Z T subset Sym_P(Z),
    K=Z K_1+...+Z K_m,    m<=P(P+1)/2.                    (2)

These are integer matrices with polynomial written height in the complete system. The integer kernel spans the rational kernel, so (2) is the full affine family, not a chosen one-direction subfamily. If m=0, test the unique H_* directly for positive definiteness and stop.

## 2. The searched metric and the perpendicular offset

Supply a positive rational bilinear form Q on the real vector space Sym_P(R) and a rational positive-definite reference H_0. Neither positivity of H_0 nor the identities T(H_0)=b is inferred. A useful choice is ordinary Frobenius Q(A,B)=tr(AB); a coordinate-invariant choice relative to H_0 is

    Q_0(A,B)=tr(H_0^-1 A H_0^-1 B).                       (3)

Both are positive on symmetric matrices. Formula (3) is computed rationally; a matrix square root is needed only in its proof. Put B_ij=Q(K_i,K_j). Let D be a positive common denominator of B, and let g>0 be the gcd of all entries of the positive integral matrix D B. Then

    B_int=(D/g) B,        tau=g/D                         (4)

is a positive primitive integral Gram on the ACTUAL correction lattice. The numerical searched radius squared in Q is tau. Clearing denominators without restoring this factor would change the theorem. All of D,g,tau and their written heights are acquired exactly.

Write E=H_0-H_*. Compute a_i=Q(K_i,E), t=B^-1 a, and

    E_parallel=sum_i t_i K_i,
    E_perp=E-E_parallel,  delta^2=Q(E_perp,E_perp).         (5)

These are rational and have polynomial bit height. Orthogonality gives, for every v in Z^m,

    Q(H_*+sum_i v_i K_i-H_0)
          =(v-t)^t B(v-t)+delta^2.                       (6)

Thus the reference need not lie in the affine family. If T(H_0)=b, its difference from H_* belongs to ker_Q T, which is spanned by the K_i, and delta=0. Otherwise the perpendicular constant must be retained; projecting and silently keeping the old radius would be incorrect.

There is an automatic even-content refinement for Frobenius that uses the actual value span. For every integer identity correction C in K, reduction of f(x)^t C f(x)=0 modulo2 gives sum_i C_ii f_i(x)=0, since each integral square equals its base modulo2. The values f(S) span Z^P, so every C_ii is even. For any C,E in K, tr(CE)=sum_i C_ii E_ii+2sum_(i<j) C_ij E_ij is consequently even. Thus a nonzero Frobenius correction lattice has positive content g divisible by2. Its automatically available squared search radius is at least2; this is not a guarantee that a positive completion lies in that ball.

For Frobenius, D=1 may be used and tau is the integral content of the correction Gram. For a requested total radius squared r^2 with 0<=r^2<=tau, the theorem below lists every positive integral completion at Q-distance squared at most r^2 from H_0. Taking r^2=tau is the largest complete ball supplied by this normalization. Larger balls require a separate priced operation.

## 3. The exact ordinary quantum call and its output size

Primary Theorem 26.1(a) has the following absolute contract. Given an integral rank-m lattice Gram, a rational target t, a full-rank dual set with norms at most 12m and a failure parameter epsilon, it returns a sound subset of the closed radius-one ball around t, and with probability at least 1-epsilon returns the entire ball. Its time and qubits have the stated quasipolynomial dimension and fixed polynomial input-height bounds. Theorem 1.4(a) acquires the required dual advice by a Las Vegas quantum algorithm with the same expected-time scale. Its norm bound is for length, not squared length. These are primary algorithmic results. Their quantum constructions are proved in the [closed radius-one chapter](CLOSED_RADIUS_ONE_LIST_DECODING.md) and [Fourier/bootstrap chapter](DUAL_GAUSSIAN_BOOTSTRAP.md); no generic CVP oracle replaces them.

Apply that algorithm to B_int and the rational t from (5). If delta^2>r^2, the requested ball is empty and no call is needed. Otherwise list all v with (v-t)^t B_int(v-t)<=1, and keep only those satisfying

    (v-t)^t B(v-t)+delta^2<=r^2,
    H_*+sum_i v_i K_i positive definite.                  (7)

Both tests are exact rational tests, with positive definiteness checked by rational elimination or principal minors. The retained matrices are ALWAYS integral, positive and satisfy (1). Every matrix satisfying (7) occurs on the completeness event: (6) and r^2<=tau imply its correction lies in the primary radius-one ball. Recompute the lattice and radius checks on every reported output, so no unsupported output can become an admitted metric.

The list is polynomially bounded, independently of its center. In any integral rank-m lattice, distinct points v,w in one closed unit ball satisfy q(v-w) in {1,2,3,4}. In the m+1 formal variables Y_0,Y_1,...,Y_m define

    F_v(Y_0,Y)=prod_(j=1)^4 [Y_0-2b(v,Y)+q(v)-j].         (8)

At the lifted point (q(w),w), this polynomial is 24 when w=v and zero at every other listed point. Therefore these polynomials are linearly independent. They have total degree at most four in m+1 variables, so

    number of outputs <= binom(m+5,4).                   (9)

This is an output bound, not a classical enumeration algorithm. It also covers boundary points at distance exactly one. Coordinate bounds from the inverse of B_int show that every returned correction has polynomial written bit height: |v_i-t_i|^2<=(B_int^-1)_ii.

Advice can be charged in expected time as stated in the primary. For a bounded-time version, cap each Las Vegas attempt at twice its proved expected bound, verify the resulting advice exactly, and repeat O(log(1/epsilon)) times. Markov's inequality gives at least one-half success per attempt; allocate half the failure budget to advice and half to list completeness. This uses fresh bounded attempts, not unverified advice or an unbounded loop inside a circuit.

## 4. Positivity, original readout and the large-bank budget

For the intrinsic form (3), write A=H_0^-1/2 (H-H_0) H_0^-1/2. Then Q_0(H-H_0)=tr(A^2), so Q_0(H-H_0)<1 implies every eigenvalue of A exceeds -1 and H>0. Thus any requested r^2<1 gives an automatically positive neighborhood, provided the full radius including delta^2 is used. At equality, or for a larger tau, the exact positive-definite test in (7) remains necessary. For ordinary Frobenius, a supplied rational lower bound sigma<=lambda_min(H_0) gives the sufficient condition Q(H-H_0)<sigma^2. One may acquire sigma=1/tr(H_0^-1)>0; no numerical spectral oracle is required.

All completions have the same written pure values p on S. If a source first word x belongs to S and p(x)=1, its actual tag is a unit for EVERY admitted completion. Ordinary unit listing in dimension P, followed by a supplied complete projective or affine original-word reader and exact original tests, then recovers it on the joint completeness event, whenever at least one admitted completion exists. Arbitrary value-lattice units are not presumed to be source tags. There are at most 2P units per positive integral metric, and (9) prices all returned metrics and false readers. Divide the failure budget over the complete portfolio, not only over a successful branch.

Consequently simultaneous metric acquisition and original-word recovery have the same quasipolynomial cost class: all admitted completions share p, (9) bounds the metric list, and each metric has at most 2P units. Run every supplied complete reader and retain the least verified original energy. This introduces no additional useful-branch amplitude premise. The hypotheses are that a first lies in S with p=1 and that the searched ball contains an admitted completion. No normalized coherent list state or generic cold-state preparation is asserted.

Let C_acq include actual Gamma acquisition, the complete identity system (1), reference construction and original reader. The remaining classical matrix/integer work is polynomial in their explicit dimensions and heights. The first quantum rank is m<=P(P+1)/2; subsequent ranks are P. Hence P=exp(polylog N), a QP-sized written identity system and QP numerical tag degree still give an overall quasipolynomial dimension cost and a fixed polynomial exponent on the original input height. This does not assume that an implicit large polynomial system is free to expand, or that a ball of arbitrary physical radius can be rescaled to one without changing integrality.

## 5. Two explicit nonproduct calibrations

The published A2 control uses f=(x^2,xy,y^2), actual Gamma=Z^3 and

    H(t)=[[1,-1,t],[-1,3-2t,-1],[t,-1,1]],
    p=(x^2-xy+y^2)^2,   -1/2<t<1 exactly for H(t)>0.

The full integer affine family is H(0)+Z C with C=[[0,0,1],[0,-2,0],[1,0,0]]. Its Frobenius Gram is [6], so tau=6 and B_int=[1]. With reference H_0=H(1/4), t=1/4 and delta=0, the primary unit ball contains exactly the integers 0 and 1. They give H(0), which is integral positive, and H(1), which is singular and is rejected. The squared Frobenius distance to H(0) is 6/16. Its six units are the signs of f(1,0), f(0,1), f(1,1), so the complete original reader recovers the grade-two A2 shell. The same calculation handles the written scaling a[[2,-1],[-1,2]] at binary-large a. This is a recognizable calibration already solved by the one-direction processor, not a new hard-input family.

A second calibration uses an ordinary positive even integral rank-eight lattice and the source S={x:q(x)=2 mod12}. Use all raw homogeneous cubics, of dimension P=binom(10,3)=120. The actual value lattice is acquired by the published quadratic-congruence block DP and total-degree-three Newton closure at numerical modulus12. Empty sources are handled explicitly; a nonempty source contains an affine12-grid, so its cubic values have full rational rank. The written rational kernel

    K(x,y)=b(x,y)^3/6-q(x)q(y)b(x,y)/24                  (10)

is integral on every pair of source values: q(x)/2 and q(y)/2 are 1 modulo6, while b^3-b is divisible by6 for every integer b. In harmonic coordinates its cubic coefficient is 1/6 and its q-times-linear coefficient is

    1/[2(N+2)]-1/24=1/120 at N=8,

both strictly positive. Thus (10) is positive definite on the full cubic feature space, and its pure value is q(x)^3/8. Transport its rational raw Gram through the ACTUAL value basis; pairwise integrality makes the transported Gram H an acquired positive integral matrix. Every actual grade-two tag is an H-unit. A full cubic projective consistency check recovers its original primitive line, and the original test q=2 rejects false unit lines. No saturation or exact finite-shell acquisition is used.

For a concrete occupied source, take E8=D8 union(D8+(1/2,...,1/2)), with D8 the integer vectors of even coordinate sum. It is even integral of covolume one, and its first grade is two: nonzero integer words have squared norm at least two and half-integer words at least 8/4. The explicit word (1,1,0,...,0) shows occupancy. An actual lattice basis transports the construction to original integer coordinates. This fixed-rank control is not a growing-rank coverage assertion.

There are nonzero rational cubic Gram identities: Sym_120 has dimension7260, whereas homogeneous sextics in eight variables have dimension binom(13,6)=1716. Acquire a nonzero integer identity C by the same exact map (1). With sigma=1/tr(H^-1), B=sum_ij |C_ij| and eta=min(1,sigma)/(4(B+1)), the source-derived reference H_0=H+eta C is positive and has Frobenius distance less than1/4 from the known integral H. Its identities are unchanged. Since the Frobenius correction content g is a positive integer, H lies in the searched radius tau=g. This supplies a strict, explicitly acquired passing reference for the full correction-space algorithm; it does not assert such proximity for arbitrary banks.

## 6. Prior work, exact advance and remaining condition

[ALL_METRICS_AND_ONE_WITNESS_CONTINUATION.md](../../research-audits/global-unconditional-audit-2026-12-06/ALL_METRICS_AND_ONE_WITNESS_CONTINUATION.md) (SHA256 35b26a869262eea52bb3c19cf4a25e769f808b34f1ba79190cb02fc491377c01) and [METRIC_SELECTION_COST_AUDIT.md](../../research-audits/global-unconditional-audit-2026-12-06/METRIC_SELECTION_COST_AUDIT.md) (SHA256 ebdb904ed2f66ca11b05a0ee2a4d67dc0b0d4dfaaf0b487b6b0e401a61228a89) distinguish global metric reductions, numerical index prices, entering-word contact and physical versus scalar theta information. They do not supply the particular affine lattice of Gram completions searched here. None of their original-word obligations is bypassed by (1)--(7).

[ONE_VERONESE_IDEAL_DIRECTION_AND_EXACT_INTEGRAL_POSITIVE_METRIC_ACQUISITION.md](../../research-audits/global-unconditional-audit-2026-12-06/ONE_VERONESE_IDEAL_DIRECTION_AND_EXACT_INTEGRAL_POSITIVE_METRIC_ACQUISITION.md) (SHA256 0c678f0381790dbf1a28cd0948d93ef613d0a07cf8ea29e491c9e2be36f74e8c), decides every member of one acquired correction line without a proximity restriction. The present construction instead searches all simultaneous identity directions in an explicitly normalized ball, possibly of QP ordinary rank. It does not dominate that complete one-dimensional interval algorithm. The [A2 note](../../research-audits/global-unconditional-audit-2026-12-06/NONANNIHILATING_VERONESE_CORRECTION_AND_AN_EXACT_A2_UNIT_METRIC.md) supplies its complete calibration. The actual congruence-module acquisition uses the [AFFINE_GRADE_TWO_HARMONIC_KERNELS_AND_ACTUAL_CONGRUENCE_VALUE_LATTICES.md](../../research-audits/global-unconditional-audit-2026-12-06/AFFINE_GRADE_TWO_HARMONIC_KERNELS_AND_ACTUAL_CONGRUENCE_VALUE_LATTICES.md); no Gaussian normalizer supplies that lattice.

[FINITE_INDEX_COEFFICIENT_DECODING_AND_POSITIVE_COMPLETION_COSTS.md](../../research-audits/global-unconditional-audit-2026-12-06/FINITE_INDEX_COEFFICIENT_DECODING_AND_POSITIVE_COMPLETION_COSTS.md) (SHA256 740de51d5601fe5171c6840c7a64387dae07ff62fb6a2bdd3ff23317e34f59f8) already records exact original-scale uses of the integral radius-one decoder. That imported quantum decoder is not new here. The new composition is its use on the ACTUAL integer Gram-identity lattice, together with the perpendicular offset, content-restored radius, finite output bound, positivity filter and original-tag reader.

The [closed radius-one chapter](CLOSED_RADIUS_ONE_LIST_DECODING.md) proves the absolute-radius contract, including boundary points, advice acquisition and affine offsets; the [integral decoder](INTEGRAL_DECODER.md) and [bootstrap](DUAL_GAUSSIAN_BOOTSTRAP.md) establish its earlier quantum ingredients. These are an exposition of the primary algorithm. The new composition in this chapter is the correction-lattice search and its complete original-tag readout. Its nearby protecting-completion condition is not replaced by a finite-shell or covariance oracle.
