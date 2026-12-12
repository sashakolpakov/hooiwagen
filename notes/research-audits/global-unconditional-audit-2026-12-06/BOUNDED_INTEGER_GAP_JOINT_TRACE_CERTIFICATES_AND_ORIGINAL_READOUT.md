# Bounded integer-gap joint trace certificates and original readout

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

A polynomial inequality valid on actual lattice words need not be valid on the surrounding continuous cap. This note permits such inequalities in a finite joint-trace certificate class. Explicit coefficient budgets replace the continuous-node compactness argument. A fixed identity at the incumbent energy makes these bounded classes genuinely nested as the tested energy decreases. The resulting compatible metric is acquired by a bounded rational algorithm, with complete original-word readout when its determinant gate passes.

The arithmetic inequalities and their acquisition are explicit. A budget, a certificate degree, and a first-bearing passing branch are still substantive parameters. No statement that every singleton first-shell chamber has a small certificate is inferred.

## 1. Actual source, features and lattice-valid cuts

Let K=Q(zeta_(2N)), N>=2 dyadic, and R=Z[zeta_(2N)], with the normalized trace convention. An attained rational affine lattice L is supplied in actual integer coordinates. Its rational physical coordinate space has dimension d>=1, its unchanged original objective is

    q(y)=E+(y-p)^t G(y-p),     G=G^t>0, E>=0,             (1)

and its injective rational affine packing is Y:Q^d -> K. Keep the exact inverse of Y on its rational image. The physical cap is

    C_U={y in P:q(y)<=U},     0<=U<=Umax,                 (2)

where P is a written rational polytope. The incumbent Umax is written and positive; its word may lie outside this branch. There is no assumption that C_U has interior or contains an actual word. Exact affine equalities may be eliminated before the construction. Dimension-zero sources are checked directly.

Supply a nonconstant g in K[X] of degree D>=1, a field center z, and T>=1. Put e=DT and u=T+1. Choose an independent certificate order s>=e and set

    D0=Nu,       W=binomial(d+s,s).                       (3)

The larger order s controls a physical SOS representation, not the final quantum coefficient rank. With v_s(y) the column of all real monomials of degree at most s, the ordinary coefficient column

    a(y)=coeff(1,bar(g(Y(y))-z),...,bar(g(Y(y))-z)^T)
        =F v_s(y)                                       (4)

has a rational D0-by-W matrix F, with zero columns above degree e. All expanded coefficients are charged.

Supply a finite written list h_1,...,h_m of rational polynomials of degree at most 2s, with certified

    h_j(y)>=0   for every y in L intersect C_Umax.        (5)

They may be negative at real points of C_Umax. No physical strict point or value h_j(c)>0 is required. One fully source-computable family comes from affine readings ell that are integer-valued on L: in actual integer source coordinates their constant and linear coefficients are integers, which is an exact rational test. For every written integer k,

    h_(ell,k)=(ell-k)(ell-k-1)>=0 on L.                  (6)

These are the familiar adjacent-integer gap inequalities. Every finite selection is valid, without knowing any word. Products of such gaps, nonnegative powers, and actual nonnegative affine clauses of P are also valid on L intersect C_Umax. The expanded product list, degrees and sign derivations are paid; no unbounded hierarchy or general positivity oracle is invoked.

If n_r readings have a proved first-word range [-B,B], a list containing all their gaps with -B-1<=k<=B has O(n_r(B+1)) entries. Its numerical B is charged. The inequalities remain valid on all lattice words, including words outside that range; the bounded range is used only to price this optional complete scalar-grid list. The short integral reading bank in the singleton-chamber construction supplies polynomial numerical n_r,B on its declared successful preprocessing event. A large binary range is not treated as a polynomial list.

## 2. One fixed coefficient identity and monotone constraints

Let J0 be the simultaneous scalar rotation on the u raw coefficient tracks. A rational symmetric Q_D satisfying

    J0^t Q_D J0=Q_D                                   (7)

is the normalized-trace realization of one K-Hermitian inverse metric. Its evaluation mean is Psi_Q(y)=a(y)^t Q_D a(y). For a positive Q_D, this is the mean over all N embeddings of the squared local evaluation operator norms of the same original word.

Introduce nonnegative scalars lambda,mu_1,...,mu_m and a symmetric W-by-W matrix Z. Use the fixed identity

    1-Psi_Q(y)+lambda[(1+q(y))^s-(1+Umax)^s]
                      -sum_j mu_j h_j(y)=v_s(y)^t Z v_s(y).       (8)

All its rational affine coefficient equalities, as well as (7), are independent of the queried grade. Z is not required to be positive. At grade U require instead

    S_U=Z+lambda Delta(U) e0 e0^t >=0,
    Delta(U)=(1+Umax)^s-(1+U)^s,                         (9)

where e0 selects the constant monomial. This is equivalent to a sum-of-squares certificate for

    1-Psi_Q+lambda[(1+q)^s-(1+U)^s]-sum_j mu_j h_j.

For every actual word y in L intersect C_U, (5), q(y)<=U and S_U>=0 imply Psi_Q(y)<=1. Nothing in this implication requires (5) on real nonlattice points.

Choose a written rational budget M and impose

    0<=Q_D<=M I,       -M I<=Z<=M I,
    0<=lambda<=M,      0<=mu_j<=M.                      (10)

The comparisons on matrices are semidefinite comparisons. There is no independent upper bound on S_U: its norm is automatically at most M(1+Delta(0)), whose binary height is paid. These bounds are unchanged with U. Since lambda>=0, lowering U adds a positive semidefinite matrix in (9). Therefore the complete bounded feasible classes are nested exactly. In particular no energy adjustment can violate a separate auxiliary-Gram budget.

## 3. An explicit strict baseline and admissible budget

There is a rational positive definite Gram C on the full degree-at-most-s monomial space such that

    (1+q(y))^s=v_s(y)^t C v_s(y),       C>0.             (11)

Indeed rational LDL writes q=E+sum_i d_i w_i^2 with d_i>0 after an invertible rational affine substitution. Expanding (1+E+sum d_i w_i^2)^s gives a positive coefficient for every squared monomial w^(2 alpha), |alpha|<=s. The induced invertible substitution on the full polynomial space preserves positive definiteness. This construction uses no square roots. Let c0>0 be a rational lower bound for its least eigenvalue, for example det(C)/(tr C)^(W-1).

Each h_j has an explicit rational symmetric Gram H_j on v_s: split every monomial into two factors of degrees at most s and use half the coefficient at off-diagonal entries. The H_j need not be positive. Let B_j>=||H_j||op and R_F>=||F^t F||op be rational absolute-entry norm bounds. Define

    lambda0=1/[4(1+Umax)^s],
    t=lambda0 c0/[4(1+R_F)],        Q0=t I.              (12)

For m>0 choose, for example,

    mu_(j,0)=lambda0 c0/[16m(1+B_j)]>0.                (13)

With no h_j the sum below is absent. Set

    Z0=lambda0 C-t F^t F
           +(1-lambda0(1+Umax)^s)e0e0^t
           -sum_j mu_(j,0)H_j.                         (14)

This satisfies (8) exactly. Since t R_F<=lambda0 c0/4 and sum_j mu_(j,0)B_j<=lambda0 c0/16,

    Z0 >= (lambda0 c0/2)I+(3/4)e0e0^t >0.             (15)

All mu_(j,0),lambda0,t are strictly positive. Consequently S_(U,0)>=Z0>0 for every 0<=U<=Umax, regardless of the signs of h_j away from lattice words.

Acquire a rational B_Z>=||Z0||op. An explicit sufficient minimum budget is

    M0=4[1+t+lambda0+sum_j mu_(j,0)+B_Z].               (16)

The theorem applies to any written rational M>=M0. Every baseline variable is strictly inside (10), with uniform slack. All entries of C,F,H_j,Z0 and all logarithmic bounds have polynomial height in W,N,u,s,m and the written input. The parameter log(2+M), not the numerical M, is charged. No uniform bound on the size of an unknown useful certificate is inferred from this baseline.

## 4. Compact optimum and finite rational optimization

For each U the feasible set of (7)–(10) is compact, with nonempty relative interior. Optimization is over the real scalar extension of the rational equality space. Mixing with the strict rational baseline makes rational feasible certificates dense near its optimum, so this real supremum is the relevant one for the rational supplier. Let OPT_M(U) be its maximum det Q_D. The baseline gives ell=t^D0<=OPT_M(U), while Q_D<=MI gives OPT_M(U)<=M^D0. Thus any maximizer has least Q eigenvalue at least

    lambda_star=ell/M^(D0-1).

Adding the uniform bound

    Q_D>=delta I,       delta=lambda_star/8             (17)

preserves the optimum and leaves the baseline strict. It is the same bound at every grade. Singular Q is never inverted.

Eliminate (7) and (8) by exact rational linear algebra. Use rational coordinates on this fixed affine equality space, with the baseline as origin. Its coordinate and inverse-coordinate maps have polynomial height. A zero-dimensional equality space is tested directly. Otherwise (10) gives a rational enclosing radius R_out of polynomial logarithmic size.

There is a known uniform relative-coordinate radius rho0>0 about the baseline satisfying (9), (10), (17) strictly. Use the positive gaps in (12)–(17) and rational upper bounds for the associated linear maps. For (9), the operator variation is bounded by that of Z plus Delta(0) times the variation in lambda. This single bound covers every grade. No real cap node, lattice word, occupied center or numerical inverse-radius enumeration is used.

Fix rational 0<eta<=1/4 and put a=eta/(8D0). Mix any unknown optimal full certificate x_* with the known strict baseline x_0. Convexity gives a feasible relative-coordinate ball of radius a rho0 around (1-a)x_*+a x_0. If C_Q bounds the Q operator variation per coordinate displacement, the smaller radius

    h=min{a rho0/2, a lambda_star/(2C_Q)}               (18)

ensures Q>=(1-3a/2)Q_* throughout the ball. Hence every point in it has determinant greater than (1-eta)OPT_M(U). Its center is not required by the algorithm. The logarithms of R_out and 1/h are polynomial in all charged dimensions, written heights and log(1/eta).

At a rational query, exact symmetric elimination checks all matrix inequalities and supplies rational negative quadratic witnesses when a check fails. Scalar checks are rational. A query passing these constraints but with det Q_D<b yields the valid central determinant cut

    tr(Q_D^(-1) X_D)>=D0.                              (19)

It follows by matrix AM–GM for every target with determinant at least b. The auxiliary-coordinate components of this cut are zero. The bounded rounded rational ellipsoid engine therefore returns an exact feasible certificate or reports that the target contains no radius-h ball. In the latter case b>(1-eta)OPT_M(U). The imported finite-bit contract is the one fully developed in the polynomial-degree edge-separation proof; it is not a decision oracle for exact emptiness or general SDP optimization.

Bisect [ell,M^D0], retaining the feasible lower witness, until the width is at most eta ell. The returned compatible rational matrix obeys

    (1-2eta)OPT_M(U)<=det Q_D<=OPT_M(U).                (20)

Ambiguous threshold answers need not be monotone. The witness invariant and the known-ball implication prove (20). The classical bit cost is polynomial in W,N,u,s,m, expanded coefficients, original heights, log(2+M) and the written accuracy bits. There is no numerical loop in M, a small eigenvalue or a small physical radius.

## 5. Exact actual module and original-word reader

Acquire the whole-source coefficient module

    Lambda_g_un={P0 in K[S]:deg P0<=T,
                         P0(g(Y(L))) subset R}.        (21)

This is integrality on the actual unbounded affine source. Nonconstant composition is formally injective on an infinite actual lattice line. The total-degree-e Newton simplex in actual integer source coordinates, followed by its integral coefficient dual, gives a full native-rank-u module. Its generic classical cost is

    (d+N+e+1)^O(e+1) poly(original written height).      (22)

The physical SOS order s does not enlarge this arithmetic bank. If the packed source is a supplied unary fractional ideal, the general q-ordering degree-e module and exact substitution preimage give the separately known polynomial numerical-degree acceleration.

The feature (4) uses the centered variable S=g(Y)-z. Translate the acquired coefficient module before forming its Gram or calling the canonical algorithm:

    tau_z P(S)=P(S+z),
    Lambda_g=tau_z Lambda_g_un
      ={Pc:deg Pc<=T, Pc(g(Y(L))-z) subset R}.

The inverse transport is P_old(T)=Pc(T-z), so Pc(g(Y)-z)=P_old(g(Y)). If C_z is the ordinary rational matrix of this field translation and A_un is the acquired unshifted basis, use A_Lambda=C_z A_un. Its actual Gram is A_Lambda^t H_D A_Lambda; equivalently the unshifted metric is C_z^t H_D C_z. The translation has field and ordinary determinant one, so the raw determinant is unchanged, although the basis and metric coordinates must be transported. Its binomial coefficients and powers of the written center have polynomial numerical-degree and written-height cost. All later occurrences of Lambda_g refer to this centered module.

Let K_Lambda=(det A_Lambda)^2. For the acquired Q_D invert exactly to H_D. Its actual ordinary determinant is

    D_M(U)=K_Lambda/det Q_D.                            (23)

For every actual word y in L intersect C_U, the lattice-valid certificate gives Psi_Q(y)<=1. Arithmetic–geometric mean then bounds by one the geometric mean of its local squared evaluation operator norms. This is a same-word product bound, without a separate continuous local factor.

If D_M(U)<1, the entire canonical prefix of squared slopes below one is nonzero and vanishes on all those actual words. For a nonzero evaluation on a semistable constituent, quotient by its saturated kernel. The rank-one quotient's squared scale is at most the constituent's slope, and its integral ideal image has squared scale at least one. The product operator bound contradicts slope below one. After a term is killed, evaluation descends to the orthogonal quotient without increasing any local operator norm; induction gives the entire prefix. This is the established product-height evaluation argument.

A nonzero centered coefficient polynomial Pc from this prefix gives a nonzero Pc(g(X)-z) of degree at most e. Equivalently translate back to P_old(T)=Pc(T-z) in Lambda_g_un and factor P_old(g(X)). List all field roots, invert Y exactly, and check actual source membership, the original clauses and admissibility, the original-word nonzero condition, and q(y)<=U. Every nonzero actual word in the processed cap is recovered on the charged canonical-filtration success event. All false roots, constants and empty inverse fibers are paid. A passing cap contains at most e source words counting zero, whether or not its continuous body is large.

## 6. Original-grade search and total cost

Handle objective zero directly before the positive-grade search. In (1) it is possible only when E=0, at the unique real point y=p. Test that point exactly for source membership, original admissibility and original-word nonzeroness. An admissible nonzero word there already minimizes the original objective. If no such word is admitted, all admissible grades are positive; ordinary homogeneous SVP excludes its sole zero word. The nonzero condition is kept separate from the objective value on an affine source.

The fixed budget construction gives a truly monotone optimum: lowering U preserves every certificate with the same Q_D,Z,lambda,mu. Therefore

    D_M^*(U)=K_Lambda/OPT_M(U)

is nondecreasing. Formula (20) gives D_M^*(U)<=D_M(U)<=D_M^*(U)/(1-2eta). Clear source grade denominators in an actual integer parametrization, including affine terms and the written incumbent energy. This gives an integer upper index Kmax of polynomial binary length, even when the incumbent is outside the branch.

Use the standard bounded grade bisection, from a declared YES sentinel at zero to a NO sentinel at Kmax+1. At each queried positive grade YES means an exact certificate with (23)<1. All other answers are NO. There is no need to decide continuous emptiness or acquire a strict physical point. If

    D_M^*(mu)<1-2eta                                   (24)

on a first-bearing branch, every queried grade at or below mu is YES. Every encountered NO is then above mu, so the final consecutive lower YES is at least mu and has a stored certificate. Run the canonical reader only there. If the final index is the zero sentinel, return no candidate from this branch. No completeness conclusion is asserted on an unpromised branch.

The equality-space basis, budgets, source module, auxiliary list and baseline are fixed before this search. Each query has polynomial binary height. There is one final quantum call of native rank u=T+1 per branch, with the developed cost

    exp(O(u^4 log^2(2N)+u^8))
              poly(acquired heights,log(1/delta_fail)). (25)

All classical metric and arithmetic costs remain separate. At fixed u, certificate order s=O(log n), polynomial physical/field/list dimensions and polynomial log(2+M), both W and the generic module count are strict quasipolynomial in n, with a fixed polynomial exponent on separate original binary height. A bounded chamber, cut-list or budget portfolio is processed at its full written size and receives a corresponding completeness-confidence allocation. No test of useful capture or hidden finite-shell enumeration is introduced.

## 7. What this gives for the singleton chamber bank

The published [biased-isolation singleton bank](BIASED_INTEGRAL_ISOLATION_AND_SINGLETON_FIRST_SHELL_CHAMBERS.md), Sections 1 and 5, acquires a polynomial list of normalized chambers. On its declared preprocessing and isolation event, at least one chamber meets the original first shell in exactly one word after root normalization. This is coverage of one original first, not a claim that the chamber bank covers the full original cap or selects each specified first. Its acquired integral dual readings have a polynomial first range; all frame transports retain the exact original objective. Thus (6), and any explicitly enumerated bounded-degree products selected from them and its rational chamber clauses, are legitimate input-derived cuts for this processor. Trying every chamber and every written budget is paid. The original scalar packing and actual unbounded coefficient module remain the ones from the source.

This is a valid cap-sensitive metric supplier without the continuous-validity restriction of the preceding SOS proof. It does not show that a particular small s or polynomial-bit budget passes on that occupied chamber. Singleton occupancy is a statement about actual points; it does not itself give a bounded-degree polynomial identity (8). An actual passing certificate, if acquired, now has a complete original reader and an exact monotone-energy implementation.

In particular the universal scalar-gap list must not be advertised as a new universal certificate theorem. The established all-level grid-SOS boundary already treats every adjacent-integer gap on certain primitive cosets and proves degree lower bounds for specified quadratic-module and preordering refutations. That whole-coset statement does not automatically apply to added source-built singleton chambers, nor does geometric singleton formation overturn it. The measured bounded class here is a different algorithmic interface, with all additional cuts and budgets explicit.

## 8. Predicates valid only on a retained target subset

The same algorithm supports a fixed target subset A of the actual source L intersect C_Umax, without enumerating A. Replace (5) by a proof that every h_j is nonnegative on A. The algorithm, budgets, baseline, equality space, optimization and energy nesting are unchanged: none of their constructions used actual target points or the sign assumption. The sign assumption is invoked only when evaluating the certificate at a protected word.

At a passing grade U, the complete prefix therefore vanishes on every word of A intersect C_U. The final root list contains every nonzero protected word and contains only original words passing the membership, clause and energy checks. It need not contain every other cap word. The cardinality conclusion is |A intersect C_U|<=e, counting zero if present, rather than a bound for the full cap. The listed roots are not required to be recognized members of A. If A contains one original first and (24) holds at its grade, the least verified candidate has the original minimum. All-tie output requires coverage and passage for each tie.

This applies to finitely many quadratic first-word predicates. Here a first means a nonzero minimum of the original homogeneous lattice, even when the current branch has affine coordinates. For an affine or constrained original optimization problem, the move must preserve that original admissible domain before optimality gives the sign below; preservation of the ambient lattice alone is insufficient. Let a be a written injective rational linear map preserving the original lattice and let u be an original lattice word. For every original first x with ax+u nonzero,

    h_(a,u)(x)=q(ax+u)-q(x)>=0.                         (26)

No inequality (26) is asserted at its exceptional zero-preimage. For each written pair, solve ax+u=0 exactly. There is at most one rational solution because a is injective. Check its original membership, nonzeroness and written energy bounds, and place every valid solution in a separate original candidate pool. Define A as the original firsts in the branch excluding this finite pool. Every predicate (26) is valid on A. If an excluded word is a first, the pool already supplies the minimum; otherwise A retains every original first in the branch. Thus no polynomial disjunction is required. One does not claim the SOS inequalities protect the excluded firsts.

The move list and its construction are separately charged. An unbounded family of translations, a numerical-height enumeration, or an unknown rank-k CVP routine is not imported by this corollary. If an independently priced finite move portfolio is supplied, its quadratic coefficient arrays are explicit and fit s>=1. Products are allowed only when their original-target nonnegativity is proved and their total degree/list size is paid. The target subset and predicate list must be fixed across the searched grades; changing them adaptively requires a separately priced search argument.

## 9. Predecessors and precise scope

The exact arithmetic inequalities (6), their full real-locus interpretation, and scoped SOS degree limits are in the published [all-level grid-SOS boundary](ALL_LEVEL_GRID_SOS_BOUNDARY.md). Sparse complete integer-interval equations and the distinction between finite zero sets and affordable original readout are developed in [integer-interval sparse tensor certificates](INTEGER_INTERVAL_SPARSE_TENSOR_CERTIFICATES.md). These are antecedents, not new ingredients.

The reviewed [higher-degree joint-trace proof](HIGHER_DEGREE_JOINT_TRACE_CERTIFICATES_ON_ORIGINAL_CONVEX_CAPS.md), source SHA256 040360c5babfd0a5b57d384d1b0e8d0afb1fe5fe17dad187f7b412cd9759ccfc, supplies the positive radial Gram and the existing continuous-valid certificate processor. Its [predecessor joint-trace v2](JOINT_TRACE_METRICS_ON_ORIGINAL_AFFINE_CAPS.md) is 54f3f15033875df453b087732a4df3fb4353ae28dccd3fb6852d1c96a49591ca; the [holomorphic composition reader](HOLOMORPHIC_FEATURE_METRICS_ON_ORIGINAL_CONVEX_CAPS.md) is 1acbc52cd4305f1ddc850460d9ea0a0994c733ddaa0fbb0d209f5665797403c7. The rational finite-cut contract is the [polynomial-degree edge-separation proof](POLYNOMIAL_DEGREE_RECTANGLE_METRICS_BY_EXACT_EDGE_SEPARATION.md), source6bbc499c, based on the explicitly priced rounded ellipsoid theorem. The actual unbounded-source module and the complete product-height prefix are inherited and spelled out above.

The increment is explicit bounded optimization with lattice-valid cuts, an independently priced SOS order, and the fixed-Umax compensated Gram that preserves budgeted energy nesting. It supplies neither a general positivity oracle nor an automatic passing class. The construction can express finite-cap arithmetic gains unavailable to a continuous-cap certificate; a proposed control must prove that gain and pay its original reader separately.
