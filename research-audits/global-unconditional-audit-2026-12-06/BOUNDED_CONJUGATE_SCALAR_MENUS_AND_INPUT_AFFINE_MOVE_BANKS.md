# Bounded conjugate scalar menus and input affine-move banks

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. This develops a complete bounded acquisition operation. It combines the public scalar-menu decoder with conjugate-linear fibers, then optimizes a rational Schur lower bound directly. A fully input-derived bank of small-rank affine comparisons supplies valid first-only cuts. The operation is conditional on a stated positive linear-objective margin; no universal margin on an occupied singleton chamber is proved.

## 1. Actual source, linear tags and scalar fibers

Let K=Q(zeta_(2n)), n>=4 dyadic, R=O_K, sigma(zeta)=zeta^5 and E=Q(i). Take 1<=h<=n/2. The original unary source is a written weighted fractional ideal I. An acquired frame F in I gives V=F^(-1)I containing R; its objective remains q(u)=q_I(Fu). Fix one of the actual biased-isolation chambers, using its exact coefficient inequalities and the original energy q<=U. All finite portfolios below are tried explicitly; no occupied chamber index or first word is supplied.

Put T_h(u)=(u,sigma u,...,sigma^(h-1)u)^t and acquire

    Gamma=span_R{T_h(u):u in V}                        (1)

by applying the tag to an ordinary basis and closing under the scalar mark. This costs polynomially many bit operations in n,h and the written source. The module has native rank h: the kernel of a nonzero order-l sigma-difference operator has E-dimension at most l, and h<=n/2. Thus no nonzero row of the h readings vanishes on V.

Fix a written invertible row matrix L in GL_h(K) and totally positive base weights d_i in K^+, 1<=i<=h. They are chosen before the energy search. They may be acquired by any priced source-only finite rule, such as the identity rows or the inverse of the explicit Vandermonde matrix (zeta^(j5^i))_(0<=i,j<h). Different choices are counted as different trials. No favorable row basis is assumed to exist merely because its finite list is supplied.

For row l_i define the actual ideal and its squared scale

    J_i=l_i Gamma,
    g_i=(N J_i)^(2/n) GM(d_i)>0.                      (2)

Every scalar equation l_i T_h(u)=y has an E-affine solution space of dimension at most h-1. Rational elimination and intersection with the original V by normal forms therefore give an empty fiber or an affine lattice of ordinary rank at most2(h-1). Original CVP, including the perpendicular offset, minimizes q on it; if it contains zero use the corresponding nonzero SVP. Rank-zero cases are checked directly. The physical inverse is multiplication by the original F, with exact original membership and nonzero checks.

This is the replacement for polynomial root factoring in the public [polynomial value-ideal and scalar-menu theorem](../dyadic-single-row/POLYNOMIAL_VALUE_IDEALS_ON_ORDINARY_AFFINE_SOURCES_AND_SCALAR_BALL_READOUT.md). Its scalar-menu coverage proof applies, but its polynomial-fiber proof is not silently imported. The small-kernel argument and the fixed-dimensional original terminal are those of [small physical fibers of conjugate readings](../dyadic-single-row/SMALL_PHYSICAL_FIBERS_OF_LAST_QUOTIENTS_OF_CONJUGATE_READINGS.md).

## 2. The disjunctive reader, with no high-rank quantum call

Suppose a positive Hermitian value matrix Qval on (1,T_h) has direction block

    B=L* diag(lambda_i d_i) L,     lambda_i>0 rational. (3)

Write Qval=[[a,b*],[b,B]], c=-B^(-1)b and s=a-b*B^(-1)b. Assume its mean evaluation is at most1 on a fixed protected set of original words. Let S in K^+ be a written scalar satisfying

    Qval-diag(S,0_h)>=0.                              (4)

Then s>=S at every embedding. In particular

    sum_i lambda_i q_(d_i)(l_i T_h(u)-l_i c)
       <=1-av(s)<=1-av(S).                            (5)

Choose rational lower bounds 0<ell_i<=g_i. The rational gate

    Phi:=av(S)+2 sum_i lambda_i ell_i >=1              (6)

ensures that every protected word satisfies at least one closed scalar inequality

    q_(d_i)(l_i T_h(u)-l_i c)<=2g_i.                   (7)

If all inequalities failed, their positive lambda-weighted sum would exceed2 sum lambda_i g_i, contradicting (5)--(6). Run the complete unary arbitrary-center2g decoder on each actual J_i at center l_i c. For each scalar label solve the physical fiber from Section1 and minimize the original objective. This is a UNION of h scalar lists; no Cartesian product or tuple matching is needed.

If a fiber contains an original first, optimizing the entire original fiber is safe even if its minimizers leave the auxiliary chamber. All returned words are genuine original competitors. The operation recovers an original minimum whenever its protected set contains one. It does not promise to enumerate all higher-grade protected words in positive-rank fibers. All-tie coverage requires the separately stated chamber coverage and complete minimum ties inside each admitted fiber.

Only unary quantum decoding is used after the metric is acquired. At h=O(log^2(2n)), all ordinary fiber costs2^O(h) and the h unary calls are strict quasipolynomial, with a fixed polynomial original-height exponent. No canonical-filtration call of native rank h or h+1 is necessary.

The exact scale data satisfy g_i^n=(N J_i)^2 N_(K/Q)(d_i), a positive rational of polynomial written height. Rational bisection with exact power comparisons gives lower ell_i and upper G_i with

    (1-epsilon)g_i<=ell_i<=g_i<=G_i<=2g_i.             (8)

Only logarithmic precision is paid. First compute coarse upper G_i within factor2, then fix the finer lower-bound precision. In a budget lambda_i<=M and for a desired additive objective tolerance delta, choosing epsilon<=delta/[64M(1+sum_i G_i)] makes the replacement of all g_i by ell_i lose at most delta/32 in Phi, uniformly over the entire class. There is no algebraic compositum or exact comparison of sums of radicals.

## 3. The bounded compensated class

Fix the actual chamber, an incumbent upper energy Umax, a rational positive original quadratic q, and a finite written list of polynomial predicates h_j. Their signs are proved nonnegative on a FIXED retained target subset of original words through Umax in this branch. They need not hold at nonintegral points or on other original cap words. Zero-preimage exceptions for first-only comparisons are pooled before choosing this subset.

Fix an independent physical SOS order r>=1, with deg h_j<=2r, and v_r the full monomial column through r. Write W=binom(n+r,r). The mean evaluation Psi_Q of (1,T_h) is quadratic in the original physical coordinates. Its rational ordinary trace representation is affine-linear in Qval.

Use variables Qval, S, lambda_1,...,lambda_h, a radial multiplier nu, cut multipliers mu_j and a symmetric W-by-W Gram Z. Impose the EXACT coefficient identity

    1-Psi_Q+nu[(1+q)^r-(1+Umax)^r]-sum_j mu_j h_j
                       =v_r^t Z v_r.                  (9)

All coefficient equalities, the structural relation (3), and field-conjugation compatibility are fixed before energy search. At a trial U<=Umax impose

    Z_U=Z+nu[(1+Umax)^r-(1+U)^r] e0 e0^t>=0,          (10)
    Qval>=0,  S>=0,  Qval-diag(S,0)>=0,
    0<=lambda_i,nu,mu_j<=M,
    Q_D<=M I,  S_D<=M I,  -M I<=Z<=M I.               (11)

Here Q_D and S_D are their rational ordinary compatible matrices. All these are rational LMIs in a fixed rational equality space. M is an explicit written positive bound, not a numerical enumeration parameter. There is no separate upper bound on Z_U. Consequently the classes are nested as U decreases, including their budgets and the menu Schur condition.

On a protected word in q<=U, (9)--(11) imply Psi_Q<=1. A member with Phi>=1 and positive lambda_i and Qval is therefore a complete menu certificate by Section2. The inequality Phi>=1 is NOT imposed while constructing a Slater baseline. It will be tested only on a returned feasible point.

## 4. A uniform strict baseline without assuming a passing menu

The [existing radial Gram proof](HIGHER_DEGREE_JOINT_TRACE_CERTIFICATES_ON_ORIGINAL_CONVEX_CAPS.md) supplies a rational C>0 with v_r^t C v_r=(1+q)^r and a rational 0<c0<=lambda_min(C). Each h_j has an explicitly written symmetric coefficient Gram H_j. Let B_j>=||H_j||, and put

    nu0=1/[4(1+Umax)^r],
    Bbar=L*diag(d_i)L,
    Qbar=diag(1,Bbar)>0.                              (12)

Let R_F be a rational upper bound for the operator norm of a coefficient Gram of Psi_(Qbar), obtained from its exact rational linear feature matrix. Choose

    t=nu0 c0/[4(1+R_F)],
    Q0=t Qbar,  lambda_i0=t,  S0=t/2,
    mu_j0=nu0 c0/[16m(1+B_j)]                         (13)

when there are m>0 cuts; omit the last variables when m=0. Define Z0 by (9). The same direct Gram subtraction as in the bounded processor gives

    Z0 >=(nu0 c0/2)I+(3/4)e0e0^t>0.                 (14)

Also Q0-diag(S0,0)=t diag(1/2,Bbar)>0. Thus the class WITHOUT Phi>=1 has a strict point for every U, independent of all predicate signs on real points. Choose M>=M0, where M0 is any explicit rational number exceeding four times one plus upper bounds for all the displayed matrix norms and positive scalar coordinates. This leaves strict room in every upper budget.

Solve the rational coefficient equalities once and use rational coordinates in their attained affine space. The baseline eigenvalue bounds, scalar slacks and operator norms of the coefficient maps give a written radius rho>0 around this point that lies in every class (10)--(11). For (10), use the largest multiplier Delta0=(1+Umax)^r; hence this radius is uniform in U. Standard rational minor bounds for the equality coordinates show that log(1/rho) and all matrix heights are polynomial in W,n,h,r, the cut count and input bits. The same bounds include the written L,d_i and log M. No real cap interior, unisolvent physical points, or finite-shell enumeration occurs.

If desired, explicit small floors may be inserted and charged relative to this baseline. They are unnecessary below: a final rational mixture with this baseline gives positive Qval and all lambda_i at a controlled objective loss. No Slater condition for the PASSING gate is asserted.

## 5. Bounded rational maximization of the linear gate

The class (9)--(11) is compact, nonempty and convex in its fixed equality coordinates. Maximize the RATIONAL LINEAR functional Phi in (6). It is bounded by

    0<=Phi<=Pmax:=M+2M sum_i ell_i.                   (15)

Exact rational linear tests and rational LDL witnesses separate every violated constraint in (10)--(11). A proposed objective threshold is another rational halfspace. The bounded finite-precision ellipsoid contract is the same one already proved in [polynomial-degree exact-separation proof](POLYNOMIAL_DEGREE_RECTANGLE_METRICS_BY_EXACT_EDGE_SEPARATION.md); it needs a known interior ball for promised success, not a generic exact feasibility oracle.

Here is the required ball near an optimum. Let x* maximize Phi and x0 be the baseline. For rational 0<delta<1, put eta=delta/[64(1+Pmax)] and x_eta=(1-eta)x*+eta x0. The equality-coordinate ball of radius eta rho around x_eta stays in the class by convexity. Its center loses at most delta/64 in objective. Bound the Euclidean norm of the rational coefficient vector of Phi by a written L_Phi. A ball of radius

    xi=min{eta rho/2, delta/[64(1+L_Phi)]}             (16)

therefore lies in the class and within delta/32 of the optimal objective. Its radius has polynomial logarithmic height in the above parameters and log(1/delta).

Use the rounded ellipsoid on objective halfspaces and a bounded rational bisection of the interval[0,Pmax]. A YES returns a point satisfying every rational constraint and its objective threshold. A NO after the fixed known-ball clock excludes an optimum exceeding that threshold by delta/8, by (16). Maintain an actual feasible lower point and an upper bound, updating a NO upper endpoint to threshold+delta/8. Stop when the gap is at most delta/2. This gives a feasible rational point with objective at least Phi*-delta/2, in polynomially many bit operations in the expanded dimensions and log(1/delta). The procedure does not report exact emptiness on an arbitrary thin feasible set.

Mix this returned point with x0 by the fixed rational weight eta above. The result is a verified feasible rational point with Qval>0, every lambda_i>0, and objective at least Phi*-delta. Its equality, PSD and budget constraints are checked exactly. The final lower eigenvalues may be small; their logarithms are bounded by the baseline and mixing precision, so centers, inverses and all scalar-list inputs retain polynomial written height. Accept only if its exact Phi>=1. Otherwise report no certificate for this trial. Every false trial has the same bounded clock.

This proves a quantified acquisition theorem: an optimum Phi*>1+delta produces a passing actual scalar menu, within the stated budgets. The theorem concerns the fixed source-built row/weight class, not every possible Hermitian direction block. By (8), a robust optimum for the corresponding true-scale objective transfers to this rational lower-scale objective with the explicitly priced additional loss.

## 6. No supplied first grade and no native-h quantum cost

The objective and all equalities and budgets are independent of U; only the nested PSD condition (10) changes. Thus Phi*(U) is nonincreasing in U. Use the actual rational original grade denominator D_q, also clearing Umax or taking floor(D_q Umax). If Phi*(mu)>1+delta at an original first grade mu in an occupied branch, every query at or below mu passes. The usual bounded binary-search invariant, with grade zero as a bookkeeping YES sentinel and the grade beyond the incumbent as a NO sentinel, then leaves a positive final passing grade at or above mu. Only its stored actual menu invokes the unary decoders. Nothing is inferred from a numerical scan of all grades or from monotonicity of an approximate returned metric.

Choose consistent stricter margins if one uses the bisection threshold1+delta/4 rather than1; the argument is identical. At a final grade a protected original first appears in one scalar list and its small original fiber supplies a minimum. All returned candidates, including those from wrong chambers or false scalar labels, are checked in the original lattice and objective. If a pooled exception was a first, it already supplies the minimum independently of this certificate.

At fixed physical SOS order the classical work is polynomial in n,h, the explicit cut list, written input bits, log M and log(1/delta). More generally it is polynomial in W=binom(n+r,r) and those parameters. For r=O(log n), h=O(log^2 n), quasipolynomially many written cuts/trials, and the stated budget/accuracy heights, this is strict quasipolynomial with a fixed original-bit exponent. The baseline log M0 can be polynomial in W and is charged accordingly. There are h unary quantum lists and at most their total number of original fiber CVPs, each of dimension at most2(h-1). No high-native-rank canonical call appears. Confidence for all preparation and scalar-list calls is amplified and union-bounded across the paid portfolio; membership checks do not certify completeness.

For comparison, an arbitrary acquired positive B can also be eliminated as B=L*diag(d_i)L with metric-dependent rows. The same scalar menu works and its actual row-image index Drow=[direct-sum J_i:L Gamma] is computed by normal forms. The public identity

    g_B(Gamma)^h=Drow^(2/n) product_i g_i

gives the exact closed sufficient radius H<=2h g_B(Gamma) Drow^(-2/(nh)). Drow is not automatically small, even if Gamma has small dyadic index in the natural product of source ideals. Direct optimization of (6) avoids that unsupported inference by fixing the rows and charging their actual J_i beforehand.

The whole-source conjugate-module index is nevertheless explicit for every h<=n/2:

    [direct-sum_(i<h) sigma^i V:Gamma]=2^kappa_h,
    kappa_h=4 sum_(j=1)^(h-1) (h-j) 2^(v_2(j)).       (17)

The Vandermonde determinant uses nodes zeta^(5^i). Its pair at separation j has pi-valuation2^(v_2(5^j-1))=4*2^(v_2(j)); these nodes are distinct in the allowed range. At the unique dyadic place normalize by the conjugates of a local generator of V; at odd places the Vandermonde is invertible after simultaneous semilocal generation. This is the same whole-source localization proof as for h2 and3. Formula(17) supplies no bound for a subsequent metric-dependent row-image index, and no finite-target ideal is substituted for Gamma or J_i.

## 7. An explicit original-input bank of mixed small-rank comparisons

For a unary input I, ordinary semistability follows from the irreducible scalar mark. Let g be its squared determinant scale. The proved independent-short-vector preparation on I and its physical dual supplies ordinary independent actual words b_i in I and dual integer readings f_j, 1<=i,j<=n, with

    ||b_i||<=2000n sqrt(g),
    ||f_j||_*<=2000n/sqrt(g).                         (18)

Use bounded preparation clocks and their declared confidence; membership and the written looser bounds are verified. Exact scale comparisons use determinant powers or certified rational padding. This is not a short ordinary basis assumption: these vectors may generate proper sublattices.

For every i,j choose the original additive endomorphism

    A_ij=Id+2 b_i f_j.                               (19)

It is integral and injective, since det(A_ij)=1+2f_j(b_i) is a nonzero odd integer. Its operator norm in the original metric is at most C=1+8,000,000 n^2. For every nonempty subset of at most k of the independent b_l, take its actual ordinary correction lattice M. Its exact minimum and an incumbent cost2^O(k) polynomial written bits. The public [low-rank affine-move portfolio](../dyadic-single-row/LOW_RANK_AFFINE_MOVES_AND_NECESSARY_INEQUALITIES_ON_FIRST_WORDS.md) acquires all corrections through (C+1)^2 mu(M) by at most(1+floor(2(C+1)))^k ordinary k-dimensional CVPs. This enumerates no unknown original first.

The whole bank has n^2(n+1)^k pairs and n^O(k) written corrections. For fixed k it is polynomial, and for k=O(log n) it is strict quasipolynomial. Choose the least known incumbent, solve and pool every nonzero original zero-preimage A_ij x=-u through that cap, and retain all other original firsts as the target subset. Each resulting quadratic predicate

    q_I(A_ij x+u)-q_I(x)>=0                           (20)

holds on that subset. In the actual chamber variable use x=Fz, retaining F^(-1)A_ij F and F^(-1)u exactly. No untransported reading is declared integral. Products with chamber clauses or other gap predicates are included only when their signs and expanded degree are paid.

This instantiates the public portfolio theorem with source-acquired, polynomial-norm transformations, rather than supplying a helpful transformation as data. It supplies VALID cuts for the convex menu processor, not a proof that their objective exceeds one. The bank may also contain redundant pairs. In particular if (A-U)I is contained in M for a lattice isometry U, then Ax+M=Ux+M for every original x, so the complete affine comparison family is exactly the corresponding isometric correction family, apart from the same pooled zero images. A rank-one update corrected along its own image does not create a new inequality merely by being called mixed. Other correction subspaces in (19) are permitted, but their gain still requires a quantified certificate.

## 8. Scope and credits

The scalar-menu coverage, actual row-image-index identity and numerical scale comparisons are from the public polynomial-value source. The conjugate small-kernel original fiber terminal is from the public small-physical-fibers source. The [compensated bounded SOS processor](BOUNDED_INTEGER_GAP_JOINT_TRACE_CERTIFICATES_AND_ORIGINAL_READOUT.md) supplies the uniform radial baseline and fixed-Umax nesting; the present direct objective is the rational Schur-menu functional rather than a determinant followed by an assumed favorable row index. The low-rank affine portfolio and exact single-exponential CVP are explicit algorithmic imports. Equation(18) uses the bounded independent-short-vector construction of Chapter35, [Module Gaussian preparation and independent short vectors](../../manuscript/advent-2026-working/MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md), separately on the original input and its ordinary dual. All preparation and output costs are retained.

The result is an input-derived, finite, bounded operation with a quantitative success premise Phi*>1+delta. It supports logarithmically squared conjugate length without a growing-native-rank quantum call, and admits genuine first-only arithmetic predicates. Neither singleton chamber occupancy, the bank(19), nor the whole-source index(17) establishes that premise on every input. No universal shortest-word claim is made.

## 9. Exact ordinary-affine-source adapter

The direct menu acquisition and readout extend to an arbitrary written ordinary rational affine lattice of direction rank d, with its original positive rational metric and exact coordinate inverse. This is the [published scalar-packing adapter](../dyadic-single-row/SMALL_PHYSICAL_FIBERS_OF_LAST_QUOTIENTS_OF_CONJUGATE_READINGS.md). Handle bounded dimensions directly; otherwise choose a dyadic field K' of degree N with d<=N<2d and N>=4. Pack the actual integer coordinates into the first d power-basis slots. Include the attained affine anchor in the written map Y and keep its exact rational inverse. Its image is a+A with A an actual additive lattice of ordinary rank d. The original energy becomes a positive rational quadratic in the same d physical coordinates, including any perpendicular offset. No scalar invariance of that original energy is asserted.

Use sigma(zeta)=zeta^5 in K' and 1<=h<=N/2. If d<=2(h-1), solve the original affine minimum directly by ordinary dimension-d CVP/SVP, costing2^O(h) polynomial original bits in the intended range. Otherwise acquire

    Gamma_A=span_(R'){T_h(z):z in A}

from the actual additive basis and its scalar rotations. It has full native rank h: a nonzero row killing A would have ordinary kernel dimension at most2(h-1), contradicting d. For each fixed row l_i, J_i=l_i Gamma_A is a nonzero actual fractional ideal, even though A itself need not be an ideal. Every source scalar value lies in l_i T_h(a)+J_i. Consequently the decoder in Section2 uses center l_i c-l_i T_h(a) in J_i, adds the actual anchor value to each returned label, and intersects the resulting scalar equation with a+A using the original integer-coordinate inverse.

Each physical original fiber still has ordinary dimension at most2(h-1). Its CVP uses the unchanged original nonnegative squared objective and perpendicular offset, allowing a rational CVP target. Test the forbidden ORIGINAL zero via the original inverse; an affine packing need not send that point to field zero. First solve unrestricted CVP on the fiber. If the forbidden zero is a closest point, the fiber is its homogeneous difference lattice L, but the objective need not be centered there. A closest allowed nonzero point cannot lie in2L: its midpoint with zero would be a nonzero lattice point of strictly smaller objective by strict convexity. Run CVP in every nonzero coset of L/2L and compare. Complete ties can be listed by a further parity split within these cosets and equality testing of their attained original objectives; there are at most4^dim(L) such calls, still2^O(h) total dimension cost. The simpler homogeneous SVP rule is valid when q(0)=0, as in the original-norm setting of Section1. Minimum recovery again permits dropping auxiliary cap clauses only because all candidates remain original words.

In Sections3--6 replace the physical monomial count by W=binom(d+r,r), the field degree in all compatible matrices and ideal norms by N, and the value module by Gamma_A. All rational identities, fixed-Umax nesting, strict radial baseline, linear Phi objective and its bounded ellipsoid proof are unchanged. They use the positive original quadratic in physical coordinates, not a fictitious invariant metric on A. The exact row ideals are computed by normal forms. In particular formula(17), which concerns an ideal source, is NOT asserted for this arbitrary additive source.

Before the positive-grade bisection, compute the unique real minimizer of the original nonnegative quadratic on its physical affine span by rational linear algebra. If its value is zero, test the point in the actual original source and against the forbidden original zero. An admitted nonzero point is already the unique original minimum and is returned directly. Otherwise every allowed original point has strictly positive objective, so the rational grade grid and grade-zero bookkeeping sentinel used in Section6 are valid. No positive-grade assumption is imposed on a nonzero CVP target that has objective zero.

For h=O(log^2(2d)) within its allowed field order, every quantum list call remains unary and every original CVP has dimension O(log²d). The same expanded-dimension, cut-count, budget-height and accuracy conditions give strict quasipolynomial cost in d with a fixed original-height exponent. This charges all false labels and all candidate menus. It is a bounded optimizer for supplied or source-built valid cuts and row banks, with the same robust objective-margin premise. No universal passing cap or finite-shell lattice oracle is obtained by packing.

Section7's particular uniform primal/dual short-frame bound remains a unary-marked assertion. It is not silently extended to arbitrary ordinary lattices by this adapter. The [public general affine-move portfolio](../dyadic-single-row/LOW_RANK_AFFINE_MOVES_AND_NECESSARY_INEQUALITIES_ON_FIRST_WORDS.md) can still be used on arbitrary originals with its own measured operator norms, correction ranks and fully paid bank size.

## 10. Acquiring the entire scalar shapes by rational convex cuts

The base weights in Sections1--6 can be made variables without changing the actual row ideals or original fiber reader. Keep the source-built row matrix L fixed. Write N for the coefficient-field degree and d for the original physical dimension, so N=n in the unary setting and N is the field degree of Section9 in the ordinary adapter. The actual nonzero ideals J_i and all affine offsets are acquired exactly as before. This extension needs no additional nonlinear tag or inverse.

Work in the row coordinates f=L T_h, including the actual attained offset in the affine case. The coefficient matrix in these coordinates is

    Qhat=[[A,b*],[b,diag(d_1,...,d_h)]],
    d_i in K^+ totally positive.                       (21)

All d_i are now variables, rather than scalar multiples of fixed shapes. The original feature matrix is Qval=diag(1,L)* Qhat diag(1,L), so its physical mean evaluation is unchanged by this exact basis conversion. The budgets below are written in the row coordinates. Bounds in the previous coordinates convert using explicit squared operator-norm bounds for diag(1,L) and its inverse; their logarithmic heights are polynomial in the written L. No uncharged coordinate change or unchanged-budget assertion is used.

Require Qhat-diag(S,0)>=0. Then completing squares gives

    s=A-sum_i |b_i|^2/d_i >=S,   c_i=-b_i/d_i,
    Psi_Q=av(s)+sum_i q_(d_i)(f_i-c_i).                (22)

Put j_i=(N J_i)^(2/N), and introduce nonnegative rational variables rho_i with

    rho_i<=g_i(d_i):=j_i GM(d_i),
    Phi_new=av(S)+2 sum_i rho_i.                       (23)

When Psi_Q<=1 and Phi_new>=1 on a retained word, at least one scalar value satisfies q_(d_i)(f_i-c_i)<=2rho_i<=2g_i(d_i). The same union of unary2g lists and original fiber CVPs therefore applies. For the affine adapter, subtract the actual row anchor from the list center and add it back to each label, exactly as in Section9. The direction block remains diagonal in the FIXED rows L; no inverse or favorable ideal is presumed for a new metric-dependent row.

The hypographs in (23) are convex. The function g_i is a positive multiple of the geometric mean of the positive embeddings, hence concave and homogeneous. Its Nth power is the exact rational

    g_i(d_i)^N=(N J_i)^2 N_(K/Q)(d_i).                (24)

Here is a complete rational separation oracle, including points arbitrarily close to the boundary. At a rational field point d0>0 and a rational rho0>=0, compare rho0^N with the right side of (24). If the inequality holds, accept this constraint. Otherwise let

    R0=(N J_i)^2 N(d0),  Delta=rho0^N-R0>0,
    eta0=Delta/[N max(1,rho0)^(N-1)],
    u=rho0-eta0/2.                                    (25)

Writing g0=g_i(d0), the difference-of-powers identity gives

    Delta=(rho0-g0) sum_(j=0)^(N-1) rho0^(N-1-j) g0^j
             <=N max(1,rho0)^(N-1)(rho0-g0).

Thus g0<u<rho0. Arithmetic-geometric mean gives the global tangent inequality g_i(d)<=g0 av(d/d0) on the positive cone. Consequently

    rho_i<=u av(d_i/d0)                               (26)

is a valid rational halfspace for the entire hypograph and separates the proposed point. Every coefficient is computed by field inversion and trace. Rational numerator and denominator lengths in (24)--(26) are polynomial in N, the actual ideal height and the current rational-point height. Equality in (24) is accepted. No root approximation, algebraic compositum or small-violation promise is needed inside this cutting loop. A nonpositive proposed d0 is first separated by the rational PSD floor test below.

For the bounded class use the SAME fixed predicates, retained target subset, original energy, incumbent Umax and compensated identity (9), with Psi_Q evaluated through (21). Keep the physical SOS order r and W=binom(d+r,r). Let Qhat_D and S_D denote the ordinary rational compatible matrices. Add explicit rational floors and budgets

    epsilon I<=Qhat_D<=M I,  epsilon I<=S_D<=M I,
    Qhat_D-diag(S_D,0)>=epsilon I,
    0<=nu,mu_j<=M,   -M I<=Z<=M I,
    0<=rho_i<=M j_i^+,  rho_i<=g_i(d_i),               (27)

where coarse positive rational bounds j_i^-<=j_i<=j_i^+<=2j_i^- are acquired once from j_i^N=(N J_i)^2. The resulting d_i have every embedding in [epsilon,M]. The upper bounds and floors describe this measured certificate class. Comparators outside them are not included in its completeness statement. The only energy-dependent condition remains the lower PSD condition (10) on Z_U; there is still no upper budget on Z_U.

A strict point is obtained before imposing Phi_new>=1. Use the positive radial Gram C and lower bound c0 from Section4. Let H_F be a rational coefficient Gram for the mean evaluation of the identity matrix on (1,f), with a rational bound B_F>=||H_F||. Let H_j and B_j represent the fixed predicates as in Section4. Set

    nu0=1/[4(1+Umax)^r],  t=nu0 c0/[8(1+B_F)],
    Qhat0=t I, S0=t/2, d_i0=t, rho_i0=t j_i^-/4,
    mu_j0=nu0 c0/[16m(1+B_j)]                         (28)

when there are m>0 predicates, omitting that line when m=0. The coefficient identity gives

    Z0=(3/4)e0e0^t+nu0 C-t H_F-sum_j mu_j0 H_j
        >=(13/16)nu0 c0 I+(3/4)e0e0^t.               (29)

Choose epsilon=t/16 and any written M>=M0, where M0 exceeds twice one plus rational upper bounds for these baseline matrix norms and scalar multiplier values, and t. Then every inequality in (27) has strict slack at this point; rho_i0<g_i(t)=t j_i. This statement does not assume that the passing objective has a feasible point.

There is an explicit rational equality-coordinate inner ball uniform in U. Use the matrix and scalar margins in (27)--(29), the fixed operator bounds for the equality-coordinate map, and the maximal compensation (1+Umax)^r for (10). Additionally keep every embedding perturbation of each d_i below t/2 and each rho_i perturbation below t j_i^-/8. These inequalities give g_i(d_i)>=t j_i/2 while rho_i<=3t j_i^-/8, leaving a strict hypograph margin. The minimum of these finitely many rational radius bounds is positive and has polynomial logarithmic inverse in the expanded dimensions and written heights.

The objective is rational linear and lies in [0,Pmax], with Pmax=M+2M sum_i j_i^+. All separation is rational: use (26) for the new cones and the existing linear/LDL witnesses for the other constraints. For tolerance delta, mix a real maximizer with the baseline with weight eta=delta/[64(1+Pmax)]. Convexity supplies a ball of radius eta times the preceding radius around the mixture, whose center loses at most delta/64 in objective. Shrink this ball by a rational norm bound for the objective coefficient vector, as in (16), so the entire smaller ball remains within delta/32 of the optimum. Its logarithmic inverse is polynomial in the input bounds and log(1/delta).

The bounded rounded ellipsoid and objective bisection of Section5 therefore apply verbatim with this new oracle. Every YES is an exact rational feasible point, and a timed NO excludes an objective exceeding its tested level by the specified additive margin. A final rational mixture with the baseline preserves all cones and floors at a charged loss. The result is a verified point with Phi_new>=Phi_new* -delta, in polynomial time in N,h,W, cut count, written coefficient/ideal heights, log M, log(1/epsilon) and log(1/delta). This is not an exact decision procedure for an arbitrary thin feasible set. Root isolation is used only for the initial coarse rational j_i bounds; it has polynomial bit cost.

Because the new cones, floors, budgets and equalities are independent of U, Phi_new*(U) is nonincreasing. The grade search of Sections6 and9 remains valid: a robust margin Phi_new*(mu)>1+delta at a retained first forces every query at or below that grade to return an actual passing menu. The final stored passing grade is at least mu. The original-zero and affine-CVP exceptions, actual scalar offsets, complete minimum ties and confidence budgets are exactly those already proved above. A positive-dimensional scalar fiber is minimized in the original objective; this does not enumerate all its higher-grade words.

Thus the public conjugate-menu operation now acquires whole scalar shapes and centers within the written bounded class, rather than only multipliers of preset shapes. It uses the same h unary quantum calls and the same original fibers of dimension at most2(h-1). In particular h=O(log^2(2d)), the priced SOS order and portfolio sizes retain the earlier strict quasipolynomial regime with a fixed original-height exponent. There is no new high-native-rank quantum call or tuple matching. The actual first-only move bank supplies valid predicates as before; it does not by itself prove a positive optimum margin. For one channel this reformulation can coincide with a balanced determinant criterion and does not assert greater geometric coverage merely from being convex.
