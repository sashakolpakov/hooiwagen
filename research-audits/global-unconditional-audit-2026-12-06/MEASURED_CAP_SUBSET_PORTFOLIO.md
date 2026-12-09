# Acquired subset certificates and their best finite readout cap

Analytical audit, 2026-12-09. Full final repository-copy analytical reviews by root, proof auditor, Socratic peer and results auditor: all PASS. This composes the measured-rho optimizer with the published complete odd-moment decoder. It does not prove that the resulting cap reaches every original minimum. No mathematical program or experiment was run.

## 1. Origin-centered input and exact subset modules

Let K=Q(zeta_(2n)) have dyadic degree n>=2, R=O_K, and let I be a nonzero fractional R-ideal with positive invariant rational metric q(x)=av_K(alpha x bar(x)). Fix 1<=D<2n and the odd tap universe T_0={a:1<=a<=D, a odd}. Let L=|T_0| and let N be the number of odd-partition monomials of tap weight at most D, including the constant. Acquire the actual integral-valued Witt coefficient module M of [SHARED_ODD_WITT_INTERPOLATION.md](SHARED_ODD_WITT_INTERPOLATION.md) on that full dictionary. No new saturation or ideal principality assumption is made.

This theorem uses CENTER ZERO. The multiplier decoder requires the original module to be closed under its integral multipliers. The affine metric optimizer alone does not establish an analogous readout for an arbitrary translated ideal coset.

For every nonempty A subset T_0 acquire

    M_A=M intersect span_K{X^j: support(j) subset A,
                                  1<=sum_a a j_a<=D}.       (1)

This is an exact intersection inside the ORIGINAL coefficient module. In a written ordinary basis of M, set the forbidden coefficient coordinates to zero and acquire the integer kernel/HNF. Restrict the marked scalar action and the rational Gaussian Gram. The result is a saturated projective R-submodule with the original integral-evaluation property. Its K-span is the full displayed monomial space: M contains the baseline direct sum of nonzero coefficient ideals, so every allowed monomial has a nonzero R-lattice of coefficients in M. In particular M_A is nonzero. For a supplied proper coefficient submodule the same construction remains valid, but zero intersections must be discarded explicitly.

Write d_A for the largest tap weight of an allowed nonconstant monomial, and r_A for their number. Both are read from the written dictionary; 1<=d_A<=D and 1<=r_A<=N-1. At rational rho>0, the metric on these monomials is

    ||X^j||_sigma^2=product_a j_a! (rho/sigma_a(alpha))^(j_a).

Thus the ordinary degrees are between 1 and d_A. Fix a rational 0<t<1, common to the portfolio, and put S_A(t)=sum_(a in A)t^a. For q(x)<=B the restricted evaluation norm has geometric mean at most

    t^(-d_A) exp(B S_A(t)/rho).                            (2)

Indeed, insert t^(sum a j_a), bound that weight by d_A, and majorize the remaining sum by the product of exponential series on A. The actual restriction metric can only decrease the evaluation dual norm. Exact acquisition of all (1) costs 2^L times polynomial written module arithmetic; every intersection is acquired directly from the original M, not recursively from a previously enlarged input.

## 2. Optimized labeled relation spaces

Let lambda_A(rho) be the first squared canonical slope of M_A and define

    b_A(rho)=rho/S_A(t) * (d_A log t-log lambda_A(rho)),
    b_A^*=max_(rho>0)b_A(rho),
    c(k)=max(1,k-1), h(k)=least power of two at least c(k). (3)

Each b_A^* is finite and positive. Apply the [measured-rho optimizer](ACTUAL_SLOPE_GAUSSIAN_PARAMETER_SEARCH.md) with D replaced by d_A and error 0<epsilon<=1/2. Numerical 1/epsilon is charged. It acquires a finite rational grid, the whole first canonical term at each grid point, and a rational certified radius H_i whenever that radius is positive. Retain the K-span U_i of that first term, its containing tap subset A_i, and the radius label H_i. Every polynomial in U_i vanishes on the entire original ball through H_i, since the first R-term does and evaluation is K-linear.

For precision, if L_A bounds |log_2 lambda_A(1)| by the explicit ordinary Gram estimate, put K_A=L_A+d_A(h_t+1)+10, where log_2(1/t)<=h_t. Use the grid from 2^(-4K_A) to 2^(L_A) with ratio 1+epsilon/(8d_A). There are O(d_A K_A/epsilon) points. A lower approximation a_- to d_A log t-log lambda_A(rho) of error at most epsilon/16 gives

    H_i=(rho/S_A(t)) max(0,a_- -epsilon/16).              (4)

Positive labels have strict logarithmic slack at least epsilon/16. For each A at least one label satisfies H_i>=(1-epsilon)b_A^*. The limit/cutoff proof, exact normalization and all-call bit bounds are in [the measured-rho parameter-search proof](ACTUAL_SLOPE_GAUSSIAN_PARAMETER_SEARCH.md); no new continuous optimization oracle is used.

Define the baseline measurable comparison

    R_* = max_{nonempty A subset T_0,
                    d_A<2n/h(|A|)} b_A^*/c(|A|).         (5)

This set is nonempty because A={1} has d_A=D<2n. Its maximum is finite and positive. The subsequent algorithm returns a certified complete-listing cap at least (1-epsilon)R_*. It can improve on that lower guarantee by combining already acquired relation spaces. It does NOT approximate the optimum of a stronger continuous-rho active-arity problem: the canonical first-term span can change with rho, while the grid proof controls its slope rather than its coordinate intersections.

## 3. Exact active-arity reduction and aggregation

Sort all positive labels H_i in decreasing order and form

    Z_H = sum_{i:H_i>=H} U_i.                             (6)

These are exact K-linear subspaces of the fixed positive-weight dictionary. Every element of Z_H is certified on the entire original H-ball. As labels decrease, keep only stages at which this span strictly increases. There are at most N-1 such stages. Adding a dependent space at a lower label does not improve any subsequent readout score, since the relation span is unchanged and the label has decreased.

For each retained stage H and every nonempty T subset T_0, put

    e_T=min(D, floor((2n-1)/h(|T|))),
    V_T=span_K{X^j: support(j) subset T,
                              1<=sum_a a j_a<=e_T}.        (7)

Test Z_H intersect V_T by exact coefficient linear algebra. If it is nonzero, acquire a nonzero polynomial P in that intersection. Its true active tap set is nonempty and contained in T. Its weight is at most e_T, so it satisfies the strict decoder degree condition for T and for its true active subset. Record the safe listing cap

    R_(H,T)=H/c(|T|).                                    (8)

One can replace T by the actual support of the acquired P and improve the displayed score; enumeration of all subsets already covers that possibility. No original word, unknown torus point, short sample or physical tag is used to choose P.

Choose the largest recorded rational cap R_out and one corresponding polynomial. The published [FACTORIZATION_ODD_MOMENT_READOUT.md](FACTORIZATION_ODD_MOMENT_READOUT.md) implements the complete-listing contract of [ODD_MOMENT_HYPERSURFACE_READOUT.md](ODD_MOMENT_HYPERSURFACE_READOUT.md) and lists the COMPLETE nonzero original ball through R_out; zero is handled directly. For one active tap its separate root-orbit branch certifies that this nonzero ball is empty. All other branches use at most |T|-1 atoms. The input polynomial is certified on the whole H-ball, and H=c(|T|)R_out for the selected recorded branch, exactly as required. If the actual arity is smaller, the available H only increases the relevant safety margin. Additional original congruences may be imposed on the complete final list.

The baseline bound follows by taking A eligible in (5) and a grid label H_i>=(1-epsilon)b_A^*. At its insertion stage U_i lies in Z_(H_i) and in V_A. If the span had already contained it at a larger label, the same intersection was available earlier with an even better score. Therefore

    R_out >= (1-epsilon) R_*.                            (9)

The aggregation is exactly optimal for the finite acquired certificate data under the following rule: take a K-linear combination of spaces whose labels are at least H, choose any decoder-valid tap restriction, and use the guaranteed score H/c(|T|). Between consecutive labels the space is constant and the score increases with H, so only the displayed stages need be tested. This is not optimality over all true equations or all possible metric parameters.

## 4. Every cost and failure branch

Let beta include the ORIGINAL source, t and epsilon bit lengths. Write F(n,N) for the structural factor in the published canonical-filtration acquisition bound for ring rank at most N. The shared-Witt note supplies the conservative choice

    F(n,N)=exp(O((N+1)^4 log^2(2n)+(N+1)^8)).

There are at most 2^L nonempty subset acquisitions. The total number of grid calls is at most

    J = sum_(nonempty A subset T_0) O(d_A K_A/epsilon),

which is 2^L times a polynomial in n,N,D, numerical 1/epsilon and beta, with an absolute exponent on beta. Each module and grid is constructed independently from the original written M. The reviewed optimizer's ordinary Gram bounds make all rho heights polynomial in these same quantities. Metric construction, exact module restrictions and filtration calls therefore cost at most 2^O(L) F(n,N) times such a polynomial, after enlarging the structural constant as necessary.

All acquired relation spaces can be represented over K by exact row reduction. Aggregation and coordinate intersections use matrices with at most N columns. Their entries originate from the already charged J first terms. Canonical row spaces are given by minors of that original collected matrix; repeated insertion does not raise the original-height exponent at every stage. At most N-1 retained stages times 2^L coordinate-intersection tests suffice. These operations are polynomial in J,n,N and the written entry height. They introduce no coefficient basis of exponential ordinary degree and no algebraic field compositum.

Only the largest-score final relation needs the complete decoder. Its field coefficient height is polynomial in the collected input height with an absolute exponent. A conservative overall bound is

    2^O(L) [ F(n,N)+(n+D+2)^O(L) ]
        * poly(n,N,D,beta,1/epsilon),                    (10)

where every polynomial exponent on beta is absolute. The decoder term is the published direct irreducible-factorization bound, including full coefficient expansions and all false-factor arithmetic. Structural factors absorb the polynomial output-height dependence of the inherited algorithms. All subset/grid calls, rejected factors and failed arithmetic proposals are charged. Correct-or-failure quantum calls may be repeated for zero-error expected time; with fixed repetition caps, distribute an explicit failure budget across all calls and never report an empty ball on a failed call.

For constant epsilon, D=O((log log(2n))^2) gives N=exp(O(sqrt D))=polylog(n), L=O(D), and (10) is quasipolynomial in n with fixed polynomial dependence on original bits. More generally the displayed structural parameters, rather than a claim about log N alone, determine the cost.

If the complete final list is nonempty, its shortest word is an ORIGINAL GLOBAL minimum: any shorter word would also lie in the fully listed ball. If the list is empty, the successful decoder certifies the genuine lower bound mu(I)>R_out. This is a useful acquired output but is not a continuation algorithm guaranteed to find the minimum. The present theorem supplies no universally successful alternative operation on that second branch.

## 5. Acquired branches using the full certificate cap

The same labeled spaces admit additional exact tests before dividing by the atom count. They can improve the result of Section 3, but their tests are not guaranteed to pass at an adequate label.

First scan Z_H for intersections with each one- and two-monomial coordinate space. This uses O(N^2) linear-algebra tests per retained stage. A nonzero monomial equation excludes every nonzero H-word, since every conjugate of a nonzero field word is nonzero. A one-dimensional intersection supported on two monomials gives

    x^Theta=b, Theta=sum_a (j_a-k_a) sigma_a !=0.          (11)

The inequality follows from distinct monomials and distinct positive odd tap indices below 2n. If an intersection has dimension two it already contains a monomial, so it gives the preceding exclusion. Every true original H-word satisfies (11).

Apply the PUBLISHED [SMALL_TAP_BINOMIAL_LINE_COVERS.md](SMALL_TAP_BINOMIAL_LINE_COVERS.md) to each such binomial at cap H. It acquires at most 2n lines over a field of degree at most 2D. Run original SVP on EVERY retained nonzero intersection, retain original words of energy at most H, and minimize over those outputs. If any output exists, the actual global minimum is at most H and hence satisfies the certified equation. That minimum is covered by one retained line, whose own minimum is no longer. Thus the smallest output is a certified ORIGINAL GLOBAL minimum. A shorter line output need not individually satisfy the binomial; it must not be rejected merely for that reason. If every line has no word through H, then the entire nonzero original H-ball is empty. This is decision/optimization from the certified relation, not complete H-ball listing. No knowledge of mu is used.

The additional cost of all these tests is at most a polynomial in n,N and written bits times 2^O(D), with an absolute original-height exponent. There are at most N retained stages and O(N^2) binomial tests at each. All zero kernels, extra phase lines, rejected outputs and quantum arithmetic failures are charged as in the published line-cover theorem.

A second optional branch imports the already proved physical-root lemma in the [tracked research manuscript](../dyadic-single-row/FOLDED_PHYSICAL_WORD_DECODING.md), Alexander Kolpakov, *One folded polynomial recovers physical words on a dyadic ideal*. This is a separately identified prior, not a newly proved generic readout. Its interface lists all original solutions of a supplied polynomial on b consecutive sigma_5 taps when its total degree and numerical cap/g are polynomial in n and b=O(log n).

Here its numerical cap requirement can be met without knowing mu. Acquire rational g_plus with g<=g_plus<=2g from the positive rational identity g^n=det(G_original). Minkowski gives mu<=n g. Replace a certified label H by

    H'=min(H,n g_plus).                                  (12)

Then H'/g<=2n, and H'>=mu whenever H>=mu. Fix b_0=min(n/2,ceil(log_2 n)) for n>=4. Scan all n Galois starts u for the tap window {u5^j modulo 2n:0<=j<b_0}. Intersect Z_H with the coordinate space of monomials supported in that window. A nonzero intersection supplies a polynomial of ordinary degree at most D<2n in that window; a shorter window is already contained in one of these. Transport to y=sigma_u x, I'=sigma_u I and alpha'=sigma_u alpha. This is an acquired Galois chart and preserves the original energies and g exactly.

The inherited physical-root construction may choose its prime p congruent to 5 modulo 2n above max(D,18n,5), since H'/g<=2n. Its prime search and p have polynomial numerical size in n+D, and its expanded residue polynomial and number of residue branches cost (n+D)^O(b_0). All local normalizations and original ideal/cap checks retain polynomial original-bit dependence. Every sampled residue is completed in the actual physical ideal coset, as required by that prior; it is not a formal factor-lifting assumption.

The folded branch lists the entire nonzero original H'-ball (discarding zero separately), because the relation is certified on the larger H-ball. A nonempty list gives a global minimum. An empty list certifies absence only through H' when clipping occurred. It does not claim a full H-ball list after clipping. For n=2 direct ordinary dimension-two SVP is a separately priced operation. Across at most N stages and n windows, the added folded cost is n^O(log n) times polynomial written bits and the already charged relation heights.

Adding these two branches to (10) therefore adds the structural terms 2^O(D) and n^O(log n), with polynomial factors in the acquired bank parameters and an absolute exponent on ORIGINAL bits. They can be run on each retained labeled space; any successful minimum certificate terminates the SVP task. Their absence at all adequate labels is not ruled out by this theorem.

## 6. Scope of the continuation

The procedure returns complete listing through R_out and exact minimum certificates whenever any of its valid full-cap branches succeeds. If all such outputs are empty, it returns the proved lower bounds supplied by the corresponding complete or covered caps. No branch here guarantees that a label reaches the original minimum, nor that a monomial/binomial/window restriction exists at a useful label.

The independent coefficient-wise Witt-envelope audit also bounds the origin-centered Gaussian labels used above by H/g<=D^2/exp(1), even after optimizing rho, t and tap subsets. The [Witt Gaussian radius ceiling](WITT_GAUSSIAN_RADIUS_CEILING.md), through (10), includes stronger per-tap and embeddingwise diagonal versions. This bound applies to the initial labeled certificates, not to arbitrary true relations in the bank. Taking linear combinations preserves a common label and cannot raise it. A Schur quotient can change a numerical slope, but its evaluation argument is valid only on the set where the locked equations are already known to vanish; a larger numerical radius certified by the quotient does not by itself enlarge that inherited set.

Accordingly this working theorem does not add a multi-round tensor or Schur claim. A new operation that escapes the current labeled-certificate ceiling, or another original-word supplier when all acquired caps miss the minimum, remains necessary for the unrestricted goal. The actual ideal-class high-minimum families cannot be dismissed as coefficient-cube coordinate artifacts.

The cost (10) now uses the published direct-factorization decoder. Its readout is quasipolynomial for polylogarithmic active arity even when the full dictionary is larger than polylogarithmic. This removes the old Basu acquisition term from this composition; it does not reduce the independently charged canonical-filtration factor F(n,N), improve H/c(|T|), or make any acquired label reach the original minimum.

Review record: the amended complete working proof through (12), Sections 1–6 has fresh full saved-copy reviews from root, proof auditor, Socratic peer and results auditor: all PASS. These reviews include the published direct-factorization cost and tracked folded-manuscript provenance. Full final repository-copy analytical reviews by root, proof auditor, Socratic peer and results auditor: all PASS. Mathematics and links are frozen.
