# Monotone energy search for certified ellipse caps

Alexander Kolpakov — Advent 2026

Analytical proof addendum, 11 December 2026.

The preceding Chebyshev ellipse reader accepts a written original energy cap. For its simple source-derived enclosure factory, that cap need not be supplied at the unknown minimum. Fix all approximation grids before the search. The resulting exact determinant test is monotone in the energy bound, so a polynomial-bit binary search finds its largest passing grade. Only the final passing body needs a canonical-prefix call. If the conservative test passes at an original first in one member of the paid chamber bank, the final root list contains an original first.

This is a conditional coverage theorem with a complete grade-search algorithm. It does not show that a first-bearing chamber passes the ellipse test. It also does not assert monotonicity of normalized continuous-volume Grams.

## 1. Original grade lattice and a finite search interval

Let V be an actual fractional unary ideal in the dyadic field K of degree n, with its actual ordinary rational basis B_V. The original objective in these coordinates is q(x)=x^t Gx with rational positive definite G. In a framed application q(x)=q_I(Fx), exactly, and F maps V onto the original source I.

Acquire the rational matrix Q=B_V^t G B_V and choose a positive integer D_q clearing all its denominators. Then

    q(V) subset (1/D_q) Z.                              (1)

Its bit length is polynomial in the written source: a common multiple of all matrix denominators suffices, and its bit length is at most the sum of their bit lengths. There is no numerical scan through D_q.

Choose any supplied or acquired genuine nonzero original word as an incumbent; one vector of the written original ordinary basis suffices if no better incumbent is available. Its exact original norm M is rational and bounds the global minimum from above. Transporting it by F gives a member of V, so

    K_max=D_q M is a positive integer.                  (2)

Its binary length is polynomial in the original written data and the incumbent encoding. The incumbent need not lie in the chamber currently being processed. If several frames are used, each can use its own written denominator and the same original M.

Fix a positive-sided rational box B, a degree T>=1, a rational rho>1, and the two orientations e=1,i. Let p be the exact minimizer of q over B. For U>=0 set

    C_U=B intersect {q<=U}.                              (3)

The point p is independent of U. If q(p)>M, every searched body is empty. If a tangent body q(p)=U occurs, it is the singleton {p}, whose actual source/chamber membership is checked directly, with zero discarded for SVP.

## 2. Fix the support approximations and grids before U

Fix positive rational accuracy parameters tau and h_b before querying any energy. They can be supplied, or chosen from a fixed-margin approximation to sqrt(g(V)) and the fixed rho, as in the parent ellipse proof. The choice is independent of the unknown minimum and of all later search answers. All their bits are charged.

At each complex embedding and for each orientation e, consider the real affine functionals

    ell_R(x)=Re(sigma((x-p)/e)),
    ell_I(x)=Im(sigma((x-p)/e)).                          (4)

Choose rational approximants of the form tilde(ell)(x)=a dot (x-p), so they vanish at p exactly. Approximate their coefficients once, with certified uniform error <=tau/8 on B. For example, coefficient error <=tau/[8(1+sum_i(h_i-l_i))] suffices. The cyclotomic embedding approximations have polynomial bit cost, using the written rational box. The same approximants are then used at every U.

Put h_s=tau/4. For each of the four rational functionals tilde(ell_R), -tilde(ell_R), tilde(ell_I), -tilde(ell_I), choose once an integer J_s with

    sup_(x in B) |tilde(ell)(x)| < J_s h_s.

This bound follows from the rational box endpoints. Its binary length, not its numerical value, enters the cost.

When U>=q(p), define j_ell(U) to be the largest integer j in [-J_s,J_s] for which there exists x in C_U with tilde(ell)(x)>=j h_s. It is found by binary search using exact rational convex QP on

    B intersect {tilde(ell)>=j h_s}.

First handle an empty rational polytope by linear programming; otherwise minimize q on it and compare its exact minimum with U. Thus the feasibility decision includes equality. It follows that

    j_ell(U)=floor(sup_(C_U) tilde(ell)/h_s),
    (j_ell(U)+1)h_s > sup_(C_U) tilde(ell).              (5)

The deliberate extra grid step at an exact endpoint is harmless and makes every upper bound safe. The integer j_ell(U) is nondecreasing in U because the bodies are nested. No irrational extremum is tested for equality.

Let A_sigma(U) be the larger of the two real-direction upper bounds in (5), plus tau/8, and let B_sigma(U) be the analogous imaginary bound. These are nonnegative certified upper bounds for the absolute supports in (4), nondecreasing in U. Their excess above the true absolute support is at most h_s+tau/4=tau/2. The point p lies in every nonempty C_U, ensuring that each corresponding exact or approximated support is nonnegative.

Write L=rho+rho^(-1), S=rho-rho^(-1), and put

    R_e(U)=max_sigma [A_sigma(U)^2/L^2
                                      +B_sigma(U)^2/S^2].

Using exact rational comparisons, choose

    b_e(U)=h_b [1+floor(sqrt(R_e(U))/h_b)].              (6)

The square root is not treated as an exact algebraic input: find the largest nonnegative integer j with j^2 h_b^2<=R_e(U) by integer binary search. A fixed bound from the box supports supplies the search interval. Formula (6) is strictly positive, nondecreasing in U, and strictly larger than sqrt(R_e(U)), including exact square endpoints.

Consequently every C_U with U>=q(p) is contained, at every complex place, in

    sigma(p)+sigma(e)b_e(U) E_rho.                      (7)

The finite support and radius grids are fixed before U. This is the feature which establishes genuine monotonicity; changing an approximation tolerance or an enclosure orientation adaptively would need a new argument.

## 3. The exact monotone determinant predicate

Acquire the parent proof's full global degree-at-most-T integer-valued module Lambda_T on V. It depends on V,T, not on U. Its q-ordering acquisition has polynomial cost in n,T and original height. Let u=T+1 and let H_e(U) be the parent's Chebyshev metric with center p and scale b=e b_e(U).

In an actual ordinary basis of Lambda_T, its rational trace determinant has the form

    det G_(Lambda,H_e(U)) = K_e b_e(U)^(nT(T+1)),       (8)

where K_e>0 is a fixed rational independent of U. This follows directly from the triangular leading coefficients in the parent proof: translating by p does not change their determinant, and the scalar radius contributes the displayed power. One may compute K_e from the exact metric at b=e and the acquired basis. No canonical-filtration call or unknown shortest vector is used to obtain it.

For U>q(p), define the predicate

    Pass_e(U) iff u^(nu) K_e b_e(U)^(nT(T+1))<1.       (9)

This is an exact comparison of positive rationals. It is nonincreasing as a Boolean function of U: once false, it remains false at every larger energy. Define Pass_e(U) to be true when U<=q(p), handling the empty and tangent bodies as in Section 1. This convention preserves monotonicity and requires no polynomial metric at an empty body. It never asserts occupancy.

On an interior passing body, (9) is exactly the sufficient determinant test in the parent theorem. Hence the complete low-slope prefix vanishes on all V intersect C_U and a nonzero polynomial of degree <=T supplies every such source word by classical K-factorization. The exact half-open chamber and original conditions are checked at the end.

## 4. Largest passing grade and original minimum recovery

For each orientation separately, find

    k_e=max {0<=k<=K_max : Pass_e(k/D_q)}.               (10)

The set is an initial interval of integers and contains zero. Test K_max first. If it fails, integer binary search between the known true endpoint zero and false endpoint K_max finds the boundary. This uses O(log(K_max+1)) predicate calls, regardless of the numerical size of K_max.

At the final energy U_e=k_e/D_q, return no candidates if the body is empty; check the singleton directly if tangent; otherwise run one canonical-prefix call at the strict determinant gate, factor one nonzero relation, and check all its roots. All nonzero outputs are genuine original words after transport by F. Each final interior branch contains at most T source words. A structural empty list is not mistaken for a proof about an unprocessed larger cap.

Suppose an actual original first x, written u_x=F^(-1)x, belongs to the exact chamber and its closed box, and suppose the CONSERVATIVE predicate (9) passes at U=mu=q_I(x) for one orientation (or that body is tangent). Equation (1) makes D_q mu an integer in the search interval. Monotonicity and (10) give

    U_e>=mu.

Thus u_x belongs to the final passing body and is among its complete roots. The original first grade was not supplied or guessed. For a finite paid chamber bank, process every member and orientation and return the least original norm among all genuine candidates. If some first-bearing member has the stated passing property, the returned minimum is the true original minimum; all passing branches' ties within their final caps are retained. This does not assert that the bank contains every original tie in a passing branch.

Even without the global first-bearing premise, if a processed chamber returns a candidate, the least-norm candidate is the true minimum within that exact chamber: any lower-norm word in the chamber would also lie in the same final cap and would have been returned. Global minimum recovery still needs the bank coverage premise above.

## 5. Costs, failures and scope

All geometry is deterministic exact rational convex QP or certified coefficient approximation. There are O(n) support functionals per orientation and O(log(K_max+1)) energy queries. Each support query uses O(log(1+J_s)) rational feasibility calls. The final radius rounding also uses integer binary search in a fixed interval of polynomial bit length. Every query's coefficients, energy numerator, and exact minimizer have polynomial bit length in n,T and the original data, including tau,h_b and the incumbent. Empty and lower-dimensional halfspace intersections are included in the exact QP interface.

The integer-valued module and K_e are acquired once per frame and degree. Exact rational powering in (9) has numerical exponent nT(T+1), already charged. Thus all preprocessing and grade-search work is polynomial in n,T and written bits, with a fixed exponent on the original height. There are at most two canonical-filtration calls per chamber member, each of native rank T+1, with the parent's exp(O((T+1)^4 log^2(2n)+(T+1)^8)) clock. All failed geometric members and every factored root are charged.

For a bounded bank of J_B members, allocate the recognized-preparation and filtration failure budgets across all 2J_B possible final calls; a bounded adaptive bank uses its stated maximum size. The deterministic grade search itself introduces no sampling failure. At fixed T and a polynomial-size original chamber bank, the total is strict quasipolynomial in n times a fixed polynomial in original height and the requested confidence bits.

The passing hypothesis concerns the fully rounded, source-computable predicate, not an ideal limiting ellipse. The parent's fixed strict geometric margin allows sufficiently fine fixed pre-search grids, but no general margin is supplied by singleton occupancy. The normalization preserves the original q throughout; neither a coefficient radius nor a new shortest word in a surrogate metric replaces the original first.

This monotonicity argument is specific to the fixed-center, fixed-orientation Chebyshev enclosure whose determinant is (8). A normalized-volume Gram on C_U need not be Loewner-monotone or determinant-monotone as U grows. No binary-search theorem for that different metric follows here.

## 6. Operative source and analytical record

The complete metric, exact q-ordering index, semistable prefix contraction, factorization reader and imports are proved in the [Chebyshev ellipse proof](CHEBYSHEV_ELLIPSE_METRICS_ON_SOURCE_ACQUIRED_CAPS.md), reviewed source-draft SHA256 2be0495055c44f6a8dcba60a3fdca8ba05bd9d5110f42fd1885f373bdfb905d7. Its independent full review is c72c19ca7c10cb8f11075f1b388cd3cbae24138914fe1752a0e2c902d3108e99. The present addendum supplies the exact monotone enclosure implementation and removes a supplied-first-grade requirement under that same conservative passing premise. The parent/root independently proposed and checked the grade-lattice binary-search interface.

This is analytical work. No mathematical program, numerical experiment, test, build, repository edit or Git mutation was performed.
