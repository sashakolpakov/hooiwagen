# Conjugate-tag modules and bounded certificates on actual carry chambers

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. This note keeps the actual unary source and the published biased-isolation chambers. It proves the whole-source value-module index for two and three conjugate readings, gives their complete bounded-certificate readout, and derives an exact covariance inequality on the chamber closure. It does not prove that an occupied chamber has a passing bounded certificate.

## 1. The source and the finite-dimensional reader

Let K=Q(zeta_(2n)), n>=4 dyadic, R=O_K, pi=1-zeta, and sigma(zeta)=zeta^5. Its fixed field is E=Q(i), and its order is n/2. Let V be a written fractional R-ideal containing R, with the original rational objective q_I(Fu) transported exactly from u=x/F. Write Q=[V:R]^(1/n); equivalently covol_0(V)=Q^(-n), in the normalized coefficient metric. This Q is a scale, not an enumeration bound. Use h=2, or h=3 when n>=8, and put

    T_h(u)=(u,sigma u,...,sigma^(h-1)u)^t,
    Gamma_h(V)=span_R{T_h(u):u in V}.

The public [small physical fiber theorem](../dyadic-single-row/SMALL_PHYSICAL_FIBERS_OF_LAST_QUOTIENTS_OF_CONJUGATE_READINGS.md) proves the following exact reader. For a written positive Hermitian value metric Qval protecting a specified set of actual original words by av (1,T_h(u))* Qval (1,T_h(u))<=1, complete the square. Write B for the direction block, c for its center and s>0 for its scalar Schur complement. The resulting squared radius is R0^2=1-av(s). A negative radius excludes a protected word; radius zero fixes T_h(u)=c, so its first coordinate gives the sole possible original u.

At positive radius, compute the actual last canonical quotient P Gamma_h(V), of native rank k and squared scale lambda. If R0^2<=lambda/gamma^2 for fixed rational gamma>1, its complete affine label list is paid by Theorem B(a). At k=1 the public closed affine-2g reader permits R0^2<=2lambda instead. The actual labels, not arbitrary elements of K^k, are enumerated.

For each label, P T_h(u)=y is an E-affine linear system. Its homogeneous E-dimension is at most h-k. Indeed a nonzero order-l operator sum_(i=0)^l d_i sigma^i has E-kernel dimension at most l: dividing by a nonzero solution reduces it through sigma-1 to order l-1, and ker(sigma-1)=E. Consequently the Moore columns of j E-independent inputs have K-rank j for j<=h. Applying this to ker P proves the asserted dimension. Rational elimination and integer normal forms intersect the solution space with the original source. The nonempty physical fibers have ordinary rank at most 2(h-k), hence at most two for h=2 and four for h=3.

Minimize the original objective, including its perpendicular offset, on each fiber by exact fixed-dimensional CVP. If the affine fiber contains zero, exclude zero and use the corresponding homogeneous SVP. Rank-zero fibers are directly checked. Minimum ties can be recovered with the usual fixed-dimensional parity/mod-three procedures. For original minimum search, dropping the auxiliary chamber inequalities at this terminal is safe: every resulting point is an original word, and a fiber that contains an original first cannot have a better original word. This is not a listing of every point in a binary-large fiber, or an optimizer under arbitrary additional constraints.

## 2. Sharp whole-source arithmetic at h=2 and h=3

Let J_h(V)=V direct-sum sigma(V) direct-sum ... direct-sum sigma^(h-1)(V). Then

    [J_2(V):Gamma_2(V)]=2^4,
    [J_3(V):Gamma_3(V)]=2^16.                         (1)

More precisely the finite quotients are, as R-modules,

    J_2/Gamma_2 isomorphic R/pi^4 R,
    J_3/Gamma_3 isomorphic R/pi^4 R direct-sum R/pi^12 R. (2)

These are indices of the whole unbounded source. No first word, chamber occupancy or finite-shell span is used.

First take V=R. Put alpha_i=zeta^(5^i) for 0<=i<h. The generators T_h(zeta^j) are the column vectors (alpha_i^j)_i. The monic polynomial product_i (Z-alpha_i) gives an R-linear recurrence for every column j>=h. Thus the first h columns form a basis of Gamma_h(R); their determinant is the Vandermonde product

    Delta_h=product_(0<=i<j<h)(alpha_j-alpha_i).        (3)

Every factor is a nonzero difference of roots of 2-power order, so its ideal is supported only at pi. With v_pi(pi)=1, v_pi(1-zeta^a)=2^(v_2(a)) when a is not divisible by 2n. For h=2 the difference exponent is 4 and its valuation is 4, including n=4. For h=3 the difference exponents are 4,24,20, with respective valuations 4,8,4. Their sum is 16, including n=8. Each matrix has a unit entry. Every 2-by-2 minor is divisible by pi^4, since all rows become equal modulo pi^4; the minor using rows0,1 and columns0,1 has valuation exactly4. The three elementary exponents are therefore 0,4,12. This proves (1)--(2) for R.

Now localize an arbitrary fractional V. At the unique dyadic prime choose t in V generating V_pi. Since R_pi=R tensor_Z Z_(2), every z in R_pi has a power-basis expansion with coefficients in Z_(2), fixed by sigma. Hence

    Gamma_h(V)_pi
       =diag(t,sigma t,...,sigma^(h-1)t) Gamma_h(R)_pi. (4)

Both inclusions are exact: t zeta^j are actual V-words, and every x/t in R_pi has the displayed fixed-coefficient expansion. Thus the normalized dyadic quotient has exactly the factors in (2), with no principal-ideal assumption on V.

At an odd prime P, choose t in V generating V simultaneously at the finitely many primes sigma^(-i)P, 0<=i<h; an element exists by semilocal ideal generation, or CRT after clearing denominators. All sigma^i(t) then generate the corresponding summands at P. The determinant (3) is a unit at P. The h actual words t zeta^j, 0<=j<h, consequently generate all of J_h(V)_P. There is no odd index. Since finite torsion modules are determined by these localizations, (1)--(2) follow globally.

The local generators are only a proof device. An algorithm can compute Gamma_h(V) directly from T_h applied to an ordinary basis of V and its n scalar rotations, followed by HNF. This uses polynomially many ordinary vectors and polynomial written bit height for fixed h. Thus no ideal factorization or local-generator supplier is hidden in (1).

Set kappa_2=4 and kappa_3=16. Since each sigma preserves the absolute ideal norm,

    covol_0(Gamma_h(V))=2^kappa_h Q^(-nh),
    g_0(Gamma_h(V))=2^(2kappa_h/(nh)) Q^(-2).          (5)

Let Gamma=R(1,0)+(0,Gamma_h(V)), and let Lambda be its full algebraic coefficient dual for bilinear evaluation. The normalized trace pairing on R is unimodular. Therefore, in the conjugate-inverse coefficient metric of Qval, its exact ordinary Gram determinant is

    D(Qval)=K_Lambda/Norm_(K/Q)(det Qval),
    K_Lambda=2^(-2kappa_h) Q^(2nh).                    (6)

The factors Q^(2nh) are rational determinant data computed in an actual basis; they are not obtained by enumerating [V:R]. HNF and exact trace Gram determinants retain every fractional and nonfree ideal factor.

## 3. Bounded lattice-valid certificates really apply to these tags

Use an actual normalized chamber C_(F,c), its original-energy cap, and any written polynomial predicates whose sign has been proved on a fixed retained target subset. This includes global adjacent-integer gaps of the transported integer readings

    ell_i((M+g)u)=<u,bar(M+g) zeta^i v>_0.            (7)

It does not treat ell_i(u) as integral without this transport. The chamber bank provides its published one-first coverage event only; it supplies no recognized occupied branch or retained first tuple.

The bounded processor's optimization proof needs a written polynomial feature map, compatible positive Qval, and actual coefficient equalities. T_h is rational linear in the physical coordinates, so its mean squared evaluation is a rational quadratic polynomial. Replace the scalar holomorphic feature matrix there by (1,T_h). The fixed-Umax compensated identity, budgets on its fixed Gram Z, positive full radial baseline, relative Slater ball, eigenfloor and rational determinant cuts apply verbatim. The independent SOS order s>=1 gives W=binom(n+s,s) physical monomials. It is not replaced by h. The coefficients of sigma are explicit signed permutations, and the entire affine-equality system has the original written-height bounds.

This is a specific extension of the optimization interface, not an invocation of its holomorphic root theorem. The module is the actual Lambda of Section2, and its complete terminal is Section1. It is acquired in polynomial bit work at fixed h; no ordinary degree-h value enumeration is necessary for the linear tag.

For completeness, write D=D(Qval). Unitriangular translation and Schur determinants give

    g_B(Gamma_h)^h GM(s)=D^(-1/n).

The last scale lambda is at least g_B(Gamma_h). Therefore

    R0^2/lambda
      <= (1-av s)(av s)^(1/h) D^(1/(nh))
      <= h/(h+1)^(1+1/h) D^(1/(nh)).                 (8)

For positive residual it suffices that

    D<=C_(h,gamma):=[(h+1)^(h+1)/(gamma^(2h)h^h)]^n. (9)

This is a sufficient measurable bound, not a necessary bound on a particular last quotient. Choose gamma>1 rational and fixed. The larger actual k=1 quotient test remains available independently of (9). A coefficient-prefix test D<1 is another sufficient choice: any nonconstant affine conjugate relation then has an original fiber of ordinary rank at most2(h-1), with the same paid CVP terminal. A nonzero constant relation simply admits no protected word.

All optimization budgets and predicates are fixed before the original-grade search. The feasible classes are nested as U decreases. Clear the rational source grade denominator and either clear the external incumbent denominator too or use floor(D_q Umax). Replace the processor's threshold1 by the explicit rational threshold (9). If the optimum determinant at the original first grade is below (1-2eta)C_(h,gamma), its relative determinant approximation passes every lower query. The same binary-search invariant then leaves a final passing grade at or above that first grade. Only the final acquired metric needs the canonical quotient and complete label list; no numerical grade scan occurs.

This last statement is conditional on the written bounded class passing with the specified margin. All unsuccessful metric trials are bounded. Charge the entire polynomial chamber bank, all selected integer-gap products, every budget and source-height parameter. Fixed h,gamma and the processor's stated bounds on W, cut count and log M give the corresponding quasipolynomial bound with a fixed original-height exponent. The baseline log M0 may itself be polynomial in W, and is not asserted to be polynomial in unexpanded n. Amplify and union-bound preprocessing and complete-label confidence across the paid bank; original candidate checks alone do not certify completeness.

## 4. An exact inequality on the actual chamber closure

Let c>=1/2 be one of the source bank's half-integers. The closed continuous relaxation of the coefficient inequalities defining its normalized carry-1 chamber is precisely

    1/[2(c+1)]<=u_0<=1/(2c),
    |u_j|<=1/[2(c+1)] for 1<=j<n.                     (10)

This includes the c=1/2 endpoint. Define its midpoint and half-widths

    m=(2c+1)/[4c(c+1)],
    a=1/[4c(c+1)],       b=1/[2(c+1)].                 (11)

At every embedding tau, the n vectors p_j=T_h(zeta^j)_tau satisfy

    sum_(j=0)^(n-1) p_j p_j*=n I_h,
    p_0=1_h.                                         (12)

Indeed the off-diagonal geometric sums have ratio tau(zeta)^(5^i-5^l), a nontrivial n-th root of unity. Distinct i,l<h<=n/2 cannot have ratio1. The diagonal sums are n.

Average analytically over the signed corners of (10). The centered conjugate-tag covariance is, at every place, the SAME rational matrix

    L=n b^2 I_h-(b^2-a^2)1_h1_h*,
    det L=(n b^2)^(h-1)((n-h)b^2+h a^2)>0.            (13)

No exponential corner enumeration is part of this calculation. For any direction metric B and any tag center d it gives the exact identity

    average_corners q_B(T_h(u)-d)
       =q_B(m1_h-d)+av tr(BL).                        (14)

Consequently any positive compatible Qval that bounds the mean evaluation by1 on the entire closed chamber box has

    Norm(det Qval)
       <=[(h+1)^(-(h+1)) (det L)^(-1)]^n,
    D(Qval)^(1/n)
       >=2^(-2kappa_h/n) Q^(2h)(h+1)^(h+1) det L.     (15)

To see this without restricting its center, translate the constant tag by m1_h, a determinant-one change. Corner averaging bounds the normalized trace of its product with diag(1,L) by1. Apply AM--GM to all local positive eigenvalues, and multiply their determinants over the n embeddings. Equation (6) gives the second inequality. Equality is not asserted: the corner-average relaxation need not bound the maximum at every corner.

If the original-energy cap contains the whole box, a necessary condition for this continuous-valid class to meet the sufficient determinant gate (9) is thus

    Q^2 b^2 n [1-h/n+(h/n)(a/b)^2]^(1/h)
       <= 2^(2kappa_h/(nh))/(gamma^2 h).               (16)

This only tests the determinant sufficient gate, not every possible last quotient. The exact a/b=1/(2c) shows that the thin constant-coordinate improvement in this covariance is the rank-one subtraction in (13), rather than a collapse of all h field directions. The dyadic gain remains the actual factor in (5), not a source-dependent first-shell index.

An original-energy clipping can remove corners and invalidate (15) as a lower bound for that clipped body. More importantly, lattice-valid gap certificates need not hold at these nonintegral corners at all. Therefore (15)--(16) do not obstruct those finite-cap certificates. They give a concrete benchmark on the very boxes produced by the source construction, and isolate which additional clipping or arithmetic inequality must provide any further gain.

## 5. Scope and sources

The positive operations are exact acquisition of the conjugate value module, bounded acquisition of a protecting mean metric within a written predicate class, and complete original minimization on all admitted quotient fibers. Neither the singleton event nor the small-fiber theorem supplies passage of that bounded metric class. No source-only universal passing family has been proved in this note.

The full small-fiber source read was [Small physical fibers of last quotients of conjugate readings](../dyadic-single-row/SMALL_PHYSICAL_FIBERS_OF_LAST_QUOTIENTS_OF_CONJUGATE_READINGS.md), SHA5732e433a0bfb8904718597bd98d28cb4b80bb0b3478477a0052662112cb91f7, and its last-quotient predecessor was [Decoding a polynomial tag on the last canonical quotient](../dyadic-single-row/DECODING_A_POLYNOMIAL_TAG_ON_THE_LAST_CANONICAL_QUOTIENT.md), SHAb65c1234921f6878706b267fbd8e59f447e885197ee8dbfe29a863d6eb1b1429. The semilinear small-kernel argument and enlarged last-quotient gate are credited to those public sources, not claimed here.

The actual chamber source is [Biased integral isolation and singleton first-shell chambers](BIASED_INTEGRAL_ISOLATION_AND_SINGLETON_FIRST_SHELL_CHAMBERS.md), SHA45a2a25b08f390b579503ef124510e7722de526df2e179c6d3788819175d853b. The transported-reading check was also made against the private focused audit original-dual-reading-widths-on-singleton-crossing-chambers-20261211.md, SHAb5c6168a802de4efe6e2f3485d6872aa6cc864d774adbd2d090ac67a00c85884; equations(7) and(10)--(14) above are proved here and do not import a private unproved step.

The bounded optimizer is the reviewed processor sourceab1d3264, included as [Bounded integer-gap joint trace certificates and original readout](BOUNDED_INTEGER_GAP_JOINT_TRACE_CERTIFICATES_AND_ORIGINAL_READOUT.md). Its compensated budget proof and finite-bit costs are imported explicitly; its holomorphic original-root terminal is replaced here. The complete unary affine reader and fixed-dimensional original CVP remain the declared public algorithmic imports. The immutable primary PartTwo.lean SHA0c1151c00be04549d4c13e84e78ef52a063f664057be87ac41804acc2a082f0e has Theorem_Ba at RAW line414; web-extracted line numbering suppresses blank lines and is not a valid replacement for that anchor.

Only analytical derivation and static source preparation were used. No mathematical program, experiment, test, build, repository edit or Git mutation was performed.
