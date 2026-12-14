# Low-rank dual moments, original fibers and priced integer cuts

Alexander Kolpakov — Advent 2026

Analytical proof, 11 December 2026. The exact dual of the bounded whole-shape processor includes its coefficient budgets. A failed dual certificate is not automatically a positive moment functional. This note gives a complete, source-computable operation once explicit first/second-moment tests pass: either obtain an original word through the trial energy, or acquire a valid quadratic original-word predicate which has a quantitatively priced effect on that dual functional. No representing measure, flatness or unknown first is supplied.

## 1. The actual bounded dual, including multiplier prices

Use the public [bounded conjugate scalar-menu processor](BOUNDED_CONJUGATE_SCALAR_MENUS_AND_INPUT_AFFINE_MOVE_BANKS.md), including Section10's variable scalar shapes. Work in the ACTUAL integer coordinates z in Z^d of the original rational affine source, with original nonnegative positive-definite quadratic objective q(z). The original zero, when excluded by the problem and contained in this source, has a known integer coordinate z_forbid; an affine packing need not send it to field zero. Retained subsets and pooled exceptions have the same meaning as in that processor.

Fix an actual source-built chamber C_(F,c), its original incumbent Umax, and the physical SOS order s. With A(q)=(1+q)^s, rearrange the processor identity as

    E(X):=Psi_Q-nu[A(q)-A(Umax)]+sum_j mu_j h_j
                                      +v_s^t Z v_s=1.       (1)

Let B_U be the compact convex set of all coefficient variables X satisfying the structural row/field equalities, whole-shape hypographs, positive floors, fixed budgets and

    Z+nu[A(Umax)-A(U)]e0e0^t>=0,                           (2)

but NOT the polynomial coefficient identity (1). In particular every mu_j belongs independently to its written interval [0,B_j]. The objective is the rational linear Phi=av S+2 sum_i rho_i.

For a real linear functional Lambda on physical polynomials of degree at most2s, the exact Lagrange dual function is

    D_U(Lambda)=Lambda(1)+sup_(X in B_U)
                                  [Phi(X)-Lambda(E(X))].   (3)

Every feasible primal certificate has objective at most (3). The strict baseline of the public proof is interior in the structural equality space before imposing (1), so the usual finite-dimensional separation argument gives strong duality for this bounded convex problem. This statement does not assert that an optimal dual is rational, a moment functional, flat, or of small rank.

There is also an explicit bounded region containing a near-optimal dual. The original baseline has strict Z-budget and Z_U PSD margins bounded below by epsilon_Z>0. Every coefficient polynomial p of degree<=2s has a rational symmetric coefficient Gram G_p with v_s^t G_p v_s=p and ||G_p||_F<=||coeff(p)||_2: choose one monomial split alpha=beta+gamma for each coefficient, using half entries off the diagonal. Different monomials use different pairs. Therefore perturbing only Z by G_p preserves B_U whenever ||coeff(p)||<=epsilon_Z/2. This changes E by p while leaving Phi unchanged. Consequently

    D_U(Lambda)>=Phi(X0)+(epsilon_Z/2)||Lambda||_2.         (4)

On the attained coefficient space, the known rational Pmax bound on the primal objective therefore excludes sufficiently large dual norms from approximate minimization. All these norm bounds have polynomial logarithmic height in the expanded input. Finite-precision optimization can search bounded dual candidates, but the exact moment tests below are additional checks, not a consequence of approximate optimality.

The scalar cut multipliers separate in (3). Holding all other bounds fixed gives

    D_U(Lambda)=D_U,without-cuts(Lambda)
                      +sum_j B_j max(0,-Lambda(h_j)).      (5)

Thus a negative Lambda(h_j) is permitted in the bounded dual: it is PAID, rather than forbidden. Likewise the upper Z budget prevents automatic inference that the coefficient functional has a PSD Hankel moment matrix. These features must not be dropped when interpreting a failed optimum.

If a new valid predicate h is added with an independent multiplier 0<=mu<=B, all old bounds unchanged, then exactly

    D_U,new(Lambda)=D_U,old(Lambda)
                                      +B max(0,-Lambda(h)). (6)

This is an identity for each fixed functional, not a conclusion about the next dual minimizer.

## 2. The tested low-rank moment data

Suppose a written rational Lambda is supplied by a dual search or any other paid source-only computation. First require w=Lambda(1)>0 and set ell=Lambda/w. Form

    m_i=ell(z_i),  M_ij=ell(z_i z_j),
    Sigma=M-mm^t.                                          (7)

Check Sigma>=0 by exact rational LDL and check ell(q)<=U. Equivalently the normalized first moment matrix [[1,m^t],[m,M]] is PSD. If either check fails, this particular low-rank operation reports a miss; the full bounded dual may still be valid. For SOS order s>1 no unproved implication from a radial moment bound to this energy test is used.

Let k=rank Sigma. If k exceeds the paid original-CVP dimension limit, report a miss. All ranks here are exact rational ranks. A small numerical eigenvalue is not declared zero. The useful regime is k=O(log^2(2d)), where the existing exact original CVP interface has cost2^O(k) times a fixed polynomial in written bits.

Acquire an ordinary integer row basis

    T of ker_Q(Sigma) intersect Z^d,
    rank(T)=d-k.                                           (8)

The row lattice is saturated: if an integer row has a nonzero integer multiple in the kernel then it is already in the kernel. Smith normal form therefore has all nonzero invariant factors equal to1, so

    T Z^d=Z^(d-k).                                         (9)

This primitivity is essential; merely selecting integer rows spanning the same rational subspace would not justify (9). Rational elimination, saturation and normal forms compute (8), with polynomial height in the rational moment data and original dimension.

Every row t of T has zero variance. Therefore for a=t m and j=floor(a),

    ell((t z-j)(t z-j-1))=(a-j)(a-j-1).                    (10)

If any coordinate of Tm is nonintegral, (10) is strictly negative. The displayed polynomial is nonnegative on EVERY actual integer-coordinate original word, because t z is an integer. This immediately supplies the new predicate required below. No source word, atom or finite-shell value has been obtained or presumed.

## 3. An actual low-dimensional original fiber

Otherwise a=Tm is an integer vector. By (9),

    C={z in Z^d:Tz=a}                                     (11)

is a nonempty actual affine lattice of ordinary rank k. Its anchor and difference basis are computed by Smith/Hermite normal forms. Minimize the ORIGINAL q on C, excluding z_forbid if required. This is an exact low-dimensional CVP, not a search in the feature metric.

If k>0, exclusion of at most one original zero retains a nonempty lattice. Use the ordinary nonzero-aware CVP rule proved in the public menu adapter: unrestricted CVP first; if the excluded point is a minimizer, the closest allowed point cannot be in twice the homogeneous difference lattice about that point, by midpoint strict convexity. The nonzero parity cosets give a complete2^O(k) procedure; complete ties have the same paid single-exponential scale. When the original objective is centered at the excluded zero, the homogeneous SVP shortcut is valid. Rank-zero fibers are checked as single points.

Let mu_C be the exact minimum over allowed original words in C. If mu_C<=U, return its verified original minimizers. They are genuine original competitors through U, even if they leave the auxiliary chamber. In particular a first is recovered when U equals the unknown original minimum. No claim of optimality is made merely from a candidate at a larger trial U.

Suppose instead mu_C>U. Put M_C=max(1,mu_C) and define

    h_C(z)=q(z)-mu_C+M_C ||Tz-a||_2^2.                    (12)

This is nonnegative on every allowed original word. Inside C this is the defining CVP lower bound. Outside C the integer residual has squared norm at least1, so q(z)-mu_C+M_C||Tz-a||^2>=0 follows from q>=0. There is no statement that C contains the unknown first.

The same predicate is strictly violated by the supplied moments. Since T Sigma=0 and Tm=a,

    ell(||Tz-a||^2)=0,
    ell(h_C)=ell(q)-mu_C<=U-mu_C<0.                       (13)

If k=0 and C consists only of the forbidden original zero, there is no finite mu_C. In that case T is a square unimodular matrix and

    h_C(z)=||Tz-a||^2-1                                  (14)

is nonnegative on every allowed original word and has ell(h_C)=-1. In the homogeneous coordinates this explicitly includes k=0, a=0 and C={0}. This handles the empty allowed fiber without an infinite coefficient or an invalid minimum.

Equations (10)--(14) prove the following complete alternative: every exact rational normalized PSD moment candidate with ell(q)<=U and covariance rank at most the paid limit yields either an actual original word through U or a strict, globally valid quadratic original-word cut. The conclusion does not require a representing measure or flat extension. It also does not make the affine fiber (11) a first-retaining section.

### How integral sign-moment columns force a small original section

On a genuine nonzero half-sign source \(x=A(1,\sigma)^{\mathsf T}/2\) with integral columns \(A\) in the original lattice basis, let \(\Gamma\succeq0\) be rational with unit diagonal. Check its uncentered physical second moment \(X=A\Gamma A^{\mathsf T}/4\) and \(\operatorname{tr}(GX)\le g\), with \(g>0\). At \(X=0\), the inequality \(\|z\|^2\ge1\) already separates. Otherwise for each \(u_i=A\Gamma e_i\) find the least positive integer \(d_i\) making \(w_i=d_i u_i\) integral. Select spanning columns by increasing clearance, and let \(D\) be their largest clearance. They span \(\operatorname{im}X\) since \(\operatorname{im}(A\Gamma)=\operatorname{im}(A\Gamma^{1/2})\). Test every nonzero pair difference of these original words and zero at the original grade. A hit returns an original cap word, possibly outside the source.

On a miss the physical rank is less than \(2^{53D^2}\). Indeed \(u_i u_i^{\mathsf T}\preceq4X\) by Cauchy–Schwarz. In physical coordinates divided by \(\sqrt g\) the points lie in an ellipsoid with squared semiaxes summing to at most \(4D^2\), separated by more than one. Retain the largest \(p=\min(\operatorname{rank}X,64D^2)\) axes. Each discarded norm is at most \(1/4\), so balls of radius \(1/3\) about the projections are disjoint. Their union fits in an ellipsoid with axes \(\sqrt{2(a_i^2+1/9)}\). Volume comparison and arithmetic–geometric means give at most \((2+72D^2/p)^{p/2}\le(25/8)^{32D^2}<2^{53D^2}\) points for \(p>0\). The first expression increases with \(p\). If \(d\Gamma\) is integral, \(D\le d\). Individual physical clearances allow a smaller bound.

At \(2\Gamma\) integral the stronger bound is **rank at most 15** after a polynomial row scan. Put \(M=2\Gamma\). In an independent principal block \(H=M_{II}\), the vectors \(H^{-1}M_{Ij}\) have Gram \(M\), also for singular \(M\). The constructive norm-two root algorithm gives their integral simple-root coordinates. The \(A,D\) blocks have integral Euclidean coordinates, and \(E_6,E_7,E_8\) embed in \(E_8\) with coordinates either integral or all half-integral. Pairing coordinates by \((a,b)\mapsto(a+b,a-b)\), with zero padding on integral blocks, gives an integral \(R\) with \(R^{\mathsf T}R=4\Gamma\). The actual row words \(w_j=A R_{j,:}^{\mathsf T}\) satisfy \(\sum_j w_jw_j^{\mathsf T}=16X\). If every nonzero row costs more than \(g\), there are at most 15 such rows. With only \(A,D\) blocks the integral factor of \(2\Gamma\) gives seven. [Constructive root algorithm, §6](FORCED_ROOT_BLOCKS_AND_REFERENCE_FREE_INTEGRAL_GRAM_COMPLETION.md#6-acquiring-the-chart-from-every-forced-integral-norm-two-block)

In both cases saturate \(\operatorname{im}X\) in the original lattice and solve exact SVP at its measured rank \(k\). After a miss, integral rows \(T\) with this common kernel give \(\|Tz\|^2\ge1\) on every nonzero original cap word, while \(\operatorname{tr}(TXT^{\mathsf T})=0\) at the supplied query. At rank zero take \(T=I\). A full-rank miss proves the cap empty. The cost is \(2^{O(k)}\) times a polynomial in written input and query size, hence polynomial at any fixed clearance. Acquiring a query with these clearances is a separate cost. [Integral PSD capture under a primitive promise](PRIMITIVE_INTEGRAL_PSD_CAPTURE.md)

## 4. What this does to the bounded certificate problem

For any cut h from the preceding alternative, Delta=-Lambda(h)>0 is an exact rational of polynomial written height. Replace it by

    h_tilde=h/Delta,
    Lambda(h_tilde)=-1.                                  (15)

It remains a valid original-word predicate. Add it to (1) with a new multiplier in [0,2]. By (6),

    D_U,new(Lambda)=D_U,old(Lambda)+2.                     (16)

The old dual function is at least the nonnegative objective of the old strict baseline. Hence the same Lambda cannot still certify an upper objective of1 after this addition. This is a finite, quantitatively priced removal of that particular low-rank dual witness. It does not imply that another low-cost dual witness is absent or has smaller rank.

All old primal points remain feasible by setting the new multiplier to zero. A strict baseline also remains available without enlarging the old budgets. Let H_tilde be an exact symmetric coefficient Gram for h_tilde in the current v_s basis, with rational operator upper bound Hbar. Let epsilon_Z>0 lower-bound the old uniform strict Z/Z_U eigenvalue and Z-budget margins. Choose mu_new=min(1/2,epsilon_Z/[4(1+Hbar)]) and replace Z0 by Z0-mu_new H_tilde. The identity is restored, 0<mu_new<2, and all old matrix margins remain positive. Since (12) and (14) are quadratic and (10) is quadratic, every cut fits the existing physical SOS order s>=1; W does not grow. Only the number of scalar cut multipliers and their written heights grow.

The predicates in (10), (12) and (14) are globally valid on the original allowed affine lattice. They may therefore be frozen and reused at every subsequent original energy U, preserving the fixed-Umax monotonicity. They also preserve any previously specified retained first subset and any separately pooled exceptional words. Restarting or continuing the priced optimizer must update its known-ball constants and confidence bookkeeping; previous returned original competitors remain in the pool.

## 5. Heights, false branches and a robust variant

The moment tests, normalization, exact rank, primitive rows and original affine fiber bases have polynomial bit cost in d and the written moment/source heights. A CVP incumbent obtained from an actual fiber point bounds the exact minimizing coordinates using the smallest eigenvalue of its rational positive Gram. Rational determinant bounds show that those coordinate and objective heights are polynomial in the same input heights. Thus mu_C, M_C, every cut coefficient and the normalization (15) have polynomial bit length, including an exponentially small but rational strict deficit. No integer range, lattice index or original energy is enumerated numerically.

The one-step cost is2^O(k) times a fixed polynomial in the written original, moment and cut data. All failed tests and wrong original candidates are charged. For a portfolio of B calls, the total is the sum of those costs, with a predetermined dimension, cut-count and written-height limit if a strict quasipolynomial overall bound is desired. No convergence bound for repeated adaptive cuts is inferred from (16). Numerical approximate moment output need not have an exact low-rank rational representative.

There is nevertheless an exactly testable robust variant. For any acquired primitive integer row matrix T and integer a with a low-dimensional fiber C, compute its original minimum as above. If mu_C>U, the globally valid predicate (12) still works whenever

    ell(q)-mu_C+M_C ell(||Tz-a||^2)<0.                    (17)

Thus an exact zero variance is sufficient but not necessary. With a nonintegral reading mean, the integer-gap test is similarly

    Var_ell(t z)<(a-j)(j+1-a),  j=floor(a).                (18)

Both tests use the actual rational moments. A proposed approximate kernel or integer row receives no guarantee until (17) or (18) passes. Failure is an affordable miss rather than a presumed relation.

## 6. Actual carry chambers and mixed affine predicates

The public [fixed-native-rank singleton bank](SINGLETON_CARRY_CHAMBERS_AT_EVERY_FIXED_NATIVE_RANK.md) supplies actual frames F, half-integer c, and the exact source inequalities on u=F^(-1)x. In original integer coordinates these become written rational linear inequalities. The first-track reference interval is [1/(2(c+1)),1/(2c)] and the transverse bounds are those of that source; other tracks retain their stated caps. No arbitrary singleton polytope is substituted here. The bank's promised occupied member is not recognized by any moment test.

For a rational affine reading y and known interval [a,b], the valid quadratic predicate (y-a)(b-y)>=0 gives, for any normalized PSD moments satisfying its nonnegative moment,

    Var_ell(y)<=(ell(y)-a)(b-ell(y))<=(b-a)^2/4.           (19)

These inequalities can bound covariance in actual chamber directions even without representability. They do not automatically make the full covariance low rank or make an original integer score interval short; the frame transport is retained in every reading.

For the original quadratic q(x)=x^t G x, write m and Sigma in the actual original vector coordinates, by exact affine transport of (7). A first-only affine comparison q(Ax+u)-q(x)>=0 has moment

    q(Am+u)-q(m)+Tr((A^t G A-G)Sigma).                   (20)

Pure translations A=I constrain only the mean; their covariance term cancels. For the actual integral rank-one moves A=I+2b f of the public source-built bank, where f is an integer row, the covariance term is exactly

    4 f Sigma G b+4 q(b) f Sigma f^t.                    (21)

This identifies the part of those mixed predicates that can influence a dual covariance. Its sign is not universally negative, so it supplies no automatic upper bound on covariance or positive whole-shape margin. The low-rank alternative of Sections2--4 is instead an actual additional operation whenever the measured data pass, and produces new original inequalities while retaining all firsts.

## 7. Negative integer-gap localizers use the same budget mechanism

The mechanism applies more generally to any rational polynomial p of degree<=s-1 and any actual integer reading l(z). For every integer a,

    h(z)=p(z)^2(l(z)-a)(l(z)-a-1)>=0                     (22)

on all original integer-coordinate words. If a source-computed truncated functional has Lambda(h)<0, normalization (15) and the exact price (16) apply. The degree is at most2s, so the current W=binom(d+s,s) is unchanged. Coefficient-Gram construction and its norm bounds have polynomial cost in W and all written coefficients. A negative rational localizer witness gives such a p by exact LDL; it is not an atom extraction.

Separating all integer a by a matrix-polynomial inertia computation is a separate acquisition step. Once a particular rational witness (22) is returned, this note completely prices its insertion and its effect on the ACTUAL bounded dual. A negative localizer does not literally exclude that functional from the enlarged bounded dual: it increases its support-function price. Neither such cuts nor low covariance rank are guaranteed to occur on every failed optimum.

## 8. Acquiring a near-optimal rational bounded dual

The rational functional needed by Sections2--7 can itself be acquired from the written source and the bounded primal class. This does not make it positive, normalized, low rank or flat. Fix a trial U, the already acquired structural class B_U, its strict baseline X0 with E(X0)=1, and an accuracy 0<delta<=1. The following procedure is deterministic classical after those written objects are present. It invokes the same paid known-ball rational convex optimizer used by the public whole-shape processor, with a different linear objective.

Write p=binom(d+2s,2s) for the dimension of the physical coefficient space, using its ordinary Euclidean norm. Take a rational upper bound Pmax>=sup_(X in B_U) Phi(X) and put Phi0=Phi(X0). Such a bound follows directly from the written coefficient budgets. Set

    rho=epsilon_Z/2,
    R=(Pmax-Phi0+1)/rho.                                  (23)

By (4), D_U is coercive. It is finite and continuous, being a linear term plus the support function of a compact set. It therefore attains its minimum Dstar. Since D_U(0)<=Pmax, every minimizer Lambda_star satisfies ||Lambda_star||<R. Strong duality from Section1 identifies Dstar with the bounded primal optimum. The fixed outer search ball is ||Lambda||<=2R. No rationality of an exact minimizer is assumed.

Acquire a rational bound

    K>=max(1, sup_(X in B_U) ||coeff(1-E(X))||_2).          (24)

The fixed polynomial map E is affine linear in the coefficient variables, so its written matrix and their fixed budgets give (24), for example by triangle and row-sum bounds. Its logarithmic height is polynomial in the expanded source. The function D_U is globally K-Lipschitz: it is the supremum of the affine functions Phi(X)+Lambda(1-E(X)) with slopes bounded by K. If tau>=Dstar+a for any a>0, the exact level set inside the outer ball contains the ball

    B(Lambda_star, r_a),  r_a=min(R/2,a/(2K)).              (25)

Indeed its points remain inside ||Lambda||<2R and have D_U<=Dstar+a/2<=tau. This is the needed interior certificate for a robust level test; the exact optimum level set need not have interior.

For a rational query Lambda and epsilon>0, maximize the linear objective

    X -> Phi(X)-Lambda(E(X))

over B_U, to additive error epsilon, returning an EXACTLY FEASIBLE rational X. The known baseline and structural equality coordinates are those already proved for B_U before imposing E=1. All whole-shape cone calls still use the public exact rational hypograph separators. Removing E=1 does not discard any budget or cone, and the baseline is still strictly interior in the remaining structural equality space.

The objective coefficients now depend on the written Lambda. Their norm and range follow from its written height, the fixed coefficient map and the fixed variable budgets. Mixing an optimum with the baseline gives the usual near-optimal interior ball with radius at least the baseline radius times a rational epsilon/objective-range factor. Consequently this inner optimization has polynomial cost in the expanded dimensions, the source and query bit lengths, and log(1/epsilon). It does not use an unpriced SDP solver, a dual-reconstruction routine or an exact optimum on an algebraic boundary. Its rational output remains feasible by the same inward-slack construction as in the public processor.

Let

    L=Lambda(1)+Phi(X)-Lambda(E(X)),
    g=coeff(1-E(X)).                                     (26)

Then L<=D_U(Lambda)<=L+epsilon. If L>tau, every Lambda' with D_U(Lambda')<=tau satisfies the exact rational cut

    g dot (Lambda'-Lambda)<=tau-L<0.                     (27)

This follows because the single feasible X supplies an affine lower support function for D_U at every Lambda'. Its weaker central cut g dot (Lambda'-Lambda)<=0 is sufficient for a rounded ellipsoid. If g=0 and L>tau, the exact sublevel is empty. If L<=tau, return an approximate YES with this rational Lambda and the sound bound D_U(Lambda)<=tau+epsilon. It is not an assertion that D_U(Lambda)<=tau.

Use (27), together with exact separation of the outer ball, in a bounded rounded ellipsoid. The clock is chosen for the known inner radius (25). If the clock expires with no approximate YES, report a timed NO. This implies

    Dstar>tau-a,                                         (28)

since otherwise (25) would supply a preserved ball of radius r_a and the valid central-cut process could not exhaust that clock. In particular, a timed NO is not an exact assertion that the level tau is empty. With p-dimensional roundoff controlled as in the public known-ball algorithm, its count is polynomial in p and log(1+R/r_a). A sufficient positive scale is r_a, not a spectral gap of an unknown dual matrix.

For completeness, a robust binary search uses epsilon=a=delta/16. Start with

    LB=Phi0,  UB=Pmax,  stored Lambda=0.

The initial interval contains Dstar, and the stored witness has D_U(Lambda)<=UB. At tau=(LB+UB)/2, an approximate YES updates UB to min(UB,tau+epsilon), storing its witness when it improves UB. A timed NO updates LB to max(LB,tau-a). These updates preserve both invariants. Each new interval has width at most half the old width plus delta/16. Stop when UB-LB<=delta/2. This takes O(log(2+(Pmax-Phi0)/delta)) tests and returns a rational witness satisfying

    D_U(Lambda)<=Dstar+delta/2.                           (29)

All endpoints, queries, feasible inner points and cuts are rational. The outer ellipsoid uses a fixed rounding precision determined by p, R and r_a; therefore every query has a predetermined polynomial bit bound. The inner linear objective and its requested additive accuracy then have polynomial written height, as do the returned support cuts. Rounding the outer ellipsoid after each update prevents a recursive growth of unrounded denominators. All false threshold calls use the same finite clock; there is no scan of a numerical objective range.

Thus near-optimal bounded-dual acquisition costs a fixed polynomial in the written expanded dimensions and coefficient heights and in log(1/delta), on top of the already paid source preparation. The same statement remains valid after a finite list of cuts, using its actual enlarged budgets, predicates and updated strict-baseline margin. A prescribed portfolio of grades or adaptive cuts charges its total call count, expanded heights and preparation confidence. This procedure itself adds no probabilistic reconstruction event.

The acquired rational functional must STILL pass the exact normalization, PSD, energy and rank tests of Section2 before its low-rank original-CVP alternative applies. Alternatively an available negative localizer may yield Section7's priced cut. A near-optimal dual can fail all these tests. The procedure supplies a source-only bounded dual, not universal moment structure, an original first, or a bound on the number of useful refinements.

## Sources and scope

The primal class, exact rational whole-shape cuts, fixed-Umax identity, strict baseline and original fiber/nonzero-CVP contract are in the public [Bounded conjugate scalar menus and input affine move banks](BOUNDED_CONJUGATE_SCALAR_MENUS_AND_INPUT_AFFINE_MOVE_BANKS.md), including its additive Section10. The exact source geometry and first-retention promise are in [Singleton carry chambers at every fixed native rank](SINGLETON_CARRY_CHAMBERS_AT_EVERY_FIXED_NATIVE_RANK.md). The first-only move bank and its original transport are those already proved in the public menu source. The quadratic fiber predicate (12) and the exact finite-budget price (16) are the additional operations developed here.

The companion [Exact integer-gap separation and flat original-word readout](EXACT_INTEGER_GAP_SEPARATION_AND_FLAT_ORIGINAL_WORD_READOUT.md) supplies all-integer-gap separation and flat extraction for use with this finite-budget accounting.

At an unknown first grade mu, a passing low-rank moment candidate either yields an actual first or an additional globally valid original predicate. This is a meaningful alternative at that candidate, not a theorem that every failed bounded optimum supplies such a candidate, or that finitely many such alternatives force passage. Full-rank or nonpositive budgeted dual functionals, exact-rank acquisition and the number of successive useful cuts remain explicitly outside the guarantee.

All work is static analytical proof and source preparation. No mathematical program, numerical experiment, test, build, repository edit or Git mutation was performed.

## Physical residuals at the same query

The rank-fifteen test above extends to nearby data. In its integral half-sign source let \(A\) denote the original columns, \(\Gamma\) the rational positive semidefinite correlation matrix and \(S=A\Gamma A^t/4\). Round \(2\Gamma\) entrywise to an integral matrix \(M\) and test \(M\succeq0\) exactly. A passing matrix has diagonal two. The root factorization above gives \(R^tR=2M\). Its physical row words have total grade \(16E_0\), where \(E_0=\operatorname{tr}(GA M A^t)/8\). If none is nonzero through the integer cap \(g\), the rank of their span is at most \(\lfloor16E_0/(g+1)\rfloor\). Solve the original saturated section on that span. After a miss let \(Q_\perp\) be the rational squared distance to the span in the original Gram, and let \(h\) be the rational gcd of its diagonals and doubled off-diagonals. Every remaining nonzero cap word has \(Q_\perp[x]\ge h\). Thus \(\operatorname{tr}(Q_\perp S)<h\) separates the **original** query, even when its difference from the rounded matrix has both signs. For full span the section search already decides the cap.

An ordinary coordinate-plane version uses a cap-containing integral prefix \(F\) and a coordinate box \([-K,K]^D\). On a supplied rational affine plane of dimension \(p\), enumerate the clipped nearest-integer patterns on all faces of the half-integer arrangement, including unbounded faces and ties. A tuple at squared coordinate distance below \((b+1)/4\) differs from one pattern on at most \(b\) coordinates. Complete these coordinates by exact original affine CVP (with nonzero SVP in a zero coset). This costs \((1+DK)^{O(p)}(D+1)^{O(b)}2^{O(b)}\operatorname{poly}(\mathrm{bits})\). A complete miss proves the distance floor for all cap words, giving a strict cut whenever the old squared residual is smaller. Numerical \(K\), plane rank and correction rank are all charged.

There are two ways to price a residual at a measured mean. Use a fixed-rank isometric dyadic mark, a certified \(0<a\le s_1(L)\), a verified incumbent \(B\), and \(a\le g\le B\) with \(B/a\le\Pi=\operatorname{poly}(n)\). These bounds can be acquired: approximate the first canonical squared slope from below within two, then run the verified all-center Gaussian routine on its first block at a center several times its polynomial approximation radius away from zero. An accepted point is an original nonzero incumbent of polynomially bounded grade relative to \(a\). [All-center Gaussian bound](../dyadic-single-row/QUOTIENT_GAUSSIANS_AND_ALL_SUCCESSIVE_MINIMA_AT_FIXED_CYCLOTOMIC_RANK.md)

* **A covariance plane.** For mean \(m\), covariance \(C\succeq0\) and \(\operatorname{tr}(G(C+mm^t))\le g\), take a rational projection \(P\) of rank \(d\). Set \(E=(1-P)C(1-P)^t\), \(\eta=(1024N\Pi)^{-1}\) in ordinary dimension \(N\), and \(R=\operatorname{av}_J E+\eta gG^{-1}\), where the average conjugates the covariance by the mark. The canonical-slope optimizer gives an invariant rational \(A\) with \(s_1(L,A)\ge1\) and \(v=\operatorname{tr}(AR)\) within a factor two of the infimum under this normalization. Indeed the graded blocks of the \(R^{-1}\)-filtration with squared slopes \(s_i\) are rescaled by rational factors between \(1/s_i\) and \(2/s_i\); the optimal trace is \(\sum_i d_i/s_i\). At \(v\le1/12\), every original cap point has \(A\)-grade at most \(v/\eta\), and the measured squared distance to \(m+\operatorname{im}P\) is at most \(v\). Mesh its parallel projection to squared accuracy \(1/256\) in \((3+32\sqrt{dv/\eta})^d\) centers. Every cap word at squared distance at most \(3/32\) from the plane is within squared distance \(25/256<1/9\) of a center. Certified affine lists there return an original word after repricing or prove the valid distance floor \(3/32\), strictly above the measured value. [Centered metric optimization](INVERSE_COVARIANCE_AFFINE_CAP_ORACLES_AND_SCHUR_RESIDUAL_READOUT.md) · [Complete fixed-rank lists](../dyadic-single-row/COMPLETE_AFFINE_BALLS_IN_EVERY_FIXED_CYCLOTOMIC_MODULE_RANK.md)
* **Finite coordinate data.** Let \(F\) be an original basis of a primitive prefix containing the entire cap, and \(H=F^tGF\). Suppose literal nonnegative unary and pair tables have consistent marginals and cap-covering finite alphabets. At one coordinate \(i\), use its indicators \(\delta_j\), masses \(p_j\) and cross columns \(c_j=\ell(z\delta_j)\). Test the joint Gram of the coordinates and indicators for positive semidefiniteness. Put \(u_j=c_j/p_j\) for positive mass and zero otherwise. The measured prediction error is exactly \(v_i=\operatorname{tr}(H[\ell(zz^t)-\sum_{p_j>0}c_jc_j^t/p_j])\). It uses only pair data because \(Q(z)=\|Fz-Fu_{z_i}\|_G^2\) expands linearly in the features \(zz^t,\delta_j z,\delta_j\). If \(v_i\le a/16\), run a complete original list through squared distance \(a/9\) at each positive-mass center. After misses, every nonzero cap word has \(Q(z)/a\ge3/32\): a zero-mass label has center zero and grade at least \(a\). The old value is at most \(1/16\). The cost is one expected fixed-rank list call per occupied label plus polynomial table and bit work. No joint probability law is required.

The covariance plane can itself be acquired. Suppose some real invariant \(A_*\) satisfies \(s_1(L,A_*)\ge1\), \(g\operatorname{tr}(A_*G^{-1})\le1/(64\eta)\), and the sum of eigenvalues after the largest \(r\) of \(A_*^{1/2}CA_*^{1/2}\) is at most \(1/128\). Principal-minor volume sampling of \(2r\) scalar coordinates gives some Schur residual of trace at most twice this tail: its expected trace is \((2r+1)e_{2r+1}/e_{2r}\), where \(e_j\) are the elementary symmetric functions of the eigenvalues. For rank at most \(2r\) choose an independent principal minor directly. Enlarge the selected coordinates to their complete conjugate-pair eigenspaces of the mark. The Schur residual only decreases, and these same eigenspaces are orthogonal for every invariant metric. Enumerate all sets of at most \(2r\) such blocks, retaining independent reading rows in each conditional covariance; their projections have rank at most \(4k r\) for native rank \(k\). Each projector is defined over the real cyclotomic field. Write it as \(UV\) with \(VU=I\); approximate the factors rationally and use \(U'(V'U')^{-1}V'\). Polynomial-bit precision makes the operator error in \(G\)-norm at most \(1/(32\sqrt{1/(64\eta)})\). The cap-trace bound then keeps the residual trace below \(1/40\) (apply the triangle inequality to the covariance square root), and the ridge costs at most \(1/64\). Thus the factor-two optimizer passes \(1/12\). For \(r=O(\log n)\) and fixed native rank, both the block bank and every mesh have strict expected quasipolynomial cost. Failure of all measured guards leaves the cap undecided. [Deshpande–Rademacher, Section 5](https://arxiv.org/pdf/1004.4057)
