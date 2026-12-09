# General odd-moment hypersurfaces give complete scale readout

Analytical research note, 2026-12-08. The working proof and final repository copy received four full saved-copy reviews from root, proof auditor, Socratic peer and results auditor: all PASS. Mathematics and citations are frozen. The result gives complete listing from a supplied certified equation, with its cap loss and written-dictionary cost explicit; it does not supply that equation or establish global radius coverage. No mathematical programs or experiments were run.

Cost upgrade, 9 December 2026: [direct number-field factorization](FACTORIZATION_ODD_MOMENT_READOUT.md) replaces the normalized-divisor acquisition below by irreducible factorization over K, giving (n+D+2)^{O(l)} beta^{O(1)} with an absolute exponent on ORIGINAL bit length. Under the same certificate and degree hypotheses, l=polylog(n) suffices for quasipolynomial readout even when the full dictionary is larger than polylogarithmic. Sections 1--7 below preserve the original Basu implementation and its valid, more conservative cost; their N=polylog(n) requirement is specific to that implementation. The complete-listing contract, H/max(1,l-1) cap loss, and missing relation/radius and higher-rank line acquisition are unchanged.

## 1. Statement and written parameters

Let n>=2 be dyadic, K=Q(zeta_(2n)), R=O_K, and let I be any nonzero fractional R-ideal with positive invariant rational metric q(x)=av_K(alpha x bar(x)). Supply a rational B>=0 and distinct positive odd taps

    1<=a_1<...<a_l=A<2n,

and a nonzero polynomial P in K[X_1,...,X_l], where X_j represents sigma_(a_j)(x) and has weight a_j. Let its weighted degree be at most D. Unused variables can be deleted; thus A<=D whenever at least one variable is present. For l>=2 put

    d=l-1, h=2^ceil(log_2 d), and assume D<2n/h.              (1)

The supplied certification is on the ENTIRE inflated original ball:

    P((sigma_(a_j)x)_j)=0 for all x in I with q(x)<=dB.       (2)

There is an algorithm listing the COMPLETE nonzero original B-ball. Its arithmetic part has zero-error expected quantum running time; its exact finite-dimensional algebraic operations are deterministic. No principal generator or free R-basis of I is assumed; ordinary integer normal forms are acquired. After acquired factor parameters have passed the exact scale tests, at most 2n floor(D/w) scale candidates remain, where w is the first relation degree acquired below. Every failed factor and arithmetic proposal is charged separately. Zero is handled directly.

For l=1 the premise (l-1)B=0 is NOT sufficient: P=X_1 illustrates this. Instead require certification through B and D<2n. Any nonzero target x gives 2n distinct values sigma_(a_1)(zeta^k x), all roots of the nonzero one-variable P. Its ordinary degree is at most D<2n, a contradiction. Thus this separate one-tap branch excludes every nonzero target. Equivalently the inflated-cap convention is max(1,l-1)B, with the hypersurface construction below restricted to l>=2. B=0 is handled immediately. A nonzero constant certificate excludes every target directly; the substantive case has at least one variable.

Define the FULL written weighted dictionaries and parameter expansion bound

    W_v={mu in Z_(>=0)^l: sum_j a_j mu_j=v},
    N=sum_(v=0)^D |W_v|,  M=binom(D+d,d).                  (3)

Their acquisition, not merely the sparse support of P, is charged. Let beta include all original source, cap, tap and coefficient bit lengths. A conservative bound for the complete procedure is

    (n+D+N+M+2)^{O((N+1)^2)} beta^{O(1)}.                 (4)

All original-height exponents are absolute constants. In particular this is quasipolynomial in n when N is polylogarithmic: D<2n and l<=N give log M=O(l log(2n+l))=polylog(n). Merely log N=polylog(n) is insufficient for the algebraic parameter step. No exponential original-SVP term remains. In the shared-Witt regime D=O((log log n)^2), the full odd-tap bank has N=exp(O(sqrt D))=polylog(n), so (4) is affordable. The cap loss d remains explicit.

Additional original congruences may be imposed by exact final filtering of the complete list. The input certification remains (2) on the whole inflated ball; a certificate confined to a single residue class is not substituted for it.

## 2. The atom map and its first relation

Consider the polynomial map over Q

    Phi_d: (Z_1,...,Z_d) |-> (sum_(i=1)^d Z_i^(a_j))_(j=1)^l.

Its generic rank is d. Indeed, the Jacobian minor from any d distinct taps is a nonzero constant times det(Z_i^(a_j-1))_(j,i). In its determinant expansion different permutations give distinct exponent vectors because the a_j are distinct, so the determinant is not the zero polynomial. Therefore the first d corresponding coordinate functions are algebraically independent in characteristic zero. The image has dimension d=l-1.

The kernel of substitution

    Q[X_1,...,X_l] -> Q[Z_1,...,Z_d]                       (5)

is prime of height one. It is graded by the positive tap weights, because substitution sends weight v to ordinary homogeneous degree v. The same dimension and primeness statements hold after extension to an algebraic closure.

For v=1,...,D, acquire the integer coefficient matrix B_(d,v) whose columns are the expansions of Phi_d(X^mu), mu in W_v, in the ordinary degree-v monomials in Z. It has at most binom(v+d-1,d-1) rows. Each column is nonzero and has nonnegative coefficients whose sum is d^(sum_j mu_j)<=d^D. Repeated sparse multiplication, followed by rational elimination, acquires these matrices and their kernels in time polynomial in N,M,D,d and the relevant written heights. Their integer entry bits are O(D log(d+1)).

If there is no nonzero kernel through degree D, report that the nonzero original B-ball is empty. This is a valid exclusion under (2): for any nonzero target x, finite-grid transfer gives

    P((sigma_(a_j)(x) sum_i Z_i^(a_j))_j)=0.               (6)

The diagonal scaling is invertible, so this is a nonzero polynomial relation of weight at most D. Its nonzero homogeneous components give a nonzero kernel at some v<=D, a contradiction. This does not require a supplied bound for the first relation's degree.

Otherwise let w be the first nonzero kernel degree and choose a nonzero rational polynomial Q in that kernel. It is absolutely irreducible. If it factored over an algebraic closure, its positive-weight homogeneity would make its nonconstant factors homogeneous: the minimum and maximum weights add under products, so their weight widths must both vanish. Since the substitution kernel is prime, a factor of smaller positive weight would lie in it. A nonzero algebraic solution of that integer coefficient-kernel system implies a nonzero rational solution at the smaller weight, contradicting minimality.

The height-one prime in (5) is therefore generated by Q, over Q and over an algebraic closure. In particular the first kernel is one-dimensional. Normalize one nonzero coefficient q_mu to one if desired. Rational elimination bounds every coefficient height by a polynomial in N,M,D; no unavailable implicit-equation oracle is used. Q has at least two monomials, since the substitution of any single monomial is nonzero. Fix one index mu with q_mu!=0 and write S=supp(Q).

## 3. Every target supplies a normalized factor

Equation (6) is the published finite multiplier-grid transfer applied to P: an h-by-d sign matrix gives a 1/h short fraction of the root grid, and D<2n/h forces the specialization to vanish identically. All multiplier words are in the original I. This uses the certificate at dB exactly, with no extra energy slack and no short-word sampler.

For any nonzero target x set s_j=sigma_(a_j)(x). Since the atom-map kernel is (Q), the polynomial

    F_x(X)=(s^mu/q_mu) Q(X_1/s_1,...,X_l/s_l)             (7)

divides P over K. It is homogeneous of weight w, its coefficient at X^mu is one, and its coefficient at X^nu is nonzero for every nu in S. Here s^mu=product_j s_j^(mu_j). More precisely, for each such nu,

    (F_x)_nu=(q_nu/q_mu) product_j s_j^(mu_j-nu_j).

Thus every nu in S other than mu supplies a binomial

    x^(Theta_nu)=b_nu,
    Theta_nu=sum_j (mu_j-nu_j) sigma_(a_j),
    b_nu=(q_mu/q_nu) (F_x)_nu.                           (8)

Each operator Theta_nu in (8) is nonzero: mu!=nu and the distinct taps a_j<2n give distinct automorphisms. An individual operator may be singular. The collection is jointly invertible in the sense proved next. All tap indices are at most A<=D and every total absolute exponent sum is at most 2D.

## 4. Odd parity gives full exponent-difference rank

The rational span of {mu-nu:nu in S} is exactly the hyperplane perpendicular to the tap-weight vector a=(a_1,...,a_l). Homogeneity gives one containment. To prove equality, let lambda in C^l annihilate all these differences. The diagonal Euler derivation sum_j lambda_j X_j d/dX_j then sends Q to a scalar multiple of Q. Consequently the vector (lambda_j p_(a_j)(Z))_j, where p_a=sum_i Z_i^a, is tangent to the moment hypersurface at its generic smooth point. Its Jacobian has rank d=l-1, so the following determinant vanishes identically:

    det[ a_j Z_i^(a_j-1) (i=1,...,d) | lambda_j sum_i Z_i^a_j ]=0.

Expand the last column and the determinant. Each term has one doubled variable Z_i, carrying exponent a_j+a_k-1 for a pair of distinct rows j,k. This exponent is ODD. Every other variable has one exponent a_v-1, which is EVEN; these singleton exponents are distinct. Thus a resulting monomial identifies the doubled variable and, from the singleton exponents, the omitted unordered pair {j,k}. The only two assignments contributing to that monomial interchange rows j,k between the last column and column i. Its coefficient is a nonzero signed product of the other a_v times

    lambda_j a_k-lambda_k a_j.

There is no cancellation from another pair or doubled variable. Hence all these cross-differences vanish, so lambda is proportional to a. This proves the asserted full rank, including l=2 where the singleton list is empty. The tangent argument is an identity on a dense open parameter set and therefore gives the displayed polynomial identity; no smoothness assumption at a special atom tuple is used.

It follows that the group-ring operators Theta_nu have no common character zero. Indeed, if a character chi of Gal(K/Q) killed all of them, the vector (chi(sigma_(a_j)))_j would be perpendicular to their exponent-difference span and hence equal to c(a_j)_j. All its coordinates have absolute value one, impossible for distinct positive a_j. The rational group algebra is semisimple and commutative, so acquire by rational linear algebra

    sum_(nu in S\{mu}) r_nu Theta_nu=1, r_nu in Q[Gal(K/Q)]. (9)

The regular-representation system has n equations and at most n(N-1) unknowns, with integer entries bounded by 2D. Choosing a full-rank minor gives polynomial coefficient bit heights in n,N,log(2D). In particular log(1+sum_nu ||r_nu||_1) is polynomial. The identity holds on every finite-prime orbit and archimedean permutation module. Neither large field power products nor a character table are required by the acquisition algorithm.

## 5. Finite factor parameters without multivariate factorization

Introduce coefficients for a general homogeneous polynomial F of weight w and a general polynomial G of weighted degree at most D-w. Impose

    F G=P,  F_mu=1,  F_nu!=0 for every nu in S.            (10)

Coefficient equality is imposed on the full weighted dictionary through D. These are bilinear equations in at most |W_w|+sum_(v<=D-w)|W_v|<=2N complex variables, together with the displayed normalization and inequation. Their construction uses polynomially many coefficient operations in N and D; no substitution exponent is hidden in a circuit. The quotient degree bound follows from additivity of maximum weight in a product of nonzero polynomials.

The algebraic solution set is FINITE over an algebraic closure. Write the fixed nonzero P as c product_i P_i^(e_i) into distinct irreducibles. Every factor F is a scalar times product_i P_i^(k_i), 0<=k_i<=e_i. Its nonzero coefficient at X^mu determines the scalar uniquely. The quotient G=P/F is then unique. Thus (10) has at most product_i(e_i+1)<=2^(deg P) solutions. In fact deg P<=floor(D/a_1)<=N-1, because that many powers of X_1 belong to the full bank. Thus at most 2^(N-1) raw samples need be returned. This argument proves finiteness; it is not an instruction to factor P. Homogeneity and the nonzero-coefficient conditions only discard some possibilities. Every correct F_x is retained. The raw set may contain reducible divisors; the smaller verified-factor bound is justified only after Section 6.

To acquire the finite set, use K=K^+(i) and one primitive real coordinate T=zeta+zeta^(-1) for K^+. Fix its intended embedding by its defining polynomial and an isolating interval. Split every unknown coefficient into real and imaginary parts. There are at most k=4N+1 real variables. The coefficient identities have degree at most max(2,n), their number and construction size are polynomial in N,D,n, and their rational coefficient heights are polynomial in beta and those structural parameters. Express each F_nu!=0 separately by a positive squared absolute value, keeping degree two.

Basu's exact component-sampling algorithm gives at least one point in every connected component, and here every component is one isolated point. Its conservative arithmetic bound s^(k+1) delta^(O(k^2)) and coefficient-height bound tau delta^(O(k^2)) price this entire finite acquisition with an absolute exponent on the original height. Each sample is supplied in one joint real algebraic representation, including T. Test that the real and imaginary parts of EVERY coefficient belong to the rational span of 1,T,...,T^(n/2-1), using exact field linear algebra in that representation. No compositum across samples is formed. Discard samples not defined over the intended K and verify (10) exactly on every retained pair.

The field-membership operation and fixed primitive-coordinate method are the same acquired interface as [shared odd-Witt interpolation](SHARED_ODD_WITT_INTERPOLATION.md), Appendix A.4. All samples, rejected field tests and coefficient heights are charged. This is not a finite-locus assumption on the original word variety: finiteness follows from divisors of the explicitly supplied nonzero P.

## 6. Joint ideal/profile reconstruction and complete scales

For each retained factor pair form b_nu=(q_mu/q_nu)F_nu in K^* for every nu in S other than mu. Use the same precomputed identity (9) on all proposals. Choose an integer M_0>=1 clearing the original I and a power of two U_0>=1 bounding every |sigma x| for an original B-word. A certified upper bound on sqrt(nB/min_sigma sigma(alpha)) suffices, with polynomial logarithmic height. Put V=ceil(n log_2(M_0 U_0)). For every target, the finite valuations of M_0 x lie in [0,V], and

    -n log M_0-(n-1)log U_0 <= log|sigma x| <= log U_0.    (11)

Factor the numerator and denominator ideals of all b_nu, and M_0, using verified quantum integer factorization and cyclotomic prime decomposition. Complete their Galois orbits. On each orbit compute

    v(x)=sum_nu r_nu v(b_nu),
    log|sigma x|=sum_nu r_nu log|sigma b_nu|.              (12)

These are rational linear combinations, not field power products. Outside the displayed prime orbits all candidate valuations are zero by (9). Reject noninteger valuations or valuations of M_0 x outside [0,V] BEFORE constructing ideal powers. Every retained candidate ideal J has polynomial written height; all false branches obey the same bound.

At archimedean embeddings the norm sum_nu ||r_nu||_1 has polynomial logarithmic height, so it charges all precision loss in (12). Approximate the proposed logs to preliminary error <=1/4 and use a fixed 1/2 guard outside interval (11), rejecting trials certified farther out before exponentiation. On all retained exponentiation intervals the derivative of exp(2t) is at most 2 exp(2) U_0^2. Thus polynomial precision suffices to reconstruct M_0^2 x bar(x): inverse cyclotomic Fourier interpolation with coefficient error <1/4 and integer rounding supplies the unique possible integral coefficients. Divide the rounded field element by M_0^2 to obtain the candidate eta=x bar(x). No exact transcendental boundary comparison is used.

Reject unless the resulting eta is real and totally positive and J bar(J)=(eta), exactly. The prescribed-generator theorem of Lenstra--Silverberg supplies x_0 with (x_0)=J and x_0 bar(x_0)=eta, or rejects; clear the fractional ideal denominator and scale eta by its square for the integral interface. Enumerate the 2n root phases of x_0. Every genuine scale occurs. Indeed, two simultaneous solutions of all the binomials have a ratio with zero valuations and zero archimedean logarithms by (9); it is an integral unit with all conjugate absolute values one, hence a root of unity in K.

For EVERY candidate verify all equations (8), the FULL scaled-factor equality F=F_x from (7), and the original P evaluation, I-membership, B-cap, nonzeroness and any requested congruences. Each exponent total is <=2D. These exact checks have polynomial cost and height in D and the written candidate data. In particular a raw reducible or incorrectly shaped divisor cannot pass the scaled-factor check. Every passing F is the normalized scaled absolutely irreducible Q, of weight w; distinct such factors of P number at most floor(D/w). Therefore at most 2n floor(D/w) candidates remain after these tests. This smaller bound is NOT asserted for the raw divisor sample set.

Completeness follows because every original target supplies F_x in (10), survives all valuation/profile bounds, and appears among its root phases. Soundness follows from the original exact filters. If every completed branch rejects, there is no nonzero original target under (2). A failed probabilistic arithmetic call is never an absence certificate: repeat correct-or-failure calls for zero-error expected time, or report an explicitly charged failure probability under a fixed repetition cap.

All factor samples, field-membership rejections, invalid valuation/profile proposals and root phases are charged. Joint rational inversion and each guarded arithmetic trial are polynomial in n,D,N and the relevant written heights. The Basu sample bound already charges the number and heights of the finite raw divisors. Together with polynomial construction in N,M,D, these give (4). The coefficient-height output is linear in the input height times a structural factor; applying a fixed number of subsequent polynomial operations retains an absolute exponent on the ORIGINAL bit length. No original SVP or CVP call is needed in this stronger proof.

## 7. Prior scope and the explicit cap loss

The readout is uniform for ANY supplied nonzero polynomial satisfying (1)--(2). It needs no further three-tap intersection, finite normalized-word locus, transporter-rank test, pure-power coefficient, or implicit assumption that an individual binomial is invertible. Its cap loss is d=l-1 for l>=2, and its finite algebraic acquisition pays for O(N) coefficient variables. It is a complete-ball decoder, not a new polynomial relation supplier.

For l=3 and taps 1,3,5, Q is the familiar two-atom equation and the method recovers the [three-tap scale branch](FINITE_MULTIPLIER_GRID_TRANSFER.md). The new ingredients for arbitrary odd taps are the full exponent-difference rank proof and joint inversion, together with the finite normalized-divisor parameter acquisition. The [singular-binomial line-cover theorem](SMALL_TAP_BINOMIAL_LINE_COVERS.md) remains useful for a general lone binomial; it is not invoked here.

The unpublished workspace manuscript `research-audits/dyadic-single-row/FOLDED_PHYSICAL_WORD_DECODING.md` already proves a physical-root lemma for ANY relation on consecutive sigma_5 taps, with complete listing at its stated numerical degree/cap-to-determinant and window-width bounds. `research-audits/dyadic-single-row/POWER_SUM_READOUT_OF_CONJUGATE_WORDS.md` already supplies structured moment-template readout. Those are prior credits, not dependencies of this proof. General odd tap indices need not lie in a short consecutive Frobenius window; this theorem uses a binary cap and a measured full dictionary. No strict portfolio gain is inferred merely from these differing hypotheses.

If a supplied relation is certified through radius H, the guaranteed original listing cap here is H/max(1,l-1), subject to the written degree condition. Applying this to the full odd-tap Witt bank takes roughly l=D/2 and therefore roughly D/2 cap inflation, unless one acquires a relation using fewer taps. The known c_D=Theta(D^(1/4)(log D)^2) interpolation radius then yields c_D/max(1,l-1), which does not grow for that full bank. The known radius also does not itself cover arbitrary minima relative to determinant scale. Acquired smaller active arity, a stronger radius theorem, or another operation would be needed for a global consequence. No assertion that isolated minima force a finite low-degree locus is used.

There is a precise limitation on an unqualified UNIFORM complete-radius composition. On (R,q_0), g=1 and sums of l roots pairwise distinct up to sign have energy l. If

    D<2n-2(l-1),                                         (13)

an l-tap polynomial vanishing on the full ball through l must be zero. Indeed, after substitution by l atoms, fixing l-1 admissible roots leaves at least 2n-2(l-1)>D choices for the last. Repeated univariate interpolation forces an identity on all atom variables. The l-atom map to l distinct taps is dominant by the same nonzero generalized Vandermonde Jacobian, so the original polynomial was zero. The punctured grid is nonempty since (13) implies l<=n. Thus a supplier of nonzero l-tap equations valid through c*g on EVERY unary input must have c<l under (13). Combining only that guarantee with this theorem yields a uniform complete cap C<=c/(l-1)<l/(l-1)<=2 for l>=2. This is not an exact-SVP or portfolio lower bound: the coefficient input is easy, input-specific stronger caps may exist elsewhere, and high-minimum promises may exclude it. The precise additional degree bound (13) holds in the intended polylogarithmic tap/weight regime for large n.

Sources and dependencies: [finite multiplier-grid transfer](FINITE_MULTIPLIER_GRID_TRANSFER.md), Sections 1--3, supplies the exact finite-grid transfer (its short proof is summarized in Section 3); [shared odd-Witt interpolation](SHARED_ODD_WITT_INTERPOLATION.md), Appendix A.4--A.5, supplies the sample-field membership and guarded ideal/profile arithmetic interfaces, extended explicitly to the joint identity (9) above. Primary component sampling and height bounds: [Basu, Theorem 3.6](https://www.math.purdue.edu/~sbasu/raag_survey2011.pdf). Prescribed-generator theorem: [Lenstra--Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373). No additional unbundled manuscript proof is imported.

Review record: all four full working-copy and final repository-copy reviews through (13), Sections 1--7 PASS. The final header/footer update records review status only; mathematics and citations are unchanged. No mathematical execution or Git operation was used.
