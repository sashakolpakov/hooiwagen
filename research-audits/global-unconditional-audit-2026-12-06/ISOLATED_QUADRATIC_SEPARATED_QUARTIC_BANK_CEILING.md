# The scalar encoding scale in separated quadratic–quartic banks

Analytical proof audit, 2026-12-09. All four full private and final source-copy reviews by root, proof auditor, Socratic peer and results auditor: PASS. Mathematics and citations are frozen; the final update records review status only.

## 1. Original source and precise bank

Let n>=8 be dyadic, K=Q(zeta_(2n)), R=O_K, and I bar(I)=R. Use the canonical integral unimodular metric q(x)=Tr(x bar(x))/n on the ACTUAL fractional ideal I. In an acquired ordinary integer basis write q(z)=z^T Gz, with G integral and det G=1. Let J be the integral matrix of multiplication by zeta. Then q(Jz)=q(z), and det(J-I)=det(J+I)=2. The basis need not be a free R-basis or an isometric copy of the coefficient ring.

Let ell be a primitive integer row, let s>=4, and set

    epsilon=2^(-s), Q=q+epsilon ell^2,
    S=2^s Q=2^s q+ell^2.                                  (1)

Put tau=sigma_(-3), W(x)=x^3 tau(x), and Gamma=Gal(K/Q(i)). Choose any written subset A of Gamma and put Y_a(x)=sigma_a(W(x)). We study the COMPLETE integer-valued coefficient module in the ADDITIVELY SEPARATED space

    F(T,Y)=P(T)+R_0(Y_a:a in A),
    deg P<=d, R_0(0)=0,
    F(Q(x),Y(x)) in R for EVERY x in I.                    (2)

The monomial list and numerical degrees of R_0 are charged whenever this module is acquired. No bound on those degrees is needed for the conclusion below. Mixed terms T^a Y^b with both a>0 and |b|>0 are EXCLUDED. The constant term is assigned uniquely to P. Every Y_a is fixed by x->zeta x, and all Y_a have the same Gaussian phase: above i they acquire phase exp(4i theta), and above -i the conjugate phase.

For every actual degree j>=1 radial leading coefficient a_j in (2), define h_j=(2j)!/2. We prove

    a_j belongs to 2^(s j)/(2^(3+v_2(j)) h_j) R.            (3)

For ANY positive compatible K-Hermitian metric on any projective submodule of (2), let U be its first semistable term, lambda its squared normalized determinant scale, and E_B(U) the maximum geometric mean of its squared evaluation kernels on the full CONTINUOUS Q-ball Q<=B. If the radial projection of U has highest degree j>=1, then

    lambda E_B(U)
      >= [(2^s B/4)^j/(2^(3+v_2(j)) h_j)]^2.
    lambda E_B(U)<1  implies  B<128*2^(-s) j^2.             (4)

The exact continuous maximum need not be computationally available: (4) holds even if it is supplied for free. This is a limitation on this honest separated coefficient space, not on arbitrary joint tensors or arithmetic-restricted evaluation.

## 2. Actual square-line interpolation

For a polynomial A(T) of degree j taking the values A(t^2) in R_p for every integer t, Lagrange interpolation at 0^2,...,j^2 shows h_j times its leading coefficient is in R_p. The denominators of the leading-coefficient formula are

    D_0=(-1)^j (j!)^2,
    D_i=(-1)^(j-i) (j-i)!(j+i)!/2,  1<=i<=j.              (5)

Every D_i divides h_j: the i=0 case uses the even integer binom(2j,j), and the other cases use binom(2j,j-i). The square denominator is sharp for this test set, since

    product_(0<=i<j)(t^2-i^2)/h_j
       =binom(t+j,2j)+binom(t+j-1,2j)

is an integer for every integer t and has leading coefficient 1/h_j as a polynomial in t^2. We do NOT identify the whole source value set with all squares.

Apply this to the actual-source difference

    F(Q(tJx),Y(tJx))-F(Q(tx),Y(tx))
       =P(t^2 Q(Jx))-P(t^2 Q(x)).

The entire R_0 term cancels exactly, independently of its degree. Thus at every rational prime p,

    h_j a_j 2^(-s j) [S(Jx)^j-S(x)^j] is in R_p            (6)

for every actual original x. Sections3–4 supply suitable actual x modulo p or a small power of2. They do not assume an occupied cap or a shortest word.

## 3. Odd-prime probes with no exceptional degree

Fix an odd p. The two rows ell J-ell and ell J+ell are nonzero modulo p: otherwise the inverse of J-I or J+I, integral at p because its determinant is2, would make the primitive row ell divisible by p. Therefore there are compatible values b=ell(x), a=ell(Jx) with a^2!=b^2 in F_p. If the rows ell,ell J are independent, use b=0,a=1; if dependent, write ell J=c ell with c!=+/-1 and use b=1,a=c.

The fibre of these at most two linear equations is an affine space x_0+V. The restriction of the nondegenerate quadratic q to V has rank at least n-4: restricting a nondegenerate form to codimension r loses at most2r in rank. A nondegenerate subspace of dimension at least two therefore remains. On that subspace complete the affine square; every nondegenerate quadratic in at least two variables over F_p represents every element of F_p. For the last assertion, diagonalize and intersect two scaled square sets, each of cardinality(p+1)/2. Consequently choose a point of the fibre with q(x)=-2^(-s)b^2. Then

    S(x)=0, S(Jx)=a^2-b^2!=0 modulo p.

An integer lift in the acquired original basis is an actual I-word. For EVERY j>=1 its bracket in (6) is a p-unit. Equation(6) therefore gives a_j in 2^(s j) h_j^(-1) R_p at every odd p, including p dividing j. No finite-field degree or residue-count assumption depends on j.

## 4. Dyadic probes and the odd-pair requirement

The rows ell and ell J are nonzero modulo2 because J is unimodular. If they differ modulo2, they are independent there; choose an actual x with ell(x) odd and ell(Jx) even. Then S(x) is odd and S(Jx) is even, so the bracket in (6) is odd for every j.

Otherwise define integral rows u=(ell J-ell)/2 and v=(ell J+ell)/2. Both are primitive modulo2. Indeed, if ell(J-I) were divisible by4, multiplication by adj(J-I)/2 would make ell divisible by2; the same argument applies to J+I. Since v-u=ell, the nonzero rows u and ell are distinct modulo2 and hence independent. Choose x with ell(x) odd and u(x) even. Adding2y with u(y) odd if necessary makes u(x)=2 modulo4, while keeping ell(x) odd. These are small modular linear calculations, not a cap search.

Now ell(Jx)=ell(x)+2u(x) is odd, the difference of the two readings has valuation2, and their sum has valuation1. Their square difference has valuation exactly3. Since s>=4,

    S(x)=S(Jx)=1 modulo8,
    v_2(S(Jx)^j-S(x)^j)=3+v_2(j).

The second equality follows from the elementary odd-number lifting-the-exponent identity; for odd j the quotient of the power difference by the first difference is odd, and for even j the extra factor S(Jx)+S(x) has valuation1. A point with merely a small square difference would not suffice: if both readings were even, the power-difference valuation could grow linearly in j. The construction above explicitly avoids that case.

Combining (6) at2 with Section3 at all odd primes proves (3). Valuations here are of rational integers; at the unique prime of K over2 they multiply by n. The exponent and factorial have bit length O(sj+j log(j+1)), with an absolute exponent on original written heights. This is a proof of a coefficient envelope; it does not enumerate all primes or compute an actual capped word.

## 5. Arbitrary metrics: remove every separated quartic term

The coefficient space is honest. On the independent complex coordinates indexed by Gamma, the full tag map has monomial exponent matrix 3I+P_tau, which is nonsingular because all eigenvalues of P_tau have modulus1. It is dominant on the complex torus, so its selected distinct coordinates have no polynomial identities. A physical identity P(Q)+R_0(Y)=0 would, after root rotation and comparison of top radial degree, force Q(Jx)^j=Q(x)^j. Positivity then forces ell J=+/-ell, impossible since det(J+/-I)=2. Hence P is constant, and evaluation at0 and tag dominance finish the assertion.

Let j>=1 be the highest radial degree occurring in U. The leading radial coefficient is a nonzero K-linear functional with image ideal A_j and squared operator norms kappa_sigma. Formula(3) gives

    Norm(A_j)^(2/n)
       >=[2^(s j)/(2^(3+v_2(j)) h_j)]^2.

The exact rank-one quotient metric is |a|^2/kappa_sigma. Semistability and the saturated-kernel/quotient determinant identity give lambda GM_sigma kappa_sigma>=Norm(A_j)^(2/n), in the coefficient-image direction of WITT_ARBITRARY_METRIC_MAHLER_CEILING.

Choose a nonzero continuous vector v with ell(v)=ell(iv)=0 and normalize q(v)=1. Such a vector exists because these are at most two real linear constraints in dimension n>=8. Their common kernel is a complex subspace. On the complex line through v, x=sqrt(t) exp(i theta)v has Q(x)=q(x)=t, for every t>=0, while each tag at an embedding has the common phase exp(+/-4i theta).

At each embedding choose a unit coefficient vector attaining sqrt(kappa_sigma). Its value on this circle is P_sigma(t) plus a polynomial in exp(+/-4i theta) with zero constant term. Jensen's circle formula therefore bounds the average log squared absolute value below by log|P_sigma(t)|^2, regardless of the degrees or cancellations in R_0. The evaluation kernel dominates that squared value. Next integrate t over the arcsine measure on[0,B], using t=B/2+(B/4)(z+z^(-1)). Multiplying the degree-j Laurent polynomial P_sigma(t) by z^j gives leading coefficient a_(j,sigma)(B/4)^j; Jensen again yields

    E_B(U)>=GM_sigma kappa_sigma (B/4)^(2j).

All integration points belong to the actual CONTINUOUS Q-ball; they are not asserted integral. The same t and theta are used across places, so embedding correlations are respected by summing logarithms before taking the maximum. Nonzero polynomial logarithms are integrable. This proves (4), since (2^(3+v_2(j)))^(1/j)<=8 and h_j^(1/j)<=(2j)^2.

If the radial projection consists only of a nonzero constant, evaluation at x=0 and integrality of that constant already give lambda E_B(U)>=1. Thus beyond the bound(4), a strictly passing first term must have ZERO radial projection. It may still contain genuine equations in the tags alone; their acquisition and readout are separate. No ceiling for that remaining pure-tag branch is asserted here.

## 6. The scalar lemma and the full-code scale

The simpler scalar bound needs no rotation. For any positive rational homogeneous quadratic Q_h on an ordinary lattice, let delta>0 be its primitive value grade: Q_h(values) generates delta Z. At each p some actual v has Q_h(v)/delta a p-unit. Applying (5) to P(t^2 Q_h(v)) gives, for a degree-j scalar polynomial integral on the entire source,

    a_j belongs to (h_j delta^j)^(-1) R,
    a strict scalar continuous certificate through B
       requires B<4 delta h_j^(1/j)<=16 delta j^2.          (7)

The same coefficient-quotient/arcsine proof handles any compatible metric. For a positive affine quadratic Q=Q_h+L+c, ordinary leading finite differences on P(Q(tv)) replace h_j by (2j)!, and the continuous interval is[min_R Q,B]. Thus the analogous necessary condition is B-min_R Q<16 delta j^2. This affine scalar assertion does not transfer the joint rotation proof to an affine encoder.

For (1), S has primitive value grade1. At2, primitivity of ell gives x with ell(x) odd and hence S(x) odd. At an odd p, if S vanished on every original residue, polarization would give 2^s G+ell^T ell=0 modulo p. The first summand has full rank n, whereas the second has rank at most1, a contradiction. Therefore the homogeneous Q in (1) has grade delta=2^(-s), and (7) strengthens the scalar-only special case of(4).

There is a quantitative reason the full integer code makes s large. On a canonical unimodular source choose C0=2n, which contains every original minimum by the known bound mu<=n. The continuous half-ball (q<=n/2) contains a whitened cube of side sqrt(2), of volume 2^(n/2). Since the lattice covolume is1, averaging lattice-point counts over translates of this half-ball gives a translate with at least N_0=2^(n/2) points. Subtracting one of them puts at least N_0 distinct original lattice words into q<=2n. This is an existence/count argument, not an enumeration algorithm.

Let the primitive integer ell be injective on that original cap, as is the balanced-base code in ISOLATED_QUADRATIC_VALUE_READOUT. Put T_ell=ell G^(-1)ell^T. Cauchy and distinct integer readings imply

    2 sqrt(C0 T_ell)+1>=N_0,
    C0 T_ell>=(N_0-1)^2/4.

Choose a dyadic epsilon obeying epsilon C0 T_ell<1/8, for example by rounding the published safe epsilon downward to a power of2. Then

    2^s>2(N_0-1)^2>=2^(n-1).

Consequently any strict separated-bank certificate through B>=1 with a nonzero radial projection requires numerical radial degree greater than 2^((n-8)/2), by(4). The scalar-only version gives the stronger constant from(7). In particular, a quasipolynomial numerical radial degree cannot use the radial component at such caps in this full-code architecture. The bound applies even if the targeted isolated sublevel contains only one nonzero word; the large cap is used to price the code, not to assume many target minima.

All encoding coefficients still have polynomial written height. The obstruction is a numerical-degree requirement for this declared continuous certificate, not a bit-complexity lower bound for exact rational-value decoding. An input with a different cap or another encoding must use its actual epsilon and grade rather than importing the displayed exponential consequence.

## 7. Prior credit and exact remaining scope

[CANONICAL_UNITARY_RADIAL_QUARTIC_JOINT_MODULE](CANONICAL_UNITARY_RADIAL_QUARTIC_JOINT_MODULE.md) supplies the unperturbed radial comparison and unitary source conventions. [ISOLATED_QUADRATIC_VALUE_READOUT](ISOLATED_QUADRATIC_VALUE_READOUT.md) supplies the exact code/grade decoder and explicitly charges numerical gap-dependent searches. [WITT_ARBITRARY_METRIC_MAHLER_CEILING](WITT_ARBITRARY_METRIC_MAHLER_CEILING.md) supplies the coefficient-image semistability convention; its needed quotient and Jensen arguments are reproduced here. [QUADRATIC_AND_READING_VALUE_MODULES](QUADRATIC_AND_READING_VALUE_MODULES.md) can acquire a written whole-source bank, with all downward features and physical degree charged, but no module-acquisition result implies a passing evaluation bound.

Root proposed the root-rotation cancellation and the separated-bank extension; proof auditor supplied and independently checked the actual odd-prime fibre probes, the dyadic odd-pair construction and the continuous complex-line argument. The exact square-line lemma and scalar encoding-scale comparison were developed in the same audit. All arguments above are self-contained apart from the stated canonical-unitary and filtration conventions.

The conclusion allows arbitrarily many written holomorphic Gamma-taps and arbitrarily high pure-tag degree, but it excludes mixed Q^a Y^b terms, conjugate-tag mixtures with both Gaussian phase signs at one place, affine coarse-score/fine-code encoders in the JOINT theorem, and smaller arithmetic-conditioned evaluation sets. Adding the written linear reading itself recovers q=Q-epsilon ell^2 exactly; a tensor operation retaining that reading is outside(2). No scalar-only argument is being presented as a general tensor obstruction. Nothing here proves a uniformly successful supplier for the surviving pure-tag branch or for the genuinely mixed Q/W module.

All four full private and final source-copy analytical reviews: PASS. Mathematics and citations are frozen. No implementation, benchmark or unconditional global SVP algorithm is asserted.
