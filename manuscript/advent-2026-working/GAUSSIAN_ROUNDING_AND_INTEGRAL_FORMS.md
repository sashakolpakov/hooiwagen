# Gaussian rounding and the construction of integral forms

**Alexander Kolpakov — Advent 2026**

**WORKING CHAPTER 23 — 10 December 2026.** This chapter proves an algorithm that turns majorized forms on the components of a tensor filtration into a positive integral form on the original module. The quantum operation is the previously constructed ordinary dual-Gaussian sampler. Every accepted output is checked by exact arithmetic. The chapter proves both the expected number of sampling calls and a simultaneous bit bound for the entire adaptive rounding history. It does not yet give the initial majorants, the improvement iteration, or the complete canonical-filtration algorithm.

The preceding algebraic unit constructs the integral comparison maps and the actual lattices on which we round. The quantitative tensor unit supplies their norm estimates. Here those maps and bounds are written inputs. This separation will let us identify exactly where the later construction uses quantum computation.

## 1. Conventions and the available sampling algorithm

Let E be the totally real dyadic cyclotomic field of degree N, let O be its ring of integers, and put tr=Tr_(E/Q)/N. We use the integral basis theta_0=1, theta_j=z^j+z^(-j), 1<=j<N, from Chapter 20. It is orthogonal for tr(ab), with squared lengths d_0=1 and d_j=2 for j>0. Its normalized-trace dual satisfies

    O^# = Z theta_0 + sum_(j>0) Z(theta_j/2),
    O subset O^# subset (1/2)O,   4(O^#)^2 subset O.       (1)

A lattice Sigma over O is an actual projective O-module of finite rank, written by a pseudo-basis and fractional coefficient ideals. Sigma^vee=Hom_O(Sigma,O). All metrics in this chapter are positive at every real embedding. For a metric S=(S_v), its ordinary real form is mean_v S_v. If S is defined over E, this is tr composed with S. The same convention applies to linear functionals c.

For a free abelian lattice L, a positive form S on L_R, and a real functional c, define the dual Gaussian by

    Pr[y] = exp(-pi S^(-1)(y-c,y-c)) / rho_(S^-1)(L^vee-c),
    y in L^vee=Hom(L,Z).                                (2)

Here rho_Q(A)=sum_(a in A) exp(-pi Q(a,a)); the subscript is a form, not a width. The inverse form in (2) is on the dual vector space.

The preceding quantum chapters prove the following interface. Given an ordinary integral positive Gram b, a rational positive form S, a rational functional c and epsilon in {1/4,1/8}, the condition

    Tr(S^(-1)b) <= 1/(4 ln(2/epsilon))                   (3)

permits sampling (2) to statistical distance at most epsilon. Its expected preprocessing and each subsequent sample cost 2^{O(log^2(2D))} poly(beta), where D=rank_Z L and beta includes the written rational input. Every advice string used by the circuit is verified. The accuracy holds conditionally on every preceding history and every valid advice string, not merely for the marginal distribution of an isolated call. Advice may be cached for a repeated b. This is the actual circuit and advice-acquisition theorem of the earlier chapters, rather than a new sampling assumption.

We first prove the probability estimates that make this sampler useful for rounding.

## 2. Gaussian estimates with their normalizers

**Lemma 1.** Suppose b is positive on L_R and b(w,w)>=1 for every nonzero w in L.

(a) If Tr(S^(-1)b)<=1/8, then rho_S(L minus {0})<=1/100.

(b) If rho_S(L minus {0})<=1/100, a sample y from (2) satisfies, for z in L_R and x>=1,

    Pr[ |(y-c)(z)|^2 > x S(z,z) ] <= 1.03 exp(-x).       (4)

(c) If Tr(S^(-1)b)<=1/16 and c=0, then for every nonzero e in L_R,

    Pr[y(e)=0] <= 3/4.                                  (5)

**Proof.** We recall the quadratic Gaussian-tail inequality proved in the Gaussian class-state chapter. In a Euclidean space, for a lattice Gaussian of width one and center c, a positive semidefinite operator A has upper-tail threshold

    (sqrt(Tr A)+sqrt(2x ||A||))^2/(2pi),

with probability at most exp(-x) times the ratio of the centered Gaussian normalizer to the normalizer at c. That proof is by a Gaussian moment bound, Poisson summation and Markov's inequality, and applies to every positive rational metric.

For (a), use the space (L_R,S), the centered Gaussian on L, and the operator A=S^(-1)b. Since ||A||<=Tr A<=1/8, at x=6 the threshold is at most

    (sqrt(1/8)+sqrt(12/8))^2/(2pi) < 1.

All nonzero lattice vectors have b-value at least one. Thus, writing R=rho_S(L minus {0}), we obtain R/(1+R)<=exp(-6), whence R<=exp(-6)/(1-exp(-6))<=2exp(-6)<1/100.

For (b), the assertion is immediate if z=0. Otherwise apply the same tail inequality on (L_R^*,S^(-1)) to the orthogonal projection onto S(z, .). Its trace and norm are both one, and its quadratic value on w is w(z)^2/S(z,z). For x>=1,

    (1+sqrt(2x))^2/(2pi) <= x.

Poisson summation gives

    rho_(S^-1)(L^vee-c)
      = (det_L S)^(1/2) sum_(a in L) exp(-pi S(a,a)) exp(2pi i c(a)).  (6)

The centered numerator is at most 1.01(det_L S)^(1/2), while the denominator is at least .99(det_L S)^(1/2). Their ratio is at most 101/99<1.03, proving (4).

For (c), rescale e so that S(e,e)=1, which does not change the event. The indicator of y(e)=0 is at most exp(-pi y(e)^2). Its expectation is the quotient of centered Gaussian masses for the dual forms

    A=S^(-1)+ e e^t,    S'=A^(-1)=S-(1/2)S(e, .)^2.

The rank-one inverse identity shows S'>=S/2 and det_L S'=(det_L S)/2. Consequently Tr(S'^(-1)b)<=1/8. Part (a), followed by (6), bounds the numerator by 1.01(det_L S)^(1/2)/sqrt(2); the denominator is at least (det_L S)^(1/2). Their ratio is less than 3/4. No assumption that e is an integral vector was used. □

The argument for (a) is independent of dimension once the trace is small. In particular it does not replace the lattice minimum by a determinant estimate.

## 3. From an ordinary dual sample to an O-valued functional

An integral form phi on Sigma means a symmetric O-valued bilinear form that is positive at all real embeddings. Let S and c be defined over E and suppose

    sum_v Tr(S_v^(-1) phi_v) <= 1/64.                   (7)

**Lemma 2.** The map chi -> tr composed with chi identifies Sigma^vee with Hom(O^# Sigma,Z). On a written Z-basis of L=O^# Sigma,

    b=4 tr composed with phi,  S_ord=tr composed with S,
    c_ord=tr composed with c                               (8)

is a valid sampling instance for either error epsilon=1/4 or epsilon=1/8. For the ideal Gaussian law on Sigma^vee, every v, z in Sigma_v tensor C and x>=1 satisfies

    Pr[ |(chi_v-c_v)(z)|^2 > x N S_v(z,bar z) ] <= 5 exp(-x).  (9)

**Proof.** Every homomorphism L->Z extends uniquely to a rational functional on Sigma_Q. Nondegeneracy of the trace pairing expresses it uniquely as tr composed with an E-linear chi. For y in Sigma, integrality on O^# y says tr(O^# chi(y)) subset Z. The trace dual of O^# is O, so chi(y) belongs to O. This proves both directions of the identification.

It is also explicit. Extend a given integer functional y on L rationally. Then

    chi(x)=sum_(j=0)^(N-1) y(theta_j x) theta_j/d_j.     (10)

Orthogonality of the theta_j verifies the formula by pairing with each theta_j. Hence no generator or ideal factorization is required to read the O-valued sample.

Equation (1) implies that b in (8) takes integer values on L. Indeed products of two factors from O^# become integral after multiplication by four, and tr(O) subset Z. Its positive values on nonzero lattice vectors are therefore at least one. In a basis adapted to the N real summands,

    Tr(S_ord^(-1)b)=4 sum_v Tr(S_v^(-1)phi_v)<=1/16.

This is less than 1/(4 ln 16), and so implies (3) for both allowed epsilon.

For real z in the v-th summand, the ordinary functional value is (chi_v-c_v)(z)/N and the ordinary S-value is S_v(z,z)/N. Substituting these into (4) gives (9) with 1.03 instead of 5. For complex z, apply that assertion to its real and imaginary parts with the same x and add the squared inequalities. The failure probability is at most 2.06 exp(-x), which is smaller than the stated bound. □

The factors N and four are necessary: one comes from normalized trace, and the other from the actual trace-dual module. Dropping either would change the sampling contract.

## 4. One rounding with an exact acceptance test

A norming set P_v below is a specified collection of complex vectors, such as the unit flag tensors. We do not assume that its members are enumerable. A **majorized form** on (Sigma,T,P) is a triple (phi,G,s), where phi is integral positive, G is a metric over E, s>0, and at every place

    Tr(G_v^(-1) phi_v)<=1,
    G_v(z,bar z)<=s for z in P_v.                       (11)

Let iota be a written injective E-linear map from Sigma_E^* to symmetric forms on a finite-dimensional E-space X. Let A be a written form on X positive at every place, and let m_Z>=1. Suppose that, for each v, a finite set Z_v subset P_v of cardinality at most m_Z exists and satisfies

    +/- iota_v(u) <= epsilon_iota max_(z in Z_v)|u(z)| A_v
        for every real functional u.                   (12)

The inequalities are inequalities of quadratic forms. The sets Z_v need not be computed: the algorithm tests the resulting form inequality directly.

Put

    Theta_0(N,m_Z)=17 N sqrt(ln(2Nm_Z)).                  (13)

Its square is at least 64 N^2 ln(20Nm_Z). To check this, at Nm_Z=1 the comparison follows from 289 ln 2>200 and 64 ln 20<192; increasing ln(Nm_Z) increases the difference with positive coefficient 225. Rational upper bounds for (13) to a fixed factor are computed using ordinary interval approximations for logarithms and square roots.

**Theorem 3 (rounding one functional).** Given the data above, a center c in Sigma_E^*, and rational rho>=Theta_0(N,m_Z) epsilon_iota sqrt(s), one computes chi in Sigma^vee such that

    +/- iota(chi-c) <= rho A                            (14)

at every place. The expected number of calls to the previously constructed Gaussian sampler is at most two. Every returned chi satisfies (14), even on an atypical sampling history.

**Algorithm and proof.** Use Lemma 2 with S=64 N G and error epsilon=1/4. Equation (11) implies (7). Draw a sample, convert it by (10), and accept it precisely when (14) holds.

For the ideal law, take x=ln(20Nm_Z). There are at most Nm_Z test vectors in all the sets Z_v. By (9), with probability at least 3/4 they all satisfy

    |(chi_v-c_v)(z)|^2 <= x N (64 N G_v(z,bar z))
                            <=Theta_0(N,m_Z)^2 s.

Equation (12) then implies (14). Conditional statistical error at most 1/4 lowers the actual success probability to at least 1/2 on every attempt, with the entire preceding history fixed. The geometric tail bounds the expected number of attempts by two.

The test itself is exact. Positive semidefiniteness of a symmetric matrix over E at all real embeddings can be decided by rational symmetric elimination with exact signs of real algebraic numbers. A negative diagonal pivot rejects; a zero diagonal with a nonzero entry in its row rejects; a positive pivot reduces to its Schur complement. Algebraic sign isolation and these operations have polynomial bit complexity in the written matrices and field degree. Thus acceptance uses no finite sampling of the sphere and no undecided numerical sign. □

The accepted output need not have a Gaussian distribution. Only the sampler's proposal distribution was Gaussian. Exact acceptance, rather than its output law, is the invariant used in subsequent steps.

## 5. Rounding successively along an actual filtration

Fix a lattice (Sigma,T) with T defined over E. Let S be either all E-bilinear forms on Sigma_E or all symmetric ones. A **filtered space of forms** consists of a finite totally ordered set Acal and, for each alpha in Acal:

* a nonzero actual O-lattice Sigma_alpha with metric and norming sets (T_alpha,P_alpha);
* injective E-linear maps iota_alpha and vartheta_alpha from Sigma_alpha,E^* into S;
* a positive constant epsilon_alpha.

The required properties are

    S = direct_sum_alpha iota_alpha(Sigma_alpha,E^*);
    vartheta_alpha(Sigma_alpha^vee) consists of O-valued forms;
    vartheta_alpha(u)-2 iota_alpha(u) lies in S_(>alpha); (15)

where [F]_alpha denotes the component in this direct sum, and S_(>alpha) means vanishing components at all indices <=alpha. Finally there are sets Z_(alpha,v) subset P_(alpha,v), each of at most m_Z vectors, such that

    ||iota_alpha,v(u)||_(T_v)
            <=epsilon_alpha max_(z in Z_(alpha,v))|u(z)|. (16)

For a bilinear form the norm is sup |F(x,y)| over two T-unit vectors. The coefficient two in (15) is retained, including when it originates in symmetrization. In the tensor application the iota maps describe orthogonal representation components; generic data satisfying (15) need not be orthogonal. Their values need not be integral. The vartheta maps describe integral comparison maps; they need not be orthogonal. The construction must keep both.

Let Bcal={alpha:alpha_-<=alpha<=alpha_+} be an interval. Assume a majorized form with bound s_alpha and a rational

    rho_alpha>=Theta_0(N,m_Z) epsilon_alpha sqrt(s_alpha) (17)

are supplied for every alpha in Bcal.

**Theorem 4 (filtered rounding).** For any written F_* in S_(>=alpha_-), one computes an O-valued F in that same space and an error F_e such that

    F-F_*-F_e belongs to S_(>alpha_+),
    ||F_e||_v<=2 sum_(alpha in Bcal) rho_alpha.          (18)

It uses |Bcal| accepted roundings and at most 2|Bcal| Gaussian calls in expectation.

**Proof.** For a possibly nonsymmetric F define a symmetric form on Sigma_E direct_sum Sigma_E by

    Fhat((x,y),(x',y'))=F(x,y')+F(x',y).

Its matrix has off-diagonal blocks F and F^t. Consequently ||F||_T<=r is equivalent to +/-Fhat<=r(T direct_sum T). This reduces (16) to the symmetric setting of Theorem 3.

Process alpha in increasing order. After the earlier chi_beta have been accepted, compute

    c_alpha=[F_*-sum_(beta<alpha, beta in Bcal) vartheta_beta(chi_beta)]_alpha.

Apply Theorem 3 at center c_alpha/2 to obtain

    ||iota_alpha(chi_alpha-c_alpha/2)||_v<=rho_alpha.

At the end set

    F=sum_alpha vartheta_alpha(chi_alpha),
    F_e=sum_alpha iota_alpha(2chi_alpha-c_alpha).        (19)

The first is integral by (15), and the norm bound follows by the triangle inequality. By triangularity, its alpha component is

    2chi_alpha + [sum_(beta<alpha) vartheta_beta(chi_beta)]_alpha
       =2chi_alpha-c_alpha+[F_*]_alpha.

This is the component of F_*+F_e. All components before alpha_- vanish. Thus (18) follows. Conditional success at each call was proved for every center, so adaptivity changes neither correctness nor the expectation. □

The construction does not round each coefficient independently. The later centers compensate for the higher components of earlier integral maps. That compensation is why the actual filtration, rather than a rational direct-sum replacement of its lattice, is needed.

## 6. The integral square-root step

**Theorem 5.** Suppose the hypotheses of Theorem 4 hold for every component of S. Let X>0 be rational and satisfy X>=16 sum_alpha rho_alpha. Then an algorithm constructs an integral positive form F on Sigma with

    (3/4)XT <= F <= (5/4)XT.                            (20)

**Proof.** Set F_*=(X/2)T and round over the whole index set. There are no components after its last element, so Theorem 4 gives an O-valued bilinear form

    B_0=(X/2)T+F_e,    ||F_e||_v<=X/8.

Put F(x,y)=B_0(x,y)+B_0(y,x). It is symmetric and O-valued. Its value at x is XT(x,x)+2F_e(x,x), which proves (20), including positive definiteness. □

This is a construction of an integral form from supplied component majorants. Let r=rank_O Sigma and assume P consists of T-unit vectors. Taking s=(5/4)Xr makes (F,sT,s) a new majorized form: Tr((sT)^(-1)F)<=r(5X/4)/s=1, and (sT)(z,bar z)=s on P. Moreover that trace is at least 3/5. If the input bounds have the form s_alpha=exp(Omega_alpha), choosing the rho_alpha and X within fixed factors of their lower bounds gives

    ln s <= (1/2)max_alpha Omega_alpha
              +ln Theta_0(N,m_Z)
              +ln(r |Acal| max_alpha epsilon_alpha)+O(1). (21)

The square root in (17) is the source of the name and of the halving of the logarithmic error in (21). This theorem alone does not control the component constants or supply initial majorants. Those are the tasks of the tensor estimates and the subsequent improvement algorithm.

## 7. Why adaptive rounding has a fixed bit exponent

A separate height argument is essential. Merely bounding each new center polynomially in all previous centers could multiply the polynomial exponent once per component. We instead bound all accepted outputs simultaneously.

First recall an elementary fact. If a written E-linear map L:E^r->E^s is injective and Lambda is a written finitely generated additive subgroup of E^r, then vectors u in Lambda with |L(u)|<=Y have polynomially bounded bit length in the data and log(2+Y). Here |.| is the maximum absolute coordinate at every embedding. Indeed compute a rational left inverse of L; its coefficients have polynomial bit length by minors or exact elimination. Thus |u|<=2^{poly(beta)}Y. A common denominator of the generators of Lambda has at most beta bits. After clearing it, every theta-coordinate of u is an integer bounded by twice its archimedean bound, by orthogonality of the theta basis. This gives the asserted bit bound. The statement works for nonfree coefficient ideals because it is about their actual additive generators.

Let x be the total written size of F_*, T, all component maps, all Sigma_alpha and all rho_alpha in one call to Theorem 4. Fix any initial segment Ccal of accepted components. On families (u_alpha)_(alpha in Ccal), define

    L_C((u_alpha)) =
      ( iotahat_gamma( [sum_(alpha in Ccal) vartheta_alpha(u_alpha)]_gamma )
                                                        )_(gamma in Ccal). (22)

The hat is the symmetric doubling used above. By (15), this map is block triangular with injective diagonal maps 2 iotahat_gamma. It is therefore injective. Its matrices and the additive group direct_sum_(alpha in Ccal) Sigma_alpha^vee are computed from the original data with polynomial bit length in x.

For the actual accepted family, the component formula in the proof of Theorem 4 gives

    L_C((chi_alpha))_gamma
       = iotahat_gamma([F_*]_gamma)
                    +iotahat_gamma(2chi_gamma-c_gamma). (23)

The last term is bounded between +/-2rho_gamma(T direct_sum T). Its matrix entries at each embedding are bounded by 2rho_gamma times the geometric means of the corresponding diagonal entries of T direct_sum T. Hence every entry on the right of (23) is at most 2^{poly(x)}. Applying the preceding injective-map bound to the whole family proves that all accepted chi_alpha in this initial segment have total bit length x^C for an absolute C. The bound is uniform over the initial segment and over the sampling history.

All centers c_alpha, partial sums F and F_e are then obtained by polynomially many additions and applications of the originally written linear maps; they too have total bit length x^C after enlarging the same absolute exponent. This proof never iterates a polynomial height bound along the component chain.

For actual sampling costs, include in the input length also the component majorants phi_alpha,G_alpha,s_alpha and their rational upper bounds. Equations (8), S=64NG_alpha, and the uniformly bounded centers show that every sampling instance has polynomial height in this total input. Rejected samples have the output-size bound of the earlier finite sampler at that instance. Exact acceptance, component extraction and arithmetic between attempts all have polynomial bit cost. If D_max=max_alpha N rank_O Sigma_alpha, the expected cost of this single filtered rounding is therefore

    |Bcal| 2^{O(log^2(2D_max))} poly(total written input). (24)

The exponent on the original input height is fixed. Caching can only reduce repeated advice acquisition; alternatively pay for fresh valid advice on each attempt. For a bounded-error rather than expected-time statement, interrupt after twice a proved expectation bound and report failure on timeout. Every completed answer still passes all exact tests. A later proof of the full algorithm must additionally bound how many filtered roundings it invokes and the data supplied to them; (24) does not assert those global bounds.

## 8. What has now been acquired

Given the written component majorants and the actual integral comparison maps, the positive form (20) is now produced by an algorithm with a proved success and height budget. The norming points are used only to prove the acceptance probability; no enumeration of a sphere, flags, or tensor coordinates is hidden in the algorithm. No postselection with an unknown normalizer is used. The sampler handles the normalized law in (2) at the admitted width, and acceptance has probability at least one half.

The subsequent canonical-filtration construction must still provide the component majorants, prove the tensor norm bounds used in (17), perform the shape/improvement iteration, and recover the exact polygon and sections. Those obligations are not consequences of the existence of (20). Once they are met, this chapter identifies the repeated Gaussian-sampling primitive as the quantum part of this rounding construction.

## Sources and exact scope

This chapter develops Sections 19.1–19.3 and Appendix D, Lemma D.3 on rounding heights of the [primary paper](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), pinned at formal-math commit 487d55985d80f85f6b749248c513ec43eae38336. The source's constants 2^6 and 2^-6 are written here as 64 and 1/64 to avoid ambiguous extracted superscripts. Lemma 1 is proved from the Gaussian tail and Poisson identities already developed in this manuscript; Lemma 2 uses the explicit trace-dual arithmetic of Chapter 20. Exact normal forms, real-algebraic sign determination and rational linear algebra are the standard arithmetic foundations stated there. The ordinary quantum sampling circuit is developed in the earlier decoder chapters and connected to (3) in [Chapter 19](https://github.com/sashakolpakov/hooiwagen/blob/05ec3a79475ecc9af5f45c294a538b2261968019/manuscript/advent-2026-working/CANONICAL_FILTRATION_FOUNDATIONS_AND_SAMPLING.md).
