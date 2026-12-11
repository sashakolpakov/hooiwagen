# Improvement trials and the iteration of canonical integral forms

**Alexander Kolpakov — Advent 2026**

**WORKING CHAPTER 27 — 10 December 2026.** This chapter assembles the preceding construction of a flag-vanishing form and the rank-two pullback theorem into an improvement procedure. It proves the conditional progress probabilities, the bound on the number of iterations, and a simultaneous bound on all written heights. The rank-two oracle is an explicit dependency: its construction by induction along the field tower, in primary Section 23, is not proved here.

The procedure returns either an improved positive integral form or a saturated submodule of a certified degree. Every completed output is checked. Termination and expected cost require the stated Gaussian sampling and correct rank-two oracle contracts. No probability of sampling an original shortest vector is assumed.

## 1. Actual modules, degrees and the input

Let E be the totally real dyadic cyclotomic field of degree N, with ring of integers O and normalized trace tr=Tr_(E/Q)/N. Its distinguished integral basis theta_1,...,theta_N has trace Gram matrix diag(1,2,...,2), and |theta_(a,v)|<=2 at every real embedding v. The normalized trace dual O^sharp satisfies 2O^sharp subset O. The ordinary dual of O^sharp Sigma identifies with Sigma^vee=Hom_O(Sigma,O), by xi -> tr composed with xi.

Let U be an actual torsion-free O-module of native rank delta>=2 with a written positive E-valued metric. Fix integers

    0<g<delta,       4<=m=2j<=D,       t_g=g(delta-g),
    Sigma=L_(m omega_g)(U),       Sigma'=L_(j omega_g)(U).

Write T,T' for their tensor metrics and R=rank_O Sigma. These are the actual Weyl lattices acquired in the earlier chapters, including their coefficient ideals and saturated associated quotients. At each embedding P_v denotes the complex unit flag powers in Sigma_v tensor C. In particular P_v contains real flag powers. The representation is irreducible, and the compact unitary group acts transitively on P_v.

A majorized integral form is a triple (phi,G,s), where phi is a symmetric O-valued form, positive at every embedding, G is a positive E-valued metric, s>0 is rational, and

    Tr(G_v^(-1)phi_v)<=1,       sup_(p in P_v) G_v(p,bar p)<=s.       (1)

The trace in the first inequality is the matrix trace at one embedding, not the normalized field trace. Positivity implies phi<=G. Averaging p tensor bar p over the unitary orbit gives T_v^(-1)/R; hence the second inequality implies Tr(T_v^(-1)G_v)<=Rs and therefore

    G_v<=Rs T_v.                                                    (2)

For a saturated rank-one module Y=c y, its degree is

    deg_H Y=-(1/N)log Nm(c)-(1/(2N))sum_v log H_v(y,y).               (3)

Scaling a squared metric by a positive scalar a changes degree by -(1/2)log a. Comparisons of degrees below will be implemented by rational norm products, not floating-point logarithms.

The input includes a majorized form on Sigma and majorized forms (phi_alpha,G_alpha,s_alpha) on the component modules Sigma_alpha indexed by the nonempty even labels alpha in P_j. The previously acquired positive weights w_alpha obey the supplied bound

    sum_(alpha in P_j) w_alpha sqrt(s_alpha)<=B_sum,                 (4)

where B_sum=exp(Omega_sum) is a written positive power of two. The construction needs (4), rather than an asymptotic estimate for these weights. The separate weight estimate used later in the canonical algorithm has the additional hypothesis m>=2^(delta^2).

## 2. The two oracle contracts and fixed parameters

An admitted Gaussian sampling instance on an ordinary integral lattice (L,b) has a positive rational metric S, a rational center, and epsilon in {1/4,1/8}, with

    Tr(S^(-1)b)<=1/(4 log(2/epsilon)).                              (5)

For an instance of beta' bits the sampling oracle returns an element of L^vee of at most (beta')^(c_s) bits. A Gaussian oracle has, conditionally on every preceding history, total variation distance at most epsilon from the specified lattice Gaussian. The proved sampler supplies this contract in expected quasi-polynomial time in the ordinary rank and fixed polynomial dependence on beta'. The finite output bound is part of the contract; an ideal Gaussian itself has unbounded support.

For a power of two r and t in E put

    g_(r,t)(z_1,z_2)=r(z_1-tz_2)^2+z_2^2/r.                       (6)

This metric on O^2 has determinant one at each place. A correct rank-two oracle, at a nonnegative kappa specified by the rational number exp(2kappa), returns one of:

* an O-valued symmetric form h with (1/3)g_(r,t)<=h<=a_0 exp(2kappa)g_(r,t);
* a saturated rank-one submodule ell of O^2 with deg_(g_(r,t)) ell>kappa.

All comparisons hold at every embedding. The oracle may be randomized and depend on the complete history. Correctness means that every returned answer satisfies its alternative. Its construction and running time remain dependencies. As in primary Definition 17.7, a_0 is a fixed dyadic upper approximation to C_a Theta_0(N)^4, with Theta_0(N)=17N sqrt(log(2N^2)) and a fixed C_a>=6 supplied by the later tower theorem. In particular a_0 is polynomial in N. The oracle is not required to return a shortest vector.

Choose a sufficiently large power of two Theta from

    Delta=2^(delta^2) N ceil(log_2 D),       Theta in [Delta^C,4Delta^C],
    r=Theta^11,       exp(2kappa)=Theta^4,       c_Q=22 log Theta.     (7)

The absolute constant C is chosen after the fixed constants of the two preceding chapters and the rank-two contract. It enforces all their parameter guards, as well as

    Theta>=(2048/9)N^2,
    Theta>=128*2^(2t_g)*N^2*log(80N n_Z),
    Theta^2>=1728a_0,       Theta^18>=384,
    sqrt(Theta)>=100000N.                                          (8)

Here n_Z is the finite norming-set bound from the quantitative tensor chapter; log n_Z=O(delta^2 log(delta m)). No set of n_Z points is enumerated. Fixed rational upper bounds for the logarithms suffice in selecting Theta. These are polynomial guards in Delta, so one absolute C suffices, and

    c_Q=O(log(2N)+delta^2+log log D).                               (9)

The quantities Theta,r,exp(2kappa) and exp(c_Q) are powers of two. The logarithms kappa and c_Q are notation for their rational exponentials.

## 3. A height reset for majorized forms

We first prove the height-reset operation used at the start and after every successful improvement. It is the operative construction of primary Lemma 17.4.

**Lemma 1.** Let (Sigma,T) have beta_Sigma bits, let (phi,G,s) satisfy (1), and let s' be a power of two with s'>=4s. One can compute a positive E-valued metric G' such that (phi,G',s') satisfies (1), and the entire triple has at most

    (beta_Sigma+|log s|+|log s'|+1)^C                              (10)

bits. The computation is polynomial in its written input. The output bound does not depend on the old denominators of G.

**Proof.** Set G_1=G+sT. Equation (2) gives sT<=G_1<=s(R+1)T, while the flag bound is at most 2s. Rational definiteness algorithms give a power-of-two lower bound tau_0=2^(-poly(beta_Sigma)) for all eigenvalues of the matrices T_v in the written E-basis. Choose a power of two epsilon with

    s tau_0/8<RN epsilon<=s tau_0/4.

Round the theta-coordinates of the symmetric entries of G_1 to nearest multiples of epsilon, using the same rounded entry on the two sides of the diagonal. Call the result G_2. Each entry changes by at most N epsilon at every embedding. Thus

    -(s/4)T<=G_2-G_1<=(s/4)T,
    (3/4)G_1<=G_2<=(5/4)G_1.

Put G'=(4/3)G_2. Then G<=G_1<=G'<=(5/3)G_1, so its trace bound is at most one and its flag bound is at most (10/3)s<=s'. Its coordinates lie in the fixed grid (4epsilon/3)Z. Their magnitudes are at most C sR|T|, and

    sR|T|/epsilon<=8R^2N|T|/tau_0.

This proves the height bound for G'. Finally phi is O-valued on the actual module and satisfies phi<=G'<=(5/3)s(R+1)T. The group of O-valued symmetric forms is a written rational lattice, computed from the coefficient ideals of Sigma. A bound on all embeddings in this fixed lattice gives the same polynomial height bound for phi. Integrality is essential to this last inference: magnitude alone would not bound denominators of an arbitrary rational form. This proves (10). □

The least power of two s'>=4s satisfies s'<8s. Thus an initial reset increases the logarithm of the bound by less than log 8<3. In every later use we reset to a prescribed dyadic s', rather than repeatedly multiplying uncontrolled rational denominators.

## 4. The fixed preparation of one improvement step

Suppose the current bound s is a power of two and define

    B=exp(Omega)=Theta^(-22)s.

Assume (4) with B in place of B_sum. Choose a power of two L with sqrt(Theta B)<=L<=4sqrt(Theta B), and put

    lambda=L^2,       k=rTheta,       I=kL.

The preceding flag-completion chapter constructs q, chi and G, with no rank-two call, such that

    q is symmetric and O-valued,       chi in Sigma^vee,
    K=q+chi^2/k^2>0,       K>=(lambda/(16R))T,
    Tr(G_v^(-1)K_v)<=1,       ||G_v||_P<=Theta lambda,               (11)
    q(p,p)=0 for every flag power over E,
    ||chi_v||_P<=5I/4,       |chi_v(p)|>=3I/4 for real p in P_v.

Every saturated rank-one module of positive K-degree is a flag line: all its nonempty component equations R_alpha(y tensor y)=0 hold. The notation R_alpha here denotes the component map, not the rank R.

That chapter supplies an actual construction with exact acceptance tests, expected at most 2(1+|P_j|) Gaussian calls, and expected at most two random-sign trials in each of its prescribed low-rank rounds. Its simultaneous height bounds apply to the complete preparation, not merely to one correction. We use this proved construction once per improvement step; q,chi,G remain fixed throughout the trials of that step.

Let Gamma=ker chi and Phi'=128N G. Linear algebra over E gives the unique u with chi(u)=1 that is Phi'-orthogonal to Gamma. The lower bound on chi at real flags and the minimizing property of u give

    Phi'_v(u,u)<= (16/9)*128NTheta lambda/I^2
                =(2048/9)N/(Theta r^2)<=1/(Nr^2).                (12)

Set

    Phi=Phi'+(256N-Phi'(u,u))chi^2,
    D[xi] proportional to exp(-pi ||xi||_(Phi^(-1))^2),
         xi in Sigma^vee.                                         (13)

Thus Phi=Phi' on Gamma, u remains orthogonal to Gamma, and Phi_v(u,u)=256N. The distinguished squared scalar width is 256N; its width is 16sqrt(N).

The form Q=q+chi^2 is O-valued and positive, since k>=1 and Q>=K. Moreover Q<=K+chi^2, Phi>=Phi', and Phi_v^(-1)(chi,chi)=1/(256N), so

    sum_v Tr(Phi_v^(-1)Q_v)<=1/128+1/256=3/256<1/64.              (14)

On the ordinary lattice O^sharp Sigma, b=4tr(Q) is integral and positive: 4(O^sharp)^2 subset O and tr(O) subset Z. Its trace against tr(Phi) is at most 3/64<1/16, which satisfies (5) at epsilon=1/8. Every trial therefore uses a valid, fixed sampling instance of ordinary rank NR. No arbitrarily small error is requested at this fixed width.

For analysis, define the additional fixed quantities

    kappa'=kappa-(1/2)log(3/2),
    (k')^2=(2/9)rTheta^4,
    U''=3rTheta^2 lambda,
    H'=q+2chi^2/(k')^2.                                           (15)

Only (k')^2 occurs in the algorithmic forms; a rational square root is unnecessary. We have kappa'>=0, 0<k'<=k, H'>=K, and

    (k')^2=I^2 exp(2kappa')/U''.

Whether H' has a positive-degree line is used only to prove progress. The algorithm does not decide this alternative in advance.

## 5. Shear-invariant events and the tail test

For xi put t=xi(u), xi^circ=xi-tchi, and f=(xi,chi):Sigma -> O^2. Then

    g_(r,t) composed with f = r(xi^circ)^2+chi^2/r.                 (16)

Adding a chi with a in O to xi leaves xi^circ and xi restricted to Gamma unchanged. It replaces t by t+a; the integral shear (z_1,z_2)->(z_1+az_2,z_2) is an isometry of the two resulting rank-two lattices. Consequently every event determined by xi^circ, the degrees of their saturated lines, and xi restricted to Gamma is invariant under this replacement.

After sampling, we reduce every theta-coordinate of t to (-1/2,1/2] by this integral shear. The reduced xi need not have law D. Nevertheless, for each invariant event its conditional probability differs from its probability under the ideal law D by at most 1/8. This follows directly from the conditional total-variation contract before the shear. We will use a single such error bound for each union of invariant bad events; no independence between tests is claimed.

The exact tail test is

    -Theta L T'<=iota_0(xi^circ)<=Theta L T'.                      (17)

The quantitative tensor norm theorem implies ||xi^circ_v||_P<=Theta L whenever (17) holds. It also supplies finite sets Z_v, of total size at most Nn_Z, such that the operator norm squared of iota_0 is bounded by 2^(2t_g) times the largest squared evaluation on Z_v.

For z in Z_v set z^circ=z-chi(z)u. This is its Phi'-orthogonal projection to Gamma_v tensor C. Hence

    Phi_v(z^circ,bar z^circ)<=Phi'_v(z,bar z)<=128NTheta lambda,
    xi_v^circ(z)=xi_v(z^circ).

The Gaussian functional tail proved in the rounding chapter bounds the probability that |xi_v(z^circ)|^2 exceeds xN Phi_v(z^circ,bar z^circ) by 5exp(-x). At x=log(80Nn_Z), a union bound and (8) give

    Pr_D[(17) fails]<=1/16.                                       (18)

The finite sets are an analytic norm certificate. The algorithm tests the two positive-semidefinite matrix inequalities in (17), and does not enumerate them.

## 6. Dyadic rounding and verification of a rank-two answer

Round the reduced theta-coordinates of t to nearest multiples of 1/(16Nr), obtaining t_tilde. At every embedding, |r(t_v-t_tilde_v)|<=1/16. In the real coordinates y_1=sqrt(r)(z_1-t_vz_2), y_2=z_2/sqrt(r), write x=r(t_v-t_tilde_v). Then

    g=y_1^2+y_2^2,       g_tilde=(y_1+xy_2)^2+y_2^2,
    |g_tilde-g|<=(|x|+x^2)g<=(17/256)g<(1/8)g.

In particular the convenient weaker bounds are

    (2/3)g<=g_tilde<=(3/2)g.                                     (19)

Call the rank-two oracle on (O^2,g_tilde) and kappa. Check its answer before using it. For a form, test symmetry, O-integrality, and both inequalities of the form alternative. For a line, test rank one, inclusion in O^2, saturation, and its strict degree inequality. Rational trace-form definiteness, ideal/HNF arithmetic and norm products make all these tests exact. For example exp(-2N deg ell) is a rational product of an ideal norm squared and the field norm of its rank-one Gram entry; comparison with exp(2kappa)=Theta^4 is therefore rational.

If an answer fails a test, discard the trial. This guarantees sound outputs even for incorrect oracle answers. No termination or bounded processing time for arbitrarily long malformed answers is inferred. For the resource theorem we use the stipulated correct oracle with its standard written encoding, and charge its call cost separately.

The rounded coordinates lie in [-1,1], their denominator divides 16Nr, and

    g_tilde has matrix [[r,-rt_tilde],[-rt_tilde,rt_tilde^2+1/r]].

Its entries belong to (16Nr)^(-2)O and have bounded embedding size O(rN^2). Their entire encoding has O(N log(2Nr)) bits; the two ideals O require O(N^2) bits. Since log r=c_Q/2, each oracle query has

    O(N(N+c_Q)) bits,                                             (20)

independent of the original metric height and of the trial number. The additional parameter exp(2kappa)=Theta^4 has O(c_Q) bits.

## 7. The complete trial and soundness of its outputs

At the beginning of the improvement step set J=Sigma_E. Store J by the HNF basis of the attained lattice Sigma intersect J. Repeat the following trial.

1. Sample on (13) with epsilon=1/8 and perform the exact integral shear reduction of t.
2. If (17) fails, end this trial without changing J.
3. Round t as in Section 6, call the rank-two oracle, and check its answer. If it fails, end the trial without changing J.
4. On a form answer h, construct the pullback form and majorant below, reset its height by Lemma 1 to the bound Theta^(-2)s, and return it.
5. On a line answer ell, write ell_E=E(z_ell,1), replace J by J intersect ker(xi-z_ell chi), and continue if dim_E J>=2. If its dimension is at most one, test Y=Sigma intersect J. Return its underlying saturated rank-g module W only if Y has rank one, 2deg_T Y>=Omega, and every R_alpha(y tensor y)=0. If these tests fail, reset J=Sigma_E and begin another trial.

The number z_ell exists: the saturated horizontal line O(1,0) has degree -(1/2)log r<0 even for g_tilde, whereas an accepted line has degree greater than kappa>=0.

For the form branch put a=(3/2)a_0Theta^4. Equations (19) and the checked inequalities give (2/9)g<=h<=ag. Since k^2=r^2Theta^2 and 2rTheta^2>=9,

    chi^2/k^2<=(2/9)chi^2/r<=(2/9)g composed with f<=h composed with f.

The upper bound in (16) on unit flags is

    r(Theta L)^2+(5I/4)^2/r=(41/16)rTheta^2lambda<=U''.

The preceding pullback theorem consequently makes

    phi_new=q+h composed with f,
    G_new=3G+3ar(xi^circ)^2+(3a/r)chi^2,
    s_new=3Theta lambda+3aU''                                     (21)

a positive integral majorized form. In particular all O-integrality is preserved on the actual Sigma. Using lambda<=16Theta B and r=Theta^11,

    s_new=3Theta lambda+(27/2)a_0Theta^17lambda
          <=48Theta^2B+216a_0Theta^18B
          <=(1/4)Theta^20B=(1/4)Theta^(-2)s.                      (22)

The last step is precisely the two middle guards of (8). Lemma 1 is therefore applicable with s'=Theta^(-2)s.

For the line branch the acquired flag equations recognize y as a flag power over E. The actual lattice recognition theorem supplies a saturated W subset U of rank g with

    Y=(exterior^g W)^(tensor m),       deg_T Y=m deg W.             (23)

This is equality of actual modules, not merely their E-spans. Therefore every returned section satisfies 2m deg W>=Omega. These soundness assertions require no probabilistic assumption on either oracle; every use of an answer follows the indicated exact tests.

## 8. Progress when H' has no positive-degree line

Suppose that no saturated rank-one module of Sigma has positive H'-degree. The exceptional-line theorem of the preceding chapter applies with k' from (15). Define

    s_0^2=max_v Phi'_v(u,u)+256N/(k')^2,
    B_0=max{1,sqrt(N)*r*s_0}.

The square root here encloses N alone: the factor is sqrt(N) times r times s_0. For the ideal law D that theorem gives

    Pr[there is a g_(r,t)-line of degree at least kappa']
      <=(3/2)[2^(11/2)B_0 exp(-2kappa')]^N.                       (24)

By (12), sqrt(N)r sqrt(max_v Phi'_v(u,u))<=1. Also

    sqrt(N)r*(16sqrt(N)/k')=24sqrt(2)NTheta^(7/2).

Thus B_0<=1+24sqrt(2)NTheta^(7/2), and

    exp(-2kappa')B_0
      <=(3/2)Theta^(-4)+36sqrt(2)NTheta^(-1/2)
      <=(3/2)Theta^(-4)+51NTheta^(-1/2).

The last guard of (8) makes 2^(11/2) times this quantity less than 1/12. Hence (24) is at most (3/2)(1/12)^N<=1/8. This proof sums over lines only analytically; no line list is computed.

If the exceptional event does not occur, an accepted line for g_tilde is impossible. Indeed (19) implies

    deg_(g_tilde) ell<=deg_g ell+(1/2)log(3/2),

so degree greater than kappa would imply deg_g ell>kappa'. A correct rank-two answer must then be a form. The union of the exceptional event and the failure of (17) is shear-invariant. By (18) and one conditional total-variation allowance, every trial returns a form with conditional probability at least

    1-1/8-1/16-1/8=11/16>=1/2.                                  (25)

This holds after any history, including previous rank-two answers. It bounds the expected number of trials in this case by two.

## 9. Progress when a positive-degree H'-line exists

Fix a saturated line Y_0=c y_0 of positive H'-degree. It is used only in the proof and is not supplied to the algorithm. Since H'>=K, its K-degree is positive too. The completion theorem implies the flag equations for y_0, hence q vanishes on this line. Every real localization is spanned by a real unit flag. There 2chi^2>=(9/8)I^2T>=I^2T, so

    H' restricted to Y_0 >= (I/k')^2 T
                         = U''exp(-2kappa')T.

Degree scaling yields

    2deg_T Y_0>log(U''exp(-2kappa'))>=Omega,                        (26)

because U''exp(-2kappa')=(9/2)rTheta^(-2)lambda>=B.

Every accepted line ell has deg_g ell>kappa'. If f(Y_0) were not contained in ell, the pullback line inequality from the preceding chapter would give

    deg_T Y_0+deg_g ell<=(1/2)log U'',

contradicting (26). Thus every accepted equation xi-z_ell chi annihilates Y_0. The space J always contains Y_0. If dim J<=1, its attained lattice is exactly Y_0 and all return tests pass. In this case the reset of J can never occur.

We include the anti-concentration argument needed for an actual dimension decrease. For an ordinary integral (L,b) and positive S with Tr(S^(-1)b)<=1/16, the centered dual Gaussian satisfies

    Pr[xi(e)=0]<=3/4                                               (27)

for every nonzero real e. Rescale e so S(e,e)=1. The zero indicator is at most exp(-pi xi(e)^2). Its expectation is the quotient of the centered dual masses for S^(-1)+e e^t and S^(-1). The inverse of the first form is

    S'=S-(1/2)S(e,.)^2>=S/2,       det S'=(det S)/2.

Thus Tr((S')^(-1)b)<=1/8. The previously proved Gaussian mass lemma gives rho_(S')(L)<=1.01. Poisson summation bounds the expectation by 1.01/sqrt(2)<3/4, proving (27). No integrality of e and no conditioning on the tail test have been used.

Before every unfinished trial dim J>=2, whereas ker chi has codimension one. Choose a nonzero e in J intersect Gamma_E as a deterministic function of the history. Apply (27) to L=O^sharp Sigma, b=4tr(Q), S=tr(Phi), using (14). The field equality xi(e)=0 implies the ordinary equality tr(xi(e))=0. Its probability under D is at most 3/4.

If xi(e) is nonzero and the tail test passes, a correct oracle either returns a form, completing the step, or a line whose equation is nonzero on e and therefore strictly decreases dim J. Both bad events are shear-invariant. Their union, followed by the conditional TV bound, gives a probability at least

    1-3/4-1/16-1/8=1/16                                          (28)

of returning an output or decreasing dimension. Independence of xi(e), the tail test, and the chosen oracle answer is neither needed nor asserted.

**Theorem 2 (one improvement step).** Every output is a reset majorized form of bound Theta^(-2)s, or a saturated W of rank g with 2m deg W>=Omega. Under the Gaussian and correct rank-two contracts, conditionally on the history at entry to the step, the expected number of trials is at most 16R, and the step terminates with probability one.

**Proof.** Soundness was proved in Section 7. In the first case (25) gives the bound two. In the second case J never loses Y_0 and never resets. There are at most R-1 strict decreases before a section is returned; a form can terminate sooner. The conditional probability of an output or a decrease is at least 1/16 at every unfinished trial. The expected waiting time for each such progress event is at most 16, by the product bound on conditional failure probabilities. At most R such events suffice, giving 16R. The same geometric tail argument gives almost-sure termination. This proof allows all calls to adapt to the preceding history. □

## 10. Iterating the improvement

Keep the component majorants and B_sum in (4) fixed. Reset the initial majorized form on Sigma by Lemma 1, choosing the least power of two s>=4s_in. While

    s>Theta^22 B_sum,                                              (29)

execute an improvement step. Return any section it produces; otherwise replace the current majorant by the returned reset one. When (29) fails, return the current majorized form.

Every called step has B=Theta^(-22)s>B_sum, so the weighted input condition is valid. A returned section satisfies 2m deg W>=Omega>Omega_sum. A final form satisfies

    s<=Theta^22 B_sum,       log s<=Omega_sum+c_Q.                 (30)

Let Omega_in=log s_in. Initially log s<Omega_in+3. Every completed form step subtracts 2log Theta>=1 from this number. Before the k-th step, log s>Omega_sum+c_Q>=Omega_sum+3. Consequently k-1<Omega_in-Omega_sum whenever this step is reached. The following convenient bound covers all cases:

    number of improvement steps <=2+max{0,Omega_in-Omega_sum}.      (31)

This is a deterministic bound on the number of steps reached in any execution, even if an oracle prevents one of them from terminating. The implementation compares powers of two and subtracts their binary exponents. It does not scan the numerical value of s or B_sum.

**Theorem 3 (conditional improvement procedure).** Given the actual modules and majorants of Section 1, the procedure returns a majorized form obeying (30), computed by Lemma 1, or a saturated rank-g section with 2m deg W>=Omega_sum. Every returned output is sound. With Gaussian sampling and a correct rank-two oracle it terminates almost surely, uses at most (31) improvement steps, and has conditional expected trial count at most 16R per step. Its rank-two calls obey (20), with r and kappa depending only on N,delta,D and the fixed oracle constant.

This proves the improvement interface of primary Proposition 17.9. It does not construct the rank-two oracle, the subsequent canonical-filtration routine, or the final Find/Approx algorithms.

## 11. Heights, rejected trials and the total cost

Let beta include the original module and metric, every supplied majorant, the component data, and the written scalar bounds. Put

    L_size=(1+2D)^(C_0 delta^2),
    X=N L_size (beta+1),
    D_G=max(NR, max_alpha N rank_O Sigma_alpha).

The constant C_0 is large enough for the actual representation lattices, all component maps, and the finite norm certificates acquired in the preceding chapters. Their acquisition has polynomial cost in L_size beta. All polynomial exponents below are absolute, apart from the fixed sampler output exponent c_s.

First, the current powers of two have uniformly bounded logarithms. They start below 8s_in, decrease by Theta^2, and, if a form step crosses the stopping threshold, the new value is still greater than Theta^20 B_sum. An input already below threshold needs only its initial reset. Thus |log s| throughout is bounded by the original logarithmic data and O(log Theta). The same holds for B,lambda,k,I and all scalar scales. Their numerical iteration counts in the preparation are those already charged in the flag-completion chapter; binary length is not substituted for an actual number of summands or rounds.

Second, Lemma 1 bounds every majorized form passed between improvement steps using the fixed (Sigma,T) and these logarithmic bounds. The component majorants remain the originally supplied ones. Hence the preparation theorem is always invoked on X^C bits, with one fixed exponent. Its random-sign loop and filtered rounding families already have simultaneous height bounds. Applying a fresh polynomial bound recursively to the previous output height is unnecessary and would not suffice.

Third, within a trial loop Q and Phi remain fixed. By the sampler contract every accepted or rejected sampling answer has X^C bits. Computing t, its integral shear and xi^circ uses only polynomial-time field arithmetic on these fixed inputs. A correct form answer h has bounded embedding norm because h<=a_0Theta^4g_tilde, and belongs to the actual lattice of O-valued forms; hence its coefficients have polynomial height. A correct line answer has degree greater than kappa>=0, so its canonical HNF basis has polynomial height in the bounded query metric. This is the operative bounded-degree submodule estimate of primary Lemma C.6(c). Computing z_ell preserves a polynomial height bound.

Only Sigma intersect J passes between trials. Before a reset, retain a maximal independent set of its defining field equations. There are at most R of them, each already bounded in height. Compute the attained kernel from these rows in the original fixed basis. Integer kernel and HNF minor bounds give an X^C-bit basis, as in primary Lemma C.6(e). This simultaneously bounds every intermediate J; it does not iterate an uncontrolled height exponent. The returned W is computed from this attained flag line by the already priced exact recognition procedure.

All degree and definiteness comparisons are exact. In a pseudo-basis W=sum b_i f_i,

    exp(-2N deg_H W)=Nm(product_i b_i)^2 Nm(det(H(f_i,f_l))).        (32)

For the comparisons here the other exponential is a written rational power of two, so integer/rational product comparison decides the inequalities. Positive-semidefinite inequalities over E are equivalent to those of the rational normalized-trace matrix. Neither the progress proof nor the implementation relies on a numerical tolerance around zero.

For a quantitative expected-cost statement, let T_prep(X) be the proved cost of the Chapter 25 preparation on this uniform size bound. Its explicit estimate is

    T_prep(X)<=(i_0 n_s+1+|P_j|)X^C
                 +(1+|P_j|)2^{O(log^2(2D_G))}X^C,

where n_s is its computed number of random-sign functionals in each low-rank approximation and i_0 its computed number of such rounds. These numerical quantities are bounded by X^C and charged as displayed; they are not replaced by their bit lengths. Let

    T_samp(X)=2^{O(log^2(2D_G))}X^C

include ordinary sampling and its preprocessing, and let T_2 be a conditional expected bound for the rank-two oracle on the inputs (20), if such a bound is supplied. With B_steps=2+max(0,Omega_in-Omega_sum), the full expected cost is at most

    B_steps [ T_prep(X)+16R(T_samp(X)+X^C+T_2) ]+X^C.             (33)

The X^C term per trial includes all rejected answers, matrix tests, field arithmetic and attained intersections. Without a supplied T_2, the valid statement is the expected number of rank-two calls and the bound on work outside them, not an unconditional end-to-end running time. Conditional cost bounds for each oracle call suffice: summing over histories and using the conditional trial bounds proves (33), with no independence hypothesis. The final X^C includes input resets and the case of zero improvement steps.

For fixed delta and quasi-polynomial D, the preparation and outside-oracle factors are quasi-polynomial in N with a fixed polynomial dependence on the original beta. For growing rank the displayed factors must be retained. The separate tower induction is needed to substitute an actual T_2. No statement about the complete canonical or shortest-vector algorithm is imported from that unfinished dependency.

A deterministic clock at a fixed multiple of the bound in (33), when that bound is available, returns a recognized failure on timeout with the corresponding Markov bound. It never accepts an unchecked output. One may similarly cap the number of trials using its proved expectation; this does not bound the duration of an unpriced oracle call. Repetition with fresh internal randomness is justified by the same conditional contracts. There is no uncharged successful-branch probability or Gaussian normalizer in this argument.

## 12. Source correspondence and remaining obligations

The primary source is [Quasi-polynomial quantum algorithms for lattices](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), fixed at commit 487d55985d80f85f6b749248c513ec43eae38336. This chapter expands Sections 22.1–22.5, especially Construction 22.10, Lemmas 22.12–22.15, Proposition 22.11 and Construction 22.16. The height reset is the full proof of Lemma 17.4; the exact arithmetic and simultaneous trial-height bounds use Lemmas C.4–C.6 and the operative loop argument of Appendix D.3.

The immediate proved manuscript dependencies are [Flag-vanishing forms and low-rank completion](FLAG_VANISHING_FORMS_AND_LOW_RANK_COMPLETION.md) and [Rank-two pullbacks and exceptional Gaussian probabilities](RANK_TWO_PULLBACK_AND_GAUSSIAN_PROBABILITY.md). Their exact contracts are restated where used. The ordinary Gaussian sampling and anti-concentration facts come from the earlier [Gaussian rounding chapter](GAUSSIAN_ROUNDING_AND_INTEGRAL_FORMS.md).

The remaining algorithmic dependency is primary Section 23: the rank-two oracle over E is to be constructed through the lower field, with its own conditional cost and height proof. The assembly of these improvements into Approx/Find and the complete canonical-filtration exposition is also outside this unit. The present theorem is the conditional improvement mechanism, with sound outputs and fully charged trials; it is not an all-input first-word selection claim for a separate coefficient bank.

This manuscript was prepared by full static source reads and analytical proof checking. No mathematical program, numerical experiment, test, build or repository edit was used. A separate full author receipt records the source hashes, complete readback, constants, probability cases, exact tests, height resets and explicit dependencies. Independent full-read review has been completed; the frozen draft and review identities are recorded in the publication checkpoint.
