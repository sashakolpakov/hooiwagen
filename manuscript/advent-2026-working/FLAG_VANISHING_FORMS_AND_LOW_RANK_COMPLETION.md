# An integral form vanishing on flags, with a positive low-rank completion

**Alexander Kolpakov — Advent 2026**

**WORKING CHAPTER 25 — 10 December 2026.** This chapter constructs an actual integral symmetric form which vanishes on every flag power. Adding the square of a simultaneously constructed integral functional makes it positive definite. The resulting positive metric admits a majorant whose flag bound is independent of the possibly very large dimension of the flag representation, apart from the logarithmic parameter already specified below. Moreover, every rank-one submodule of positive degree for this metric is a flag line.

These are constructive conclusions from written component majorants. The construction uses the ordinary dual-Gaussian sampling algorithm already proved in the rounding chapter, together with classical random signs and exact arithmetic. It does not invoke the rank-two oracle or the probabilistic theorem about rank-one submodules in Section 22.7 of the primary paper. Those belong to the subsequent improvement step.

## 1. Actual modules, forms and previously proved interfaces

Let E be the totally real dyadic cyclotomic field of degree N, O its ring of integers, and U an actual O-lattice of native rank delta>=2 with positive E-valued metric. Fix

    0<g<delta,  4<=m=2j<=D,  t=g(delta-g),  e_*=4t+8.

Let Sigma=L_(m omega_g)(U), Sigma'=L_(j omega_g)(U), with metrics T,T', and put R=rank_O Sigma. A flag power here is a scalar multiple of (u_1 wedge ... wedge u_g)^(tensor m); the nonzero exterior product records a g-dimensional subspace. Their norming sets P_v,P'_v consist of complex unit flag powers. Forms are extended complex bilinearly; their positive norms use T_v(z,bar z). The operator norm ||F||_v of a real symmetric form is the least a with -aT_v<=F_v<=aT_v.

The preceding algebraic and quantitative chapters acquire the following objects on the actual lattices, not on a replacement rational direct sum. The symmetric forms S on Sigma_E have components indexed by the even-size partitions alpha in A_m^+, ordered by increasing size. There are actual component lattices Sigma_alpha, equivariant maps R_alpha and component maps [F]_alpha, and

    F=sum_alpha iota_alpha([F]_alpha),  iota_alpha(u)=u R_alpha.

There are O-valued correction maps vartheta_alpha with

    vartheta_alpha(u)-2iota_alpha(u) in S_(>alpha),
    vartheta_alpha(Sigma_alpha^vee) O-valued on Sigma.               (1)

Here Sigma_alpha^vee=Hom_O(Sigma_alpha,O). Define

    S_e={F:[F]_alpha=0 whenever |alpha|<e},
    pr_* F=sum_(|alpha|<e_*) iota_alpha([F]_alpha).                   (2)

Thus ker pr_*=S_(e_*). The empty partition is the only label below size two. The flag-power theorem says that S_2 is exactly the space of forms vanishing on every flag power, over E and at all complexified places. It also says that a nonzero y with R_alpha(y tensor y)=0 for every nonempty even alpha is a flag vector. Odd components of y tensor y vanish automatically.

There is an explicit bound n_Z, with log n_Z=O(delta^2 log(2delta m)), for all the finite norming sets used below. We may use the bound from the quantitative chapter,

    D_max=(1+2m)^(delta(delta-1)/2),
    n_Z=2^(e_*+3)D_max^3.

The sets themselves need not be computed. For every place v there are at most n_Z pairs of complex T-unit vectors such that, for every F,

    ||pr_* F||_v <= c_* max_(z,z') |F_v(z,z')|,
    c_*=2^(3t+3e_*).                                               (3)

In particular ||pr_* F||_v<=c_*||F||_v. There are also at most n_Z flags Z_v in P_v with

    ||u||_(P_v)<=||iota_0(u)||'_v<=2^t max_(z in Z_v)|u(z)|,        (4)

where iota_0(u)=u R'_empty and R'_empty:Sigma'_E tensor Sigma'_E->Sigma_E is the normalized Cartan projection. The module Sigma is the actual saturated symmetric submodule of Sigma' tensor Sigma', and

    P_v={p' tensor p':p' in P'_v},
    iota_0(u)(p',p')=u(p' tensor p').                              (5)

A majorized form on a module with metric T and flags P is a triple (phi,G,s): phi is symmetric, O-valued and positive definite, G is a positive E-valued metric, s>0 is rational, and at every place

    Tr(G_v^(-1)phi_v)<=1,   sup_(p in P_v)G_v(p,bar p)<=s.          (6)

More generally (G,s) satisfies (6) for a positive metric K if phi is replaced by K. Notice that K need not be integral in this latter statement. The ordinary underlying metric always uses the normalized trace Tr_(E/Q)/N.

We will use two already proved rounding algorithms. Set

    Theta_0(N,n_Z)=17N sqrt(ln(2Nn_Z)).

First, a majorized form with bound s and an injective linear map iota satisfying a finite norming inequality with coefficient epsilon permit rounding any written center c to chi in the actual dual module with

    +/-iota(chi-c)<=rho A,  rho>=Theta_0 epsilon sqrt(s).            (7)

This takes at most two Gaussian calls in expectation, conditionally on every preceding history. Second, on an interval B of the actual filtration, component majorants with bounds s_alpha and rational rho_alpha>=Theta_0 epsilon_alpha sqrt(s_alpha) permit rounding F_* to an O-valued F with

    F-F_*-X in the components after B,
    ||X||_v<=2 sum_(alpha in B)rho_alpha.                           (8)

Both F and X start in the first component of B. This uses |B| accepted roundings and at most 2|B| Gaussian calls in expectation. Its simultaneous height theorem bounds every accepted functional, center and partial sum polynomially in the whole original input to the call, with an absolute exponent. It does not iterate a polynomial height bound once per component.

## 2. Parameters and the statement to be constructed

For every nonempty even label put

    w_alpha=epsilon_alpha                     if |alpha|<e_*,
    w_alpha=(3j)^t epsilon_alpha               if |alpha|>=e_*.

Here epsilon_alpha are the explicitly acquired powers of two of the quantitative chapter. Let P_j denote these nonempty even labels. We are given a majorized form (phi,G_Sigma,s) on Sigma and one (phi_alpha,G_alpha,s_alpha) on every Sigma_alpha, alpha in P_j. The bound s is a power of two. Choose a power of two Theta and define the rational number E_Omega by

    E_Omega=Theta^(-22)s.

The input hypothesis is the actual weighted bound

    sum_(alpha in P_j) w_alpha sqrt(s_alpha)<=E_Omega.              (9)

Writing E_Omega=e^Omega is only notation; the algorithm never evaluates a transcendental exponential. The construction here does not require the separate asymptotic weight theorem's hypothesis m>=2^(delta^2). It uses (9) as its written input hypothesis for every even m>=4.

The parameter Theta depends only on N,delta,D. It can be chosen as a sufficiently large power of

    Delta=2^(delta^2) N ceil(log_2 D),                              (10)

rounded upward to a power of two. This differs from the primary's 2^(delta^2)N log D by fixed factors only. For precision, the following are sufficient guards for this chapter. Put epsilon=2^(-7)/c_*, take n_s to be the least power of two at least Theta^(1/4), and choose the least integer i_0>=1 with

    2^(-i_0)(2c_*+3/32)<=1/(16R).                                 (11)

We require

    sqrt(Theta)>=max(128,Theta_0),
    Theta^(3/2)>=4·2^t Theta_0,
    6i_0 n_s^2+1<=Theta,                                          (12)
    n_s/2^(2t+6)>=ln(8Nn_Z n_s),
    epsilon^2 n_s/32>=ln(16Nn_Z).

One may replace each logarithm on the right by a larger integer binary-length bound and compare squares where a square root occurs. Thus these are effective integer/rational guards, not ideal real-number tests. The least i_0 satisfying (11) is O(delta^2+log R). Also R<=(m+1)^t<=(3j)^t and log n_Z=O(delta^2 log(2delta m)). Consequently all guards follow from Theta=Delta^C for a sufficiently large absolute C, with upward dyadic rounding, uniformly for every g and m<=D. The inequalities involving n_s have n_s of order Theta^(1/4), while their other factors are fixed powers of Delta or logarithms of Theta. The inequality for the majorant has n_s^2 of order Theta^(1/2). This explains why a single fixed exponent C suffices.

Choose a dyadic rational L with

    sqrt(Theta E_Omega)<=L<=4sqrt(Theta E_Omega),
    lambda=L^2,  r=Theta^11,  k=rTheta,  I=kL.                     (13)

All these numbers are rational, and Theta E_Omega<=lambda<=16Theta E_Omega. The letters r and k here are scalar parameters, not module ranks.

**Theorem 1 (integral flag-vanishing form).** From the stated input one constructs an O-valued symmetric form q on Sigma, a functional chi in Sigma^vee, and a positive E-valued metric G, such that

    K=q+chi^2/k^2 is positive definite,
    K>=lambda T/(16R),
    Tr(G_v^(-1)K_v)<=1,  ||G_v||_(P_v)<=Theta lambda.               (14)

Moreover q vanishes at every flag power over E,

    ||chi_v||_(P_v)<=5I/4,
    |chi_v(p)|>=3I/4 for every real p in P_v,                       (15)

and every saturated rank-one submodule c y_0 of positive degree for K satisfies

    R_alpha(y_0 tensor y_0)=0 for every alpha in P_j.                (16)

Thus every such positive-degree line is a flag line. The algorithm uses no rank-two oracle. Every output is certified by exact tests; with the proved Gaussian sampler its expected number of Gaussian calls is at most 2(1+|P_j|). In addition it uses at most 2i_0 classical sign trials in expectation. The arithmetic and height bounds are specified in Section 8.

The remainder of the chapter proves this theorem by constructing its outputs. In particular, (14) is not a condition left for a future verifier to satisfy.

## 3. A square which agrees with a metric on flag powers

Let psi_0 be the restriction to Sigma_E of the functional x tensor y -> T'(x,y). Define, for a functional psi with

    +/-iota_0(psi-psi_0)<=T'/4,
    T'_psi=T'+iota_0(psi-psi_0),
    Q_psi=(T'_psi tensor T'_psi)|Sigma.                             (17)

**Lemma 2.** These forms satisfy

    (9/16)T<=Q_psi<=(25/16)T,  Q_psi-psi^2 in S_2,
    |psi(p)|<=5/4 on P_v,  |psi(p)|>=3/4 on real P_v.               (18)

**Proof.** The hypothesis gives (3/4)T'<=T'_psi<=(5/4)T'. Diagonalizing the positive operator relative to T' shows that its tensor square lies between 9/16 and 25/16 times T' tensor T'; restriction gives the first bound. For p=p' tensor p' in P_v, (5) gives

    T'_psi(p',p')=T'(p',p')+(psi-psi_0)(p)=psi(p).

Therefore Q_psi(p,p)=psi(p)^2, proving membership in S_2. For a real symmetric positive form A, |A(z,z)|<=A(z,bar z). Hence |psi(p)|<=5/4. If p is real, a square root p' of the rank-one symmetric tensor p is real or i times a real vector: comparing p' tensor p' with its conjugate gives bar p'=+/-p'. Thus |T'_psi(p',p')|=T'_psi(p',bar p')>=3/4. This also explains why the lower bound is asserted on real flags only. □

The form q will be a carefully rounded version of lambda(Q_psi-psi^2). Its square term will remain exactly chi^2/k^2. Ordinary full-rank approximation to lambda T would give a majorant of size at least lambda R. The next lemma removes that dimension factor modulo the high components.

## 4. Classical low-rank approximation modulo the high components

**Lemma 3.** Let b>0 be rational and let B be a written symmetric E-form with 0<=B<=bT at every place. One computes functionals f_1,...,f_(n_s) on Sigma_E such that

    A=(1/n_s)sum_i f_i^2,
    ||A_v||_(P_v)<=n_s b,
    ||pr_*(B-A)||_v<=b/32.                                       (19)

No Gaussian or rank-two oracle is used. Each independent sign trial succeeds with probability at least one half. The output bit lengths are polynomial in the written (Sigma,T), b and the fixed parameters, independently of the bit length of B. The work in a trial is polynomial also in the input length of B.

**Proof: algorithm and rounding.** Diagonalize B over E as

    B=sum_(l<=R) h_l u_l^2,

where the h_l are totally positive and zero summands are permitted. Exact semidefinite elimination produces this decomposition: a nonzero pivot is positive at every embedding, and a zero diagonal of a positive semidefinite form has zero row. For independent uniform signs s_(il) in {+1,-1}, form at each place

    fhat_(i,v)=sum_l s_(il) sqrt(h_(l,v))u_(l,v).

The positive square roots are used only for approximations in this classical step; no field square root is asserted. For a complex T-unit vector z, Cauchy–Schwarz gives |fhat_(i,v)(z)|^2<=R B_v(z,bar z)<=Rb.

Let e_a be the written E-basis and tau_0>0 a rational lower bound for the least eigenvalue of every T_v in this basis. The encoding lemmas compute such a bound with polynomial bit length. In the fixed integral basis theta_j of E, round the family of real values fhat_(i,v)(e_a) to an element f_i(e_a) in 2^(-ell)O, with

    |f_(i,v)(e_a)-fhat_(i,v)(e_a)|<=2^(1-ell)N,
    2^(1-ell)N<=(epsilon/3)sqrt(b tau_0)/R.                        (20)

Choose the least ell>=0 satisfying the second inequality. The first follows by expressing the real embedding family in the theta basis and rounding the resulting real coefficients, with sufficient certified approximation precision. Each |theta_(j,v)|<=2. This is simultaneous rounding to one element of E, not independent choices of algebraic values at the places.

For a T-unit z the sum of the absolute basis coordinates is at most sqrt(R/tau_0). It follows that

    |(f_i-fhat_i)(z)|<=(epsilon/3)sqrt(b/R),
    |f_i(z)f_i(z')-fhat_i(z)fhat_i(z')|<=epsilon b                 (21)

for unit z,z'. The second bound follows by expanding the product: its error is at most (2epsilon/3)b+(epsilon^2/(9R))b<=epsilon b. The values fhat_i(e_a) are bounded by sqrt(RbT(e_a,e_a)), so (20) gives the claimed output-height bound independently of B's denominators or of its chosen diagonalization.

Let rho_0 be a power of two with n_s b/4<rho_0^2<=n_s b. Compute A and accept exactly when

    ||pr_*(B-A)||_v<=b/32 at every v,
    +/-iota_0(f_i)<=rho_0 T' for every i.                          (22)

These are inequalities between written E-forms. They are decided exactly by the arithmetic foundations. The algorithm does not compute the norming points in (3) or (4). The second test and (4) give ||A_v||_(P_v)<=rho_0^2<=n_s b.

**Moment bounds.** If Y=sum_l s_l c_l is real with variance d^2, expanding its even moments shows that they are at most the corresponding Gaussian moments: repeated even multiplicities of a Rademacher variable contribute one, whereas Gaussian even moments contribute at least one. Thus

    E|Y|^(2a)<=(2a-1)!!d^(2a)<=a!(2d^2)^a.

For complex Y=fhat_i(z), the variances of its real and imaginary parts add to B_v(z,bar z)<=b. Apply the triangle inequality in L^a to their squares. For Y'=fhat_i(z'), Cauchy–Schwarz then gives

    E|Y|^(2a)<=a!(2b)^a,
    E|YY'|^a<=a!(2b)^a,
    E exp(|Y|^2/(4b))<=2.                                        (23)

If X is the real or imaginary part of either YY' or -YY', the power series and (23) give, for 0<=mu<=1/(4b),

    E exp(mu X)<=exp(mu EX+8b^2mu^2).                             (24)

Indeed the absolute contribution of terms of order at least two is at most sum_(a>=2)(2bmu)^a<=8b^2mu^2. No independence between Y and Y' is needed; independence between distinct rows i will be used next.

**Probability of acceptance.** The mean of fhat_i(z)fhat_i(z') is B_v(z,z'). Markov's inequality applied to (23), and to products of (24) over i with mu=epsilon/(16b), shows that the following two events hold simultaneously, except with probability at most

    2Nn_Z n_s exp(-n_s/2^(2t+6))
       +4Nn_Z exp(-epsilon^2 n_s/32):                             (25)

    |fhat_i(z)|^2<=2^(-2t-4)n_s b                 (z in Z_v),
    |(1/n_s)sum_i fhat_i(z)fhat_i(z')-B_v(z,z')|
          <=sqrt(2)epsilon b                    ((z,z') in Z_v^(2)).

For the second event, bound each of the real and imaginary deviations by epsilon b and both signs; this accounts for the factor four. The guards (12) make each summand in (25) at most one quarter. Since epsilon<=2^(-t-2), (21) implies

    |f_i(z)|<=2^(-t-1)sqrt(n_s b)  on Z_v.

Equation (4) then gives +/-iota_0(f_i)<=sqrt(n_s b)T'/2<rho_0T'. For the paired tests (21) gives |(A-B)(z,z')|<=3epsilon b, and (3) gives ||pr_*(A-B)||<=3c_*epsilon b<=b/32. Both exact tests pass on this event. Each fresh sign trial therefore succeeds with probability at least one half, even when B was determined by an earlier history. Failed trials pass no data to the next trial. □

## 5. Completing prescribed low components by an integral high part

This step will be used with Psi a square, but it does not require that special form.

**Proposition 4.** Let lambda>0 be rational. Suppose F is O-valued and symmetric, and Psi,K_0 are written symmetric E-forms with

    F+Psi-K_0 in S_(e_*),   (lambda/2)T<=K_0<=2lambda T.

Put lambda_0=lambda/(16R). For every alpha with |alpha|>=e_* suppose a component majorant and a rational rho_alpha>=sqrt(Theta)epsilon_alpha sqrt(s_alpha) are given, with

    2sum_(|alpha|>=e_*)rho_alpha<=lambda_0.                         (26)

One constructs an O-valued F' in F+S_(e_*) and a metric G such that

    K=F'+Psi>=lambda_0T,  K-K_0 in S_(e_*),
    Tr(G_v^(-1)K_v)<=1,  ||G_v||_(P_v)<=Theta lambda.              (27)

**Proof: low-rank approximation.** Set K_1=K_0-3lambda_0T and b=3lambda. Then (lambda/4)T<=K_1<=2lambda T. Start W_0=0. For 0<=i<i_0, apply Lemma 3 to

    B_i=K_1+2W_i,
    A_i=(1/n_s)sum_l f_(il)^2,
    W_(i+1)=pr_*(B_i-A_i).                                       (28)

Inductively ||W_i||_v<=3lambda/32. Thus B_i lies between lambda T/16 and (35/16)lambda T, in particular between zero and bT. Every call is legitimate. The W_i lie in the image of pr_*, and the recurrence has the exact closed form

    W_i=(2^i-1)pr_*K_1
            -sum_(i'<i)2^(i-1-i')pr_*A_(i').                     (29)

Let

    K_*=sum_(i<i_0)2^(-i-1)A_i,
    W_*=pr_*(K_1-K_*).

Equation (29) gives W_*=2^(-i_0)(pr_*K_1+W_(i_0)). Since ||pr_*K_1||<=2c_*lambda, (11) yields ||W_*||<=lambda_0. By definition,

    K_*+W_*-K_1 in S_(e_*).                                      (30)

**Integral high-component correction.** Define

    F_*=K_*+W_*+3lambda_0T-Psi-F.

It belongs to S_(e_*), by (30) and the hypothesis. The high-size labels form a final interval. Apply (8) to this entire interval, using sqrt(Theta)>=Theta_0. Because there are no later components, it produces an O-valued F'' in S_(e_*) with

    ||F''-F_*||_v<=lambda_0.

If the interval is empty, S_(e_*)=0 and F_*=F''=0. In either case put F'=F+F'' and write

    K=F'+Psi=K_*+K_2,
    K_2=W_*+3lambda_0T+(F''-F_*).

Then lambda_0T<=K_2<=5lambda_0T. Since K_* is a sum of squares, this proves positivity and the asserted lower bound. The congruence K-K_0 in S_(e_*) follows directly from F'=F+F''.

**A majorant with a small flag bound.** Put

    G=2i_0 n_s K_*+2R K_2.                                      (31)

The rank of K_* is at most i_0 n_s. If A>=0 has rank d and H>=cA is positive definite, the nonzero eigenvalues of H^(-1/2)AH^(-1/2) are at most 1/c, so Tr(H^(-1)A)<=d/c. Apply this separately to K_* and K_2 in (31). Each contributes at most one half, proving the trace bound. Also ||K_*||_P<=n_s b because the positive weights 2^(-i-1) have sum below one. Hence

    ||G||_P<=2i_0 n_s^2 b+10Rlambda_0
            <=(6i_0 n_s^2+1)lambda<=Theta lambda.                 (32)

All matrices in (31) are written E-matrices; the positivity assertion does not identify the irrational proof-space norming points as arithmetic data. □

## 6. Construction of chi and q

We now prove the first assertions of Theorem 1. Because s=Theta^22E_Omega and I=k sqrt(lambda), (12)-(13) give

    I/(4sqrt(s))>=Theta^(3/2)/4>=2^t Theta_0.

Apply (7) on Sigma with center Ipsi_0, the map iota_0, comparison metric T', and radius I/4. Its hypothesis is (4). The output chi in Sigma^vee satisfies

    +/-iota_0(chi-Ipsi_0)<=IT'/4.

Set psi=chi/I. Lemma 2 applies and proves the bounds (15).

For every alpha in P_j choose a rational power of two rho_alpha between sqrt(Theta)epsilon_alpha sqrt(s_alpha) and four times that number. Such choices require only comparisons of rational squares. From (9), the definition of w_alpha and lambda>=Theta E_Omega, we get

    2sum_(|alpha|<e_*)rho_alpha
          <=8sqrt(Theta)E_Omega<=lambda/16,
    2sum_(|alpha|>=e_*)rho_alpha
          <=8sqrt(Theta)(3j)^(-t)E_Omega
          <=lambda/[16(3j)^t]<=lambda/(16R)=lambda_0.              (33)

The first two final inequalities use sqrt(Theta)>=128. In particular rho_alpha<=lambda/32 for low labels; every high rho_alpha is at most lambda_0. Also rho_alpha>=Theta_0 epsilon_alpha sqrt(s_alpha), so all filtered roundings are admitted.

The form lambda(Q_psi-psi^2) lies in S_2. The nonempty labels of size below e_* form an interval, beginning with the first nonempty even label (2). Apply (8) to this interval. It returns an O-valued F in S_2 and a symmetric error X with

    ||X||_v<=lambda/16,
    F-lambda(Q_psi-psi^2)-X in S_(e_*).                            (34)

Set

    Psi=lambda psi^2=chi^2/k^2,
    K_0=lambda Q_psi+X.

Then F+Psi-K_0 is in S_(e_*), while (18) and (34) give

    (lambda/2)T<=K_0<=(13lambda/8)T<=2lambda T.

The high-label data satisfy Proposition 4 by (33). Apply that proposition and set q=F'. We have q in F+S_(e_*) subset S_2, so q is O-valued, symmetric and vanishes on every flag power. Equations (27) give precisely K=q+chi^2/k^2 and (14).

The form q alone is not asserted positive. In fact its prescribed vanishing on flags is the reason to keep the exact square term. The metric K is not asserted O-valued; its rational denominator k^2 is retained. The later integral form q+chi^2 is positive because k>=1 and K is positive, but that later use is not needed in this construction.

## 7. Why every positive-degree line is a flag line

Let c y_0 be a saturated rank-one submodule of Sigma with positive degree for K. For the absolute ideal norm Nm(c), our normalized-trace degree convention is

    deg_K(c y_0)=-(1/N)ln Nm(c)
                  -(1/(2N))sum_v ln K_v(y_0,y_0).

Thus positive degree is equivalent to

    Nm(c)^2 product_v K_v(y_0,y_0)<1.                             (35)

Suppose a nonempty component of y_0 tensor y_0 is nonzero, and choose the last such label alpha in the ordered tensor filtration. Odd components vanish by symmetry, so alpha belongs to P_j. Put z=R_alpha(y_0 tensor y_0). The actual lattice filtration, including its coefficient ideals, gives

    c^2 z subset Sigma_alpha.                                    (36)

Indeed c^2(y_0 tensor y_0) belongs to the actual tensor-square lattice and has no components after alpha; applying its actual associated-quotient map is exactly (36). It is here that replacing the filtration by an arbitrary rational direct sum would be insufficient.

Since phi_alpha is integral and positive, a=phi_alpha(z,z) is a nonzero totally positive element of c^(-4). We will bound a at every place by K(y_0,y_0)^2, contradicting the product formula.

Fix v and let u=phi_(alpha,v)(.,z). The component estimate, Cauchy–Schwarz for phi_alpha, and phi_alpha<=G_alpha give

    phi_alpha(z,z)=iota_alpha(u)(y_0,y_0)
       <=epsilon_alpha ||u||_(P_alpha) T(y_0,y_0)
       <=epsilon_alpha sqrt(s_alpha)
                       sqrt(phi_alpha(z,z)) T(y_0,y_0).

Divide by its positive square root. Since rho_alpha>=epsilon_alpha sqrt(s_alpha),

    sqrt(a_v)<=rho_alpha T_v(y_0,y_0).                            (37)

If |alpha|>=e_*, (33) and K>=lambda_0T make the right side at most K_v(y_0,y_0). If |alpha|<e_*, the maximality of alpha implies that every component of size at least e_* vanishes on y_0 tensor y_0. Hence every form in S_(e_*) vanishes at (y_0,y_0). As K-K_0 is in that space,

    K_v(y_0,y_0)=K_(0,v)(y_0,y_0)
                 >=(lambda/2)T_v(y_0,y_0)
                 >=rho_alpha T_v(y_0,y_0).

Thus a_v<=K_v(y_0,y_0)^2 everywhere. A nonzero element a of c^(-4) has |Nm_(E/Q)(a)|>=Nm(c)^(-4), since the integral ideal (a)c^4 has norm at least one. But (35) gives

    |Nm(a)|<=product_v K_v(y_0,y_0)^2<Nm(c)^(-4),

a contradiction. Therefore (16) holds. The flag-power recognition theorem now applies to the supplied line y_0, but the present theorem does not assert that a positive-degree line exists or acquire one. □

## 8. Success probabilities, actual heights and cost

The chi rounding uses one accepted Gaussian rounding. The low and high intervals partition P_j, so together they use |P_j| accepted roundings. Each has conditional success probability at least one half for the previously constructed Gaussian sampler, whose law is within the specified total-variation error at the admitted width. Thus the expected number of Gaussian calls is at most 2(1+|P_j|). Every returned functional and correction passes an exact membership and form-inequality test. This remains a correctness statement for any answers presented to those tests; the termination and expected-cost assertion use the proved sampler.

The i_0 invocations of Lemma 3 have conditional expected trial counts at most two. They use only fresh classical random signs, polynomial-precision approximations and exact tests. Conditional bounds suffice for their adaptive use in (28). No tiny branch probability or Gaussian normalizer is omitted.

We spell out the height argument for (28), because recursive polynomial estimates would be inadequate. Lemma 3 places every f_(il)(e_a) in a fixed grid 2^(-ell)O whose ell is determined by T,b and epsilon, and bounds its absolute values at every embedding independently of B_i. Consequently every A_i has polynomial bit length in those fixed data. Equation (29) expresses every W_i as a linear combination of the originally written pr_*K_1 and the bounded A_(i'), with integer coefficients having at most i_0 bits. The map pr_* is fixed throughout. It follows simultaneously that all W_i, B_i, K_*, W_* and F_* have polynomial bit length in the data at the start of this loop. There is no repeated exponentiation of a height bound.

The chi rounding has the height theorem of the preceding rounding chapter. The low-label and high-label filtered roundings each have its simultaneous triangular-family height theorem. There are only these finitely many successive calls and the one loop just controlled. Applying their bounds therefore gives one absolute polynomial exponent for the total output height in the complete written input and the numerical representation-size parameters. Rejected Gaussian outputs have the finite sampler's output-size bound at that instance; failed sign trials have the same bounded grid output and discard it. Arithmetic on the diagonalization of B_i is charged to its now uniformly bounded input height.

For a concrete cost summary, let beta be the original encoding length including the supplied majorants and scalar bounds. Let L_size=(1+2D)^(C_0 delta^2) be a bound large enough for the acquired compact representation spaces, maps and all component dimensions, and let

    D_G=max(NR, max_alpha N rank_O Sigma_alpha).

The tensor chapters acquire the actual spaces and maps in (L_size beta)^C time and output size, with absolute exponents. Exact diagonalization, field arithmetic, simultaneous embedding approximation, membership, and positive-semidefinite tests take polynomial time in their written sizes. With the proved ordinary quantum sampler, the present construction has expected cost bounded by

    (i_0 n_s + 1+|P_j|) (L_size beta)^C
       +(1+|P_j|) 2^{O(log^2(2D_G))}(L_size beta)^C.               (38)

Enlarging C absorbs the polynomially many matrix operations per sign trial. The exponent of beta is absolute and independent of delta,D or the number of components. The numerical parameters n_s and i_0 are charged; merely their binary lengths are not substituted for the number of trials or summands. With fixed native rank delta and D at most quasi-polynomial in N, all these factors are quasi-polynomial in N, with a fixed polynomial dependence on beta. For growing delta, (38) is the relevant expression and no fixed-rank simplification is asserted.

A deterministic time cutoff at a fixed multiple of the proved expectation gives recognized failure with the corresponding Markov bound; it never changes the correctness of a completed output. The stronger useful statement here is the expected Las Vegas construction itself.

## 9. What this does and does not use from the subsequent improvement step

The construction has now produced q, chi and G, including positivity, the flag bound and the flag-line consequence for all positive-degree rank-one submodules. It is the full operative construction of primary Proposition 22.6, including Lemmas 22.17–22.18 and Proposition 22.19, rather than a conditional verifier for small forms.

No call to a rank-two oracle occurs. Primary Lemma 22.9, which bounds the probability that a sampled rank-two lattice has a large-degree line, is not a premise of any proof here. Nor have we used the later trial that either pulls back a rank-two integral form or intersects the kernels of equations supplied by rank-two lines. Those operations are needed to turn this construction into an improvement algorithm; this chapter does not claim their outcomes or their progress probability.

The later sampling preparation sets Phi'=2^7 N G. Then the local trace bound in (14) gives sum_v Tr(Phi'_v^(-1)K_v)<=2^(-7). Its distinguished squared scalar width is 2^8 N. These are powers of two, namely 128N and 256N, not 27N or 28N. They are recorded only to fix the normalization of the subsequent interface; neither metric is needed to construct the outputs of this chapter. Likewise the separate rounding sampler used in (7) has scale 2^6 N G=64NG and the already proved normalized-trace factor N.

The form q vanishes identically on the whole flag variety. That algebraic identity does not select an original shortest word. Positive-degree flag-line recognition is useful only when the later algorithm actually acquires such a line. The supplied component majorants, their weighted bound (9), the subsequent improvement iteration and the final original-word recovery remain logically distinct obligations.

## 10. Sources and author audit

The primary source is Sections 22.2–22.3 and 22.6 of [Quasi-polynomial quantum algorithms for lattices](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), pinned at formal-math commit 487d55985d80f85f6b749248c513ec43eae38336. The full operative passage is the local extracted text at lines 8209–8454; the parameter and input definitions are at 7813–7910. This chapter also uses the already proved primary Proposition 21.13 interfaces and the whole-family height argument of Appendix D, Lemma D.3 and its loop application.

The immediate manuscript predecessors are [Quantitative flag-tensor norms and finite orbit bounds](QUANTITATIVE_FLAG_TENSOR_NORMS.md) and [Gaussian rounding and the construction of integral forms](GAUSSIAN_ROUNDING_AND_INTEGRAL_FORMS.md). The published [canonical-filtration foundations and sampling chapter](https://github.com/sashakolpakov/hooiwagen/blob/05ec3a79475ecc9af5f45c294a538b2261968019/manuscript/advent-2026-working/CANONICAL_FILTRATION_FOUNDATIONS_AND_SAMPLING.md) states the ordinary quantum sampling interface used by the latter.

This unit was developed by static source reads and analytical derivations only. No mathematical program, numerical experiment, test, build or shared-repository edit was used. A separate full author receipt records source scope, constants, the constructive algorithm, expected costs, height resets and the remaining oracle and original-word obligations.
