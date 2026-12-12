# Shape error potentials and the two-stage contraction

**Alexander Kolpakov — Advent 2026**

**WORKING MANUSCRIPT CHAPTER — 10 December 2026.** This chapter proves the numerical and combinatorial part of primary Section 16. It gives the finite degree budget, the weighted rectangular estimates, the descending square-root argument, and their quantitative contraction. These are scalar inequalities that the following Approx assembly chapter will apply to logarithms of bounds of actual computed integral forms. No canonical-filtration oracle, unknown canonical polygon, or infimum of forms is used as an algorithmic input here.

The constructive point is the following. Suppose an acquired family has error at most A times a simple shape potential. The first stage improves long rectangular shapes. The second stage transfers that gain to every shape, including short ones, and replaces A by (1-1/(4tau))A. Every list used in this argument has an explicit numerical size. At fixed native rank and fixed target error, its degree and list sizes are polynomial in the field degree.

## 1. Shapes, the potential, and dominance

Fix a native rank delta>=2. Put

    t_g=g(delta-g), 0<=g<=delta,
    tau=floor(delta^2/4)=max_g t_g,
    delta_0=floor(delta/2).

A shape is a partition nu=(nu_1,...,nu_delta), padded with zeros. Write

    omega_g=(1,...,1,0,...,0), with g ones,
    nu=sum_(g=1)^delta a_g omega_g,  a_g=nu_g-nu_(g+1)>=0.

It has a_g columns of length g and l=nu_1=sum_g a_g columns in total. Its determinant-free part is

    nu^circ=nu-a_delta omega_delta.

Thus nu^circ has nu_1-nu_delta columns and no column of length delta. The word determinant-free describes a shape only; it makes no assertion about the arithmetic determinant of a lattice.

For any function u on {0,...,delta} with u(0)=0, extend u linearly to R^delta by

    u(x)=sum_(g=1)^delta (x_g-x_(g+1))u(g), x_(delta+1)=0.

The shape potential is

    f(nu)=sum_g a_g t_g.                                         (1)

It ignores determinant columns: f(nu)=f(nu^circ). For a shape with l columns and a_delta=0,

    (delta-1)l <= f(nu) <= tau l.                                (2)

Define x<=x' in dominance order when all initial coordinate sums for x are at most the corresponding sums for x', with equality for the full sum. This convention is important: a more dominant shape is on the right.

**Lemma 1 (concave functions and potential loss).** If u is concave on the integer interval and x<=x', then u(x)<=u(x'). If nu has l columns and no determinant columns, and lambda<=2nu, then

    f(lambda)<=2f(nu).                                          (3)

If, in addition, lambda^circ has at most l columns, then

    f(lambda)<=2(1-1/(2tau))f(nu).                              (4)

**Proof.** Let d_g=sum_(a<=g)(x'_a-x_a), so d_g>=0 and d_delta=0. Two summations by parts give

    u(x')-u(x)
       =sum_(g<delta)[2u(g)-u(g-1)-u(g+1)]d_g.

Every bracket is nonnegative. For u(g)=t_g each bracket is exactly 2. Applied to x=lambda and x'=2nu, this gives

    2f(nu)-f(lambda)=2sum_(g<delta)d_g.

Here d_1=2l-lambda_1 and d_(delta-1)=lambda_delta, because nu_delta=0 and the full sums agree. Thus the number of columns of lambda^circ is

    lambda_1-lambda_delta=2l-d_1-d_(delta-1).

If this is at most l, then 2sum d_g>=d_1+d_(delta-1)>=l. This remains true for delta=2, where the two displayed endpoint terms are the same d_1 and must both be counted. Finally l>=f(nu)/tau by (2). This proves (4), and omitting the extra assumption proves (3). □

The exact quadratic potential t_g is useful because moving two columns away from a common length has an exact, not asymptotic, loss.

## 2. The rectangular replacement shapes

Fix 0<g<delta and m>=1. A label alpha is a partition with at most min(g,delta-g) parts and alpha_1<=m. Set a=alpha_1. If alpha is nonempty, let c_1>=...>=c_a>=1 be its column lengths. Define omega_0=0 and

    lambda_-(alpha)=sum_(k=1)^a omega_(g-c_k),
    lambda_+(alpha)=sum_(k=1)^a omega_(g+c_k),
    nu(alpha)=2(m-a)omega_g+lambda_-(alpha)+lambda_+(alpha).        (5)

Equivalently, after padding alpha with zeros,

    nu(alpha)=(2m-alpha_g,...,2m-alpha_1,
                                      alpha_1,...,alpha_(delta-g)).

The first block has g entries. Formula (5) replaces, for each column of alpha, two columns of length g by columns of lengths g-c_k and g+c_k. It follows directly that

    nu(alpha)<=2m omega_g,
    f(nu(alpha))=2m t_g-2sum_k c_k^2.                            (6)

For every concave p with p(0)=0, midpoint concavity on the integer interval gives

    p(lambda_-+lambda_+)<=2a p(g).                             (7)

Both lambda_- and lambda_+ have at most a columns, and lambda_- has no determinant column. The shape lambda_- may be zero; this case will be included explicitly below.

For even m=2j>=4, let P_j consist of the nonempty labels in this box whose size e=|alpha|=sum_k c_k is even. Then

    a<=e<=delta_0 a.                                           (8)

Despite the name P_j, its width bound is alpha_1<=m=2j. This matters when forming the actual component lattice: nu(alpha) may have up to 2m columns. The first-stage bound nevertheless uses only old shapes lambda_-,lambda_+ with at most m columns and the earlier rectangular value at m-a.

## 3. Error budgets and a finite choice of constants

Let N be dyadic and let 0<eta<=1 be rational. All logarithms in this chapter are natural logarithms. Put

    Theta_0(N)=17N sqrt(log(2N^2)),
    theta_0=log Theta_0(N),
    c_phi=2theta_0+12,
    z(l)=C_z delta^2 log(1+l),
    c(l)=4theta_0+C_c delta^2(1+log l), l>=1.                   (9)

The constant C_z is supplied by the already proved square-root step. The constants chosen below depend on C_z and on the fixed improvement constants, but not on N,delta,eta or the original metric height.

First choose an integer

    C_c>=8(C_z+2).

Then, for every l>=1,

    (1/2)c(2l)+(1/2)c_phi+theta_0+z(l)<=c(l),
    log 4+(1/2)delta^2 log(1+l)<=c(l).                         (10)

To check the first inequality, write u=1+log l>=1. After cancelling 4theta_0, the desired inequality is

    (C_c/2)delta^2(u-log 2)>=6+C_z delta^2 log(1+l).

Use u-log 2>=u/4, log(1+l)<=u, and delta^2>=4. The stated C_c suffices. The second inequality follows from log 4<2<=delta^2/2 and log(1+l)<=u. This proof records the constants needed to absorb one square-root error and one determinant-column error.

Put L_c=log(2delta N/eta). Choose a fixed integer C_m large enough that

    C_m>=8[8+C_c(4+log(4C_m))],                               (11)

and let m_c be a power of two in

    [C_m delta^2 L_c/eta, 4C_m delta^2 L_c/eta].

Such an integer C_m is obtained by doubling and testing (11); the left side grows linearly while the right side grows logarithmically. The tests can use certified rational upper bounds for the displayed logarithm. There is no search depending on the lattice input.

For completeness, theta_0<=8log(2N). Also

    log m_c<=log(4C_m)+3L_c.

Since delta>=2 and L_c>1, these inequalities imply

    c(m_c)<=delta^2 L_c[8+C_c(4+log(4C_m))]
             <=eta m_c/8,
    m_c>=delta^2.                                             (12)

The exponent m_c is the later polygon-certificate exponent. It is polynomial in the numerical quantities delta,N,1/eta and logarithmic in N when delta and eta are fixed.

Now put

    L=log(2N)+delta^2+log(1/eta),
    M a power of two in [exp(C_M L),4exp(C_M L)],
    D=16tau M,              A_*=eta/(4tau).                    (13)

The improvement loss satisfies a proved bound of the form

    0<=c_Q<=Q_0[L+log log D]                                  (14)

for a fixed constant Q_0. This includes the primary bound O(log(2N)+delta^2+log log D). We choose C_M after Q_0 and C_m. The dependence of c_Q on D is only through log log D; it creates no circular constant selection.

**Lemma 2 (finite numerical guards).** For any fixed requested multiplier C_*, one can choose a single integer C_M so that, for all inputs,

    log M>=C_*[L+c_Q],       M>=m_c,
    M>=2^(delta^2),          log D<=2log M,
    c(D)+c_phi+c_Q<=(log M)^2,
    eta M^(1/4)>=delta^3(log M)^4.                            (15)

One can at the same time require

    log M>=16(75+2C_c)L,
    log M>=16(c_Q+4),        log M>=1024.                      (16)

**Proof with a finite selection rule.** Let u=log M. Since L>=4, for C_M>=2 we have

    C_M L<=u<=(C_M+1/2)L,
    log(16tau)<=log(4L)<=L,
    log D<=(C_M+2)L<=2u.

Thus (14) gives c_Q<=Q(C_M)L, where

    Q(C)=Q_0[2+(1/4)log(C+2)].

The estimate theta_0<=8L and delta^2<=L give

    c(D)+c_phi+c_Q
       <=[13+C_c(C_M+9/4)+(1/4)Q(C_M)]L^2.                   (17)

Also log m_c<=[3+(1/4)log(4C_m)]L, because L_c<=L. Choose C_M by doubling until all of the following fixed scalar inequalities hold:

    C_M>=256,
    C_M>=3+(1/4)log(4C_m),
    C_M>=C_*[1+Q(C_M)],
    C_M>=16(75+2C_c),
    C_M>=16[1+Q(C_M)],
    C_M^2>=13+C_c(C_M+9/4)+(1/4)Q(C_M).                      (18)

Every condition eventually holds, since Q(C)=O(log C). These choices imply all the assertions except the last inequality in (15). For it, use

    log(delta^3/eta)<=2L<=u/8,
    u^4<=exp(u/8) for u>=1024.

The latter follows at u=1024 from log 2<1 and persists because the derivative of u/8-4log u is positive for u>32. Multiplication gives delta^3 u^4/eta<=exp(u/4)=M^(1/4). Finally M>=2^(delta^2) follows from u>=L>=delta^2>delta^2 log 2. This proves the lemma. □

In particular,

    log D=O(log(2N)+delta^2+log(1/eta)).                      (19)

The bound M>=2^(delta^2) is the exponentiated condition needed by the quantitative tensor-weight theorem. It must not be read as M>=2delta^2.

## 4. Actual weight bounds and the master sum

For every 0<g<delta and even M<m=2j<=D, use positive weights w_alpha, alpha in P_j, satisfying

    sum_(|alpha|=e) w_alpha
       <=exp(delta^2 e)m^(-e/8),       2<=e<=m^(1/4),
    sum_(|alpha|=e) w_alpha<=m^(2delta^2),  e>=2.              (20)

These are the actual effective weights from the quantitative flag-tensor chapter. That chapter constructs their finite label set and rational arithmetic within the compact tensor budget, and proves (20) when m>=2^(delta^2). The present chapter uses those established bounds; it does not infer small weights from a formal representation decomposition alone.

**Lemma 3 (master weighted sum).** If A>=A_* and M<m=2j<=D, then

    sum_(alpha in P_j) w_alpha
        exp[2c(alpha_1)+(1/2)c_phi-(A/4)alpha_1]
          <=exp(-c_Q-2),                                     (21)
    (A/2)m>c(D)+c_Q+2.                                       (22)

**Proof.** Put u=log M, e=|alpha| and a=alpha_1. Split the sum at e=m^(1/4).

For 2<=e<=m^(1/4), (8), (9), theta_0<=8L and 1+log e<=e give

    2c(a)+(1/2)c_phi<= (74+2C_c)Le.

Discarding the nonpositive term -Aa/4, the total of all labels of size e is at most

    exp[(75+2C_c)Le]m^(-e/8)<=m^(-e/16),                     (23)

by (16). Only even e occur. Their geometric series is at most 2m^(-1/8), and (16) makes this at most (1/2)exp(-c_Q-2).

For e>m^(1/4), use (8), A>=eta/(4tau), and 8tau delta_0<=delta^3. The negative exponent has the uniform bound

    Aa/4>=eta m^(1/4)/(16tau delta_0)>=(1/2)u^4.              (24)

There are at most delta_0 m<=m^2 possible values of e. The second bound in (20), c(m)<=c(D), and (15) give for this entire tail

    exp[(2+2delta^2)log m+2c(m)+(1/2)c_phi-(1/2)u^4]
       <=exp[7u^2-(1/2)u^4]
       <=(1/2)exp(-c_Q-2).                                  (25)

Here log m<=2u, delta^2<=u, c_Q<=u^2, and u>=1024 justify the last two elementary bounds. This proves (21).

Finally

    Am/2>=eta M/(8tau)>=(log M)^4,

because eta M^(1/4)>=delta^3 u^4 and delta^3/(8tau)>=1. Since c(D)+c_Q<=u^2 and u>=1024, (22) follows. □

The small labels are controlled by their weights; the large labels are controlled by the loss of potential. Neither part requires inspecting an exponentially long numerical interval of original grades.

## 5. Shape bounds and determinant columns

Let p be any concave function on {0,...,delta} with p(0)=0. Extend p to shapes by the convention of Section 1. For a real function H on shapes, H(0)=0, say that it satisfies the shape bound at A if

    H(nu)<=2p(nu)+A f(nu)+c(nu_1)                             (26)

for every nonzero nu with a_delta=0 and at most D columns.

We will use two functions H,H', each satisfying the determinant-column extension rule

    H(lambda)<=H(lambda^circ)+2k p(delta)+c_phi,
    lambda=lambda^circ+k omega_delta, k>=1, lambda_1<=D,     (27)

and the same rule for H'. For actual families this is realized by multiplying the acquired determinant-power form, with cost already priced by the rank-one chapter. If H obeys (26), then

    H(lambda)<=2p(lambda)+A f(lambda)+c(lambda_1)+c_phi        (28)

for every nonzero lambda with at most D columns. This also covers lambda^circ=0: then H(0)=0 and the extra c(lambda_1) is only a harmless upper bound.

For A>=A_* set

    A'=(1-1/(2tau))A,
    B_g(i)=2i p(g)+A't_g i+(A/2)M+c(M), i>=0.               (29)

Since t_g<=tau, we have

    2i p(g)+A t_g i+c(i)<=B_g(i), 1<=i<=M,
    2p(g)+A t_g<=B_g(i+1)-B_g(i)+A/2.                       (30)

The first follows by moving at most (A/2)i to the fixed reserve (A/2)M and using c(i)<=c(M). The second is exactly t_g(A-A')<=A/2. No sign restriction on p(g) is used.

The desired first-stage values gamma_g(i), with gamma_g(0)=0, satisfy

    gamma_g(i)<=B_g(i) if i<=M or i is even,
    gamma_g(i)<=B_g(i)+A/2+c(1) for every 1<=i<=D.            (31)

The extra allowance is needed for odd i>M, which will be made by appending one column to the preceding even rectangle.

## 6. The constructive first-stage inequality

**Lemma 4 (rectangular step).** Suppose H satisfies (26)-(27), A>=A_*, and M<m=2j<=D. Suppose gamma_g(0)=0 and the second bound in (31) holds for 1<=i<m. Then

    sum_(alpha in P_j) w_alpha
       exp[gamma_g(m-alpha_1)+(1/2)H(lambda_-(alpha))
                                  +(1/2)H(lambda_+(alpha))]
        <=exp[B_g(m)-c_Q-2].                                 (32)

Moreover the threshold on the right has the strict surplus

    B_g(m)-c_Q-2
       >2m p(g)+A(t_g-1)m+c(m).                              (33)

**Proof.** Write t=t_g and a=alpha_1. Equations (7), (26) and (28) give

    (1/2)H(lambda_-)+(1/2)H(lambda_+)
       <=2a p(g)+Aat-A sum_k c_k^2+c(a)+(1/2)c_phi.           (34)

If lambda_-=0, its zero value is bounded by the same c(a) allowance. Only lambda_+ can have determinant columns, so there is only one half of c_phi in (34).

Insert the induction bound for gamma_g(m-a), valid also at m-a=0 since B_g(0)+A/2+c(1)>0. The linear terms in p(g) cancel, and t(A-A')<=A/2 and c(1)<=c(a) give

    gamma_g(m-a)+(1/2)H(lambda_-)+(1/2)H(lambda_+)
       <=B_g(m)+A[(a+1)/2-sum_k c_k^2]
                                      +2c(a)+(1/2)c_phi.      (35)

If a>=2, then sum c_k^2>=a and (a+1)/2-a<=-a/4. If a=1, its single column has even length e>=2, so sum c_k^2>=4 and the same conclusion holds. Nonempty even size is essential in this last case. Apply (21) to obtain (32).

For (33), tA'm>=A(t-1/2)m. Subtracting the right side of (33) from its left gives at least Am/2-c(m)-c_Q-2, which is positive by (22). The positive reserve AM/2+c(M) was not needed for this final lower bound. □

Here is the exact finite scalar schedule supplied to the next chapter. Copy the old rectangular values for i<=M. For m=M+2,M+4,...,D, first set the odd value at m-1 by the sum of the value at m-2 and H(omega_g). Form the component bounds in (32), and ask the already proved improvement procedure with threshold

    y=B_g(m)-c_Q-2.                                          (36)

The actual algorithm rounds exp(y) upward to a power of two within a factor four. Its logarithm is between y and y+log 4. Since log 4<2, a returned form of bound at most exp(y+log 4+c_Q) obeys the even bound gamma_g(m)<=B_g(m). The odd bound follows from (30) and H(omega_g)<=2p(g)+At_g+c(1). If improvement instead returns a saturated submodule, (33) is the surplus the assembly uses to certify a new canonical term. This chapter supplies the inequality; it does not replace the exact geometric canonical-term criterion by a height comparison.

The initial form given to improvement may use the product at m-2 and the old rectangle of width two. Its logarithmic bound obeys

    Omega_in<=B_g(m-2)+4p(g)+2At_g+c(2)
                <=B_g(m)+A+c(2).

Thus its excess over the actual rounded threshold is at most

    Omega_in-Omega_sum<=A+c(2)+c_Q+2.                         (37)

This prices the number of improvement iterations by the already proved improvement theorem; no bound on an unobserved form is substituted for a supplied one.

## 7. Transferring the gain to every shape

Put

    A_bar=(1-1/(4tau))A.                                    (38)

**Lemma 5 (second-stage contraction).** Assume H obeys (26)-(27), the values gamma_g(i) obey (31), and H' obeys (27). Suppose that for every determinant-free nonzero shape nu with l<=D columns:

* if l>D/2, then H'(nu)<=3+sum_(a_g>0) gamma_g(a_g);
* if l<=D/2, then for some lambda<=2nu,

      H'(nu)<=(1/2)H_l(lambda)+theta_0+z(l),

  where H_l(lambda)=H'(lambda) if lambda^circ has more than l columns, and H_l(lambda)=H(lambda) otherwise.

Then H' obeys (26) with A_bar in place of A.

**Proof, long shapes.** The first assumption and (31) imply

    H'(nu)-2p(nu)
      <=A'f(nu)+delta[AM/2+A/2+2c(M)+3]
      <=A'f(nu)+delta AM.                                   (39)

Indeed M>=4 gives A/2<=AM/4. Put u=log M. Also AM/4>=eta M/(16tau)>=u^4/2>=2c(M)+3, by the guards proved above. Every column contributes at least delta-1>=delta/2 to f, so l>D/2 implies

    f(nu)>=delta D/4=4tau delta M.

Hence delta AM<=Af(nu)/(4tau), and (39) is at most A_bar f(nu). This is slightly stronger than the desired bound, since no c(l) term is needed.

**Proof, short shapes.** Proceed by descending l=D/2,...,1. A shape lambda<=2nu has at most 2l<=D columns and p(lambda)<=2p(nu). If lambda^circ has more than l columns, its H' bound is already available. Extending by (27) gives

    H'(lambda)-2p(lambda)
       <=A_bar f(lambda)+c(2l)+c_phi
       <=2A_bar f(nu)+c(2l)+c_phi.                           (40)

Otherwise use the old H bound and the strict potential improvement (4):

    H(lambda)-2p(lambda)
       <=A f(lambda)+c(2l)+c_phi
       <=2A'f(nu)+c(2l)+c_phi
       <=2A_bar f(nu)+c(2l)+c_phi.                           (41)

Substitute either inequality into the square-root hypothesis and then use (10). The result is

    H'(nu)-2p(nu)<=A_bar f(nu)+c(l).

This closes the descending induction. □

The traversal order is part of the constructive statement. A newly used determinant-free shape has strictly more columns than the current shape, so its new form has already been computed. Shapes that do not have this property use the old family. There is no simultaneous fixed-point equation or implicit recursive call at the same width.

## 8. The abstract bootstrap and its precise algorithmic meaning

The scalar theorem can now be stated independently of lattices. Let H be finite-valued on all shapes, H(0)=0, and assume:

    H(nu+nu')<=H(nu)+H(nu'),                                 (42)
    H(k omega_delta)<=2k p(delta)+c_phi, k>=1,                (43)
    H(nu)<=(1/2)max_(lambda<=2nu) H(lambda)+theta_0+z(l),
                                 1<=l=nu_1<=D/2,            (44)

and, for every 0<g<delta and even M<m=2j<=D,

    H(m omega_g)
      <=max{2m p(g),
             log sum_(alpha in P_j) w_alpha exp[H(nu(alpha))/2]}
                                                     +c_Q+2. (45)

**Theorem 6 (bootstrap on shapes).** These four inequalities imply the shape bound (26) at A=A_*.

**Proof.** There are finitely many determinant-free nonzero shapes with at most D columns, and each has positive f by (2). Hence a least A>=A_* satisfying (26) exists. Equations (42)-(43) give (27).

Set gamma_g(i)=H(i omega_g). For i<=M the first bound in (31) follows from (30). Proceed in increasing even m>M. By (42),

    H(nu(alpha))/2
       <=gamma_g(m-a)+H(lambda_-)/2+H(lambda_+)/2.

Lemma 4 bounds the sum in (45), and (33) gives 2mp(g)<B_g(m)-c_Q-2 because t_g>=1. Thus (45) proves gamma_g(m)<=B_g(m). Each intervening odd value follows from (42) and (30). All of (31) follows.

Apply Lemma 5 with H'=H, using (42) for its long-shape hypothesis and (44) for its short-shape hypothesis. The bound improves from A to A_bar. If A>A_*, then max(A_*,A_bar)<A also satisfies (26), contradicting minimality. Thus A=A_*. □

This last minimality argument is an existence proof, not a request to compute an infimum of tensor-form bounds. The actual algorithm will maintain written forms with a known scalar A, use the finite schedule of Sections 6-7, and replace A by max(A_*,A_bar). It uses the polygon p_W of its acquired chain, not the unknown p_U.

Starting at any known A_0>=1, the number of successful contractions needed is at most

    1+4tau log(A_0/A_*),                                     (46)

since -log(1-1/(4tau))>=1/(4tau). When A_0<=beta^C, this is O(delta^2 log(2beta/eta)). The next assembly chapter must separately charge interruptions that acquire a new canonical term; there can be at most delta-1 distinct proper terms in a chain. If p increases pointwise after such an insertion, (26) remains valid because every column coefficient a_g is nonnegative.

## 9. Finite lists, degree, and original-bit costs

All shape lists here are literal finite lists. A determinant-free shape with at most D columns is specified by nonnegative a_1,...,a_(delta-1) of sum at most D. There are

    binom(D+delta-1,delta-1)<=(D+1)^(delta-1)                 (47)

such tuples. Labels alpha at width m have at most delta_0 parts, each at most m, so at most (m+1)^(delta_0) candidates need be considered. They are filtered by partition order, nonemptiness and even size. Even first-stage widths number at most D. The labels and all shapes in (5) are obtained by integer additions and comparisons on O(delta log(2D))-bit descriptions.

Intermediate component shapes can have 2D columns. For every relevant Weyl module, the previously proved dimension formula gives

    rank L_lambda <=(1+2D)^(delta(delta-1)/2).                 (48)

Indeed each factor (lambda_a-lambda_b+b-a)/(b-a) is at most 1+2D. The actual compact-lattice and map acquisition theorem therefore prices the required modules, metrics and comparison maps by a bound of the form

    [N(1+2D)^(C delta^2) beta]^C,                            (49)

with absolute exponents. Formula (49) uses the proved compact constructions; it is not permission to expand the full ambient tensor product. Counting all pairs of shapes or all dominance candidates still fits this bound. The effective weights in (20) are computed within the same budget.

Equations (19), (47)-(49) show precisely why fixed delta and fixed eta give polynomial numerical degree and a polynomial control-table budget in N and beta. For general delta and eta the cost is exponential in O(delta^2[log(2N)+delta^2+log(1/eta)]), apart from a fixed polynomial in beta. It is not polynomial in log D. In particular the rank-four eta=1 instance needed by the field-tower chapter has D<=(2N)^C and all outside-oracle shape work of polynomial numerical size in N.

The values p(g) in the later application are logarithms of rational ideal-and-Gram norm products, and the form bounds are written rational scales. The scalar estimates above justify their chosen rounding intervals. They do not require exact representation of an arbitrary real function H, or evaluation of the unknown p_U. Parameters (9)-(18) can be chosen by certified logarithm/exponential approximations with constant slack; their written lengths are polynomial in log N, delta^2, log(1/eta), and the fixed constants. Numerical D and every list indexed by it are then charged by (47)-(49).

The scalar chapter alone produces no sampled functional or integral form. For the actual iteration, simultaneous bit-height resets, exact acceptance tests, and history-dependent expected costs are supplied by the preceding improvement and rounding chapters and the following assembly proof. No sampler call, hidden success event, or original shortest word is used in deriving this chapter's contraction.

## 10. Dependencies, completed interface, and sources

The completed interface to the next chapter consists of: the guards (15)-(16); effective weight estimates (20); the first-stage component sum (32); the strict canonical-term surplus (33); the improvement excess (37); the second-stage contraction of Lemma 5; and the finite degree and list budgets (19), (47)-(49). These statements prove primary Lemmas 16.4 and 16.7-16.9 and Proposition 16.6, with the underlying dominance and potential arguments included.

The external mathematical inputs are explicit. The square-root loss constant C_z and the effective weights are supplied by the audited tensor/rounding chapters. Actual Weyl lattices, maps and the dimension formula are supplied by the earlier integral flag-lattice and Pieri chapters. Their finite orbit norming sets are used only in those proofs; this chapter neither lists such points nor assumes a representation-theoretic algorithm oracle. The exact geometric criterion turning (33) into a new canonical term, and the initialization, both stages on actual forms, final certificate, and simultaneous height analysis, belong to the following Approx assembly chapter. Find remains a later construction.

The primary source is [Quasi-polynomial quantum algorithms for lattices](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), pinned at commit 487d55985d80f85f6b749248c513ec43eae38336. The operative primary locus is Section 16 in full, printed pages 101-106, with the parameter definitions of Section 14.1, the shape convention of Definition 15.10, and the actual two-stage interface of Constructions 17.12-17.13 and Proposition 17.14, printed pages 111-112. The reviewed transcription has SHA-256 bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729; the pinned primary PDF is the public source.

Immediate manuscript sources are [QUANTITATIVE_FLAG_TENSOR_NORMS.md](QUANTITATIVE_FLAG_TENSOR_NORMS.md) for the effective weight and dimension estimates, [IMPROVEMENT_TRIALS_AND_CANONICAL_FORM_ITERATION.md](IMPROVEMENT_TRIALS_AND_CANONICAL_FORM_ITERATION.md) for rounded improvement calls and resets, and [RANK_TWO_ORACLES_AND_FIELD_TOWER_INDUCTION.md](RANK_TWO_ORACLES_AND_FIELD_TOWER_INDUCTION.md) for the precise rank-four assembly contract this chapter helps discharge. None is silently treated as an unproved full Approx or Find oracle.

This manuscript was prepared by static source reads and analytical proof checking. No mathematical program, numerical experiment, test, build, or repository edit was used. A separate author receipt records the complete readback and exact source hashes. The complete chapter has passed independent static review.
