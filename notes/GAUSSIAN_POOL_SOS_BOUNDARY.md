# Broad Gaussian pools can require linear SOS degree

Independent discussion note, 2026-11-30. This is a mathematical argument,
not a Lean formalization. It concerns the unaugmented ideal iid Gaussian
pool, including its completion under scalar isometries. It does not claim
a lower bound for exact SVP, arbitrary enriched constraint pools, or every
distribution within the approximate sampler's allowed statistical error.

A later [polynomial-height rank-one construction](ODD_DUAL_TRANSFERENCE_BOUNDARY.md)
extends the degree obstruction to every valid odd covector on some
instances. The present note retains its specific raw-sampler scope;
the stronger construction rules out repairing this inequality hierarchy
uniformly just by selecting shorter valid odd covectors. Exact
odd-integer equalities remain a different representation.

## 1. A real spherical moment obstruction

Let D >= 2, G positive definite, B > 0, and q(x)=x^T G x. Consider
the quadratic-module refutation

    -1 = s_0 + s_B(B-q) + s_N(N-||x||^2)
             + sum_i s_i(ell_i(x)^2-1),

where all s are real sums of squares, N >= cB, and cG-I is positive
semidefinite. A degree bound refers to the degree of every summand.
Allow arbitrary polynomial Gram representations.

For an integer t >= 0, put

    A_t = t(t+D-2),        C_t = 4(A_t+D).

**Claim.** If B ell_i^T G^{-1} ell_i >= C_t for every i, no such
refutation has degree at most 2t+2.

**Proof.** Let U be uniform on the unit sphere S^{D-1} and set
X=sqrt(B) G^{-1/2}U. This is an ordinary probability measure, whose
expectation on polynomials will be the truncated moment functional.

First, for every real polynomial p of degree at most t on the sphere,

    E[U_1^2 p(U)^2] >= E[p(U)^2] / C_t.                  (1)

To see this, write u=U_1, P=||p||_2 and H=||up||_2. Spherical
integration by parts applied to the tangential field p^2 u grad_S u gives

    P^2 = D H^2 - 2 E[up grad_S p . grad_S u].

Indeed, ||grad_S u||^2=1-u^2 and Delta_S u=-(D-1)u. The restriction
of a degree-t polynomial is a sum of spherical harmonics of degrees
at most t. Their Laplace eigenvalues are j(j+D-2), so

    ||grad_S p||_2^2 <= A_t P^2.

Using ||grad_S u|| <= 1 and Cauchy-Schwarz gives

    P^2 <= D H^2 + 2 sqrt(A_t) H P.

If P is nonzero, solve the quadratic inequality:

    H/P >= 1/(sqrt(A_t+D)+sqrt(A_t))
         >= 1/(2 sqrt(A_t+D)).

This proves (1); the zero case is immediate. Rotation invariance and
the linear change of variables yield, for degree-t p in x,

    E[ell(X)^2 p(X)^2]
      >= (B ell^T G^{-1}ell / C_t) E[p(X)^2].             (2)

Thus every ell_i^2-1 localizer is nonnegative on squares of degree
at most t. Also q(X)=B, and ||X||^2 <= cB <= N pointwise. Expectation
is nonnegative on all squares, without any degree restriction. Apply
expectation to a purported degree-(2t+2) identity: its right side is
nonnegative and its left side is -1, a contradiction.

For t=D, C_D=4(2D^2-D)<8D^2. Consequently a pool satisfying
B ell_i^T G^{-1}ell_i >= 8D^2 admits no refutation through degree
2D+2. Completing the pool under G-isometries preserves these norms,
so preserves this obstruction.

## 2. Explicit promised rank-one NO family

Take D a power of two, R=Z[X]/(X^D+1), L=R in its coefficient basis,
J the negacyclic shift, and G=2I. The ring rank is one. With
K=(1-J)L, reduction modulo K is the sum of the coefficients modulo 2.
Choose C to be its nonzero coset, and B=1. Then

    min_{v in C} q(v)=2,       lambda_1(K,q)^2=4 > B.

For the second equality every nonzero even-parity integer vector has
squared coefficient norm at least 2, and e_1-e_2 attains it. The odd
dual coset is

    D_C=(2Z+1)^D,             ||ell||_{G^{-1}}^2=||ell||_2^2/2.

This is therefore a promised NO instance in the stated target class.
Its elementary solvability is irrelevant to a lower bound for this
particular constraint-generation and certificate scheme.

Use the pool note's a=2^30(D+1)^8 and physical Gaussian width s=a,
since B=1. In coefficient coordinates the ideal shifted Gaussian
has independent odd coordinates with weights

    Pr[ell_j=k] = exp(-pi k^2/(2a^2)) / Z_a,  k odd.

Since a is an even integer, there are exactly a odd integers in [-a,a].
Their weights are at least exp(-pi/2), so

    Z_a >= a exp(-pi/2).

There are at most 4D+1 odd integers in (-4D,4D). Thus

    Pr[||ell||_2 < 4D]
      <= Pr[|ell_j|<4D for every j]
      <= [ (4D+1) exp(pi/2) / a ]^D.                     (3)

For m independent samples, the probability that any sample fails
||ell||_2 >= 4D is at most m times (3). All remaining samples obey

    B ||ell||_{G^{-1}}^2 >= 8D^2 > C_D.

For polynomial m(D), the failure probability is exp(-Omega(D log D)).
By Section 1, with the complementary probability, the full bounded
quadratic module has no refutation of degree <= 2D+2. This conclusion
allows arbitrary real SOS coefficients, Gram freedom, and all scalar
orbit translates of every sampled constraint.

The existing Gaussian-strip/VC theorem asserts that sufficiently many
polynomially many ideal samples make the system infeasible with
probability at least 1-delta. A union bound with (3) therefore gives
the same pool both properties with probability at least

    1-delta-m[(4D+1)exp(pi/2)/a]^D:

it excludes the entire ellipsoid, but has no quadratic-module SOS
refutation through linear degree 2D+2. No independence between these
two properties is required.

## 3. Approximate sampling and short extra constraints

The conclusion above is for the ideal raw Gaussian pool. If every
draw uses a law nu at total-variation distance epsilon from the ideal
law, transferring this event by a product coupling loses at most
m epsilon. The currently specified epsilon=p_0/100 need not make
m epsilon small. Such a law could deliberately mix in short covectors.

Likewise, the height-filter fallback ell_0 may be short. Replacing a
sample with ell_0 can invalidate the norm hypothesis. One must bound
the probability of any replacement, make ell_0 long, or separately
analyze those extra constraints before extending this result to that
specific implementation. Optional deterministic short seeds also need
separate analysis.

The precise consequence is that neither ideal Gaussian coverage nor
fixed ring rank alone proves a polylogarithmic degree bound for this
unaugmented sampled quadratic module. An enriched pool, different
hierarchy (for example products of constraints), or a different
decision procedure remains possible.

## 4. Independent Gaussian proof of a related bound

The following gives a second, slightly weaker real moment witness.
Let Y be standard Gaussian in R^D. Orthogonal Hermite expansion shows,
for degree-t p,

    E||grad p||^2 <= t E[p^2].

Write P=||p||_2, H=||Y_1 p||_2. Gaussian integration by parts gives

    P^2 = H^2 - 2E[Y_1 p partial_1 p]
         <= H^2 + 2 sqrt(t) H P,

and hence H^2 >= P^2/[4(t+1)]. Also, if Q^2=E[||Y||^2p^2],

    Q^2 = DP^2 + 2E[p Y . grad p]
         <= DP^2 + 2 sqrt(t) QP,

so Q^2 <= (sqrt(D+t)+sqrt(t))^2 P^2 <= (2D+4t)P^2.
Set X=tau G^{-1/2}Y with tau^2=B/(2D+4t). These moments localize
B-q nonnegatively on degree-t squares. They also localize every
ell^2-1 if

    B ell^T G^{-1}ell >= 4(t+1)(2D+4t).

Finally N-||x||^2 = c(B-q)+x^T(cG-I)x+(N-cB), so its localizer
is also nonnegative. This recovers the broader-SOS obstruction by
an independent measure and elementary Gaussian identities.

## 5. Extension to every promised NO instance

The main working thread observed that the probability bound extends to
every promised NO input, using the Voronoi comparison already proved
in DUAL_GAUSSIAN_POOL.md. The following verifies that extension.

Work throughout in physical Euclidean coordinates. On a promised NO
instance, M=K disjoint-union C has lambda_1(M)>sqrt(B). For
Lambda=2M^*, its dual is M/2, so the transference inequality gives

    rho := covering_radius(Lambda)
          <= D/[2 lambda_1(Lambda^*)] < D/sqrt(B).

This is also the covering radius of every shifted point set Lambda+c.
For s=a/sqrt(B), the parameter rho sqrt(D)/s is at most D^(3/2)/a,
which is below 1/100. The existing Voronoi partition comparison yields

    Z_s := sum_{ell in Lambda+c} exp(-pi ||ell||^2/s^2)
           >= s^D/(2 det Lambda).

Every Voronoi cell centered at a point ell in the radius-R ball is
contained in the radius-(R+rho) ball: its points are within rho of ell.
These cells have disjoint interiors and volume det Lambda, including
for a shifted lattice. Boundaries have measure zero. Therefore

    #( (Lambda+c) intersect ball_R ) det Lambda
      <= v_D (R+rho)^D,

where v_D is the unit-ball volume. Individual Gaussian weights are
at most one, so

    Pr_mu[||ell|| <= R]
      <= 2 v_D ((R+rho)/s)^D.                            (4)

Using v_D <= (2 pi e / D)^(D/2), and setting
R=sqrt(8) D/sqrt(B), gives

    Pr_mu[||ell|| <= sqrt(8) D/sqrt(B)]
      <= 2 [sqrt(2 pi e)(sqrt(8)+1) sqrt(D)/a]^D
      <= 2 (16 sqrt(D)/a)^D.                             (5)

Outside this event, B||ell||^2 > 8D^2 > C_D. For m ideal samples,
Section 1 thus excludes quadratic-module refutations through degree
2D+2 with probability at least 1-2m(16sqrt(D)/a)^D. This holds
uniformly over every promised NO instance, arbitrary integral bases,
nonfree modules and invariant metrics. It includes the indecomposable
minimum-54 family at threshold B=52.

Together with the existing coverage result, both infeasibility and this
degree obstruction hold with probability at least

    1-delta-2m(16sqrt(D)/a)^D.

All ideal-law, approximation-error and fallback caveats of Section 3
remain in force. This extension does not assume or provide an efficient
Voronoi-cell algorithm: the cells serve only in a measure bound.

## 6. Architect corollary: products of constraints also have an obstruction

The separate architect audit extends the spherical argument to the full
preordering of the same generators. This strengthens the independent
Socratic argument in Section 1 and the main thread's probability bound
in Section 5. In particular, the suggestion of products as a possible
escape in Section 3 is resolved negatively for the raw pools considered
here. The scope concerning short extra constraints and approximate laws
is unchanged.

Write g_i(x)=ell_i(x)^2-1, and let the preordering also allow products
of distinct g_i, B-q and N-||x||^2, with SOS multipliers. Repeated even
powers of generators may be absorbed into their SOS multipliers, so
distinct products suffice. As before, degree means the degree of every
summand in a putative identity for -1. Put

    L_min = min_i B ell_i^T G^{-1} ell_i,
    C_t = 4[t(t+D-2)+D].

**Corollary.** If

    L_min >= 2(t+1) C_t,                                (6)

the full preordering has no refutation of degree at most 2t+2.

Use the actual sphere measure X from Section 1. Consider a summand
p(x)^2 product_{i in S} g_i(x), where j=|S| and h=degree(p).
The degree budget gives h+j<=t+1. For T contained in S define

    F_T = E[p(X)^2 product_{i in T} ell_i(X)^2] >= 0.

If i belongs to T, apply Section 1's inequality to the polynomial
p product_{k in T minus {i}} ell_k. Its degree is at most
h+j-1<=t. Thus, with c=C_t/L_min,

    F_{T minus {i}} <= c F_T,
    F_T <= c^(j-|T|) F_S.

Expansion, discarding the signs of all proper-subset terms, now gives

    E[p(X)^2 product_{i in S} (ell_i(X)^2-1)]
      = sum_{T subset S} (-1)^(j-|T|) F_T
      >= F_S - sum_{T proper-subset S} F_T
      >= F_S [2-(1+c)^j] >= 0.                          (7)

The last inequality follows from c<=1/[2(t+1)] and j<=t+1:
(1+c)^j<=exp(1/2)<2. For S empty, nonnegativity is immediate.
The argument also covers F_S=0, since the removal inequalities then
force all F_T to vanish.

Any factor B-q vanishes on this sphere. A factor N-||x||^2 can
also be handled within the same degree budget: on q=B it equals

    x^T(c_0 G-I)x + (N-c_0 B),

where c_0 G-I is positive semidefinite and N>=c_0 B. This is a
real SOS of linear polynomials and a nonnegative constant. Replacing
that factor by these squares increases h by at most one, exactly the
degree already charged to this quadratic generator. Equation (7)
therefore applies to each resulting term. Expectation of every
preordering summand is nonnegative, contradicting an identity for -1.
No particular Gram representation is used.

For t=D, one has C_D<8D^2. Hence it suffices that

    L_min >= 16D^2(D+1).

The universal raw-Gaussian estimate (4) applies with

    R = 4D sqrt(D+1)/sqrt(B).

Since rho<D/sqrt(B),

    Pr_mu[||ell|| <= R]
      <= 2 [sqrt(2 pi e) sqrt(D)(4sqrt(D+1)+1)/a]^D
      <= 2 (25D/a)^D.                                  (8)

For the last inequality use D>=2, sqrt(D+1)<=sqrt(3D/2),
sqrt(D)<=D/sqrt(2), and
sqrt(2 pi e)[4sqrt(3/2)+1/sqrt(2)]<25. Thus, for m ideal
samples, with probability at least

    1-2m(25D/a)^D,

every sample has the norm required above and the full preordering
has no refutation through degree 2D+2. Isometry-orbit completion
preserves the same norm condition. Combining with coverage gives
both infeasibility and the preordering degree obstruction with
probability at least

    1-delta-2m(25D/a)^D.

For polynomial m(D), the additional failure probability is
exp(-Omega(D log D)). This conclusion concerns the specified raw
wide Gaussian pool on promised NO inputs. It does not cover a
structured selector that supplies shorter covectors, arbitrary
changes within the approximate sampler's error allowance, or a
different energy method. It gives no lower bound on exact SVP.
