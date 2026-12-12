# Convex acquisition of normalized binary product tensors

Root derivation, independently full-read by the socratic peer in
[its saved audit](CONVEX_BINARY_WEIGHT_INDEPENDENT_AUDIT.md) and by
[proof_audit](CONVEX_BINARY_PRODUCT_WEIGHT_INDEPENDENT_AUDIT.md).
Root checked the complete final projected-subgradient version and both
audits, including all constants and output costs. No run.
For a supplied rank-two dictionary and prescribed negative margin,
convex optimization replaces enumeration of tensor multiplicities.
This does not assert a universally successful dictionary or margin.

## Exact objective

Let E/Q(i) have degree e, L have E-rank two, and q=(1/e)sum h_sigma.
Supply nonzero E-linear forms ell_1,...,ell_t and rational cap B>0.
Their image ideals have Gaussian norm generators delta_i. The
[binary product normalizer](GLOBAL_BINARY_PRODUCT_VALUE_DIVISORS.md)
supplies universal catalogs V_P with O(t) vectors and entries at most t.
For nonnegative real weights put

    d_P(w)=min_(v in V_P) v dot w,
    d_p(w)=sum_(P above p) f_(P/p) d_P(w).

On the simplex Delta={w>=0, sum w_i=1}, define

    G(w)=e log B
       +sum_sigma max_(h_sigma(z)=1) sum_i w_i log|ell_i,sigma(z)|^2
       -sum_i w_i log|delta_i|^2
       -sum_p log N(p) d_p(w).                          (1)

Zero-weight terms are omitted. Positive weights make a zero factor
have value minus infinity, so a maximizing direction avoids all active
zeros. Such directions exist. Local maxima are suprema of linear
functions of w; the d_p are concave. Thus G is convex.

For integers s>=0, K=sum s_i>0, w=s/K and the FULL joint value divisor
g_s, independent embedding directions and radial AM--GM give

    max_(q(x)<=B) |N(product ell_i^s_i)/g_s|^2=exp(K G(w)). (2)

This is a sharp whole-real-ball identity for a single product. It is
not asserted for sums of products. All individual and joint arithmetic
divisors appear in (1).

## Uniform continuity away from the simplex boundary

Let nu_i,sigma be the squared dual norm of ell_i. On h_sigma=1 set
a_i=|ell_i|^2/nu_i, so 0<=a_i<=1. Under uniform complex-sphere measure
in rank two, a_i is uniform on [0,1]. Therefore

    -1<=g_sigma(w):=max sum_i w_i log a_i<=0.             (3)

The lower bound is the mean, since integral_0^1 log u du=-1. The
remaining individual linear coefficient is alpha_i=log R_i for the
explicit positive rational

    R_i=B^e N_(F/Q)(nu_i)/|delta_i|^2.

Choose integer A>=max|alpha_i| from numerator/denominator bit lengths,
and the explicit integer bound

    D=sum_P f_(P/p) max_(v in V_P,i) v_i * ceil(log_2 N(p)).

Then G lies in [-A-e-D,A]. Put W=1+2A+e+D. For rational 0<eta<=1,
let epsilon=eta/(16W), beta=epsilon/t. Convexity shows that replacing
w by (1-epsilon)w+epsilon*(1/t,...,1/t) raises G by at most eta/16.
Thus restricting to w_i>=beta has that loss at most.

At a maximizing local direction, every log a_i<=0 and their weighted
sum is at least -1. Hence log a_i>=-1/w_i. On w_i>=beta/2 the local
active slopes are bounded by 2/beta. Including arithmetic terms, G is
l1-Lipschitz there with

    L=A+2e/beta+D.                                      (4)

No Lipschitz assumption at zero weights is needed. The numerical values
A,D,W have polynomial size in t,e and original written bit lengths.

## A fixed-rank local oracle without numerical powers

For rational positive w, write A_i(z)=|ell_i(z)|^2 in four real variables.
A maximum of sum w_i log A_i on h=1 has all A_i>0. Euler's identity
gives Lagrange multiplier one. It lies in the semialgebraic set

    h=1, product_i A_i>0,
    sum_i w_i (product_(j!=i) A_j) grad A_i
              -(product_i A_i) grad h=0.                (5)

Its degree is at most 2t+1, independently of the numerical weight
denominators. Fixed-dimensional real-algebraic connected-component
sampling has polynomial cost in t, field degree and coefficient bits.
Positivity excludes all denominator-clearing components with zeros.

The logarithmic objective is constant on every connected component of
(5). Along each smooth part of a semialgebraic path, its derivative is
grad h dotted with the tangent, hence zero. One sample per component
therefore suffices. Positive algebraic values admit outward logarithm
approximation with polynomial bit cost; root separation charges tiny
values to their degrees and coefficient heights.

A component within the requested error of the largest gives both an
approximate value and supporting slope log a_i. Evaluation at that
fixed direction is a GLOBAL affine lower bound for the local maximum.
Exact catalog minimizers give slopes for -d_P. Rounded logarithms carry
explicit additive errors and are never treated as exact rationals.

An elementary projected approximate-subgradient procedure suffices.
Let Delta_beta={w_i>=beta, sum w_i=1}, whose squared Euclidean diameter
is at most two, and put H=t(L+1)^2. At each rational iterate, request a
rational slope g with TOTAL approximate-subgradient error
epsilon_oracle<=eta/128 and infinity norm at most L+1. Here total error
includes the sum over embeddings, approximate component maximization,
and all rounded logarithms, including the arithmetic slopes. Evaluation
at a near-best component is a global affine lower bound within its
declared error at the current point. A component within local error at
most one has objective at least -2; since w_i>=beta and log a_i<=0,
its individual log a_i are at least -2/beta. Thus the slope bound follows
with arbitrarily small rational rounding. Errors in slopes contribute
at most twice their infinity error on the simplex, and are charged to
epsilon_oracle. In particular ||g||_2^2<=H.

Start at the uniform weight, choose alpha=eta/(64H), and perform

    w_(j+1)=projection_(Delta_beta)(w_j-alpha*g_j)

for T>=4096H/eta^2 iterations, rounding T upward. Projection is exact
rational sorting and water filling: subtract beta, project onto a
nonnegative simplex of mass 1-t beta, and add beta back. The projection
inequality and the approximate-subgradient inequality give, for the
average bar_w of the T queried iterates,

    G(bar_w)-min_(Delta_beta) G
       <=2/(2 alpha T)+alpha H/2+epsilon_oracle
       <=eta/64+eta/128+eta/128=eta/32<eta/16.

All logarithmic approximations can use a fixed sufficient dyadic
accuracy. Each projection introduces only division by an integer at
most t, so rational iterate bit lengths grow polynomially in T and
the written inputs. Fixed-rank local sampling remains polynomial in
those bit lengths. The resulting cost is polynomial in t,e,written
bits and 1/eta; no weak separation theorem or exact transcendental
comparison is required. The local critical equations do not expand
ell_i to the rational weight powers.

## Round once and verify the exact tensor

Choose integer Q>=2/beta and Q>=16Lt/eta. Round the first t-1 entries
of Qw down and assign the remainder to the last. Then sum s_i=Q,
s_i/Q>=beta/2 and l1 error<=2t/Q. Combining (4) and the preceding
optimization/interior losses gives

    min_Delta G<=-eta  ==>  G(s/Q)<=-eta/2.              (6)

Before rounding, increase Q by exact doubling until

    2^floor(Q eta/2) > (Q+1)^e.                         (7)

This needs polynomial numerical Q in t,e,written bits and 1/eta;
enlarging Q improves rounding. Equation (7) implies
(Q+1)^e exp(-Q eta/2)<1 by an exact integer comparison.

Acquire g_s and the degree-Q local contraction exactly. Rank-two sphere
integration gives

    kappa(N(product ell_i^s_i)/g_s) B^(Qe)
       <=(Q+1)^e exp(Q G(s/Q))<1.                      (8)

The final acceptance test is this exact rational kernel inequality,
not the logarithmic optimizer. Divisor expansion, polynomial arrays and
kernel acquisition have polynomial cost in Q and original bits because
rank two is fixed. Every accepted result is a genuine integer-valued
vanishing equation. Its at most t factor kernels have the existing
original-coordinate saturated line readout; solving child minima is
still separately priced.

Without the prescribed margin, the algorithm may pass anyway or return
no certificate. A decline is neither an SVP exclusion nor proof that
every weaker-margin product fails. With t,e,1/eta quasipolynomial in
the conductor, total cost is QP(conductor) times a fixed polynomial in
the original written bits.

## Remaining uniform requirement

This operation prices joint normalization, multiplicity choice and
compact tensor acquisition on a fixed dictionary, without enumerating
weights or assuming a favorable random covector. It does not force
min G to be negative. The missing global statement is to acquire, on
every relevant input/cap, an affordable dictionary with inverse-QP
negative margin, or a separately priced boundary/alternative certificate,
and finish recursive readout. Isolation and polynomial rigidity do not
alone establish that quantitative inequality.
