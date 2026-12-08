# Same-variable tensor powers acquire sharp pointwise certificates

Exact holomorphic contraction of powers approaches the best real
pointwise constant, with an explicit dimension factor. For sparse norm
mixtures its acquisition remains compact. This turns a supplied
positive-margin pointwise certificate into a tensor-kernel certificate;
it does not guarantee a successful polynomial on every lattice input.

## Local sphere identity

For a homogeneous holomorphic polynomial f of degree k on C^R with its
positive Hermitian metric whitened, let ||f||_B be the normalized Fock
(Bombieri) norm used by the relative-norm kernel. If
f(z)=sum_(|alpha|=k) c_alpha z^alpha, then

    ||f||_B^2=sum |c_alpha|^2 alpha!/k!.

Uniform complex-sphere integration gives

    E_(||z||=1) |f(z)|^2=||f||_B^2/D_k,
    D_k=binomial(k+R-1,k).                            (1)

Indeed independent coordinate phases kill unequal multiindices, and the
squared coordinate magnitudes have the uniform simplex distribution,
whose alpha moment is alpha! (R-1)!/(k+R-1)!. Therefore, with
C_f=max_(||z||=1)|f(z)|^2,

    C_f <= ||f||_B^2 <= D_k C_f.

Applying the same formula to f^d yields

    C_f^d <= ||f^d||_B^2 <= D_(kd) C_f^d.            (2)

This is exact SAME-VARIABLE reacquisition. The inherited tensor norm
||f||_B^(2d) can be strictly larger. For a single linear form it is
already sharp and no improvement occurs.

## Independent embeddings and sparse mixtures

Let [E:Q(i)]=m and E-rank be R. Consider a written Gaussian-integer-valued
polynomial

    P(x)=sum_(j=1)^t c_j Norm_(E/Q(i))(f_j(x)),

where c_j are Gaussian-rational and every f_j is homogeneous degree k.
Discard an identically zero P using the exact kernel before treating its
vanishing as newly acquired information.
Verified individual normalizers may be absorbed into c_j. Under the
relative complex embeddings this is holomorphic and has degree k in
EACH of the m independent C^R blocks. Let kappa(P) be its exact product
Fock norm, and C(P) its sharp bound against q(x)^(km), q=av(h).

Multihomogeneity shows that C(P) is its maximum squared value on the
product of local unit spheres. For fixed block directions, independent
radial scaling multiplies |P|^2 by product_sigma r_sigma^(2k); at fixed
average squared radius it is maximized by equal radii. Thus product-sphere
integration and (1) give

    C(P) <= kappa(P) <= D_k^m C(P),
    C(P)^d <= kappa(P^d) <= D_(kd)^m C(P)^d.          (3)

This includes sparse mixtures, not only a single field norm. It requires
the stated holomorphic degree in each block. An arbitrary absolute-norm
or real SOS polynomial does not automatically satisfy the same formula.

If P is primitive on the Gaussian lattice values, every P^d stays
primitive: at each Gaussian prime, the minimum value valuation multiplies
by d. There is no additional power-specific value divisor being assumed.

## Priced power selection and kernel acquisition

Suppose an acquired valid pointwise bound C>=C(P) satisfies
rho=C B^(km)<1. Choose d by exact integer doubling until

    D_(kd)^m rho^d <1.                               (4)

The polynomial P^d is integer-valued and (3)--(4) make its ordinary exact
tensor-kernel test prove P^d=0, hence P=0, throughout the candidate ball.
The supplied C bounds the whole real coefficient space. A bound valid only
on lattice words or a previously constrained zero set cannot be substituted
into this unconditioned product-sphere argument without a further theorem.
No new pointwise SOS search is required. For R=1, D_(kd)=1 and d=1 works.
For R>=2, the elementary bound
log D_(kd)<= (R-1) log(e(kd+R-1)/(R-1)) shows that if rho<=1-delta,
a sufficient degree multiplier has size

    d=O((1+mR/delta) log(2+k+R+mR/delta)).            (5)

This charges an inverse-margin cost. A tiny unspecified margin is not
silently quasipolynomial. When the certified ratio is a product of m
uniformly contracting local ratios, the m factor in the logarithmic
comparison cancels. The exact scalar doubling test avoids requiring
floating-point logarithms.

The power is acquired without expanding t^d ordered terms. Its multinomial
expansion has binomial(d+t-1,t-1) terms, each of the form

    (d!/product alpha_j!) product c_j^(alpha_j)
       * Norm_(E/Q(i))(product f_j^(alpha_j)).

Every local product has degree kd. Existing local contractions of size
(kd+1)^O(R), followed by field norms, acquire all exact pairwise kernels
and their rational weighted sum. A coarse cost is

    (d+1)^O(t) (kd+1)^O(R) poly(m, written heights),

with numerical degree and explicit rational-output bits charged. For
polylogarithmic t,R and quasipolynomial numerical d,k this is
quasipolynomial. No ambient tensor over all m embeddings is materialized.

For one product of linear forms, a valid near-optimal pointwise bound
is acquired by [local product optimization](LOCAL_PRODUCT_OPTIMIZATION.md).
For a general sparse mixture, its global maximum does not split into
independent local maxima. The subsequent
[convex powered-coefficient algorithm](POWERED_CONVEX_COEFFICIENT_ACQUISITION.md)
nevertheless acquires a passing mixture on a fixed support and approximates
the best sharp pointwise norm in its integer coefficient lattice, without
a pointwise-max oracle. Uniform threshold capture still requires a
favorable margin theorem or a directly passing finite power.

## Exact power-only repair of the six-factor example

For the [six-factor polynomial](MIXED_SIX_FACTOR_ISOLATED_LINE_REPAIR.md),
after whitening

    f=c u v(u^4+v^4),             |c|^2=1/16.

Its degree-six Fock norm is 1/48, so the cap-two ratio is 4/3. The square
has coefficients c^2 times u^2 v^10+2u^6 v^6+u^10 v^2. Hence

    ||f^2||_B^2
      = (1/256)[2/binomial(12,2)+4/binomial(12,6)]
      = 1/7392,
    2^12 ||f^2||_B^2 = 128/231 <1.                  (6)

Inheriting the old norm would instead give (4/3)^2=16/9>1. Thus exact
same-variable tensor contraction of the square, by itself, supplies a
strict certificate at every conductor:

    kappa((Norm f)^2) 2^(12m)=(128/231)^m<1.

The same six-line readout proves minimum 2M for the H_M family. The prior
sharp SOS constant gives a better number, but is not needed to acquire
this tensor-power certificate. Formula (6) is an exact three-term
rational calculation; no new numerical experiment was run.

## Exact power-only repair of the energy-rounded graph

The [dense graph repair](ENERGY_ROUNDED_MIXED_PAIR_GRAPH_REPAIR.md) has a
primitive orthogonal pair product P over [E:Q(i)]=2. Its actual energy grid
rounds the failed numerical cap five to the identical candidate cap four.
Its sharp pointwise ratio at four is rho=1/2.

For an orthogonal local pair f=u v, the exact degree-2d Fock norm is
the pointwise norm times 4^d/binomial(2d,d). Consequently the graph's
exact tensor-power threshold ratio is

    [4^d/binomial(2d,d)]^2 (1/2)^d.

For d=1,2,3,4 these ratios are, respectively,

    2,       16/9,       32/25,       1024/1225.

Thus P^4, of local degree eight, passes the ordinary exact reacquired
kernel test. The inherited fourth power of the old norm would instead
give 2^4=16 and fail. The same two saturated line children and original
energy-six witness from the existing graph proof then certify minimum
six. No bespoke SOS search, optimizer rerun or modification of the frozen
cap-five failures is required for this algebraic consequence.

This is the intended distinction: powers of the original one-factor
relation remain obstructed; mixed factors followed by reacquired powers
strictly strengthen the compact certificate. Global successful choice
of polynomial and margin remains the open acquisition theorem.
