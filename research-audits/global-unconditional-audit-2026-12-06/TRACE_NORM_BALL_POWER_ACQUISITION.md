# Compact acquisition with trace and norm observables

A fixed bank may combine relative norms with powers of a polylogarithmic
number of relative traces without treating the m embedding summands as
independent coefficient variables. A truncated exponential generating
function, local Wick contraction and a relative norm acquire the exact
global-ball Gram. Integer energy is an especially cheap trace observable:
its powers require only a scalar radial-moment adjustment.

This enlarges the represented bank in
[global-ball powered acquisition](GLOBAL_BALL_NONHOLOMORPHIC_POWER_ACQUISITION.md).
It does not prove a uniform successful bank, inverse-polynomial margin or
useful zero-set readout for arbitrary integral module lattices. Numerical
degrees and all normalization/output bits remain charged.

## Representation and shared trace family

Let [E:Q(i)]=m, let E-rank be R, and put N=mR. Write the positive metric
as q=av(h)=(1/m)sum_sigma h_sigma, with local convention
h=z^T H conjugate(z). Integration is uniform probability on q<=B, B>0.

Supply t local polynomials f_1,...,f_t over E in R variables and their
conjugates, and define tau_j=Tr_(E/Q(i))(f_j). The trace family is shared
across the declared support. Distinct families in different columns are
handled by taking their union and charging its size t. Scalar-normalized
traces can be absorbed into the written Gaussian denominators below.

A basic column has the form

    P_a = Norm_(E/Q(i))(g_a) * product_j tau_j^(s_(a,j)) / gamma_a,    (1)

where gamma_a is nonzero Gaussian-rational and s_(a,j) are nonnegative
integers. More generally, replace the trace monomial by a WRITTEN polynomial
Q_a(tau_1,...,tau_t) over Q(i), using the same coefficient-extraction
operator termwise.
The monomials inside Q_a are fixed data, not extra searched coefficients.
Their representation and numerical degrees must be priced.

With deg(g_a)<=k_a and deg(f_j)<=d_j, the physical degree of (1) is at most

    L_a=m k_a+sum_j s_(a,j) d_j.                     (2)

The trace power contributes its degree once, not m times. All columns must
have a separately verified Gaussian-integer-valuedness assertion on the
declared lattice or affine module coset. Integral trace polynomials in an
integral chart have the usual trace integrality; stronger divisions require
their own proof. No general primitive trace/norm-product normalization is
silently inferred from the affine linear-factor value theorem.

## Trace powers through local generating functions

For a multi-index s, write s!=product_j s_j! and T^s=product_j T_j^(s_j).
The formal identity

    product_j (Tr f_j)^(s_j)
      =s! [T^s] product_sigma exp(sum_j T_j f_j^sigma)                (3)

follows from the exponential multinomial formula. For extraction of T^s,
each local exponential can be truncated modulo T_j^(s_j+1). Discarded
terms cannot contribute, because all formal exponents are nonnegative.
Truncation precedes the relative norm; extraction of the GLOBAL target
coefficient follows it. Extracting T^s separately in every embedding would
be incorrect.

For a pair of columns a,b, put s=s_a and r=s_b and use separate formal
variables T and S even when the two trace families coincide. Set

    r_(nu,omega)=g_a conjugate(g_b)
                 * product_j f_j^(nu_j) conjugate(f_j)^(omega_j).

Conjugation acts on coefficients and interchanges z with conjugate(z).
For any local real polynomial r, let Wick_U(r) be the polynomial obtained
by integrating each bidegree-(ell,ell) component against the centered
complex Gaussian with covariance H^(-T), marking that component by U^ell.
Unbalanced components contribute zero. Define the finite polynomial

    A_ab(T,S,U)
      =sum_(0<=nu<=s, 0<=omega<=r)
         T^nu S^omega/(nu! omega!) * Wick_U(r_(nu,omega)),

    V_ab(U)=[T^s S^r] Norm_(E/Q(i))(A_ab(T,S,U))
           =sum_ell v_(ab,ell) U^ell.                (4)

The relative norm fixes T,S,U and applies the m E/Q(i) embeddings to its
coefficients. Gaussian expectations factor across embedding blocks, so
(3) proves that s!r! V_ab records precisely the unnormalized GLOBAL
Gaussian contractions for the numerator of P_a conjugate(P_b).

The exact uniform-ball pair moment is therefore

    E_ball[P_a conjugate(P_b)]
      =s!r!/(gamma_a conjugate(gamma_b))
         sum_ell v_(ab,ell) (mB)^ell N!/(N+ell)!.     (5)

The factorials s!r! restore the exponential coefficients. The final
factorial ratio is the global-ball radial transfer; it is not applied
independently in each embedding. Formula (5) allows different trace
exponents and unequal polynomial degrees on its two sides.

For general written Q_a and Q_b, replace s![T^s] and r![S^r] by their
coefficient-weighted linear combinations. The same local generating
polynomial serves all terms up to the declared coordinate degree caps.

## Acquisition and numerical-degree costs

For one pair let K bound the total local real degree in (4), all trace
exponent caps, and the input local polynomial degrees. For example one may
take one plus k_a+k_b+sum_j(s_j+r_j)(d_j+1). There are at most
(K+1)^(2t) trace multi-indices. Local coefficient arrays and Wick
contractions cost (K+1)^O(2R+2t); balanced U-degree is at most floor(K/2).
Field arithmetic and exact coefficient heights are charged.

Before extraction, the relative norm has individual T_j-degree <=m s_j,
S_j-degree <=m r_j, and U-degree <=m floor(K/2). Exact multivariate
interpolation on a rectangular grid of small integers therefore costs

    (mK+1)^O(2t+1) poly(m, written coefficient heights),              (6)

together with the local-array cost. Each grid point requires an ordinary
relative field norm. Repeated multiplication in the truncated coefficient
ring, or a division-free norm determinant over that ring, is another valid
implementation. Pivot division in a ring with nilpotents is not assumed.
No enumeration of m^s assignments of trace factors to embeddings occurs.

The extracted coefficient has the sharper physical constraint

    2 ell <= m(k_a+k_b)+sum_j(s_j+r_j)d_j.

Coefficients outside it vanish; the conservative interpolation bound (6)
does not need this sparsity. Factorials, powers, interpolation denominators
and expanded output bit lengths are paid for. Binary notation for a huge
trace exponent does not make its numerical degree free.

For u columns and power d, expand P_c^d by multiplicities, at most
binomial(d+u-1,u-1) terms. Each remains a norm times powers of the SAME
trace family: norm factors multiply and exponent vectors add. Formula (5)
computes its powered pair moments with K replaced by O(dK). Thus exact
coefficient acquisition costs

    (d+1)^O(u) (mdK+1)^O(R+t+1)

times polynomial field/bit factors. Polylogarithmic u,R,t,log(dK) in the
conductor degree give quasipolynomial acquisition, with written-height
dependence charged. Here t counts distinct trace OBSERVABLES, not embedding
summands or searched mixture coefficients.

## Energy polynomials need only scalar radial moments

The integer energy is a normalized trace,

    q=(1/m)Tr_(E/Q(i))(h).

Its integrality follows from the supplied integral Gram, including division
by m. It is one valid observable in (1), with local degree two. Radiality
gives an even cheaper rule than (4).

Let a_ell be the global Gaussian contraction coefficients for an existing
norm pair, or a previously acquired trace/norm pair. Its ell-th ball
contribution before normalization is

    a_ell (mB)^ell N!/(N+ell)!.

Multiplication by q^r changes it by exactly

    B^r (N+ell)/(N+ell+r).                           (7)

Indeed, write x=sqrt(t) y with q(y)=B. Uniform-ball t has density
N t^(N-1) on [0,1]. A balanced degree-(ell,ell) component scales by t^ell,
and q^r contributes B^r t^r. Their radial-integral ratio is (7). This also
applies to unequal-degree/nonholomorphic pairs after balanced global
degrees are collected; angular components with zero mean stay zero.

For written univariate energy polynomials p_a,p_b, expand

    p_a(q) conjugate(p_b(q))=sum_r b_r q^r.

The pair moment of p_a(q)P_a and p_b(q)P_b is obtained by multiplying its
ell-th old contribution by

    sum_r b_r B^r (N+ell)/(N+ell+r).                 (8)

No new field norm, trace interpolation variable or ambient tensor is needed.
Scalar polynomial multiplication and the ell,r sum have polynomial
numerical-degree and bit cost. Mixture powers use multiplicity expansion;
energy-polynomial and power degrees remain charged.

For constant norm factors this gives E_ball[q^r]=N B^r/(N+r). The trace
formula agrees: local Gaussian h^j moments are (R)_j, the product of their
exponential generating series is (1-T)^(-mR), and trace division by m
followed by (5) gives the same expression. This is an algebraic check,
not a new benchmark run.

## An input-derived integer-valued radial bank

An integral Gram supplies its energy content

    g=gcd({G_ii}_i,{2G_ij}_{i<j}),

so q takes values in g Z. More generally, on an acquired affine lattice
branch x=x0+Mz, expand the integral quadratic polynomial q(x0+Mz). Its
integer binomial-basis coefficient content gives q in a+g Z, with a=q(x0).
Writing G'=M^T G M and b=2M^T G x0, this is
gcd({G'_ii+b_i}_i,{2G'_ii}_i,{2G'_ij}_{i<j}). These
are exact gcd and matrix operations, requiring no energy or coset
enumeration. A constant-energy or zero-dimensional branch is handled
directly.

For any declared numerical cutoff K, acquire

    beta_j(q)=binomial((q-a)/g,j)
             =product_(r=0)^(j-1)(q-a-gr)/(g^j j!),   0<=j<=K.        (9)

Generalized binomial coefficients are integers at every integer argument,
including negative ones, so this normalization holds throughout the
declared branch. No generic integer-valued-polynomial oracle is needed.
Gaussian-integer combinations and products with verified integral
norm/trace columns preserve branch integrality.

If a,g have H-bit descriptions, each degree-j coefficient in (9) has
O(j(H+log(j+1))) bits. The full bank has O(K^2) scalar coefficients and is
acquired in polynomial K,H bit time using

    beta_(j+1)=beta_j (q-a-gj)/(g(j+1)).

The shared product recurrence itself has O(K) gates of O(H+log(K+1))-bit
scalar data. Expansion for (8) is still charged; a compact recurrence does
not make its numerical degree or coefficient output free.

## Powered acquisition and precise coverage limits

Let L bound the physical degrees (2), including written trace or energy
polynomial factors. Formula (5), or the cheaper radial rule (8), gives the
positive exact ball mean Gram with its PHYSICAL identity kernel. The
global-ball theorem applies verbatim:

    F_d(c)=M_(dL) E_ball |sum_a c_a P_a|^(2d)

is rational, convex and even in the real integer coefficient variables.
After physical identity quotienting, Jensen bounds strict passing vectors
by the fixed positive mean-Gram ellipsoid. Exact small-dimensional convex
integer optimization acquires a passing mixture whenever one exists at
the declared power; primitive tail rounds acquire its originally passing
span. There are no separate coefficient variables for embedding summands.
Numerical-power, inverse-margin, coefficient-height and readout costs
remain charged.

This enlarges the representation: q and other input-derived low-degree
correlations can enter a norm mixture without an m-term coefficient-support
penalty. Exact moment acquisition alone does not force a useful arithmetic
relation. Radial multiplication in particular has a sharp boundary limit.

Suppose B lies in the branch's energy progression and p is
Gaussian-integer-valued on that progression. If p(B)!=0, then |p(B)|>=1,
and therefore

    max_(q<=B)|p(q)P|^2 >= max_(q=B)|P|^2.           (10)

For homogeneous P the right side is its entire ball maximum. Radial
multiplication cannot repair a failed SHARP pointwise test while retaining
a nonzero multiplier on that shell. If p(B)=0, the equation p(q)P=0 puts
no restriction on P at energy B; readout must retain that shell.

There is also a bank-level statement. For verified base columns P_j and
integer-valued radial multipliers p_j, the restriction of sum_j p_j(q)P_j
to q=B is the base-bank combination with Gaussian-integer coefficients
p_j(B). A strict ball certificate implies a strict boundary bound for
this combination, unless its restriction is identically zero. Thus, if
the base integer bank admits no nonzero restricted combination with
boundary norm <1, radial factors alone cannot acquire a nontrivial
equation on that shell. This concerns the declared integer bank: new
joint value divisions, nonradial traces, new columns and other arithmetic
conditioning are not excluded.

The radial bank can improve finite-degree reference bounds, permit
unequal-degree mixtures and separate energy levels with sound integer
normalization. Uniformly successful conditioning and shell readout still
need a theorem. A numerical-energy enumeration or degree proportional to
the numerical energy bound is not silently quasipolynomial.

Separate local generating coefficients in (4) need not be positive kernels.
Only the fully integrated Gram is used for convex acquisition; no leafwise
tensor/JL extension is inferred. No benchmark or frozen artifact was
changed to obtain this operation.
