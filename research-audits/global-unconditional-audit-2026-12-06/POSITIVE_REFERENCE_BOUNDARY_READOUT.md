# Reading a positive-reference boundary without guessing kernels

The compact profile operation can exclude actual words even when its
integer-profile relaxation is nonempty. For the norm portfolios below,
an acquired PSD supporting pencil with a strictly positive reference
coefficient has no zero at any nonzero real word. This is a direct
boundary readout, not a successful-portfolio selection theorem.

Use the notation of
[COMPACT_HIGH_DEGREE_PROFILE_ACQUISITION](COMPACT_HIGH_DEGREE_PROFILE_ACQUISITION.md):
Q(x,t)=x^T G x+lambda*t², its degree-K symmetric-tensor Gram H,
degree-K columns F_j=C_j^T v_K, and supporting pencil

    A=aH+C R C^T>=0.

Suppose a>0 and A vanishes at v_K(x,1). PSD implies A v_K(x,1)=0,
so H v_K(x,1) belongs to the span of the columns C. The symmetric-tensor
Riesz identity is

    v_K(y,s)^T H v_K(x,1)=(x^T G y+lambda*s)^K.

Consequently the pure power ell(y)^K, ell(y)=x^T G y, lies in the span
of the top parts F_j(y,0).

## Invariance excludes every nonzero real zero

Assume there is one real linear map T with T²=-I such that every
F_j(y,0) is T-invariant. Then

    ell(Ty)^K=ell(y)^K.

If ell is nonzero, equality of these powers of real linear forms forces
ell composed with T=c*ell, where c is a real Kth root of unity.
Thus c=1, or c=-1 when K is even. Applying T twice gives
-ell=c² ell=ell, a contradiction. Hence x=0.

This applies to top parts of E-linear Hermitian norm polynomials and
their products, with T the E-quarter-turn J_E^(f/2), where f=[E:Q].
Indeed D_i T=T D_i and h_E(TD_i y,TD_i y)=h_E(D_i y,D_i y).
Translations disappear at s=0. The maps D_i may vary across columns;
their norms need not have the same top polynomial. Lower-degree columns
homogenized with a positive power of s have zero top part. In particular
t^K and y_l*t^(K-1) do, for K>=2.

The conclusion excludes nonzero real words and therefore nonzero
rational or integral candidates. No unknown rational kernel, polynomial
factorization, or vector enumeration is involved. The result does not
apply if a non-invariant top column is added, or to a=0 supporting pencils.

## Prefer the useful support by an exact input query

For a residue group produced by the compact profile procedure, let
y_average be the acquired boundary profile. Before accepting an arbitrary
support, ask for s satisfying

    A(s)>=0,   tau(s)=1,   s dot y_average=0,   a(s)>0.

This uses the same exact small PSD matrix and only k real variables.
Characteristic coefficients and exact real-algebraic feasibility price
the query within the existing quasipolynomial bound. If it succeeds,
positive barycentric weights make the support vanish on every eligible
profile in the group, while the theorem above excludes every actual
nonzero word. The group can be discarded despite its nonempty profile
relaxation.

The invariant-top condition also implies rank(C)<dim(H): otherwise its
top restrictions would contain every pure power, contradicting the same
argument. Thus PSD always forces a>=0 here. If the strict-positive query
fails, the remaining supporting pencils have a=0 and require their own
readout. This is a finite acquired test on each group; no universal
success or global first-minimum coverage is asserted.

## The common-top rational corollary

For K=s*n products of s translates of one fixed norm polynomial P,
all norm-column top parts are proportional to P_0(y)^s. If P_0(y)>0
on every nonzero rational word, the earlier pure-power containment alone
gives

    (x^T G y)^K=c P_0(y)^s.

For nonzero rational x in dimension at least two, choose a nonzero
rational y in its orthogonal hyperplane. Then c=0, contradicting the
nonzero linear form. This proves rational emptiness without requiring
the additional invariant-top structure. The quarter-turn argument is
stronger for the Hermitian norm portfolios and covers varying maps too.

## A compact circle-projected Gram correction

For Hermitian norm columns there is stronger invariance: their top
parts are fixed by every rotation exp(theta*T). Here T is a G-isometric
complex structure, and K is even. Let Pi_0 be the orthogonal projection
of the degree-K symmetric tensor space onto this circle's invariant
subspace. The pure-power projection satisfies

    ||Pi_0 x^K||²=c_K*q(x)^K,
    c_K=binomial(K,K/2)/2^K,

because its squared norm is the average of
<x,exp(theta*T)x>^K=q(x)^K cos(theta)^K. The complementary component
is orthogonal to all top-column tensors. Thus the original PSD pencil
satisfies the quantitative inequality

    v_K(x,t)^T A v_K(x,t)>=a*(1-c_K)*q(x)^K.           (1)

Subtracting a times the complementary top-block projector leaves a
PSD matrix. The quarter-turn-only version has c=1/2; the circle gives
the stronger displayed factor for these norm portfolios.

There is also an explicit replacement Gram for homogeneous q^K. Put
s=x^T G y and u=x^T G T y. Its reproducing kernel is

    K_circle(x,y)=(s²+u²)^(K/2).                       (2)

Indeed the circle average of (s cos(theta)+u sin(theta))^K is
c_K*(s²+u²)^(K/2). Formula (2) is a PSD kernel: its degree-two base is
the squared modulus of the associated Hermitian inner product (equivalently,
the positive circle projection of the canonical degree-two kernel),
and products preserve PSD. Its
diagonal is q(x)^K. It therefore provides an exact Veronese-null Gram
correction, represented by a small degree-two kernel and a power,
without constructing a symmetric-power matrix.

On invariant coefficient columns its dual Gram is exactly c_K times
the canonical dual Gram. This is not 2^(-K/2): tensoring the corrected
degree-two kernel and identifying equal variables changes the induced
dual metric. The coefficient c_K has O(K) written bits and is acquired
exactly; numerical K and all rational output costs remain charged.

For the augmented reference Q^K, replace only its homogeneous x block.
The corrected kernel is

    (s+lambda*t*v)^K-s^K+(s²+u²)^(K/2),               (3)

where (x,t),(y,v) are the two arguments. The first two terms together
are a positive sum of the lower x-degree kernel sectors. Its diagonal
is still Q(x,t)^K. If K_top is the acquired dual Gram of the top parts
F_j(x,0), then the new column Gram is

    K_C_corrected=K_C-(1-c_K)*K_top.                   (4)

For a common-top shifted-norm family K_top is a known rank-one matrix.
The correction is singular on the removed non-invariant top subspace.
Every declared column annihilates that subspace, so quotient it out;
the reference is then positive definite and the closed-image/profile
proof applies unchanged on the quotient.

For real dimension d=2h and even K, the retained dimension is exactly

    N_new=binomial(d+K,K)-binomial(d+K-1,K)
                              +binomial(h+K/2-1,K/2)^2.

The first subtraction removes the homogeneous x block. Its complexified
circle-invariant replacement has holomorphic and antiholomorphic degrees
K/2 each, giving the squared final binomial. This is also its real
dimension. Compute the dimension in binary; no basis of that size is
formed. Replace N by N_new and K_C by (4) in the exact compressed PSD
test and trace tau=N_new*a+Tr(R*K_C_corrected). All columns are supported
on the retained space. Thus this is a direct upgraded profile oracle,
including exact closed-image and integer-boundary acquisition, rather
than only an improved scalar bank bound.

Every old PSD pencil remains valid under this correction: its a is
nonnegative, and on the retained space the reference is unchanged or
increased. The new image cone is consequently a subset of the old one.
K_top is acquired from the unshifted norm/product kernels; the update
and binary dimension count add polynomial written-bit work.

The original a>0 emptiness theorem must NOT be transferred unchanged
to this corrected reference. Its Riesz kernel now uses a projected
pure power, so its possible zero sets differ. These are two separate
operations: positive-reference boundary exclusion for the original
Gram, and a stronger compact Gram for profile/certificate acquisition.

There is a separate corrected-reference theorem for a common positive
top part. Suppose d>=4, x,G,T are rational, and the top columns are
proportional to P_0(y)^s, positive on every nonzero rational y. If an
a>0 corrected PSD pencil vanished at (x,1), its top Riesz containment
would give

    ((x^T G y)²+(x^T G T y)²)^(K/2)=c*P_0(y)^s.

For nonzero rational x choose nonzero rational y in the two rational
orthogonal hyperplanes. Their common kernel has dimension at least
d-2>0. This forces c=0, while y=x gives q(x)^K>0, a contradiction.
Thus this common-top family still has exact rational emptiness readout
after correction. It applies to both corrections in this note because
their homogeneous top blocks agree. It does not cover d=2, arbitrary
real x, or varying-map top polynomials. These are additional hypotheses
of this new argument, rather than an automatic transfer of the earlier
invariant-top proof.

The corrected exclusion also extends to varying E-linear norm-map
tops when E has at least two complex embedding blocks. Every such top
polynomial is invariant under independent phase rotations in those
blocks. For nonzero rational E-module x, each embedding x_sigma is
nonzero. The local positive Hermitian functional
y_sigma -> h_sigma(x_sigma,y_sigma) is therefore onto C.
Choose real y with two local contributions equal to 1 and all others
zero. Rotating only one of the two phases changes
|sum_sigma h_sigma(x_sigma,y_sigma)|^K from 2^K to zero. Thus the
corrected top Riesz polynomial is not in the independently invariant
column span. This proves rational emptiness of an a>0 face for varying
map banks when [E^+:Q]>=2, for both corrected references in this note.
The argument uses real test y but rational x. It does not cover the
Gaussian field, or real x supported in only one embedding block, and
it asserts no uniform quantitative gap.

For the homogeneous product-norm bank with original self-kernel kappa,
the corrected explicit cover test becomes c_K*kappa*B^K<1. It is an
unconditionally acquired improvement to that sufficient test; no
uniformly successful bank or unrestricted SVP algorithm follows.

## Retaining every allowed balanced-degree sector

For K=2m, a product of shifted Hermitian norm polynomials has
holomorphic x-degree at most m and antiholomorphic x-degree at most m.
This gives a stronger augmented correction. At total x-degree j retain
the circle charges with a+b=j and a,b<=m. Their normalized pure-power
mass is

    c_(j,m)=2^(-j) sum_(a=max(0,j-m))^min(j,m) binomial(j,a).

For j<=m this equals one. At j=K it is the earlier c_K. Replace each
x-degree-j reference block by its retained-charge projection divided
by c_(j,m). Every such block has the same diagonal q(x)^j as before.
All declared norm-product columns, constant columns and energy-padding
columns are supported. Hence

    K_C_balanced=sum_(j=0)^K c_(j,m)*K_C_xdegree_j.     (5)

The existing norm/product contraction formulas already acquire these
graded coefficients. When their index ell denotes t-degree, the weight
in (5) is c_(K-ell,m). Weighting by c_(ell,m) would be incorrect.

The active dimension is

    N_balanced=binomial(d/2+m,m)^2.

Indeed its complexified pieces have arbitrary holomorphic and
antiholomorphic degrees a,b between zero and m, with the remaining
degree carried by t. Summing their dimensions separately gives the two
hockey-stick binomial sums. Conjugation pairs the pieces, so the real
dimension equals the displayed complex dimension. The updated exact
profile oracle uses N_balanced and (5), without building this basis.

For a direct compact kernel, write h=s+i*u for the associated Hermitian
inner product. The normalized x-degree-j block is

    [sum_(a=max(0,j-m))^min(j,m)
          binomial(j,a)*h^a*conjugate(h)^(j-a)]
                                   /(2^j*c_(j,m)).

Multiply it by binomial(K,j)*lambda^(K-j)*(t*v)^(K-j) and sum over j.
Each charge kernel is positive Hermitian; conjugate pairs give a real
PSD kernel. Its diagonal is Q^K. All rational weights have polynomial
bit size in numerical K. This supplies the correction as a compact
sum of powers and acquires its dual Gram from existing graded kernels.

For K>=4 this normalized augmented kernel is generally NOT the mth
power of the corrected degree-two augmented kernel: the intermediate
charge weights differ. The homogeneous top kernel remains exactly the
mth power in (2). These normalization distinctions prevent treating
the full augmented dual Gram as a uniform c_K multiple.

The root, critical peer and proof auditor independently checked the
Riesz containment and invariant-top argument. The circle formulas are
also independently checked with the displayed normalization.
The earlier [norm-middle-block audit](NORM_MIDDLE_COMPONENT_CAP.md) and
[norm-polynomial Gram corrections](NORM_POLYNOMIAL_GRAM_CORRECTION.md)
already develop specific null-block and AM--GM/SOS improvements. The
circle kernel is recorded as an additional reusable repository operation;
no mathematical priority claim is made.
No benchmark was run.
