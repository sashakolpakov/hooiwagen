# An acquired maximum-determinant Gram for real tensor powers

There is an explicit optimal Gram correction on the full real homogeneous
power feature space. Inverse sphere moments acquire it without an SDP,
preserve the norm of every actual power, and maximize the determinant among
all positive Grams with that same polynomial diagonal. Restriction to the
maximal real field, divided-power acquisition, and extension back to the
cyclotomic ring keep logarithmic degree affordable at fixed original rank.

This is a positive construction, not a power-capture theorem. On the saved
constant-profile-six family, even this maximum determinant is too small
for an approximately shortest ambient tensor to pass the original-word
power test. The last section proves that statement for the full feature
module and all positive definite local Gram corrections on it. It does
not cover singular quotients, a changed arithmetic bank, shell-only
identities, or cross-embedding corrections.

The root, Socratic peer, proof auditor and as-of results auditor completed
full saved-text reviews of the construction, arithmetic, costs and scope.
This note contains analytic arguments and source comparisons only. No
mathematical program, fixture, or historical verifier was executed.

## The inverse-moment construction

Let Q be a positive definite real symmetric d-by-d matrix and
q(x)=x^T Q x. Let v_k(x) be the column of all ordinary monomials x^alpha
with |alpha|=k, in a fixed order, and put

    N=binomial(d+k-1,k).

These are also the coordinates of x^(tensor k) in the integral
orbit-sum basis of the invariant tensor module. Let sigma_Q be the
probability measure on q(x)=1 obtained by transporting uniform sphere
measure through Q^(-1/2). Define

    M_Q=integral v_k(x)v_k(x)^T d sigma_Q(x),
    G_*(Q)=M_Q^(-1)/N.                                  (1)

The matrix M_Q is positive definite. A homogeneous polynomial vanishing
on q=1 vanishes everywhere by radial scaling, so a nonzero coefficient
vector has positive squared sphere integral.

The orthogonal group of q acts transitively on q=1 and preserves M_Q.
Consequently v_k(x)^T M_Q^(-1)v_k(x) is constant on that sphere.
Its integral is tr(M_Q^(-1)M_Q)=N. Homogeneity proves the identity

    v_k(x)^T G_*(Q)v_k(x)=q(x)^k                         (2)

for all real x, including x=0.

Suppose that a positive definite symmetric Gram G has the same diagonal
polynomial (2). Integrating gives tr(G M_Q)=1. The positive eigenvalues
of M_Q^(1/2)G M_Q^(1/2) therefore sum to one. AM--GM yields

    det G <= 1/(N^N det M_Q)=det G_*(Q),                 (3)

with equality precisely at G=G_*(Q). Thus (1) is the unique
maximum-determinant correction. The determinant inequality also holds
for positive semidefinite G, but a singular quotient changes the
ambient lattice and is not analyzed by this determinant comparison.

The same proof allows a positive Hermitian G on the complexification,
provided its diagonal on every real v_k(x) is (2): M_Q is real and
tr(G M_Q)=1 still holds. This does not allow arbitrary couplings between
distinct field embeddings.

## Exact moments and written-bit cost

No square root in the definition of sigma_Q must be computed. Write
gamma=alpha+beta and

    R_(d,k)=product_(j=0)^(k-1) (d+2j).

Gaussian moments and radial integration give the exact formula

    (M_Q)_(alpha,beta)
      = gamma! [t^gamma](t^T Q^(-1)t)^k
                         / (2^k k! R_(d,k)).             (4)

Here gamma! is the product of its coordinate factorials. For example,
k=1 gives M_Q=Q^(-1)/d. Formula (4) follows by expanding the Gaussian
moment generating function exp(t^T Q^(-1)t/2), then dividing its
degree-2k moments by E||g||^(2k)=R_(d,k).

For fixed d, coefficient dynamic programming in d variables computes
the needed power through degree 2k using (2k+1)^{O(d)} arithmetic work.
This avoids listing the Gaussian pairings. If Q has entries in a
specified totally real field F and is positive at every embedding,
(4), field inversion and matrix inversion acquire M_Q and G_*(Q)
exactly over F. Every embedding has the preceding positive interpretation.
The factorial and moment denominators have O(k log(k+d+1)) bits;
matrix dimensions, field arithmetic and written input heights are
charged. The resulting bit work and output heights are polynomial in
the field degree, k, N and the written input length, with a fixed
polynomial exponent on that original length.

For later arithmetic set

    g_(d,k)=(det G_*(I_d))^(1/N).

It is a positive algebraic number used in bounds; its numerical
evaluation is unnecessary. Functoriality under a real change of
coordinates and the determinant of a symmetric power give

    det G_*(Q)=g_(d,k)^N (det Q)^(kN/d).                 (5)

The exponent kN/d=binomial(d+k-1,d) is an integer. Equations (1)--(5)
are invariant under the initial choice of coordinate basis.

## Acquiring the actual module over the real field

Let K=Q(zeta_(2n)) have dyadic degree n>=2, let F=K^+ have degree
m=n/2, and write R=O_K and O=O_F. Let L be an actual projective
R-module of rank r with positive Hermitian form H, given in original
integer coordinates. Its ordinary squared norm is

    q_L(x)=Tr_(F/Q)(H(x,x))/m.

Restrict scalars to O. The same module has rank d=2r over O. The
real symmetric F-form Q_0 associated with Re H has Q_0(x)=H(x,x).
For a supplied totally positive h in F use Q=Q_0/h in (1).

Acquire the invariant module

    Gamma=Gamma_O^k L=(L tensor_O ... tensor_O L)^(S_k).

Its rank over O is N. The original integer basis generates L over O.
The corresponding surjection O^D to L, D=nr, splits because L is
projective. Taking tensor powers of a section and restricting to
invariants proves that the source orbit-sum generators map onto Gamma;
no averaging by 1/k! is required.

The existing divided-power dynamic program processes those original
generators, retaining all layers through k and compressing each actual
coefficient module by integer HNF. Its multiplication rule is

    E_alpha E_beta
        = product_i binomial(alpha_i+beta_i,alpha_i)
                                              E_(alpha+beta).

The total feature dimension is binomial(d+k,k). Thus acquisition has
polynomial work in D, n, k, that dimension and written input bits.
It requires no principal ideal generator or unpriced recovery of a
free O-basis. The original module indices are retained.

Extend this acquired module back to R:

    T_k=R tensor_O Gamma.                               (6)

The integral basis R=O direct-sum zeta O makes (6) explicit from Gamma
and its zeta multiple. Its rank over R is N. Extend G_*(Q) to its
Hermitian metric over K, followed by normalized trace. The original
powers enter through Gamma, and (2) gives

    q_(T_k)(x^(tensor k))
           = average_sigma (H(x,x)_sigma/h_sigma)^k.    (7)

The single scalar zeta on (6) is an integral isometry with nth power
-I. This is the source marking; it is not the diagonal action zeta^k
on all tensor legs. The Gram is generally rational, so clear one
positive integer denominator before a published marked-lattice call
and undo that scalar afterwards. This preserves every approximation
ratio. All coefficient, metric and normal-form heights are polynomial
in the charged dimensions, k and written input bits.

At fixed r and k=O(log(2n)), both N and binomial(d+k,k) are
polylogarithmic in n. The existing marked approximation source at this
auxiliary ring rank therefore has quasipolynomial dimension cost and
a fixed polynomial exponent on original written-bit length.

For an explicit proposed power, try a nonzero diagonal coordinate,
factor X^k-D over K, reconstruct the other coordinates from the mixed
entries, and check every monomial coordinate. Require the recovered
vector to lie in F^d and then in the ACTUAL original integer lattice.
These are exact tests, including on false candidates. The numerical
degree k and every written coordinate are charged.

If the original Gram is integral, average(h)<=B for fixed integer B,
and a passing original-word power has energy at most A_k^2 with
A_k=11nN, choose k by

    B^k n A_k^2 < (B+1)^k.                              (8)

The first such k is O_(B,r)(log(2n)). Positivity in (7) gives
q_L(x)<=B(nA_k^2)^(1/k)<B+1, hence q_L(x)<=B. A true-profile word
H(x,x)=h supplies a norm-one tensor. The construction and this
conditional readout are unconditional operations; a source output is
not thereby guaranteed to be an original-word power.

## The real-order determinant factor

The arithmetic normalization in (6) matters. In the normalized trace
metric on O the integral basis

    1, zeta^j+zeta^(-j), 1<=j<m,

is orthogonal, with squared lengths 1,2,...,2. Thus

    delta_F=det Gram(O,Tr_F/m)=2^(m-1).

In any F-coordinate chart let a be the determinant ideal of L as an
O-module, and let G_L be its original ordinary Gram. Then

    det G_L=delta_F^d Norm_F(det Q_0) Norm_F(a)^2.

Put Delta_L=(det G_L)^(1/(md)), a squared determinant scale. The
determinant ideal of Gamma is a^(kN/d). Applying (5), including the
ideal covolumes, gives its ordinary squared determinant scale over O:

    Delta_O(Gamma,G_*)
       =g_(d,k) Delta_L^k delta_F^((1-k)/m)/GM(h)^k.

Extending to R squares the determinant after removing the N copies
of the real trace determinant. Equivalently,

    det G_(T_k)=(det G_Gamma/delta_F^N)^2,

so the FINAL ordinary squared determinant scale is

    Delta_K(T_k,G_*)
       =g_(d,k) Delta_L^k delta_F^(-k/m)/GM(h)^k,        (9)

where GM(h)=Norm_F(h)^(1/m). This includes fractional and nonfree
modules through their determinant ideals. In particular, an ordinary
unimodular source has Delta_L=1. Omitting the real-order factor would
overstate the tensor determinant exponentially in k.

## A finite bound in real rank four

For d=4, let H_k=diag(k!/alpha!) be the inherited orbit-sum Gram for
Euclidean real powers. Its diagonal polynomial is ||x||^(2k), and

    (det H_k)^(1/N)<=4^k.

For a real symmetric order-k tensor S and a standard real Gaussian g,
Wick pairing groups the terms by the number j of internal pairs on
each side:

    E <S,g^(tensor k)>^2
       = sum_(j=0)^floor(k/2)
           [k!^2/(2^(2j)(j!)^2(k-2j)!)]
                                  ||Tr^j S||^2.

Every term is nonnegative; the j=0 term is k!||S||^2. Dividing by
E||g||^(2k)=2^k(k+1)! gives the sphere covariance inequality

    H_k^(1/2) M_I H_k^(1/2)
                  >= I/[2^k(k+1)].

Consequently (1) yields the exact sufficient bound

    g_(4,k)<=8^k(k+1)/N,
    N=binomial(k+3,3).                                 (10)

This uses positive contractions rather than an asymptotic entropy
estimate. The fractional powers in the proof are conceptual only;
(4) acquires the rational corrected matrix without them.

## All positive full-bank corrections still refuse the six example

Use the existing free, even unimodular rank-two family whose entire
minimum shell has constant Hermitian profile six. Its existence and
shell statement come from the norm-six neighbor construction; no
sample is acquired here. Take dyadic n>=128 and the real power bank
(6), so d=4 and ordinary dimension is nN.

Allow ANY positive definite embeddingwise Hermitian Gram correction
on this SAME full module that preserves (7) for every real original
power, not just the MAXDET correction. By (3) and (9) its squared
determinant scale is at most

    g_(4,k) delta_F^(-k/m)/GM(h)^k.

For each supplied totally positive h with average(h)<=6, take one
valid A-approximate shortest tensor, A=11nN. Apply the exact power,
original-membership and E<=A^2 tests, where E is its corrected energy.
Choose k by (8) at B=6. If the rule accepted, its original word would
have energy at most six and therefore profile exactly six. Hence

    E=6^k average(h^(-k))>=1,
    GM(h)^k>=6^k/A^2.                                 (11)

The first inequality is Jensen; the second follows from AM--GM and
the acceptance energy bound. Write delta_root=delta_F^(1/m).
Hermite's bound in dimension nN, the valid approximation guarantee,
(9)--(11) instead give

    E <= A^4 nN g_(4,k)/(6 delta_root)^k
      < (k+1)/n [49/(27 delta_root)]^k.                (12)

Here (8) gives nA^2<(7/6)^k. The factor nN in the first line is the
ORDINARY dimension, not the ring rank N.

Since n>=128 in particular implies n>=16,

    delta_root=2^(1-2/n)>=2^(7/8)>11/6,
    49/(27 delta_root)<98/99.

For every k>=1, comparison with a geometric sum gives
(k+1)(98/99)^k<99. Thus (12) is less than 99/n<1, contradicting
(11). EVERY profile branch refuses on every valid approximate-shortest
output of this specified processor. Repetition of the same guarantee
cannot supply a passing pure power.

This is stronger than failure of one chosen corrected matrix: it
includes the unique MAXDET Gram and all positive definite local
corrections preserving the full real-power diagonal on (6). It does
not include a singular metric followed by quotienting, a different
arithmetic image/value module, corrections that preserve only a
specified shell, cross-embedding couplings, later source rows, higher
tensor shells, or another original-word readout. It is not a
complexity lower bound for tensor algorithms or exact SVP.

## Prior operations and the remaining use

The inverse sphere-metric idea is prior. [Mixed-form descent](../../MIXED_FORM_DESCENT.md)
already equips a mixed polynomial coefficient space with N times its
sphere L2 metric and proves its constant reproducing diagonal by
transitivity. The construction here is its primal inverse-moment
counterpart on the full real homogeneous feature space, together with
the elementary exact maximum-determinant characterization and the
real-order extension accounting.

The [tensor certificate route](../../TENSOR_CERTIFICATE_ROUTE.md)
supplies the integral orbit-sum convention, and the
[divided-power supplier](DIVIDED_POWER_Q_ORDERING_VALUE_ACQUISITION.md)
supplies acquisition from original generators without a large source
tuple expansion. [Real-field frame cuts](../../FIXED_RANK_REFLECTION_CUTS.md)
already use the O-to-R extension. The real integral trace basis above
is recorded in the [ideal-class minimum analysis](../../IDEAL_CLASS_MINIMUM.md).
Existing [norm-polynomial Gram corrections](NORM_POLYNOMIAL_GRAM_CORRECTION.md)
and [circle-projected corrections](POSITIVE_REFERENCE_BOUNDARY_READOUT.md)
give other exact positive constructions, including singular supports.

The benchmark is the [norm-six neighbor family](../../INDECOMPOSABLE_NORM_SIX_NEIGHBORS.md).
The preceding [balanced-tensor audit](BALANCED_TENSOR_WEAK_WORD_READOUT.md)
proves the holomorphic invariant-power and actual-value-span refusal.
The present note acquires the best determinant for a larger real
positive Gram family and shows exactly why that correction alone does
not repair its approximate-shortest-output rule. It leaves useful
arithmetic changes, singular supports and same-word contractions as
distinct operations requiring their own acquisition and readout proof.
