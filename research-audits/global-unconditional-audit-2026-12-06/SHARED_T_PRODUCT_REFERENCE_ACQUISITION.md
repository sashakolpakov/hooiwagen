# A product reference with shared-variable identity projection

The [homogeneous product reference](HOMOGENEOUS_PRODUCT_REFERENCE_ACQUISITION.md)
extends to shifted local norm products by first separating the local
copies of the homogenizing variable. Their contractions are inexpensive.
Before using the resulting Gram on physical polynomials, project out
the exactly acquired identities created by identifying those variables.
This yields a valid positive quotient metric for integer-polynomial
acquisition. It does not assert a uniform shifted scaling factor or
uniform successful relation capture.

## Local balanced-sector contraction

Use E,F,f=2m,R,H and q=sum_sigma q_sigma from the homogeneous note.
Fix s>=1, K=2sm, and a positive rational lambda. A supplied column is

    P_i(x,t)=Norm_(F/Q) g_i(z,conjugate(z),t),

where g_i is real-valued, homogeneous of total degree 2s, and has
holomorphic and antiholomorphic x-degrees at most s separately. A
product of s shifted Hermitian quadratic forms satisfies this promise.
Write

    g_i(X,t)=sum_(k=0)^(2s) g_(i,k)(X) t^k,
    L_(ij,k)=g_(i,k)(Omega partial_X) g_(j,k)(X)|_0,
    Omega=[[0,f H^(-T)],[f H^(-1),0]].                  (1)

The local x-degree is 2s-k. Define the exact balanced-sector factor

    c_(j,s)=2^(-j) sum_(a=max(0,j-s))^min(j,s) binomial(j,a).

The [balanced-degree correction](POSITIVE_REFERENCE_BOUNDARY_READOUT.md)
has diagonal (q_sigma+lambda*t_sigma^2/m)^(2s), supports all these
local columns, and gives the local corrected dual pairing

    A_ij=1/(2s)! sum_(k=0)^(2s)
          c_(2s-k,s) k! (m/lambda)^k L_(ij,k).           (2)

There is one k! for the local t_sigma contraction. Its dual variance
is m/lambda; the x covariance is exactly Omega. Distinct x-degrees
are orthogonal. These observations prove all factors in (2).

## Tensor lift and the diagonal bound

Temporarily give each embedding its own independent variable t_sigma.
Let Ptilde_i be the product of its conjugate local g_i factors in those
variables. On the diagonal t_sigma=t it is P_i. The exact dual Gram
for the scaled tensor-product reference is

    Gamma_lift,ij=Norm_(F/Q)(A_ij)/m^K.                 (3)

The corresponding reference diagonal is

    Rtilde=m^K product_sigma
               (q_sigma+lambda*t_sigma^2/m)^(2s).

After identifying all t_sigma=t, its nonnegative local factors have
sum q+lambda*t^2. AM--GM consequently gives

    Rtilde(x,t,...,t)<=(q(x)+lambda*t^2)^K.              (4)

For every real coefficient vector c, tensor-space Cauchy and (4) give

    (sum_i c_i P_i(x,t))^2
          <=(c^T Gamma_lift c)(q(x)+lambda*t^2)^K.       (5)

The independent t copies are a supplied coefficient lift, not a claim
that the physical variables were originally independent. Two
coefficient tensors can differ while giving the same polynomial after
diagonal substitution. In particular, ker(Gamma_lift) alone need not
find every physical polynomial identity.

## Exact projection of the acquired physical identities

Acquire the canonical physical dual Gram Gamma_can using the
[shared-t contraction](ALL_RANK_HERMITIAN_TENSOR_KERNEL.md):

    Gamma_can,ij=1/K! sum_(a=0)^K a! lambda^(-a)
                    [z^a] Norm_(F/Q)(sum_k L_(ij,k)z^k).

Its kernel is exactly the rational coefficient space of identities
among the physical P_i. Let the columns of U span this kernel. Form

    Gamma_phys = Gamma_lift
       -Gamma_lift U (U^T Gamma_lift U)^+
                           U^T Gamma_lift,              (6)

where the inverse is taken on an exactly rank-selected positive
subspace. This can be implemented by selecting independent lifted
identity columns; no numerical pseudoinverse tolerance is involved.

Let b_i be the Hilbert-space coefficient tensor of Ptilde_i. Formula
(6) is the Gram of the orthogonal projections of b_i onto the
complement of span{sum_i U_ia b_i}. Every physical evaluation tensor
on the common-t diagonal annihilates these identity tensors. Thus
replacing each b_i by its projection leaves every P_i(x,t) unchanged.
Cauchy now proves the stronger bound

    (sum_i c_i P_i(x,t))^2
           <=(c^T Gamma_phys c)(q(x)+lambda*t^2)^K        (7)

for all real c,x,t. Also Gamma_phys<=Gamma_lift as PSD matrices.

Importantly,

    ker(Gamma_phys)=ker(Gamma_can).                     (8)

Indeed, a zero lifted tensor is a physical zero, so
ker(Gamma_lift) is contained in ker(Gamma_can). A coefficient tensor
projects to zero exactly when it lies in the lifted span of U. This
is equivalent to its coefficient vector differing from a vector of U
by an element of ker(Gamma_lift), hence to belonging to U itself.
Equation (8) follows. Thus Gamma_phys is positive definite on the
actual polynomial image quotient; identities are not confused with
small nonzero polynomials.

For a given physical polynomial, (6) is its minimum squared norm over
the affine space of coefficient lifts c+U in the supplied lifted span.
It is not necessarily the minimum over every possible tensor lift or
every Veronese-null correction. Nor is it asserted to be the inverse
Gram of a full (q+lambda*t^2)^K reference completion. All these scope
distinctions leave the exact bound (7) intact.

## Bit cost and integer-polynomial use

The local coefficient support has size (s+1)^O(R). Acquire all L_k
using the existing local contractions; form (2), and take p^2 field
norms for p written columns. Acquire Gamma_can by the original
degree-K norm-polynomial contraction. Rational rank selection and
(6) use p-sized matrices. All coefficient heights are polynomial in
f,R,s, the input heights, and the bit length of lambda. Factorials and
powers charge the numerical K and s. Thus the cost has the same
quasipolynomial regime as the original kernel acquisition: polylog R,
polynomial s, and a written quasipolynomial-size portfolio.

For actual integral words at t=1 and q<=B, integer-valued polynomial
columns obey

    |P(x,1)|^2 <= kappa_phys(P)*(B+lambda)^K.

Hence the exact strict test

    kappa_phys(P)*(B+lambda)^K<1

certifies P=0. Equation (8) provides the correct identities for the
integer image lattice, and the [quotient-LLL operation](ZERO_LOCK_POLYNOMIAL_LATTICE_ACQUISITION.md)
can retain newly proved zeros. This uses actual integrality of the
physical polynomial values, not integrality of arbitrary independent
t_sigma evaluations.

For homogeneous columns only k=0 occurs, so (3) reduces exactly to
Gamma_bal in the homogeneous note. The homogeneous lifted space has
no extra common-t identities, so the projection does not alter that
Gram. At the opposite endpoint the column t^K has lifted squared norm
lambda^(-K), agreeing with its direct physical norm. These are
symbolic normalization checks, not a new execution panel.

No dominance over every previous physical reference is claimed for
general shifted portfolios. What is guaranteed is (7), the exact
physical quotient, and improvement over this supplied unprojected
lift. Uniform useful relation capture remains open.

This note covers the declared norm-product columns and their linear
combinations. Extending a full compact profile with extra columns such
as x_j*t^(K-1) requires explicitly acquired lifted representations and
mixed contractions for those columns. The norm-entry formula does not
silently supply that padding or an exact full profile oracle.

The root, critical peer, and proof auditor independently checked the
normalization, the identity quotient, and its kernel equality. No
benchmark was executed for this extension.
