# Independent audit: powered convex coefficient acquisition

The powered coefficient search is a valid, priced operation in a declared
polynomial lattice. It does not require guessing a coefficient-size bound.
It does not prove that a small span contains a successful certificate for
every original lattice input.

## Convexity and acquisition

Take u Gaussian-integer-valued holomorphic norm polynomials of the same
local degree k at each of m independent complex blocks of dimension R.
Quotient their written Gaussian integer coefficient lattice by exact
physical polynomial identities. In fixed real integer coordinates of rank
q<=2u, P_c is injectively linear and its first product-Fock norm is
kappa_1(c)=c^T Gamma c, with rational positive definite Gamma.

For numerical integer d>=1 and D_j=binomial(j+R-1,j),

    F_d(c)=||P_c^d||^2=D_(kd)^m E |P_c|^(2d).

Each integrand is convex in the real coefficients. Integration proves global
convexity; exact contraction gives a rational homogeneous polynomial of degree
2d. Injectivity implies positivity away from zero. Physical identities,
rather than all known lattice zeros, are the correct initial quotient.

Expansion over u complex columns uses binomial(d+u-1,u-1) products.
Pairwise local contractions and real-coordinate substitution acquire F_d
in (d+1)^O(u) (kd+1)^O(R) times polynomial field/bit work. Realification may
increase the real monomial count to (2d+1)^q, already included. Numerical
degree, factorial growth, rational denominators and output bits are charged.

## Bounded exact integer acquisition

Jensen gives

    F_d(c)>=D_(kd)^m (kappa_1(c)/D_k^m)^d.

For B>0, F_d(c) B^(kdm)<1 therefore implies
kappa_1(c)<D_k^m/B^(km). This containing rational coefficient ellipsoid
is independent of d. Its squared Euclidean radius is at most
(D_k^m/B^(km))*trace(Gamma^-1), with polynomial logarithmic height.

Clear denominators so H(c)=A F_d(c) B^(kdm) has integer coefficients and
A is a positive integer. The strict integer test is exactly H(c)<=A-1.
Nonzero c is covered by q convex branches c_j>=1, using evenness under
c->-c. Add an explicitly enlarged bounding ball. Weak integer inequalities
can be converted to strict polynomial inequalities with the same integer
solutions, so boundary-only integer points cause no gap.

Hildebrand--Koppe, Theorem 1.1(a), supplies the required bounded quasiconvex
integer minimization algorithm. Its time is
s(r l M D)^O(1) 2^(2q log2(q)+O(q)), with numerical degree D, monomial count
M, coefficient bit bound l and region-bound bit length r explicit. It needs
no extra separation or nonlinear optimization oracle.
[Primary paper](https://arxiv.org/pdf/1006.4661).

For polylogarithmic u,R and quasipolynomial numerical d,k this gives the
claimed structural quasipolynomial bound, with height/output factors charged.
A polynomial-size full bank with q polynomial in n does not meet that bound.
Exponentially small margins in original input height cannot be treated as a
free degree choice.

## Exact closure and its scope

Let M be a primitive known-zero sublattice of the fixed coefficient lattice.
Choose an integer unimodular completion and retain all integer coordinates,
requiring one tail coordinate to be positive. At most q-rank(M) branches
cover every coefficient outside M up to sign. Any passing word is a new
zero; saturate the enlarged rational span and repeat. There are at most q
rank increases.

Every newly found original coefficient lies in the same Jensen ellipsoid.
Store these bounded vectors and the initial known-zero rows in original
coordinates, then recompute saturation/HNF from that list. Hadamard and
normal-form bounds keep bit heights polynomial, without repeated height
exponents. A primitive saturated basis row need not itself pass F_d: it is
valid because an integer multiple differs from already proved-zero rows.

This exhausts passing INTEGER lifts for the original F_d metric. It is not
automatically the continuous Schur quotient of the earlier quadratic
zero-lock operation, whose head coefficients may be arbitrary rationals or
reals. A stronger mixed-variable projection needs a separate acquisition
theorem. The integer closure is sound with this distinction retained.

## Uniform approximation of the best pointwise polynomial

Let C(c) be the sharp global continuous pointwise constant of P_c, and put

    lambda_infty=min_(c in Z^q, c!=0) C(c),
    lambda_d=(min_(c in Z^q, c!=0) F_d(c))^(1/d).

Both minima exist: C(c)>=kappa_1(c)/D_k^m is coercive on integer coefficients.
The product-sphere inequalities are uniform in c, so

    lambda_infty <= lambda_d <= D_(kd)^(m/d) lambda_infty.

An exact F_d minimizer is an acquired multiplicative approximation to the
best continuous pointwise certificate in this integer span. This is stronger
than evaluating proposed coefficients. The convergence factor and degree
cost are explicit, but supply no uniform strict gap at the original lattice
threshold. The optimized object is a polynomial coefficient norm, not SVP
on the original input lattice.

No numerical experiment or frozen artifact was changed for this audit.

## Affine and unequal-degree global-sphere extension

The global-sphere version also checks. Let N=mR and let P be holomorphic
of total degree at most L on the actual q-ball, where q=(1/m)sum h_sigma
and B>0. On its boundary the whitened complex radius is sqrt(mB).
Homogeneous holomorphic degrees are orthogonal; the reproducing-kernel
diagonal for degrees zero through dL is

    D_d=sum_(j=0)^(dL) binomial(N+j-1,j)=binomial(N+dL,dL).

Cauchy in that space and the holomorphic maximum principle yield

    C_B(P)^d <= D_d E_sphere |P|^(2d) <= D_d C_B(P)^d.

The middle expression is a convex rational polynomial in real coefficient
variables. Jensen confines every passing coefficient to the positive
base-mean ellipsoid E|P|^2<1. Its kernel is exactly polynomial identity:
a holomorphic polynomial zero on the entire sphere is identically zero.
No added homogenizing variable or artificial augmented ball is required.

For local homogeneous parts f_j,g_j and normalized degree-j Fock pairing,
put A(t)=sum_j j!<f_j,g_j>t^j. The coefficient of t^ell in
Norm_(E/Q(i))(A(t)) is the unnormalized global differential contraction
at degree ell. Its sphere mean contribution is precisely

    [t^ell]Norm(A(t)) * (mB)^ell * (N-1)!/(N+ell-1)!.

The factorial j! is necessary for correct degree-allocation weights.
Sum the contributions and apply the declared Gaussian normalizers and
mixture coefficients. Norm interpolation has numerical degree at most mkd;
the existing sparse expansion/local contraction costs still apply.
Integrality on an affine coset is a separate value-ideal assertion. Uniform
capture and strict margin remain separate from this enlarged operation.

## Nonholomorphic ball extension: independent check

The further extension to arbitrary complex-valued REAL polynomials is valid.
Let v=2N, and project the uniform unit sphere in R^(v+2) onto its first v
coordinates. The marginal density is proportional to
(1-|x|^2)^((2-2)/2), hence is exactly uniform on the real unit ball. This
uses two discarded real coordinates; discarding only one would give a
different measure. Scale the first coordinates to the actual q-ball.

Restrictions of ambient real polynomials of degree at most T to that sphere
have dimension

    M_T=binomial(v+2+T,T)-binomial(v+T,T-2),

where the second term is zero for T<2. Indeed the vanishing ideal is
generated by sum X_i^2-1, and its degree-at-most-T kernel consists precisely
of that quadratic times degree-at-most-(T-2) polynomials. The orthogonal
evaluation kernel of this finite space is rotation invariant, hence has
constant diagonal. Integrating the diagonal gives its dimension M_T.
This argument also holds for the complexification of the real space.

Lift any real-variable complex polynomial P by ignoring the last two sphere
coordinates. Projection reaches the whole ball, so the supremum of |P|
on the sphere equals its ball supremum. Cauchy in the degree-dL space gives

    C_B(P)^d <= M_(dL) E_ball |P|^(2d) <= M_(dL) C_B(P)^d.

No maximum principle or holomorphic assumption is used here. The coefficient
functional is convex because every integrand is the 2d power of the norm of
a real-linear scalar map. Its mean Gram has exactly the physical identity
kernel because a polynomial zero almost everywhere on a ball is identically
zero. Jensen again bounds all passing integer coefficients by the fixed
ellipsoid E_ball |P|^2<1. The preceding exact integer-convex acquisition and
fixed-coordinate closure proofs therefore apply.

For the claimed compact implementation, take local polynomials
f(z,bar(z)) and g(z,bar(z)). Form f times the complex conjugate of g; this
conjugates coefficients AND interchanges z with bar(z). In the linear-first
metric h=z^T H bar(z), standard complex-Gaussian covariance is
E[z_i bar(z_j)]=(H^(-T))_ij. Pair equal holomorphic and antiholomorphic
degrees locally by Wick contraction and put the degree-(j,j) expectation
into coefficient t^j of A(t). Unbalanced local terms integrate to zero.

For columns that are relative norms of these local polynomials, independent
embedding Gaussian expectations multiply. Thus [t^ell]Norm_(E/Q(i))(A(t))
is the full Gaussian moment at balanced global degree ell. Passing from
Gaussian measure to the UNIFORM COMPLEX BALL of radius sqrt(mB) multiplies
it by

    (mB)^ell * N!/(N+ell)!.

For example a standard complex Gaussian monomial z^alpha bar(z)^alpha has
expectation alpha!, whereas the ball expectation is
alpha! (mB)^|alpha| N!/(N+|alpha|)!. This directly verifies the factorials
and distinguishes the ball formula from the earlier sphere formula.

If each local factor polynomial has total real-variable degree at most k,
then local products in P^d have degree at most kd. Wick's balanced index is
at most kd, and the relative norm polynomial has degree at most mkd.
Local coefficient/moment dynamic programs cost (kd+1)^O(R); sparse mixture
expansion adds (d+1)^O(u). No full polynomial expansion in all m embedding
blocks is required. Exact denominators, numerical degrees and output heights
are charged as before.

Two limitations remain essential. Generic nonholomorphic local polynomials
need separately verified integer-valued normalizers: the linear-factor
value-ideal theorem does not automatically supply full primitive division.
Also the separate local coefficient pairings A_j need not be positive
semidefinite. The positive integrated ball Gram is sufficient for convex
acquisition, but does not justify applying a leafwise tensor/JL construction
to each A_j without a new positive-feature representation. There is no
automatic powered Schur-projection claim.
