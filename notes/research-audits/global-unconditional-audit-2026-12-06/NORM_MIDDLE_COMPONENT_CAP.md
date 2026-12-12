# A shared middle component caps the proposed fixed-Gram norm orbit

This is a limitation of the proposed fixed symmetric-tensor Gram test. It is
not a limitation of all Veronese corrections, typed proof circuits, or norm
polynomials. It was found before executing the proposed I193 orbit test.

Use the marked rank-one notation of
[GLOBAL_NORM_TENSOR_KERNEL.md](GLOBAL_NORM_TENSOR_KERNEL.md). Let g=det G and
P0(x) be the degree-n orbit determinant. In the metric q(x), its exact squared
dual tensor norm is

    kappa0 = n^n / (n! g).

For Q(x,t)=q(x)+lambda t², the homogeneous components with different t-degrees
are orthogonal. Consequently, at total degree 2n,

    ||P0(x)t^n||_*² = kappa0 / (binom(2n,n) lambda^n)
                   = C lambda^(-n),
    C = n! n^n / ((2n)! g).                              (1)

Consider centered norm differences

    A_u(x,t) = P_u(x,t) − P0(x) − P_u(0,1)t^n + t^n,
    F_u(x,t) = P0(x) A_u(x,t).

For u in (1−J)L, P_u(0,1) is even, so A_u and F_u are odd on the primitive
coset at t=1. Centering removes the two endpoint components of the translated
norm and then adds t^n. Every F_u therefore has exactly the same component
P0(x)t^n of bidegree (n,n). The other components have t-degree less than n.

If a fixed-Gram certificate has nonnegative weights a_u and

    H_(2n)(Q) − sum_u a_u c_(F_u)c_(F_u)^T >= 0,

restrict it to this common tensor block. The rank-one Schur condition and (1)
give

    sum_u a_u <= lambda^n / C.                           (2)

At t=1 the resulting lower bound on q can thus be no larger than

    (sum a_u)^(1/(2n)) − lambda
      <= sqrt(lambda) C^(-1/(2n)) − lambda
      <= C^(-1/n)/4
      = g^(1/n)/4 * ((2n)!/(n! n^n))^(1/n)
      <= g^(1/n)/2.                                    (3)

The last inequality follows because each factor in
(2n)!/(n! n^n)=prod_(j=1)^n(1+j/n) is at most two. In particular, this
fixed-Gram family cannot reach the ordinary determinant floor g^(1/n).
Changing the sign of the added t^n in some A_u does not help: restricting
the sum of outer products uses the squared signs and yields the same bound.

## The proposed circulant test has a direct negative witness

For the 2n shifts u_j=(1−J)J^j c with a public cyclic anchor c, write K for
their dual Gram. Its t-degree-n summand is

    K^(n)=C lambda^(-n) 11^T,

and each other t-degree summand is positive semidefinite. The proposed strict
matrix at threshold B is

    M=2n I − (B+lambda)^(2n) K.

Its quadratic form on 1 is bounded above by

    1^T M 1 <= (2n)² [1 − C (B+lambda)^(2n)/lambda^n].    (4)

Since (B+lambda)²/lambda >= 4B for B>=0,

    C (B+lambda)^(2n)/lambda^n >= C(4B)^n >= (2B)^n/g.

For the intended canonical I193 input, g=1 and B=2. The last lower bound
is 4^n, for every positive lambda. Thus M is not positive definite at any
lambda; no field-kernel computation or SDP is required to reject this
particular proposed panel mathematically.

The same issue already affects the uncentered P0(P_u−P0+t^n) orbit: its
common middle component has coefficient P_u(0,1)+1. On the fixed shift orbit
this is one common odd nonzero integer, which only strengthens (2).

## What remains open

This argument restricts an inherited tensor Gram to a monomial block. A
Veronese-null correction may change that block while compensating in other
blocks, so (2) must not be extended to arbitrary corrected Gram certificates.
Local identities among P0², P0 A_u and A_u² are one legitimate way to test
that freedom, with the global norm-kernel operation pricing their pairings.
Already at n=1, q=g x² and F=xt give the exact correction

    (g x²+lambda t²)² − 4g lambda (xt)² = (g x²−lambda t²)².

At lambda=g, it certifies q>=g on odd x with t=1, whereas the inherited
Gram ceiling in (3) is g/2. Thus the correction freedom really can remove
this particular common-component cap; it is not only a formal possibility.
No successful corrected portfolio for the proposed higher-degree input or
uniform coverage theorem is asserted.
The obstruction concerns this explicit portfolio, not certificate tensoring
as a whole and not exact SVP complexity.

## Independent check of the next restricted null family

There is also a cap for adding only the rotated local null blocks
P0² A_u²−F_u², where F_u=P0 A_u. Let their real parameters be z_u and the
positive certificate weights be a_u; put Z=sum z_u and S=sum a_u. The middle
block and the pure-x/pure-t block respectively force

    S <= Z + lambda^n/C,
    |Z| <= 2lambda^n/sqrt(A),
    A = 2^n n^(2n)/((2n)! g²).

The first inequality follows because the null block adds z_u to the F_u
diagonal. For the second, the two extreme columns are P0² and t^(2n), with
dual squared norms A and lambda^(-2n); their off-diagonal update is −Z/2.
The argument does not require the z_u to be equal. Hence the same optimization
as above gives an energy ceiling

    (1/C+2/sqrt(A))^(1/n)/4.

For n>=4 this is at most g^(1/n)/2. Indeed

    (2n)!/(n! n^n) <= 2^n−2^(n−1)/n,
    2/sqrt(2^n n^(2n)/(2n)!) <= 2,
    2^(n−1)/n >= 2.

These are necessary bounds for this specified null family, not arbitrary
Veronese corrections. The larger compact AM–GM construction in
[NORM_POLYNOMIAL_GRAM_CORRECTION.md](NORM_POLYNOMIAL_GRAM_CORRECTION.md)
recovers the determinant floor using broader correction freedom.

The Gaussian case also distinguishes the two freedoms concretely. At
n=2, lambda=1, the columns q²,t⁴,qt² have dual Gram diag(8/3,1,1/3).
A single null pencil AB−C², with off-diagonal entries −z/2 and C diagonal z,
allows a subtracted weight w only when

    |z| <= sqrt(3/2),   w <= 3+z.

Its exact maximum is 3+sqrt(3/2). The weight16 Gaussian identity in the
correction note uses a larger polynomial Gram representation and is not
attainable in that single pencil. Its lambda=1/2, weight21/20 example stays
within the corresponding pencil bound.
