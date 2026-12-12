# Explicit sparse tensor equations for integer measurement intervals

This is a positive construction with numerical degree charged. High-degree
nonhomogeneous sparse polynomials can always certify bounded integer
measurements. The obstruction is therefore not the existence of any passing
equation. The resulting affine-fiber readout must still be priced.

## A one-measurement certificate with a uniform strict margin

Let the original lattice have positive rational Gram G and let a be a
nonzero integer row, so a(x) is an integer on every original integer word.
Put nu=a G^-1 a^T. For a cap B choose an integer m>=1 with m^2>=B nu,
and put d=2m+1. Define the rational polynomial

    f_a(x)=binomial(a(x)+m,d)
          = product_(k=-m..m)(a(x)-k) / d! .             (1)

It is integer-valued on the entire original lattice, including negative
measurements. Its degree is d, and its arithmetic circuit has d affine
factors. No individual-factor normalization replaces this full product.
If a is primitive, its full integer value ideal is Z: the value at a(x)=m+1
is one. Without primitivity its value ideal is a nonzero subideal of Z;
integer-valuedness alone is enough for the following strict gate.

For real t in [0,d-1], write t=j+u, 0<=j<=d-2 and 0<=u<=1. Bounding
the factors on either side of the two nearest roots gives

    |product_(k=0..d-1)(t-k)| / d!
      <= u(1-u) (j+1)! (d-j-1)! / d!
      = u(1-u) / binomial(d,j+1)
      <= 1/(4d).                                      (2)

The endpoints are covered by the same bound. Cauchy--Schwarz gives
|a(x)|<=sqrt(B nu)<=m throughout the real ellipsoid x^T G x<=B.
Thus (2) is an explicit strict whole-ball certificate, with no numerical
sign decision, sampling, or expanded tensor Gram. At an original integer
word through the cap, f_a(x) is an integer of magnitude less than one,
so it is zero.

This does not conflict with the degree preflight for homogeneous or general
small-measurement gates: the degree here grows with sqrt(B nu). In particular
it is not bounded independently of the geometry of the supplied measurement.

## Combining sparse equations without branching over their roots

Supply M nonzero integer rows a_1,...,a_M and choose a common integer m>=1
such that

    m^2 >= B max_j(a_j G^-1 a_j^T),
    16(2m+1)^2 > M.

The single polynomial

    F(x)=sum_(j=1..M) binomial(a_j(x)+m,2m+1)^2          (3)

has degree 4m+2 and is nonnegative and integer-valued on original integer
words. Its supremum on the real cap ellipsoid is at most
M/[16(2m+1)^2]<1. Therefore it is a certified zero equation on all
through-cap words. Each summand uses only one real measurement and a
repeated product of affine factors; after acquiring the measurements the
sum is represented by a circuit with O(Mm) arithmetic operations. Evaluating
dense original rows adds O(MN), for O(M(N+m)) in total. This construction retains divisibility
arising from tensoring before normalization: d! divides every complete
univariate product on the source.

Over the real numbers, F=0 is exactly the simultaneous condition

    a_j(x) in {-m,-m+1,...,m} for every j.               (4)

No cancellation can introduce extra real zeros because (3) is a sum of
squares. If the rows span the full original real space, this is a finite
real locus, with at most (2m+1)^N points for a chosen independent N-row
subsystem. The compressed equation does not enumerate or solve that locus.
In particular finite polynomial rigidity by itself supplies no
quasipolynomial readout bound.

The supplied-row heights, numerical m and all output coefficient heights
are charged. Exact rational linear algebra computes the dual norms.
Expanded univariate coefficients have polynomial height in m and the
written input height; a circuit avoids expansion across original variables.
This is a quasipolynomial construction when M and m have the required
quasipolynomial numerical bounds. No uniform acquisition of such a small-m
full measurement frame is asserted for an arbitrary original lattice.

## What conditioning on one root actually costs

For primitive a, an attained branch a(x)=k can be written
x=x_k+H z, where x_k is an original integer word and the columns of H
are a saturated integer basis of ker(a). Bezout/HNF supplies both with
polynomial written height. Its exact objective is

    (x_k+H z)^T G (x_k+H z).

For k!=0 this is an affine closest-vector problem of ordinary dimension
N-1, with its linear term retained. For k=0 it is the corresponding
homogeneous shortest-vector problem, with zero excluded. These branches
need not be modules over the original cyclotomic field. Applying scalar
isometries to (1) preserves the certificate margin, but does not by itself
bound the joint root assignments or acquire their minimum-energy lifts.

## Link to the degree-32 transfer computation

The already acquired original embedding B_0 has 193 B_0 integral and the
perturbed metric is B_0^T(3I+T+T^T)B_0. Since 3I+T+T^T>=I, the incumbent
nine implies |(B_0 x)_j|<=3. Choose the 32 integer rows of 193 B_0,
m=579 and d=1159. Formula (3) is then a compact degree-2318 certified
equation. Its real zeros are precisely the coordinate box with
193(B_0 x)_j integral and |(B_0 x)_j|<=3.

These are larger sets than the original ideal lattice; original-word
integrality and ideal membership remain essential. The
[nearest-neighbor transfer](NEAREST_NEIGHBOR_UNITARY_IDEAL_TRANSFER.md)
prices the actual membership syndrome and local metric on that box.
This identifies a concrete compatible pair: a sparse high-degree
certificate bounds the finite locus, and a proved finite-state transfer
reads it out. The numerical index in that transfer is not uniformly
quasipolynomial in arbitrary binary inputs.

The separate [single implementation](unary-nearest-neighbor-transfer/README.md)
subsequently completed and independently certified exact squared minimum
eight. It traversed all 64 contexts and checked 5,193,757 transitions,
with 6.582699 seconds of new outer time including both compilations and
verification. The displayed binomial polynomial was proved symbolically;
the implementation solves the corresponding box directly and does not
claim to have expanded or evaluated that polynomial.

This note is an analytic derivation. No candidate arithmetic, source import,
fixture construction, seal, compilation, or mathematical run accompanied it.
The peer completed independent full-text review of the endpoint bound,
primitive-only unit value ideal, sum-of-squares strictness, real zero locus,
affine branch objective, numerical-degree pricing and transfer connection.
The independent experiment auditor also completed full-text review: see
[INTEGER_INTERVAL_TENSOR_INDEPENDENT_AUDIT.md](INTEGER_INTERVAL_TENSOR_INDEPENDENT_AUDIT.md).
