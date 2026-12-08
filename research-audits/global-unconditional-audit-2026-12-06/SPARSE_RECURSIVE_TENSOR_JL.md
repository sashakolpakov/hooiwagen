# Sparse subsets and recursive tensor Johnson--Lindenstrauss maps

One can sketch all small-support combinations of a fixed tensor dictionary
without expanding its ambient tensor space. This permits distinct factors
at different leaves, complex coefficients, and adaptive searches within
the fixed dictionary. The dense construction has polynomial dependence on
tensor depth. It does not assert universal lattice certificate capture.

## A finite-random-bit recursive construction

Let T_1,...,T_P lie in a complex tensor product of h Hilbert spaces, the
a-th leaf having written dimension D_a. Each column is a supplied simple
tensor T_j=t_(1j) tensor ... tensor t_(hj). Fix 1<=t<=P and
0<epsilon,delta<1/2. There is a random complex-linear map S into C^K such
that, with probability at least 1-delta,

    (1-epsilon)||sum c_j T_j||^2
      <= ||sum c_j S T_j||^2
      <= (1+epsilon)||sum c_j T_j||^2                  (1)

simultaneously for every coefficient vector supported on at most t columns,
where

    K = O(h^2 epsilon^(-2)
          [t log(eP/t) + log(h/delta)]).                (2)

Take K to be a perfect square, increasing it by at most a constant factor.
At each leaf apply an independent K-by-D_a sign matrix divided by sqrt(K).
At every internal node of a binary tree, tensor its two K-vectors and apply
a new independent K-by-K^2 sign matrix divided by sqrt(K). For h=1 there
is just the leaf map. There are 2h-1 maps. Every matrix is rational,
all randomness is a finite list of independent bits, and the composition
defines one linear map on the entire ambient tensor product.

Applying it to P columns uses at most

    O(P [K sum_a D_a + h K^3])                         (3)

arithmetic operations, plus matrix-generation cost of the same order without
the P factor. The K^2 intermediate products are materialized; the product
of all D_a is never materialized. This dense version prioritizes a proved
budget over optimal constants or input-sparsity time.

## Why intermediate compression prevents exponential degree loss

For any fixed complex matrix Y and an independent sign matrix A with K rows,

    Pr[ | ||AY/sqrt(K)||_F^2 - ||Y||_F^2 |
          > eta ||Y||_F^2 ] <= 2 exp(-c K eta^2),       (4)

for 0<eta<1, independently of the number of columns of Y. Put B=Re(YY*),
a real PSD matrix with trace ||Y||_F^2. The squared norm is a quadratic form
in all K independent sign rows, with matrix diag(B,...,B)/K. Its squared
Frobenius norm is at most ||Y||_F^4/K and its operator norm at most
||Y||_F^2/K. Apply [Rudelson--Vershynin, Theorem 1.1](https://public.websites.umich.edu/rudelson/papers/rv-Hanson-Wright.pdf).

Order the maps with children before parents. Each step on a general tensor
is A/sqrt(K) tensor I after permuting factors. Matricization gives (4).
Conditional on all earlier maps, the new matrix is independent. The
estimate applies even when the current tensor is not simple. Taking eta
a small constant times epsilon/h controls 2h-1 multiplicative errors.
For each fixed tensor the failure probability is at most

    2(2h-1) exp(-c' K epsilon^2/h^2).

For each t-column support take a 1/4-net of its unit sphere, of real
dimension at most 2t and with at most 9^(2t) net points. Smaller supports
extend to t-supports; there are at most (eP/t)^t. Apply the estimate at
a smaller constant distortion to all net points. The quadratic-form net
argument bounds S*S-I on each whole support span, giving (1)--(2).
The nets are used only in the proof. Gaussian maps work by weighted
chi-square concentration; signs avoid continuous random draws.

## Matching the improved lattice tensor norm

For k-fold products of relative norms on an E-module of rank R, take h=m,
the relative degree over Q(i). At embedding sigma form the already
symmetrized local degree-k Riesz tensor in Sym^k(C^R), in an orthonormal
metric chart. Its dimension binomial(R+k-1,k) is at most (k+1)^R.
The product of these m local vectors realizes the exact compact kernel
from [mixed-product capture](HOLOMORPHIC_MIXED_PRODUCT_CAPTURE.md).
A primitive Gaussian divisor is a scalar on the resulting column.

This retains the improved mixed-product contraction. Local features cost
(k+1)^O(R) per embedding/column. For polylogarithmic k,R,log P,t,
polynomial m and fixed epsilon, (2)--(3) are quasipolynomial. Sketch each
homogeneous degree separately. Shared-variable identity quotients and
stronger SOS references need their own feature maps or exact Grams.

Modern recursive sketches use sparse leaves and degree-two tensor maps
at internal nodes. [Ahle et al., Theorems 1--3](https://www.cs.cmu.edu/afs/cs/user/dwoodruf/www/mergedTensor.pdf)
give polynomial tensor-degree dependence and faster application bounds.
Their subspace guarantee is for arbitrary ambient subspaces; the displayed
application-time statement uses self-tensor columns. Our dense proof
directly covers distinct local factors and states its own larger cost.

## Exact arithmetic and safe proposal filtering

The sign maps use O(K sum D_a+hK^3) random bits. For rational leaf data,
first clear common denominators in each written leaf. Exact tree arithmetic
then has polynomial bit length in those data and h: products add operand
heights, and sums with a common denominator add logarithmic dimension factors.
Local cyclotomic embeddings and whitening need certified approximation;
their precision is a separate charged cost.

A fully priced fallback acquires the P-by-P exact compact Gram, chooses
independent columns and constructs numerical features from a rational LDL*
factorization with certified square-root intervals. Rational determinant
and eigenvalue separation bounds give polynomial precision in P and the
written Gram bit height. Express dependent columns in that independent
basis by exact rational coefficients and reconstruct their sketches using
those coefficients; this preserves identities. Independently rounding
every column would not do so. A conventional sign JL map achieves
the sparse-subspace guarantee with O(epsilon^(-2)[t log(eP/t)+log(1/delta)])
coordinates. This fallback is quasipolynomial for the declared P and makes
no subquadratic acquisition claim. A faster recursive implementation must
charge its local-feature precision and preserve dependencies, or use the
sketch to order proposals with exact search as a fallback.

A small sketch norm is only a proposal. Validate integer-valuedness and
the strict threshold in the exact compact Gram, including known zero
relations used in conditioning. If the exact squared-norm threshold is kappa(c)<T,
a safe sketch rejection under (1) requires sketch norm at least
(1+epsilon)T. Comparing directly with T could discard a valid certificate.
Exact verification handles the remaining strip. No constant margin is
needed with exact search available; approximate-only search must price
its required margin.

Uniform preservation permits adaptive choices of supports and coefficients
inside the fixed dictionary. Adding columns based on the sketch requires
a fresh independent sketch and charged failure budget, a prior uniform
family bound, or exact processing. JL preserves norms; it does not turn a
nonzero relation into an exact zero or produce a missing certificate.

## Sparse tensoring and the precise coverage target

From p columns, products of at most s factors have at most (p+1)^s indices.
For polylogarithmic s and log p that is quasipolynomial. In a fixed
degree-k product bank of size P, a uniformly selected t-subset contains
a designated u-subset, u<=t, with probability

    binomial(P-u,t-u)/binomial(P,t).

For a successful t-support the inverse hit probability is at most
binomial(P,t), quasipolynomial when t and log P are polylogarithmic.
The [sparse processor](SPARSE_TENSOR_DICTIONARY_ACQUISITION.md) supplies
complete integer coefficient search on each selected support. Random real
weights alone have no such completeness guarantee. The
[RANSAC rigidity lemma](RANSAC_POLYNOMIAL_RIGIDITY.md) compresses and checks
the whole polynomial hypothesis locus in a few parameters.

There is a sharper existence observation after isolation. If the true
relative-norm coefficient vector is b!=0, its linear annihilator already
has a basis of two-sparse equations b_a A_j-b_j A_a=0, choosing b_a!=0.
Thus the bare existence of sparse true equations is not the gap in that
case. Their unknown coefficients can be sought by the exact support lattice
search; the missing uniform assertion is that enough useful equations
pass the available arithmetic and norm/SOS tests, possibly after sparse
mixed products, zero conditioning and input-derived aggregate columns.

A sufficient global theorem would bound the dictionary construction,
product degree s, support t, arithmetic normalization, and original-coordinate
heights so that every isolated threshold instance yields certified
equations forcing a proper field-line cover or exclusion. Below-minimum
thresholds need the exclusion alternative without assuming a true b.
The processor and embedding price this search. They do not prove that
uniform certificate-strength statement. No numerical JL experiment is
claimed in this note.
