# Integer convex acquisition of sparse tensor certificates

On a fixed small support, exact tensor powers give a CONVEX search over
integer coefficients. This acquires the mixture itself; no supplied
pointwise certificate or successful random coefficient guess is required.
It also approximates the optimum continuous pointwise constant among all
nonzero polynomials in that coefficient lattice. The operation is complete
within its declared support and numerical power budget. A uniform useful
support for arbitrary lattices is still unproved.

## Setting and physical identities

Let E be dyadic cyclotomic, [E:Q(i)]=m, and let the module have E-rank R.
Supply u Gaussian-integer-valued relative-norm columns P_j, each homogeneous
of degree k in each of the m complex embedding blocks. Verified Gaussian
normalizers are absorbed into the columns. Set

    P_c=sum_j c_j P_j,                 c_j in Z[i],
    D_a=binomial(a+R-1,R-1),
    kappa_1(c)=||P_c||_Fock^2,
    F_d(c)=||P_c^d||_Fock^2,           d>=1.

The norm uses the supplied positive Hermitian metric, whitened separately
in each block for the proof; exact computation uses rational field
contractions. All integer vectors are realifications of Gaussian ones.
Compute the exact feature Gram, remove its PHYSICAL identity kernel by
integer normal forms, and retain an integer lift of the quotient lattice.
Its real dimension q is at most 2u. Its Gram Gamma is positive definite.
This quotient preserves precisely the lattice of represented polynomials:
the identity kernel is saturated, since a nonzero multiple of a polynomial
can be identically zero only if the polynomial is zero.

## Convexity and exact coefficient acquisition

Product-sphere integration, proved in
[tensor power amplification](HOLOMORPHIC_TENSOR_POWER_AMPLIFICATION.md), gives

    F_d(c)=D_(kd)^m integral |P_c(z)|^(2d) dmu(z).        (1)

For fixed z, P_c(z) is real-linear in the q coefficient variables, and
the 2d power of its complex absolute value is convex. Integration preserves
convexity. Thus F_d is a globally convex rational homogeneous polynomial
of degree 2d. No maximization over embedding directions is needed here.

Expand P_c^d by MULTIPLICITIES. There are binomial(d+u-1,u-1) product
columns, not u^d ordered terms. Each product of normalized relative norms
is another relative norm divided by its written Gaussian scalar. Exact
pairwise local contractions and relative field norms acquire its Gram.
Realifying and collecting coefficient monomials costs

    (d+1)^O(u) (kd+1)^O(R) poly(m, written bit sizes).    (2)

The [high-multiplicity processor](SPARSE_HIGH_MULTIPLICITY_TENSOR_PROCESSOR.md)
supplies the local contraction. Multinomial coefficients, divisor powers
and rational output heights are charged; numerical d and k are not free.
The powered polynomial need not be primitively renormalized: P_c is already
integer-valued, and P_c^d uses exactly that integrality.

## Strict feasibility and an automatic coefficient bound

For an energy cap B>0, the test

    B^(kdm) F_d(c)<1                                  (3)

forces P_c(x)^d=0, hence the LOW-DEGREE equation P_c(x)=0, on every lattice
word of energy at most B. The proof degree increases, not the readout
degree. A nonzero quotient vector is not a polynomial identity.

Choose a positive integer A clearing all denominators of B^(kdm)F_d,
and put h=A B^(kdm)F_d in Z[c]. Then (3) is exactly h(c)<A, or h(c)<=A-1
on integer vectors. Positive scaling and constant subtraction preserve
convexity. To exclude zero, use at most q branches c_j>0: on integer
vectors these mean c_j>=1, and F_d(-c)=F_d(c). Every nonzero vector or its
negative occurs in one of these branches.

There is no guessed coefficient-height box. Jensen's inequality gives

    F_d(c)>=D_(kd)^m [kappa_1(c)/D_k^m]^d.             (4)

Every passing vector therefore lies in the SAME rational ellipsoid

    c^T Gamma c < D_k^m/B^(km),                      (5)

independently of d. A rational lower bound for lambda_min(Gamma), obtained
from determinant and trace bounds, gives an explicit integer containing
box. Its radius BINARY length is polynomial in the written Gram height,
q, m, k and the bit size of B. Use strict box constraints with slack.

## A priced exact integer algorithm

Apply exact quasiconvex integer polynomial optimization to h-A<0, the
chosen positive-coordinate constraint, and the explicit bounding box.
The objective can be zero for feasibility. Theorem 1.1 of
[Hildebrand--Koppe](https://arxiv.org/pdf/1006.4661) gives a bound

    s (r l M D)^O(1) 2^(2q log_2 q+O(q)),             (6)

for bounded sparse input, with s constraints, coefficient bit length l,
at most M monomials, degree D, and radius BINARY length r. Including the
explicit box in the input satisfies its radius-size premise. Here D=2d
and M<=(2d+1)^O(q). Strict constraints are the source's native formulation.
No comparison-oracle version is assumed.

Together with (2), this is quasipolynomial in n=2m when u,R,log k,log d
are polylogarithmic in n, and polynomial in original written heights.
Acquired coefficient heights and numerical degree costs remain charged.
The general Lenstra-type routine has NOT been implemented or benchmarked.
If every branch fails, no polynomial in this exact support lattice passes
(3) at this d. This is not exclusion of the original lattice candidates.

## Capture the whole passing span without losing convexity

Let W be the rational span of already certified coefficient vectors,
initially zero, and saturate W intersect Z^q. Choose a unimodular primitive
basis completion whose first coordinates span that lattice. Retain ALL q
coefficient variables and require one remaining coordinate to be positive.
Linear substitution preserves convexity; sign symmetry covers either sign.
A successful call adds a vector outside W.

After at most q successful rounds, failure of every tail branch proves
that W contains EVERY vector passing the ORIGINAL test (3). Recompute
saturation/completion from successful vectors in the original coordinates;
all lie in (5), so integer normal-form height bounds prevent uncontrolled
iterated-coordinate growth. Include any initially supplied valid zero rows
in this fixed-coordinate list, charging their original heights separately.
Saturation is sound for equations: a rational combination of polynomials
zero on the candidates is zero there. Saturated basis rows need not pass
(3) themselves; only the newly acquired vectors are asserted to do so.

Do NOT replace F_d by a Schur-projected powered norm without a new proof.
For P_c=c1*x+c2*y, projecting away only the x^2 coefficient of P_c^2 gives
2 c1^2 c2^2+c2^4. This is not convex: its value at the midpoint of (2,0)
and (0,1) is 9/16, larger than their mean 1/2. Physical identity quotienting
is safe; projection onto newly known equations is a different operation.
This routine captures passing integer lifts, not every relation that might
pass a continuously optimized Schur quotient.

## Approximate the unknown optimal pointwise norm

Let C(P) be the maximum squared absolute value on the product of local
unit spheres. Homogeneity identifies it with the sharp coefficient in
|P(x)|^2<=C(P) q(x)^(km). Sphere integration and point evaluation imply
uniformly

    C(P_c)^d <= F_d(c) <= D_(kd)^m C(P_c)^d.           (7)

Both norms are coercive on the identity quotient because
C(P_c)>=kappa_1(c)/D_k^m. Their minima over nonzero integer vectors exist.
Put

    lambda_inf=min_(c!=0) C(P_c),
    lambda_d=min_(c!=0) F_d(c)^(1/d).

Then

    lambda_inf<=lambda_d<=D_(kd)^(m/d) lambda_inf.     (8)

Minimizing the convex polynomial F_d in the q coordinate branches gives
an integer vector with pointwise constant at most D_(kd)^(m/d) times
optimal. A box for optimization follows from any written nonzero test
vector's F_d value and (4). Choose d until
D_(kd)^m<=(1+epsilon)^d for a desired relative factor. Its degree cost is
explicit, with inverse-epsilon dependence; a tiny unspecified margin is
not affordable by assumption. The inequalities can be checked rationally
for rational epsilon.

A favorable sparse mixture therefore need not be guessed or accompanied
by a pointwise-max oracle. If some support vector has pointwise threshold
ratio at most 1-delta, the degree selection in the amplification note and
this exact integer search find a strict powered certificate at the charged
inverse-margin cost.

## What still needs a global theorem

Enumerating sparse supports from the high-multiplicity dictionary and
applying this operation is unconditional and finite at the stated budget.
The unresolved statement is that EVERY marked integral input and relevant
threshold admits such a support, with sufficient margin, whose equations
force a priced finite locus or exclusion. Polynomial rigidity on the finite
short-word set alone does not bound the full continuous sphere.
In E-rank one all homogeneous E-linear norm products of a fixed degree
are the same polynomial ray, so that dictionary alone cannot supply a new
relation. Lower-field restriction, affine arithmetic conditioning or other
observables need their own acquisition and coverage proofs.

No frozen experiment was modified, and no global quantum SVP theorem is
claimed by this operation.
