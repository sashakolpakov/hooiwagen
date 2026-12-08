# Independent audit of convex acquisition of powered mixtures

The [sphere/Fock theorem](HOLOMORPHIC_TENSOR_POWER_AMPLIFICATION.md) supports
integer coefficient acquisition, not merely verification of a supplied
mixture. This note independently checks the convex formulation, its exact
algorithmic premise, and a uniform approximation consequence.
The complete [powered convex acquisition note](POWERED_CONVEX_COEFFICIENT_ACQUISITION.md)
was independently read after writing this audit; its coefficient search,
fixed-coordinate closure, approximation guarantee and stated limits agree.

Start with u written integer-valued holomorphic norm columns of the same
local degree k. Quotient only their PHYSICAL polynomial identities by
exact integer normal forms. The remaining lattice has positive rational
Gram Gamma and q<=2u real integer coefficient coordinates c. Write P_c
for the lifted polynomial and D_a=binomial(a+R-1,a).

For a positive integer d,

    F_d(c)=||P_c^d||_Fock^2
           =D_(kd)^m E_product_spheres |P_c|^(2d).    (1)

At each evaluation P_c is real-linear in c and |P_c|^(2d) is convex.
Thus F_d is a convex, even, rational homogeneous polynomial of degree 2d.
Multinomial expansion and exact compact kernels acquire its coefficients
in (d+1)^O(u) structural work, with numerical degrees and output bits
charged. Arbitrary coefficient guesses are unnecessary.

Jensen gives

    F_d(c)>=D_(kd)^m [c^T Gamma c/D_k^m]^d.          (2)

Every passing vector F_d(c) B^(kdm)<1 therefore lies in the rational
ellipsoid c^T Gamma c<D_k^m/B^(km). Its Euclidean radius has polynomial
bit length, using det(Gamma)/(Tr Gamma)^(q-1) as a positive lower bound
for the smallest eigenvalue. This bound does not depend numerically on d.

After positive denominator clearing, the strict test is an integer
convex-polynomial inequality. Exclude zero by the q branches c_j>0:
on integer points these mean c_j>=1, and evenness identifies c with -c.
Add an explicit integer bounding box if needed. The bounded algorithm in
[Hildebrand--Koppe, Theorem 1.1, printed page 2](https://arxiv.org/pdf/1006.4661)
has polynomial dependence on polynomial degree, sparse monomial count,
coefficient length and BINARY radius length, times 2^(2q log_2 q+O(q)).
Including the bounding box in the input also makes its radius-bit-length
premise explicit. Hence fixed support and power have an exact
quasipolynomial-priced feasibility/optimization procedure in the stated
small-q regime. This primary theorem was independently opened and checked.

## Approximation of the unknown best sharp polynomial norm

Let C(c)=max_(q(x)=1)|P_c(x)|^2, and define over nonzero integer c

    lambda_infinity=min C(c),
    lambda_d=min F_d(c)^(1/d).

These minima exist. Sphere integration gives C(c)>=c^T Gamma c/D_k^m;
therefore each fixed sublevel contains only finitely many integer points.
The uniform power inequalities imply

    lambda_infinity<=lambda_d
                    <=D_(kd)^(m/d) lambda_infinity.  (3)

Indeed the lower inequality holds for every c, and the upper one follows
by evaluating F_d at a minimizer of C. If d is chosen so
D_(kd)^m<=(1+epsilon)^d, a minimizer c_d of F_d satisfies

    C(c_d)<= (1+epsilon) lambda_infinity.

This acquires an approximation to the best SHARP pointwise norm on the
entire written integer coefficient lattice, without a pointwise-max oracle.
Exact F_d optimization can be bounded by the value at any coordinate unit
vector. A polynomial-bit box follows again from (2). The needed numerical
d and inverse approximation accuracy retain their explicit costs; no
unknown infinitesimal threshold gap is declared inexpensive.

## More relations without losing convexity

To search outside a known-zero coefficient subspace, saturate it inside
the fixed integer coefficient lattice and complete to a unimodular basis.
Keep ALL coefficient variables and branch on a positive tail coordinate.
The linear basis change preserves convexity. Each successful original
coefficient vector remains in the SAME ellipsoid above, so its height is
uniformly bounded; saturation and completion can be recomputed from the
original bounded rows. At most q independent successes occur. If the
search then stops, every originally passing powered relation lies in the
acquired space.

Do not instead claim arbitrary Schur projection of P_c^d stays convex.
For P_c=c1*x+c2*y, projecting out only the x^2 column of the degree-two
Fock space leaves 2c1^2 c2^2+c2^4. Its value at (1,1/2) is 9/16, larger
than the average 1/2 at (2,0) and (0,1). The functional is not convex.

The [high-multiplicity processor](SPARSE_HIGH_MULTIPLICITY_TENSOR_PROCESSOR.md)
also passed independent review: distinct-factor counting, weighted catalog
costs, repeated-monomial normalization and field-norm kernels are correct.
This acquisition is complete within the declared bank and integer lattice.
It does not establish that an input-derived sparse bank always contains
a successful relation, nor replace branch-specific arithmetic premises by
a bound on the whole continuous sphere. No experiment was run here.
