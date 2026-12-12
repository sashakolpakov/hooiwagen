# Compact tensor certificates can strengthen a relaxation

Two exact examples separate three operations: taking powers of one known
inequality, changing a tensor Gram representation on the diagonal, and using
exact arithmetic relations between the factors. Only the latter two provide
new information in these examples. Neither example proves unrestricted lattice
coverage or a bound on the size of certificates needed for arbitrary inputs.

## A Veronese correction strictly improves the fixed tensor Gram cone

Put q=x²+y² and m₂=(x²,xy,y²). In the integral symmetric-tensor convention of
[TENSOR_CERTIFICATE_ROUTE.md](../../TENSOR_CERTIFICATE_ROUTE.md),

    q² = m₂ᵀ H₂ m₂,    H₂=diag(1,2,1).

For the single mixed product P=xy, the fixed-matrix certificate
H₂−a c_P c_Pᵀ positive semidefinite permits only a≤2. On the diagonal, however,

    q²−4P² = (x²−y²)².

The null Gram matrix

    Z = [[ 0, 0,-1],
         [ 0, 2, 0],
         [-1, 0, 0]]

satisfies m₂ᵀZm₂=0. Adding Z to H₂−4 c_Pc_Pᵀ gives the positive semidefinite
matrix (1,0,−1)ᵀ(1,0,−1). Thus a diagonal relation strengthens this fixed
tensor-Gram certificate from a=2 to a=4 without a larger square list.

On an odd-coordinate domain, P²≥1 then implies q≥2 instead of sqrt(2).
This is **not** an improvement over the best original quadratic certificate:
x²≥1 and y²≥1 already imply q≥2. It demonstrates the genuine additional
freedom from a Veronese-null correction, not a new lattice algorithm.

## One quartic square beats the entire degree-two Boolean relaxation

Now impose the exact arithmetic relations x²=y²=z²=1. Write

    s=x+y+z,    A=xy+xz+yz,    q=s²+x²+y²+z².

The following polynomial identity holds before imposing any relation:

    s²−1 = ½(1+A)²
           + Σ_cyclic (x²−1)[½−¼(y²+z²)−yz].                 (1)

Consequently q−4 is one square with a positive coefficient, plus equality
multipliers: add Σ_cyclic(x²−1) to the right side of (1). The positive-definite
quadratic q has exact minimum 4 on the Boolean domain, attained at (1,1,−1).
The displayed certificate has degree four and constant circuit size.

For comparison, degree-two pseudomoments can have

    E[x]=E[y]=E[z]=0,
    E[x²]=E[y²]=E[z²]=1,
    E[xy]=E[xz]=E[yz]=−½.

Their moment matrix is diag(1,C), where C has diagonal 1 and off-diagonal
−½. Its eigenvalues are 1,0,3/2,3/2, so it is positive semidefinite and
respects every degree-two consequence of the stated Boolean equalities.
It gives E[q]=3. Conversely q−3=s²+Σ(x²−1) proves the degree-two bound 3.
Thus the degree-two optimum is exactly 3 and the compact quartic certificate
strictly improves it to the true value 4.

Same-variable consistency is doing work here. Modulo the Boolean relations,
A²=3+2A: products such as (xy)(xz) reduce to yz. Independent factor variables
would not justify that reduction. This example uses equality-ideal
multipliers, not just a Veronese-null correction or the fixed H_k minus
odd-product-square cone. It is a direct example of the extra exact arithmetic
information retained by Boolean encodings.

There is an important lattice-scope limitation. On the corresponding domain
of three odd integers, the additional valid odd form s already gives s²≥1,
so the full odd-covector quadratic portfolio proves q≥4 directly. The example
does not demonstrate a new gap against that richer portfolio. Its purpose is
to prove that a compact, genuinely mixed certificate can amplify a specified
low-degree relaxation, and that tensor degree alone cannot price such proofs.

## Closure and cost obligations

Tensoring certificates in separate variables is sound. Substituting the same
variables into their factors is also sound: polynomial identities and
pointwise nonnegativity survive substitution. Products of sums of squares are
sums of squares without needing an expanded list. Products of inequality
generators belong to a preordering; they need not belong to the original
quadratic module. Equality multipliers remain unrestricted polynomials.

A high-degree product can therefore have a short arithmetic circuit. Conversely,
a product notation listing exponentially many different factors is not a short
circuit unless an actual shared construction is supplied. Explicit rational
matrix entries can have bit length proportional to the degree even when a
symbolic power has logarithmic circuit size. These representation costs must be
kept separate from polynomial degree and from certificate acquisition.

The degree lower bounds in [ALL_LEVEL_GRID_SOS_BOUNDARY.md](ALL_LEVEL_GRID_SOS_BOUNDARY.md)
remain valid. They do not imply a lower bound on arithmetic-circuit size,
shared proof DAG size, or the cost of every possible high-degree verifier.
No efficient general positive-semidefinite test for an arbitrary implicit
exponential matrix is asserted here.

## Saved independent controls

The subsequent [compact tensor panel](compact-tensor-certificates/INDEPENDENT_REVIEW.md)
independently expands the Boolean identity above and the peer's distinct
pure-inequality quartic correction. That correction proves q²>=10 from the
coordinate floors for q=(x+y+z)²+x²+y²+z², exceeding the inherited coordinate
tensor cone. For q8=8q+x², it improves the coordinate quadratic portfolio with
rounding on the final objective from 25 to the attained minimum33. Rounding
the auxiliary q, or adding the odd covector x+y+z, also proves33 without the
quartic. Those limitations are part of the checked artifact, not omitted
from the comparison. The frozen panel passed once; it was not rerun.
