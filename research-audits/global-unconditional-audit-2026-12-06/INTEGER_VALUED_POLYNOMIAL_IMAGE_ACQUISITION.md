# Acquiring the full integer-valued lattice in a written polynomial span

This operation separates a justified physical-value saturation from
arbitrary saturation of norm-grid coordinates. For homogeneous
quadratics it is polynomial in the physical dimension. At higher degree
there is an exact evaluation construction with an explicit, sometimes
exponential, number of points. It strengthens integer-polynomial
acquisition without asserting that the resulting lattice contains a
useful short relation.

## Homogeneous quadratics: a complete O(d^2) evaluation set

Let P in Q(i)[x_1,...,x_d] be homogeneous of degree two. Then

    P(Z^d) subset Z[i]
      iff every monomial coefficient of P belongs to Z[i].

Indeed, writing P=sum_i a_i x_i^2+sum_(i<j) b_ij x_i*x_j gives

    a_i=P(e_i),
    b_ij=P(e_i+e_j)-P(e_i)-P(e_j).                     (1)

These values are Gaussian integers for an integer-valued P; the
converse is immediate. The evaluation map at the d diagonal points
e_i and the binomial(d,2) pair points e_i+e_j is a unimodular Gaussian
integer transform of monomial coefficients. There are exactly
M=d(d+1)/2 points. The off-diagonal entries of a symmetric matrix
representing P can be half-integral; the assertion concerns monomial
coefficients b_ij, not those matrix entries.

For a written rational polynomial space V of such quadratics, it
follows that its FULL integer-valued lattice is

    Int(V)={P in V:P(Z^d) subset Z[i]}
          =ev^(-1)(ev(V) intersect Z[i]^M).             (2)

Every newly acquired division or combination is justified by (1).
Primitive normalization of individual columns need not give (2).
For example x^2+y^2 and x^2-y^2 are individually primitive, while
their Gaussian span lattice omits the integer-valued combinations
x^2=(P_1+P_2)/2 and y^2=(P_1-P_2)/2.

In particular, the quartic-field relative-norm coefficient bank has
physical degree m=2, so (2) acquires its complete integer-valued
lattice in polynomial bit time. Values of its norm circuits at the
M points suffice; the physical multivariate polynomial need not be
expanded. This is a stronger mathematical operation than the
primitive-column normalization in a fixed experiment. No frozen
experiment is changed by this note.

## Exact image intersection and Gram transport

Let P_1,...,P_p be the written columns and E their M-by-p Gaussian-
rational evaluation matrix. Realify complex values and coefficients:

    E_R=[[Re E,-Im E],[Im E,Re E]].

Compute a rational basis for the left kernel of E_R and clear its
denominators to an integer matrix A. Then

    Lambda=ker_Z(A)=col_Q(E_R) intersect Z^(2M)          (3)

is acquired by exact integer kernel/HNF arithmetic. It is saturated
in the physical evaluation lattice by construction. Rational linear
algebra lifts an integer basis B of Lambda to T with E_R*T=B. The
corresponding polynomial basis spans exactly (2). Unisolvence proves
that these are polynomial identities, not agreement only on an
unproved test set.

Suppose the written columns have an acquired dual coefficient Gram
whose kernel is exactly their polynomial identity space. Its real
Gram G_R transports to

    G_Int=T^T G_R T.                                   (4)

It is positive definite on the acquired image basis and preserves
every proved evaluation/energy bound. For a linear-first Hermitian
Gram Gamma, G_R=[[Re Gamma,Im Gamma],[-Im Gamma,Re Gamma]].
If the initial coefficient lift has extra nonzero tensors for physical
identities, first use the [identity projection](SHARED_T_PRODUCT_REFERENCE_ACQUISITION.md)
before asserting this exact quotient metric.

All evaluation, normal-form, lifting and Gram operations have
polynomial bit cost in d,p and the written coefficient/evaluation
heights. Gaussian integrality is handled using ordinary integer
normal forms; a separate Gaussian ideal-class operation is unnecessary.
The acquired lattice is stable under multiplication by i, so the
existing paired real quotient-LLL closure applies.

## Higher degree: exact simplex evaluation with its full cost

For total degree at most t, use the integer simplex

    T_t={alpha in Z_(>=0)^d:|alpha|<=t},
    N=|T_t|=binomial(d+t,t).

The multivariate Newton identity is

    P(x)=sum_(|alpha|<=t) (Delta^alpha P)(0)
                                product_j binomial(x_j,alpha_j). (5)

Each difference coefficient uses only values at beta<=alpha, hence
inside T_t. Therefore

    P(Z^d) subset Z[i] iff P(alpha) in Z[i] for all alpha in T_t.

The converse uses the fact that binomial(x_j,a) is an integer for
every integer x_j, including negative ones. Evaluation on T_t is
unisolvent, with a unitriangular integer matrix in the binomial basis.
The same image-intersection operation (3) thus acquires the FULL
integer-valued lattice in any written degree-at-most-t subspace V.
If V is homogeneous, its recovered polynomials remain homogeneous;
the larger ambient Newton basis does not change the declared span.

The cost is polynomial in N,p and the charged evaluation/bit costs.
For polynomial d and polylogarithmic t in the conductor degree, this
is quasipolynomial. When t grows proportionally to d, N can be
exponential in d. A compact coefficient Gram does not remove this
evaluation-count charge. The quartic-field quadratic construction
above is the smaller complete set special to homogeneous degree two.

Above degree two, coefficientwise physical saturation remains sound
but need not be complete for integer-valuedness. For example

    x*y*(x-y)/2

is a homogeneous integer-valued cubic on Z^2, although its monomial
coefficients are not integral. The binomial/evaluation construction
includes it. Cheap trace divisors and the
[weighted multinomial-content recurrence](RELATIVE_NORM_POWERS_AND_DIVISIBILITY.md)
remain useful when the full simplex is unaffordable.

## Input transport and the remaining acquisition problem

For U in GL_d(Z), P is integer-valued on Z^d exactly when P(U*x) is.
Consequently (2) and its higher-degree version are invariant under
transporting the ENTIRE polynomial span by U. If its coefficient
metric is transported as well, the resulting integer-polynomial
lattices are isometric. This removes a coordinate-dependent index
defect inside a fixed polynomial space.

It does not make different polynomial spaces identical. A newly
selected E-chart can change the common-parameter norm span itself.
Nor does full integer-valued saturation guarantee a polynomial below
the strict energy threshold. It supplies the complete admissible
coefficient lattice within the declared span, leaving the metric
shortness and gcd/finite-ray acquisition obligations explicit.

No benchmark, frozen source, or archived result was modified here.
