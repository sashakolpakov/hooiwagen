# Independent audit of convex binary product-weight acquisition

The complete saved [weight-acquisition theorem](CONVEX_BINARY_PRODUCT_WEIGHT_ACQUISITION.md),
including projected approximate-subgradient descent, passes this third
independent review. No numerical run was performed.

The objective is convex: each local log capacity is a supremum of linear
functions, while each arithmetic content is a minimum of linear functions.
All individual image-ideal norms and residual prime contents are included.
Scaling integral weights gives the exact sharp whole-real-ball ratio of
the normalized product later contracted.

The rank-two sphere log mean is minus one after dual-norm normalization.
It gives the global range and interior slope bound. Uniform mixing costs
at most eta/16, and the algorithm stays in a positively truncated simplex.
No boundary Lipschitz assumption is used. A near-maximal direction has
each normalized logarithm at least -2/beta, also bounding approximate
supporting slopes.

The critical-point oracle uses a FIXED number of real variables. Euler
gives Lagrange multiplier one; clearing positive denominators yields
degree at most 2t+1, independent of numerical weight denominators. The
log objective is constant on each connected stationary component, by
piecewise smooth semialgebraic paths. Component sampling and outward
logarithms therefore suffice even for positive-dimensional critical loci.
A near-best component gives an approximate global supporting affine
function, not an assumed exact transcendental oracle.

For H=t(L+1)^2, step eta/(64H) and at least 4096H/eta^2 iterations,
the distance, step and oracle terms sum to at most eta/32. Exact rational
water filling performs projection. Iteration count and bit growth are
polynomial in the stated parameters; no weight enumeration is hidden.

The final integer rounding keeps all weights at least beta/2 and costs
at most eta/8. Combining the interior and optimization losses yields
rounded margin at least -eta/2 from a promised margin -eta. The exact
test 2^floor(Q eta/2)>(Q+1)^e conservatively implies the needed
exponential-versus-Fock inequality. Numerical degree Q, divisor output,
coefficient arrays and exact contractions remain explicitly charged.

Final acceptance uses an exact rational tensor inequality and a complete
product-ray divisor certificate. Logarithmic approximations cannot create
a false accepted result. A failed margin promise can cause decline,
which is not an SVP exclusion. Original-coordinate kernel acquisition is
priced, and solving the children remains separate.

This is a complete constructive selection operation for a FIXED acquired
dictionary with prescribed negative margin. The integer weights are
acquired rather than given or enumerated. Uniform global coverage still
requires an affordable input-derived dictionary with inverse-QP negative
margin, or an independently priced alternative certificate/readout.
That distinction is correctly retained.

Reviewed by proof_audit on 2026-12-07.
