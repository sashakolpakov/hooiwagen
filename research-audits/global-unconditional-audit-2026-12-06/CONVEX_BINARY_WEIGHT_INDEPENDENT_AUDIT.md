# Independent audit: convex binary product weight acquisition

The socratic peer full-read
[CONVEX_BINARY_PRODUCT_WEIGHT_ACQUISITION.md](CONVEX_BINARY_PRODUCT_WEIGHT_ACQUISITION.md)
and independently checked the claims below. The root independently
checked the projected-subgradient constants before that replacement was
inserted. This is a mathematical/source review, not an execution.

## Exact arithmetic and geometric objective

The universal projective catalogs make each local divisor
`d_P(w)=min_v v.w` concave, including zero weights. The complete Gaussian
divisor subtracts precisely `sum_p log N(p) d_p(w)` from squared log
capacity. Local direction maxima are convex in the weights. Independent
real embedding directions and radial AM--GM give exactly
`exp(K G(s/K))` for the sharp whole-ball capacity of the normalized
product of total local degree K. Thus the claimed objective is convex
and includes all individual image-ideal and extra joint value content.

In complex rank two, a normalized nonzero linear form has squared value
uniform on [0,1] on the unit sphere. Its logarithm has mean -1.
Consequently every local normalized log maximum lies in [-1,0],
uniformly over all weights. This establishes the stated range, the
loss at most eta/16 when moving into Delta_beta, and the interior slope
bound. A local component within error at most one of the maximum also
has each log value at least -2/beta at a point of Delta_beta; it supplies
the same approximate-oracle bound without requiring an exact maximum.

## Oracle and optimization

The cleared critical equations have degree at most 2t+1 in four real
variables. Euler homogeneity makes their multiplier one. The strict
product positivity condition removes zero-factor components. The
logarithmic objective is constant on every connected critical component:
semialgebraic paths are piecewise differentiable, and its derivative
along the constraint is zero. Fixed-dimensional component sampling and
outward logarithm approximation therefore provide the declared local
value/slopes, with polynomial coefficient and field-degree costs.

Errors must be totaled across embeddings and all logarithmic slopes.
After this accounting, a rational epsilon-subgradient with infinity
norm at most L+1 and epsilon<=eta/128 is sufficient. Put H=t(L+1)^2,
alpha=eta/(64H), and T>=4096H/eta^2. Since Delta_beta has squared
diameter at most two, exact projected subgradient descent satisfies

    G(average iterate)-min G
       <=1/(alpha T)+alpha H/2+epsilon
       <=eta/64+eta/128+eta/128=eta/32.

Projection uses rational sorting/water filling. Fixed sufficiently
accurate dyadic slopes and division by integers at most t during each
projection cause only polynomial bit growth in T. This supplies an
elementary polynomial-in-1/eta algorithm and avoids an unspecified weak
convex-optimization oracle. The final tensor degree already has
polynomial inverse-margin dependence, so this change preserves the
declared quasipolynomial regime.

## Rounding, acceptance, and scope

Floor/remainder rounding at denominator Q>=2/beta gives positive
weights at least beta/2. Its l1 error is at most 2t/Q; Q>=16Lt/eta
therefore costs at most eta/8 in G. Including the interior and
optimization losses leaves G(s/Q)<=-eta/2 whenever the original
minimum is at most -eta.

Increasing Q until `2^floor(Q eta/2)>(Q+1)^e` is an exact integer test.
It implies the required strict domination of the rank-two Fock factor
`(Q+1)^e` by `exp(-Q eta/2)`. Exact reacquired kernels and exact full
value divisors give the final rational acceptance test; approximate
optimization is never accepted as a certificate by itself.

The rank-two hypothesis is material to both the fixed-dimensional
local optimization and polynomial numerical-degree contraction cost.
The result discovers multiplicities for a written dictionary having a
prescribed negative margin. It supplies neither a universally successful
dictionary nor such a margin, and a decline does not exclude weaker
margin products. Accepted products yield the stated union of factor
kernels; acquiring all child minima remains a separate obligation.

No compiler, frozen experiment, or old verification was rerun.
