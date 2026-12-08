# Acquiring a Gaussian graph proof from joint integer energy levels

For `h=a+bi∈Z[i]`, positive even `Q`, and numerical integer cap `B`, consider
`y=hx+Qk`, with `x,k∈Z[i]`, and `E=|x|²+|y|²`. The compiler decides whether
`0<E<=B` by acquiring bounded energy/correlation levels and exact Gaussian
divisibility certificates. Its runtime is polynomial in numerical `B` and
the written heights. It does not give polynomial dependence on `log B`, a
growing-conductor solver, or a quasipolynomial bound for the original goal.

This implements a concrete fixed-PID instance of existing
[integral covariance](../../../JOINT_INTEGRAL_TRACE.md) and
[Hermitian covariance](../../../QUARTIC_HERMITIAN_TRACE.md) ideas.
The [global covariance gap](../../dyadic-single-row/HERMITIAN_COVARIANCE_GAP.md)
explains why the Gaussian factor extraction cannot be assumed in general
cyclotomic ideal classes. The new artifact acquires the complete finite
level proof and its global divisibility evidence from the graph input.

## Integer polynomials and shared identities

All variables are derived from the original four integer coordinates
`x0,x1,k0,k1`, with `y0=a*x0-b*x1+Q*k0` and
`y1=b*x0+a*x1+Q*k1`. Put

    S=x0²+x1², T=y0²+y1²,
    R=x0*y0+x1*y1, I=x0*y1-x1*y0.

These are explicit integer polynomials, not free real covariance variables.
The compiler derives the shared identities

    T-(a²+b²)S = 2Q*((Hx)·k+(Q/2)|k|²),
    R-aS = Q*(x0*k0+x1*k1),
    I-bS = Q*(x0*k1-x1*k0),
    ST = R²+I²,
    S*y = (R+iI)*x.

Their right-hand quotient polynomials are integral because `Q` is even.
The last complex identity is cubic; the norm identity is quartic. Every
identity is checked by exact coefficient expansion in four variables.

Under the threshold, `S,T` are nonnegative integers with `1<=S+T<=B`.
The quartic identity bounds both correlation coordinates by
`floor(sqrt(ST))`. The first three identities give their residue classes.
Every original word therefore lies in one acquired finite level.

## Exact global factor pricing in the Gaussian PID

For a surviving level with `S>0`, set `r=R+iI`,

    d=r-S*h, m=S*Q, c=gaussian_gcd(d,m), g=m/c.

A Euclidean transcript supplies `c=u*d+v*m` and exact quotients showing
`c` divides `d,m`. A true word obeys `d*x=m*k`. Consequently `m` divides
`c*x`; cancellation in the integral domain gives `x=g*z`, `z∈Z[i]`.
Since `S>0`, `z` is nonzero, so `S>=|g|²`. The inequality `|g|²>S`
therefore rejects the entire original level.

Conversely, `m` divides `d*g`, so `r*g/S=h*g+Q*(d*g/m)` is Gaussian
integral. If `|g|²<=S`, take

    x'=g, y'=r*g/S.

This is an original graph word and

    |x'|²+|y'|² = |g|²*(S+T)/S <= B.

It can have smaller energy than the proposed covariance. No factorization,
sum-of-two-squares search, or oracle for an unknown shortest vector is used.
If `S=0`, then `x=0`, so a nonzero word has energy at least `Q²`; whenever
that bound fits, `(x,y)=(0,Q)` is acquired directly.

Thus exhausting all levels proves emptiness, while the first nonrejected
level returns a checked witness. A work/time interruption has no emptiness
conclusion. Gaussian division uses nearest real and imaginary quotients;
the remainder has at most half the divisor norm. The number and bit costs
of Euclidean steps are polynomial in their written operands.

## Proof representation and cost

The certificate is an integer-interval proof DAG: shared exact polynomial
identities, exhaustive finite level covers, residue/rank exclusions, and
Gaussian Bezout leaves. Its checker validates cover completeness and every
local inference. It is not presented as a flat Sherali–Adams or scalar SOS
certificate, and no SA degree claim is made. In particular, the integer
interval case rule is explicit rather than an unpriced assertion that an
arbitrary implicit PSD matrix passes.

There are `(B+1)(B+2)/2-1` nonzero energy contexts. Each has at most
`(1+2B/Q)²` correlation candidates, a conservative bound. All attempted
contexts, rejected candidates, Gaussian divisions, polynomial term products,
and written integer sizes are recorded. This is polynomial numerical-energy
work; it is not polynomial in the binary energy bound. The constructor does
not enumerate physical coefficient vectors. A small independent enumeration
is used only after construction as a test reference.

## The main actual marked minimum

For `h=1+4i`, `Q=16`, the graph is a marked rank-two Gaussian lattice of
real dimension four. Its integral Gram has Smith determinant divisor
`delta_2=4`: every two-by-two minor is divisible by four, while minors324
and256 force their gcd to be four. Hence the orbit determinant floor is2;
the energy content is also2. The public basis vector `x=1,y=1+4i` has
energy18.

Below18, the norm congruence `T=17S mod32` leaves exactly

    (S,T)=(2,2),(4,4),(6,6),(8,8).

This list is acquired by the fixed energy loop; it is not supplied to the
constructor. The weaker two-energy relaxation accepts energy4. Correlation
congruences require `R=S mod16`, `I=4S mod16`. Levels2 and6 have no permitted
imaginary correlation in their interval. Level4 has `(R,I)=(4,0)`; level8
has `(R,I)=(-8,0),(8,0)`. Their acquired generator norms are respectively
16,64,16, exceeding their `S` values. Thus every threshold17 context is
rejected. The boundary query acquires an energy18 witness from its first
surviving gcd leaf, certifying the minimum.

This is genuine arithmetic/equality information beyond the determinant and
two-energy relaxations. It is not a claim that a quartic identity is uniquely
necessary: because these four levels have `S=T`, the quadratic squared norms
`|y±x|²` and `|y±ix|²` also give the correlation intervals. Exact level
composition and global divisibility are the useful additional operations.

The Q8 control is simpler: for `h=1+2i`, `N=(S+3T)/16` is a positive
integer on every nonzero graph word, so `E>=16/3`, which rounds to6 on the
even energy grid. Its successful proof is not claimed as a higher-degree
separation. The main Q16 example remains distinct from this control.
