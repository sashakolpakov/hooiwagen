# Metric optimization still has to acquire the entering word

This audit checks the metric route in
[global Arakelov pricing](../../ARAKELOV_GLOBAL_METRIC_PRICE.md),
[transference traps](../../ARAKELOV_TRANSFERENCE_TRAPS.md), and
[marked Ryshkov walls](../../MARKED_RYSHKOV_WALL.md). It gives no general
lower bound against metric optimization or quantum Gibbs preparation.

## Concavity and sparse support do not price contact

On positive marked Grams, `F(G)=mu(G)=min_{v!=0} v^T G v` is concave and
positively homogeneous. Locally only finitely many words can be active.
Its superdifferential is the convex hull of their dyads projected to the
marked form space. Caratheodory therefore permits sparse support, of size
at most that space's dimension plus one. An exponentially large complete
facet or edge list does not imply that such a single certificate is large.

The explicit starting Ryshkov tangent cone is `s0>=|sj|`; its section is
a cube. Supporting a linear objective on that cube costs only a sign
choice per coordinate. The source's exponential edge count does not make
this operation expensive. The distinct operation is finding the next
contact along a selected direction. The source proves that general inward
segment contact, even from its explicit perfect start and known shell,
is equivalent to numerical exact SVP. It separately reduces exact SVP to
small positive-semidefinite metric updates with a supplied entire old
shell. It does not prove that pricing every specially chosen edge is hard.

A supergradient is itself substantial information. A true supergradient
`S` satisfies `<S,G>=mu(G)`: apply its inequality at `tG` on both sides
of `t=1`. More locally, suppose its additive-error inequality is valid
at `(1-delta)G` and `(1+delta)G`, for `0<delta<1`, with error `epsilon`.
Homogeneity gives

    |<S,G>-mu(G)| <= epsilon/delta.

For integral `G`, `epsilon<delta/2` recovers the numerical minimum by
rounding. This identifies the accuracy needed from a concrete gradient
construction; it does not supply that construction. Gradients of log
determinant or a warm theta function are not automatically supergradients
of the minimum. The transference source's exact warm-Gaussian covariance
identity is the same on the cube and on high-minimum selfdual ideals.

## Even a globally optimal metric can select the wrong source word

For every nonzero `x` in a fractional ideal `I`, the source's AM-GM
calculation gives

    q_h(x)/g_h(I) >= [I:xR]^(2/n).

When `I` is principal, the global optimum of `mu_h/g_h` is one. Every
shortest word at every metric attaining that value must therefore generate
`I`. The same conclusion holds at the global optimum one of the
primal-dual product: both determinant-normalized factors are at least
one, and their determinant roots multiply to one.

The existing degree-16 principal ideal `I=aR` is a concrete counterexample
to outputting such an endpoint word as a source minimum. Its exact replay
was rerun successfully in this audit. The first two grades are

    true minimum:    612639287729745938430758108296098703090
    best generator:  612866513810655173362879817392043079291.

All 32 minima are signed rotations of `a f`, where
`f=X²+X⁴-X⁸-X⁹+X¹³+X¹⁵` has absolute field norm two. The next 32 words
are generators; one is `a(-1+X⁷-X⁹)`, whose multiplier has norm one.
The exact ball enumeration certifies completeness of both grades.
Independent negacyclic integer multiplication and multiplication-matrix
determinants reproduce the two norms and energies. The gap is
`227226080909234932121709095944376201`.
[Existing certificate and executable](../../../code/experiments/arakelov_transference_trap.py).

Inverse scalar transport cannot repair this endpoint-only strategy.
For `I'=sI` and `x'=sx`, multiplication by `s` identifies the quotients,
so `[I':x'R]=[I:xR]`. An endpoint generator remains a source generator;
every source minimum here has index two. Moreover an isometric scalar
rechart, with its compensating metric change, preserves `mu/g` itself.
Improving that ratio genuinely changes the metric. A path back to the
source can still work, but must pay for acquisition of its entering words.

## A smooth theta surrogate: temperature, mass and precision

Use integral energy grid one in ordinary dimension `D`, and put

    Z_beta = sum_{x in L} exp(-beta q(x)),
    A_beta = Z_beta-1,
    f_beta = -log(A_beta)/beta.

If `mu>=1`, packing at the true minimum bounds the number of words at
energy `mu+j` by `3^D(1+j)^(D/2)`. Hence, for `a=beta-D/2>0`,

    exp(-beta mu) <= A_beta
        <= exp(-beta mu) 3^D/(1-exp(-a)),
    0 <= mu-f_beta
        <= [D log(3)-log(1-exp(-a))]/beta.

At `beta>=5D+10` the last bound is below `1/4`, so sufficiently accurate
evaluation rounds to the exact minimum. The gradient of `f_beta` is the
second moment under the **nonzero-conditioned** Gaussian. Its energy
excess is at most `3^D exp(-a)/(1-exp(-a))²`, also small at this scale.
These are direct uses of the packing calculation already present in
[native Gaussian coset selection](../../NATIVE_GAUSSIAN_COSET_SELECTION.md),
not a new sampling theorem.

On canonical unitary inputs with `mu>=alpha D` and `mu<=D`, this same
temperature gives `A_beta=exp(-Omega(D²))`, with
`log(1/A_beta)=O(D²)`. Thus estimating it by rejecting zero from an
ordinary Gaussian requires exponentially many repetitions; ordinary
amplitude amplification still has an exponential normalization factor.
But analytic evaluation to the requisite absolute accuracy needs only
`O(D²)` precision bits. Small mass is not an arithmetic precision lower
bound against an implicit theta evaluation.

The source already constructs a fixed-rank menu of odd affine windows
from the input, one of which contains a rotation of a global minimum.
A genuinely normalized Gaussian on a winning window at this temperature
hits the first shell with probability above `.99`. Zero is absent from
that distribution, so the preceding origin-rejection price does not apply
to a direct sampler for it. Its uniform preparation cost remains unproved.

[Shifted Gibbs rejection](../../GIBBS_FACTORY.md) gives the exact success
mass `M s^(cL) tau^(mu-L)/(theta(s)^D-1)`. If the certified shift is the
true minimum, the temperature penalty disappears, but a uniform efficient
certificate and lower bound on the remaining reference mass are still
needed. [Sequential cooling](../../COOLING_ROUTE.md) proves that diagonal
filters alone preserve the initial joint accepted shortest mass, even
with the optimal shift and constant success at every individual stage.
That result explicitly permits a different sampler with redistribution.

Granting the exact global class-norm floor does not fix this particular
kernel on the high-minimum classes in
[the convex-certificate bound](../dyadic-single-row/CONVEX_CERTIFICATE_COST.md#granting-class-norms-and-small-rank-integer-minima-on-each-branch).
There `kappa=m_c^(2/D)<=(1-delta)mu` for a fixed `delta>0`. With an integer
shift `1<=L<=kappa`, `tau=exp(-beta)`, and the kernel's integers `c,L>=1`,
one has `s^(cL)<=s` and `theta(s)^D-1>=2Ds`. Packing gives `M<=3^D`.
Its displayed success formula therefore implies

    p_shortest <= (3^D/(2D)) exp(-beta delta mu)
               = exp(-Omega(D²))

at the stated cold temperature and `mu=Omega(D)`. This grants acquisition
of `kappa` for free and still only bounds the specified product-reference
rejection kernel. A stronger input-derived shift or a different reference
distribution is not covered.

The reviewed sources therefore provide cheap tangent support, correct
global objectives, and cold surrogates with adequate accuracy. They do
not yet price a universally successful contact computation or a uniformly
normalized cold sampler. Sparse certificates and nonlocal arithmetic
selection remain possible; the unrestricted goal is not established.

The independently checked [all-level grid certificate note](ALL_LEVEL_GRID_SOS_BOUNDARY.md)
also treats every class-norm metric floor simultaneously inside one
specified sums-of-squares system. Its linear degree bound preserves the
distinction between global arithmetic inequalities and exact Boolean
equalities; it is not a lower bound on unrestricted algorithms or on all
compressed proofs.
