# A constant-branch graph certificate at unbounded written height

The Gaussian cap-17 proof has a special-family extension whose acquisition
does not enumerate energy or correlation levels. This is an unconditional
polynomial-bit certificate compiler for a recognizable family, not coverage
of arbitrary graph rows or metrics. It supplements the numerical-threshold
compiler in [gaussian-energy-certificates](gaussian-energy-certificates/README.md).

## Statement

Let `G` be a positive definite integral Gram matrix and let the integral
matrix `J` satisfy `J^2=-I` and `J^T G J=G`. For any even integer `k>=4`, put
`Q=k^2` and `H=I+kJ`. On the graph

    y=Hx+Qz,  x,z in Z^d,
    E=q_G(x)+q_G(y),

every nonzero word has `E>=Q+2`. If a public vector `c` with `q_G(c)=1`
is available, `(c,Hc)` attains `Q+2`, proving the exact minimum.
Checking the hypotheses, constructing the identities below, and checking
that witness all take polynomial time in the input dimensions and written
bit lengths. No norm-one vector is assumed cheaply available in an
arbitrary metric. For `G=I`, a coordinate vector provides one.

## Constant-branch proof

Write `S=q_G(x)`, `T=q_G(y)`, and `R=<x,y>_G`. All three are integers.
The marking implies `J^T G=-GJ`, and therefore

    H^T G H=(1+Q)G,
    T-(1+Q)S is divisible by 2Q,
    R-S is divisible by Q.

The second assertion uses even `Q`; its quotient is the explicit integer
polynomial `<Hx,z>_G+(Q/2)q_G(z)`. Suppose `1<=E<=Q+1`.

If `S` is odd, `T-S` is an odd multiple of `Q`. Since
`|T-S|<=E<=Q+1<2Q`, it is `Q` or `-Q`. In the first case,
`E=2S+Q>=Q+2`. In the second, `S>=Q` and oddness forces
`S>=Q+1`, giving `E=2S-Q>=Q+2`. Both contradict the cap.

If `S` is even, `T-S` is divisible by `2Q`, so the same interval forces
`T=S`. Then `0<S<=Q/2`; `S=0` would make the whole word zero.
Positivity of `q_G(y+x)` and `q_G(y-x)` gives `-S<=R<=S`.
Together with `R=S mod Q`, this leaves only

    R=S, or S=Q/2 and R=-S.

In the first branch, `q_G(y-x)=0`, hence `y=x`. The graph equation
then makes `kJx` divisible by `k^2`, so `k` divides `x` because `J`
is unimodular. Nonzero integral vectors have `q_G>=1`; therefore
`S>=k^2=Q`, a contradiction.

In the second branch, `q_G(y+x)=0`, hence `y=-x`. The graph equation
makes `(2I+kJ)x` divisible by `Q`. Multiplication by `2I-kJ` gives
`(Q+4)x=0 mod Q`, hence `4x=0 mod Q`. Since `4` divides `Q`, this
implies that `Q/4` divides `x`. Consequently
`S>=Q^2/16>Q/2`, since `Q>=16`, again a contradiction.
This finishes the lower proof with a constant number of
arithmetic branches, independent of the numerical size of `Q`.

## What this establishes

The construction uses same-variable norm identities, exact integer
congruences, and coordinate divisibility. It can be recorded as a shared
algebraic derivation and integer interval proof, using polynomial-bit
integer arithmetic. Every positivity statement has
an exact rational LDL certificate from `G`. There is no enumeration over
the `Q/2` possible even energy levels.

For `G=I_2` and the Gaussian quarter-turn, this gives
`y=(1+ki)x+k^2z` with exact minimum `k^2+2` for every even integer
`k>=4`. The two-energy congruence alone admits `S=T=2` at energy four,
for all these inputs. The case `k=4` is the frozen energy-18 example.
For arbitrary dyadic conductor, the half-turn `J_0^(n/2)` supplies the
required complex structure; the same proof works in every ring rank
whenever the graph has this form and its metric is integral and invariant.

The proof does not uniquely require a quartic or tensor certificate:
after the energy congruence forces `S=T`, the quadratic squared norms
already give the needed correlation interval. It is nevertheless a
concrete example in which additional exact arithmetic composition removes
a numerical-energy loop. General rows need not force equal energies or
alignment, and arbitrary metrics need not expose a norm-one witness.
No claim is made that the minimum is `(Q+2)` times the minimum of an
arbitrary base metric, or that this recognizable family covers the
unrestricted exact-SVP objective.

The root independently checked the constant-branch proof and observed
that the final divisibility argument works for every even `k>=4`, extending
the initial power-of-two formulation without changing its cost or scope.

This note is a symbolic theorem and compiler specification. It adds no
experimental run and changes none of the frozen Gaussian artifacts.
