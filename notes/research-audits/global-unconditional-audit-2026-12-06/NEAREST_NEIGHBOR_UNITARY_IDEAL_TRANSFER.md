# Exact transfer for the saved nearest-neighbor unitary-ideal perturbation

Status: analytic theorem and proposed finite schedule only. No executable source,
fixture, candidate arithmetic, transfer run, or historical replay accompanies
this note. It does not change the sealed index-four orbit-product operation.

## Input binding and scope

Let `n=32`, `p=193`, and let `T` be the canonical negacyclic shift:

    T(x_0,...,x_31)=(-x_31,x_0,...,x_30).

The saved [case_3.json](../../../code/research-audits/global-unconditional-audit-2026-12-06/sparse-factor-unary-theta/run/case_3.json), for
`saved-unary-6`, contains an acquired rational embedding `B`, denominator
193, `embedding_verified=true`, determinant-one original Gram, and
intersection index 193. Its [README](sparse-factor-unary-theta/README.md)
describes the independent verification. These are existing records, read
without recomputing them. A future operation must bind their hashes and
recheck against the actual new original input `(G',J)`:

1. `B` is invertible, `B^T B=G_0`, `BJ=TB`, and `T^32=-I`.
2. `G'=G_0(3I+J+J^-1)=B^T(3I+T+T^T)B`.
3. For `I=B Z^32` and `M=I intersect Z^32`, both indices
   `[Z^32:M]=[I:M]=p` hold. The integral basis of `M` is an exact
   intersection, not a primitive saturation.
4. `pB` is integral. An original integral word of `G'`-energy at most 9 is
   verified independently.

The source-only construction in
[build_panel.py](../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/build_panel.py) explicitly
uses this metric perturbation. The index-four
[protocol](unary-index-four-orbit-products/PROTOCOL.md) binds cap 8 and
incumbent 9. This note does not use the archived canonical minimum 3;
the identities and indices above suffice.

The same transfer applies more generally with a prime numerical index and
verified rational canonical embedding. Its cost is polynomial in the
**numerical** index and coordinate alphabet, not their bit lengths.

## Exact energy, syndrome, and alphabet

In canonical coordinates,

    q'(x)=3 sum_i x_i^2
          +2 sum_(i=1)^31 x_i x_(i-1)-2 x_0 x_31.             (1)

Orthogonality of `T` gives

    q'(x)=3||x||^2+2<x,Tx> >= ||x||^2.                       (2)

Every word through energy 9 therefore lies in `[-3,3]^32`. The verified
incumbent ensures that minimizing on this entire box finds the global
minimum. Words in the box above energy 9 do not affect correctness.

Let `H` be an integral column basis of `M`, `|det H|=p`. Its inverse has
denominators dividing `p`. Choose a nonintegral row and set
`a=p*row(H^-1) mod p`. This nonzero row annihilates `M`; its kernel has
index `p`, so

    M={z in Z^32 : a dot z=0 mod p}.                         (3)

This avoids a Smith transform for the syndrome. Acquisition of `H` is
exact rational lattice intersection and HNF, retaining inclusion and
original-word certificates.

Choose a nonintegral original column `v` of `B`. Its class generates the
prime-order quotient `I/M`. For `c in F_p`, center the numerators of `cv`
modulo `p` to obtain `r_i in [-96,96]`. Put `w=cv-r/p in Z^32` and
`b=a dot w mod p`. Then

    cv+M={r/p+z : z in Z^32, a dot z=b mod p}.               (4)

For coordinate `i`, use the exact list

    Z_i={z in Z : -3 <= r_i/p+z <= 3},
    t_i(z)=r_i+p z.

There are at most seven entries per list.

## Four quotient representatives

Both `I` and `Z^32`, hence `M`, are `T`-stable. The action on the
one-dimensional `F_p`-space `I/M` is multiplication by `lambda != 0`.
Since `T^32=-I`,

    lambda^32=-1,       ord(lambda)=64.                     (5)

Indeed the order divides 64 but not 32. The 192 nonzero classes thus form
exactly three length-64 orbits; together with zero, four representatives
suffice. Energy (1), the coordinate box and nonzeroness are `T`-invariant.

Acquire `lambda` using any nonzero fractional coordinate of `v` and `Tv`,
then verify `Tv-lambda*v in M`. Fix the schedule: zero first, then the
least unused nonzero `c` in `1,...,192`, marking all 64 elements of its
orbit, until none remain. Check exact disjoint coverage in `O(p)` modular
work. No old representative lookup, discrete logarithm or class-group
oracle is used. `J^2` would give six nonzero orbits and loses useful symmetry.

## Min-plus recurrence and exact closure

For a fixed representative and first digit `z_0 in Z_0`, keep states
`(s,z_i,epsilon)`: accumulated syndrome, current digit, and a flag recording
whether some physical numerator `t_j(z_j)` so far is nonzero. Costs are
integer energies scaled by `p^2`, including visited squares and internal
edges. Initialize

    D_0(a_0 z_0,z_0,[t_0 != 0])=3 t_0^2.

For `i=1,...,31`, every previous state and every `z in Z_i`, set

    s'       = s+a_i z mod p,
    epsilon' = epsilon OR [t_i(z) != 0],
    D_i(s',z,epsilon')
      = min(D_i(s',z,epsilon'),
            D_(i-1)(s,z_prev,epsilon)
            +3 t_i(z)^2+2 t_i(z)t_(i-1)(z_prev)).            (6)

At the final layer retain only `s=b` and `epsilon=true`, and add

    -2 t_0 t_31.                                           (7)

Minimize over terminal states, first digits and all four representatives,
then divide by `p^2`.

Every admissible physical word has exactly one path for its fixed first
digit and representative; (3)--(4) impose precisely membership. Conversely
each retained path gives a nonzero word of `I` in the box. Equations
(6)--(7) sum to (1). Bound (2) and the incumbent therefore prove that the
returned minimum is the unrestricted minimum of the original `G'`.

**A partial path must not be discarded merely because its current cost
exceeds `9p^2`.** Individual cross terms and the closing term can be
negative. The displayed recurrence has no such pruning. Any additional
pruning requires a separately proved admissible lower bound.

## Proposed complete schedule and certificate

If separately authorized after source and checker review:

1. Bind the saved embedding and original input; verify every identity,
   exact intersection, syndrome, quotient action and incumbent above.
2. Reacquire the four quotient representatives in the prescribed order and
   construct every coordinate digit list exactly.
3. Run every first-digit transfer for every representative. Do not stop
   at an improvement. Record every terminal minimum.
4. Backtrack a minimum path, form `x=r/p+z`, and verify `B^-1 x` is an
   integral original word whose original `G'`-energy is the reported value.
   Any representative rotation uses the recorded integral action.
5. Independently check initializations, every Bellman minimum, all terminal
   syndromes/flags/closures, quotient coverage, and the original witness.
   Interrupted work is `UNKNOWN` with verified incumbent, never an exact
   lower bound.

For alphabet bound `A=7` and `C=4` representatives there are at most
`2pA` states per layer per first digit and `A` outgoing choices per state.
Thus the complete transfer costs

    O(C n p A^3)                                           (8)

integer min-plus operations. A conservative literal bound is
`C*n*2*p*A^3` transition offers. Two layers use `O(pA)` working entries;
all predecessor layers for one first digit use `O(npA)` entries. A full
schedule of independently checkable layer records has `O(CnpA^2)` entries.
Costs have `O(log n+log p)` bits at this fixed coordinate radius; input
acquisition and original-witness conversion have polynomial written-bit
cost. Full minimum energies are retained without cap truncation.

This is a sparse transfer-tensor contraction with an explicit small
boundary state. It is a finite priced method for this nearest-neighbor
metric and numerical index, not a polynomial-`log p` solver for arbitrary
canonical ideals. No new minimum or runtime is claimed here.

## Review status

The parent independently derived the recurrence, four-coset reduction,
single-row syndrome and source bindings and completed full saved-text
review. In particular a final admissible path is an actual original
word; the box contains a global minimum because of (2) and the verified
incumbent. The independent auditor also completed full saved-text review:
the centered-coset sign, order-64 quotient, invariant box, unpruned
recurrence, closing edge and complete time/storage charges pass. No
candidate arithmetic was evaluated and no frozen source or theorem was
edited.
