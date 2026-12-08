# Identical factor theta series can give different product minima

The proposed modification of
[HALF_CLASS_THETA_COUPLING](../dyadic-single-row/HALF_CLASS_THETA_COUPLING.md)
is valid. It gives two **isometric** canonical row lattices and the identical
column lattice, while their products in the marked ambient field have different
minima whose ratio tends to infinity. Consequently the two complete unmarked
scalar theta series do not determine the product minimum, even through an
arbitrary nonlinear function. This is an information statement about that
interface, not a complexity lower bound for algorithms reading the marked
ideals or the joint Gram matrix.

## Parameters and the automorphism

Use the notation and lower-field ideals of the existing construction:

\[
 K=\mathbb Q(\zeta_{2n}),\quad R=\mathbb Z[\zeta_{2n}],\quad
 F=K^\sigma,\quad E=K^{j\sigma},\quad
 \sigma(\zeta)=-\zeta,\quad j(\zeta)=\zeta^{-1}.
\]

Fix a sufficiently large constant dyadic `m>=8`, put `e=n/m`, and choose the
same split prime `p<=n^C`. Let `P` be the selected prime of `K_m` over `p` and
put

\[
 B_u=P^2\bar P^{\,u},\quad T_u=\mu(B_u),\quad
 \ell=\lceil m p^{12/m}\rceil.
\]

Choose `m>12C`, so eventually `12 ell<e` and `4|e`. The previously proved
bounds give

\[
 p^{(4+2u)/m}\le T_u\le m p^{(4+2u)/m},\qquad
 T_1/T_0\ge p^{2/m}/m\longrightarrow\infty.
\]

In particular both minima grow. Define

\[
 \tau(\zeta)=i\zeta=\zeta^{1+n/2},\qquad i=\zeta^{n/2}.
\]

For `8|n`, the exponent `1+n/2` is a unit modulo `2n`, its square is
`1+n mod 2n`, and its fourth power is one. Thus `tau²=sigma`. Since `4|e`,
`tau(zeta^e)=zeta^e`, so `tau` fixes `K_m` pointwise. The Galois group is
abelian, hence `tau` preserves both `F` and `E`. Its restriction to `F` has
order two and sends the standard generator `eta=zeta²` to `-eta`.

Here is the direction of the action on prime ideals. If `Q_z=(p,zeta-z)`,
then an automorphism `g_a:zeta->zeta^a` sends

\[
                  Q_z\longmapsto Q_{z^{a^{-1}}}.
\]

For `tau`, `a^{-1}=1-n/2 mod 2n`. Write the roots above `bar P` as
`z_i=r_0 delta^i`, with `delta` of order `e`. Since `m` is even,
`z_i^(n/2)=r_0^(n/2)` is independent of `i`. This fixed value is a primitive
fourth root, equal to `delta^(e/4)` or its inverse. Therefore `tau` sends
`Q_i` to `Q_(i+epsilon e/4)` for one fixed sign `epsilon`. On the conjugate
primes it sends `jQ_i` to `jQ_(i+epsilon e/4)`. If that fiber is instead
indexed by ascending powers of `delta`, its index direction is reversed.
Since row exponents have period `e/2`, either sign induces the same exchange
on the row packets used below.

## Six disjoint packets and the two rows

Let `q=e/4`. In the first half of the sites use

| Role | First packet | Translated packet |
| --- | --- | --- |
| Variable | `A=[0,ell)` | `B=A+q` |
| Guard 1 | `G=[ell,2ell)` | `G+q` |
| Guard 2 | `H=[2ell,3ell)` | `H+q` |

The inequality `12 ell<e` makes all six packets disjoint and contained in
`[0,e/2)`. The row parameter `s` is one on both variable packets before
selection, two on both guard-1 packets, and zero elsewhere. The selected
variable packet gets `s=2`. Write `s_A,s_B` for selection of `A,B`,
respectively. The column parameter `t` is one on `A` and zero elsewhere.

As in the source construction, on the quartet
`(Q_i,sigma Q_i,jQ_i,j sigma Q_i)` the row and column exponents are

\[
             (s,s,-s,-s),\qquad (t,-t,-t,t),
\]

respectively. Extend them from unitary ideals `C_A,C_B` of `F` and a unitary
ideal `D` of `E`; multiply both rows by the common extension of
`(P/bar P)^2` from `K_m`. All other valuations are zero.

Translation by `q` exchanges `A,B`, exchanges each duplicated guard pair,
and preserves the complement. The row's `sigma`-periodicity removes the
direction ambiguity proved above. Since `tau` fixes the common base ideal,
the extended row ideals satisfy `(C_B R)=tau(C_A R)`. Contraction to `F`
therefore gives

\[
                       C_B=\tau|_F(C_A).
\]

There is no assertion that the column is `tau`-invariant: the comparison uses
the very same written ideal `D` in both inputs.

## The complete row theta series and inherited metric agree

For `x` in a subfield `L` of `K`, normalized trace gives

\[
 \frac{\operatorname{Tr}_{K/\mathbb Q}(x\bar x)}n
   =\frac{\operatorname{Tr}_{L/\mathbb Q}(x\bar x)}{[L:\mathbb Q]}.
\]

Thus the inherited canonical metric on each row is exactly its normalized
trace metric in `F`, with no scale or unrecorded polarization change. The
map `tau|_F:C_A->C_B` preserves this norm. More explicitly, in the standard
power basis of `eta=zeta²`, it is the signed coefficient map
`sum c_j eta^j -> sum (-1)^j c_j eta^j`. It is an isometry of the entire
underlying rational quadratic spaces and restricts to a bijection of the two
fractional ideals. Hence their full theta series agree coefficient by
coefficient. The column ideal and its inherited metric are identical.

This isometry is semilinear for the marked `F`-action. On the common real
subfield `F intersect E`, it sends the nonzero element `eta+eta^(-1)` to
its negative, so it does not preserve that marking pointwise.
Discarding that relative marking is precisely the information lost by the
two unmarked scalar theta series.

## Exact product minima

Put `I_A=(C_A R)(D R)` and `I_B=(C_B R)(D R)`. Their quartet exponents are

\[
                 (-2+s+t,-2+s-t,2-s-t,2-s+t).
\]

Thus both are unitary and their canonical lattices are integral unimodular.
At the selected overlap in `I_A`, `s=2,t=1`, while `I_B` has no packet with
both those values. Comparing valuations gives

\[
 B_1R\subseteq I_A\subseteq P^{-1}\bar P^{-2}R,\qquad
 B_0R\subseteq I_B\subseteq P^{-1}\bar P^{-2}R.
\]

The source's bounded-energy Vandermonde argument still applies verbatim to
these consecutive packets; the duplication introduces additional constraints
but weakens none. For completeness, write `x=sum_{a<e} zeta^a x_a`. The
upper ideal containment places all `x_a` in `P^{-1}bar P^{-2}`. Orthogonality
of the blocks and the norm bound `q(x_a)>=p^(-6/m)` for a nonzero coefficient
show that a word through `T_1` occupies at most `ell` blocks. On a consecutive
run of `ell` constrained roots, the first as many rows as occupied blocks
form an invertible Vandermonde matrix over the base local field. The nodes
`delta^a` are distinct; reversing their order on the conjugate fiber does
not affect invertibility. Therefore the site valuation bound holds on
every occupied coefficient `x_a`.

Guard 2 on the `P` side forces valuation at least two; guard 1 on the
`bar P` side forces valuation at least zero. The variable overlap in `I_A`
forces valuation at least one on the `bar P` side. Every coefficient is
integral at the other places. Combining this with the reverse containments
above proves

\[
 \{x\in I_A:q(x)\le T_1\}
      =\{x\in B_1R:q(x)\le T_1\},\qquad
 \{x\in I_B:q(x)\le T_1\}
      =\{x\in B_0R:q(x)\le T_1\}.
\]

The orthogonal block decomposition gives `mu(B_u R)=T_u`, so

\[
              \mu(I_A)=T_1,\qquad \mu(I_B)=T_0.
\]

The two inputs have identical row scalar theta series and identical column
scalar theta series, but different product minima. For every fixed
approximation factor the ratio eventually exceeds that factor. An arbitrary
function of those two unmarked series therefore cannot always return the
product minimum or a fixed-factor upper approximation. The conclusion also
holds if it receives the two unmarked lattice isometry types instead of
their theta series. The construction does not obstruct algorithms using the
joint marked data, including the promised-family solver already in the
source. It does not remove the large-quotient joint aggregation problem
identified in [the prime-neighbor audit](LARGE_PRIME_THETA_AGGREGATION_AUDIT.md).
