# Why the existing pair model and the literal three-square ray stall

This is a symbolic diagnostic, not another optimization run. Original case3
and the input-derived Q,H,ambient factorization are bound by the root's
[separate structural record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-graph-structure/result.json).

The coupled ambient Hermitian determinant is

    5+2(ζ+ζ̄)=(2+ζ)(2+ζ̄).

In degree16 its real norm is Norm_E(2+ζ)=2^16+1=65537. The graph modulus is8,
so metric covolume V=8^16*65537. The
[orthogonal-frame theorem](../ORTHOGONAL_FRAME_INDEX_AND_CONTENT.md) gives
kappa>=1/(4^8 V) for every primitive homogeneous orthogonal-pair product.
Its strict cap is therefore B<2 V^(1/16), approximately32, whereas the saved
incumbent48 gives cap47 and the energy content is1. This obstruction is
independent of the written basis or choice of orthogonal direction. Passing
to the index-two even submodule only increases its frame threshold by2^(1/16),
still below its rounded cap46.

The exact three-square factorization is

    q(x,y)=||(1+ζ)x||²+||x+y||²+||y||².

It provides nonorthogonal factors, but its literal unshifted product also
discards too much graph coupling. With π=1−ζ, the acquired row has reduction

    H mod2 = X²(1+X)^4(1+X+...+X^6).

The last factor is a unit moduloπ, so v_π(H)=4. The three image ideals for
the graph y=Hx+8k are πR, R, π^4R. Their norms are2,1,16. After dividing
these image ideals locally, all three maps reduce to the same nonzero
x-functional moduloπ. An x-unit word makes all three normalized factors
units, so there is no extra dyadic product content. At odd residue primes,
three proper homogeneous hyperplanes cannot cover the residue space; their
cardinalities here exceed3. The exact Gaussian norm-value divisor therefore
has squared absolute value32.

On the real coefficient space, x=y=1 has q=7 and

    |Norm_(E/Q(i))((1+ζ)x(x+y)y)/g|²
      = Norm_E(2(1+ζ))/32 = 2^12 = 4096.

Consequently no correct global-real-ball upper bound for this same normalized
ray, or any positive power of it, can be less than1 on the cap47 ball. This
also blocks normalization-only use on the x-unit arithmetic branch. It does
not block a shifted product, a mixture, or a reference conditioned on additional
joint graph equations: those can exclude the displayed real point.

The unit recurrence U=1+...+X^6, V=3+2X+4X²+2X³+3X⁴ retains the graph
equivalence Uy−Vx=0 mod8. The root record verifies it directly from G,J.
A literal forward trellis stores six y-residues and four x-residues, hence
8^10 states before periodic closure and energy restrictions. No such trellis
was allocated here, and no affordable compressed optimizer has been claimed.
The subsequent [six-slot transfer](../COUPLED_GRAPH_SIX_SLOT_TRANSFER.md)
reduces the residue-state representation by retaining accumulated pending
constraint contributions. Its state and exact boundary-closure costs remain
separately priced there; the literal ten-slot count is not a lower bound on
all transfer representations.
