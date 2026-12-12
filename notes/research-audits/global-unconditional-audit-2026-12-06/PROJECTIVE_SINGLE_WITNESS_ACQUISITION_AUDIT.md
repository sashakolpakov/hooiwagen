# Priced single-witness reductions and their remaining inputs

The existing [projective residue descent](../../PROJECTIVE_RESIDUE_DESCENT.md)
avoids numerical-index enumeration. The
[quaternion trace algorithm](../../INERT_QUATERNION_TRACES.md) also avoids
large residue-field enumeration under its norm and probe hypotheses.
Neither currently supplies an unrestricted optimizer. This audit checks
their missing inputs, rather than proposing another exact-SVP oracle.
It reviews the linked descent, predictor and factorization results; it
does not claim an exhaustive search of every repository note or every
possible predictor theorem.

## Supplied residues give a complete algorithm

Let `L` have fixed ring rank `r`, dyadic degree `n`, and written Gram and
scalar action. Supply a split prime `p`, its roots, and lists of at most
`ell` actual values in `L/P_rho L`. Suppose one minimum `f` and one scalar
`c ∈ F_p^×` satisfy `0 != c(f mod P_rho L) ∈ list_rho` at `s` roots.
Independent rootwise rescaling does not supply this hypothesis.

Set `t` minimally with `p^t>(4rn)^n`. Guessing automorphisms, `t` sites
and pairs of entries constructs twisted doubles of index
`p^((2r-1)t)`. A correct double's first canonical term is the field line
through `(f,f)`. Diagonal intersection and saturation produce a lattice
containing a minimum in dimension below `8n/s`. Incorrect branches also
have small or zero diagonal intersections, so every leaf is priced.
For `s>=8` and `s²>=2nt`, the total bound is

    n binomial(n,t) ell^(2t) · 2^O(n/s) · QP_r(n) · poly(S).

The index contributes `O(rt log p)` bits. At native-scale
`2^(n/4)<=p<2^(n/4+1)`, one has `t=O_r(log n)`. A supplier with
`s>=n/polylog(n)`, `log ell=polylog(n)` and matching total cost would
therefore suffice. Its acquisition is not part of the theorem. Merely
bounding `ell` by a polynomial in arbitrary written height does not
preserve polynomial height dependence after the exponent `2t`.

The stronger [dense pricing theorem](../../DENSE_PROJECTIVE_PRICING.md)
already gives deterministic classical polynomial reconstruction from
constant-size lists agreeing at `n/(log(2n))^e` roots for fixed `e<1/4`,
even on arbitrary invariant metrics. Reconstruction is not its open step.

## The weaker absolute-residue requirement is also unproved globally

The absolute variant needs only `u` correct quotient values with

    p^(u/n) > (C_D+1) sqrt(n),       D=rn,
    C_D=sqrt(1+4 Phi_D²),           Phi_D=(sqrt(D)+7)²/(2 pi).

One approximate-CVP call then exactly decodes each named coset. Trying
positions and entries costs `binomial(n,u) ell^u QP_r(n) poly(S)`;
native-scale `p` gives `u=O_r(log n)`. Thus absolute readings need far
fewer agreements than the common-scale overlap argument.

Calibrated dual coordinates bound the coefficient heights of integral
observables of a minimum by a polynomial in `n`, independently of Gram
height. They do not list those observables' values at a split root: each
reading still combines all coefficients. The concrete supplier in
[rotated digit windows](../../ROTATED_DIGIT_WINDOWS.md) needs a priced
path graph and polynomial relations with nonzero specializations. When
all specializations vanish, it supplies no restriction. Its extension
to calibrated coordinates explicitly keeps the affordable-graph and
informative-report hypotheses. It does not guarantee even the required
`O(log n)` absolute agreements on every input.

Completing lists with all `p^r` values gives, at `u` fixed sites,

    p^(ru) > ((C_D+1) sqrt(n))^(rn) = exp(Ω_r(n log n)).

Taking the ordinary square root remains exponential. All projective
lines in a `2r`-dimensional quotient likewise number at least
`p^(2r-1)` per site, so exhaustive `t`-site choices cost at least
`p^((2r-1)t)`. These are brute-force costs, not lower bounds on an
input-aware predictor.

[Common predictors](../../COMMON_PROJECTIVE_PREDICTOR.md),
[edge votes](../../PROJECTIVE_EDGE_VOTES.md), and
[window descent](../../PROJECTIVE_WINDOW_DESCENT.md) price unknown
coefficients, suitable joint vote margins, and all subsequent branches,
respectively. None proves a uniform supplier of the agreeing readings.

## Deterministic half-field factors do not force a principal probe side

On the odd-order unitary class subgroup `H_n`, write `sigma(ζ)=-ζ`.
The intrinsic direct sum `H_n=H_+ ⊕ H_-` has `sigma` acting as `+1,-1`.
The [deterministic factors](../dyadic-single-row/DETERMINISTIC_HALF_FIELD_FACTORS.md)
represent `(1+sigma)c/2` and `(1-sigma)c/2`. Thus the standard half-field
factor `C_F` is principal exactly when the plus component vanishes.
Scalar transports cannot change these components.

The norm-extension proof in
[slope ideal descent](../../SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)
gives `|H_+|=h_minus(n/2)` and `|H_-|=h_minus(n)/h_minus(n/2)`.
The stored exact [class-number results](../../../code/research-audits/global-unconditional-audit-2026-12-06/descent-class-count/results.json)
give `|H_64|=359057=17·21121`. Hence precisely
`(17-1)(21121-1)=337920` classes have both factors nonprincipal. Even
allowing either factor as the easy side covers only
`21137/359057`, about `5.887%`. At degree 32 the standard half-field
subgroup is trivial, so `C_F` is always principal; this special fact does
not persist. These counts concern the stated factorization, not all
possible quaternion algorithms.

With principal `C_F` and supplied reduced norm normalized to an inert
rational prime `p`, the two norm-one probes give trace-square bounds
`L_j<=16p²`. The full trace search costs `n^O(1+p²) poly(beta)`, including
failed trials. This removes the `p^(n/4)` neighbor enumeration for small
`p`. It does not acquire a minimum's norm, make that norm ideal rational
inert, or bound `p²` by a polylogarithm.

There is a useful exact strengthening of this scope check. If a minimum
of the canonical quaternion lattice has reduced norm ideal `(b)=aO`,
then necessarily `b=a` and its energy is `a`. Indeed the source's
positive-unit square property gives `b=a e²` for a real unit `e`. The
lattice is `O`-stable, so division by `e` gives another word of energy
`a`. Minimality gives `mu<=a`, whereas AM–GM and `N(e²)=1` give
`mu=av(b)=a av(e²)>=a`. Equality forces `e²=1`. Thus even allowing an
unknown positive unit does not hide a large minimum behind a small
rational norm ideal. In particular small `p` misses the canonical
families with minimum `Ω(n)`, independently of the probe-factor issue.

For arbitrary factors and a supplied rational norm ideal `(b)=aO`, the
source gives one exact half-degree call and extra cost
`n^O(1+a^4) poly(beta)`. This is a valid reduction for that norm problem.
It does not guarantee such an affordable norm ideal for an unrestricted
minimum or throughout a recursive search.

Both routes escape the theta DP's numerical-index parameter under their
stated hypotheses. Global coefficient transport supplies neither the
agreeing residues nor affordable norm/probe data. The unrestricted
exact-SVP conclusion therefore remains unproved.
