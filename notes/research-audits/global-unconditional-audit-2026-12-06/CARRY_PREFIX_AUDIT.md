# What an exact carry-prefix branch contains

This audit tests a proposed global route: combine a cheap carry lower bound with exact fiber pricing, and prune whole residue classes recursively. The calculation below identifies the actual subproblem at a prefix. It does not prove that efficient pruning is impossible, and does not supply a uniform quasipolynomial optimizer.

The existing [bulk carry-pricing theorem](../dyadic-single-row/BULK_CARRY_PRICING.md) is a stronger prior obstacle to **arbitrary** branch pricing: a prescribed carry-parity decision is NP-complete even below the exact zero-carry incumbent. Its hard branches lie well above the genuine homogeneous minimum, so it is not a hardness theorem for global shortest-vector search. The present identity explains the exact affine child and its endpoints; it should not be presented as the first identification of a branch-pricing obstacle. [Integral bulk congruence prices](../dyadic-single-row/INTEGRAL_BULK_CONGRUENCE_PRICES.md) separately establishes limits on partial-congruence and projection relaxations at the actual first minimum.

Let `R = Z[X]/(X^n+1)`, `Q = S M`, `S = 2^s`, `M = 2^t`, and `H = 1 + S K`, using fixed integral representatives. Assume `K` is a unit modulo `2R`. Put

\[
\Gamma_H(Q)=\{(x,y)\in R^2:y-Hx\in QR\},\qquad z=(y-x)/S.
\]

The carry is integral, and `z = Kx mod MR`. The norm throughout is the ordinary sum of squared coefficient norms.

## Exact branch identity

For `0 <= k <= t`, put `p = 2^k` and fix `a in R/pR`. Choose an integral representative

\[
x_0=K^{-1}a\pmod {pR},\qquad w_0=(x_0,Hx_0).
\]

For the zero residue choose `x0 = 0`. Then

\[
\boxed{\{w\in\Gamma_H(Q):z(w)=a\pmod {pR}\}
       =w_0+p\Gamma_H(Q/p).}
\tag{1}
\]

Indeed `p | M`, so the prefix condition is exactly `Kx = a mod pR`, hence `x = x0 mod pR`. Subtracting `w0` from a parent word makes both tracks divisible by `p`; division gives an integral pair `(u,v)` satisfying `v-Hu = 0 mod (Q/p)R`. Conversely, if `(u,v)` belongs to this child graph, then

\[
z(w_0+p(u,v))=Kx_0+pKu+M b
\]

for some `b in R`, which has residue `a mod pR`. These operations provide exact witnesses and inverse maps, not just an equality of real spans.

Consequently, for a nonzero prefix the exact branch minimum is

\[
p^2\operatorname{dist}\!\left(-w_0/p,\Gamma_H(Q/p)\right)^2.
\tag{2}
\]

The target has rational coefficients with denominator dividing `p`. A returned child closest vector `v` maps to the integral parent word `w0 + p v`; no extra divisibility assumption on a closest vector is needed. A nonzero prefix excludes the origin automatically. For the zero prefix, exclude the origin in the child and the exact branch minimum is `p^2 lambda_1(Gamma_H(Q/p))^2`. At `k=0`, this is precisely the original nonzero SVP problem.

At the other endpoint `k=t`, `Q/p=S` and `H=1 mod SR`, so the child is `Gamma_1(S)`. Its coefficient coordinates separate into ordinary two-dimensional congruence lattices, and an individual affine branch is polynomial-time priceable by fixed-dimensional CVP. There are still `M^n` possible prefixes. Fixing the carry **modulo M** is not fixing its complete integer value: the branch contains carries `a+M b`. This endpoint does not justify replacing the intermediate child with a unary ideal.

For comparison, fixing the entire integer carry `z` gives precisely the unary affine ideal `Kx = z mod MR`, with energy

\[
2\|x+Sz/2\|^2+(S^2/2)\|z\|^2.
\]

That is the polynomial-time fiber operation in [the half-prefix algorithm](../dyadic-single-row/HALF_PREFIX_AND_RANK.md). Equation (1) shows why it cannot simply be applied to an unresolved carry prefix: that prefix still has an additional variable track.

## Generic exact branch pricing already contains unrestricted unary SVP

The unit condition on `K` does not prevent a universal source reduction. In the unary [dyadic graph compiler](../../DYADIC_GRAPH_LIFT.md#an-unscaled-graph-with-a-unit-multiplier), round `QU` coefficientwise to `3 mod 4R`, meaning residue three in the constant coefficient and zero in all others. Each coefficient error is at most two, so the multiplication error operator has norm at most `C=2n`. Choose the added scalar `a` to be a positive multiple of four with `a>=16C(B+2)`. The compiled slope `H=P+a` then satisfies

\[
H=3\pmod {4R},\qquad S=2,\qquad K=(H-1)/2=1\pmod {2R}.
\]

The compiler's grade condition `(2aC+C^2)(B+2)<(1+a^2)/4` still holds. Choose its dyadic modulus `Qc`, at least four, large enough for the original strict separation condition

\[
Q_c>D^{1/n}(1+a+C)\sqrt{(1+a^2)(B+1/2)}.
\]

The prescribed rounding, this choice and decoding all have polynomial written-bit cost. The coefficient conversion and graph compiler therefore still send every arbitrary-metric rank-one source, including nonprincipal modules, to a child `Gamma_H(Qc)` in this unit-`K` subclass, with every child minimizer decoding to a source minimizer. As in the original compiler, original ties may split.

Now consider the **generic parent graph** `Gamma_H(2Qc)` with the same integral `H` and `S=2`. Its carry-zero prefix modulo `2R` is, by (1), exactly `2 Gamma_H(Qc)`. Thus its nonzero branch minimum is four times the child minimum. The parent is not claimed to be the output of the same original compiler run. A routine that exactly prices arbitrary such zero-prefix branches in quasipolynomial time would nevertheless solve unrestricted unary SVP. A decision routine for emptiness through an arbitrary written threshold has the same consequence using the repository's existing search-from-values reduction.

This argument concerns **exact generic branch pricing**. A cheap sufficient lower bound need not compute that branch's true optimum. It remains possible that such bounds, coupled with a useful search order, prune all losing branches on every input at bounded total cost; that is the missing algorithmic claim to prove.

## A regression for a cheap branch lower bound

Relaxing the child graph in (1) to `R^2` gives the valid bound `dist(w0,pR^2)^2`. For `k=1` and even `S`, this equals `2 wt(K^{-1}a mod 2R)`, since `H=1 mod 2R`. It is cheap, but can fail to prune every binary branch even on a separable family.

Take `K=1`, `M=S=2^s`, `s>=1`, `Q=S^2`, and `H=1+S`. The exact graph minimum is

\[
\mu=(S-1)^2+1.
\]

To prove this it suffices to work in one coefficient, since `H` is an ordinary integer. A nonzero carry has `x = z mod S` and energy at least `S^2 z^2/2`. Thus `|z|>=2` costs at least `2S^2`; zero carry and a nonzero word costs at least `2S^2`. For `z=1`, minimizing `x^2+(x+S)^2` over `x=1 mod S` gives `(x,y)=(1-S,1)` and the displayed value. The negative case is symmetric. Summing coefficient energies proves the full lattice assertion.

If `mu>2n`, all `2^n` binary prefixes have this relaxed lower bound at most `2n`, below an already optimal incumbent. Independent examination of all prefixes would therefore take exponential work. Here separability immediately supplies stronger exact branch prices, so this example is expressly **not** a lower bound against branch pruning in general. It is a useful control against claiming that the ambient-grid bound alone provides coverage at bounded total cost.

The class-counting result in [the half-prefix note](../dyadic-single-row/HALF_PREFIX_AND_RANK.md#changing-the-marked-coordinates) excludes a different proposal: sorting complete feasible carries by their own norm. It does not exclude a joint integral-lift certificate that rejects many carries at once. A successful global argument still needs both a sound, efficiently computed bound and a uniform bound on the number and cost of nodes that survive it, while retaining at least one minimum.

## Verification scope

[The independent small replay](../../../code/research-audits/global-unconditional-audit-2026-12-06/check_carry_prefix.py) uses direct negacyclic coefficient multiplication and bounded integer boxes to check (1) in both directions, including zero and nonzero prefixes and `k=t`. It also checks complete physical boxes for the separable minimum controls. These finite checks support the algebra; they do not establish the missing global complexity bound. No quantum computation is performed.

Running `python3 -B research-audits/global-unconditional-audit-2026-12-06/check_carry_prefix.py` passed 131 parent membership checks, 31,388 child membership checks, 332 prefixes and three separable minimum controls. [Recorded result](../../../code/research-audits/global-unconditional-audit-2026-12-06/carry_prefix_results.json). The run writes no existing result files. The finite checks validate the branch identity and separable controls; the compiler-rounding extension above is a mathematical proof, not an additional computational experiment.
