# Basis-direction orthogonal product bank

Design only: no new flag acquisition, norm evaluation or solver run has
occurred. Keep all eight original inputs from
[arithmetic-rounded-products](../arithmetic-rounded-products/README.md).
This is a separate fixed bank, not a retuned earlier run or a global
success claim.

## Intrinsic flags from a verified metric basis

Reuse only each saved input G,J and verified unimodular metric basis U,
plus its rational equivariant chart C. Strip all old hypotheses, image
ideals, covers, minima and witnesses. Recompute the energy content and
least column energy directly from G,U, and recompute/verify H from C^T G C.
The four bases that did not meet the prior strict LLL conditions remain
valid unimodular bases; no LLL bound is needed here.

For EVERY column j=0,...,2n-1, put w=Ue_j and v=C^-1 w in E^2. Under the
linear-first convention h(x,y)=x^T H bar(y), set

    a_v(x)=h(x,v),       a_v=(H bar(v))^T,
    b_v(x)=-v_1*x_0+v_0*x_1.

Then a_v H^(-T) bar(b_v)^T=bar(v)^T bar(b_v)^T=0. Both forms are nonzero
and independent because a_v(v)=h(v,v)>0 while b_v(v)=0.
Their kernels are the E-orthogonal complement of Ev and Ev itself.

This is independent of the auxiliary E-chart for a FIXED physical basis U.
Indeed, with V=[w,Jw,...,J^(n-1)w], the unnormalized original-coordinate
coefficient matrix of a_v is exactly V^T G. The b_v matrix kills V and has
rank n. Those identities will be checked directly. The basis U itself is
still input-basis dependent; no canonical reduction or universal capture
claim follows.

Normalize each field covector projectively by its first nonzero coefficient
for exact keys, recording the normalization scalar. Deduplicate unordered
flags (a,b) up to swapping. Record all 2n column-to-flag assignments and
charge the work of every column, including duplicates. There are at most
2n unique flags and at most 4n acquired form images. This is the complete
declared basis-column schedule, with no selection by observed score.

## Complete fixed schedule

1. Validate original data and cached basis/chart certificates. Compute
   g=gcd(Gii,2Gij), attained U0=min_j (Ue_j)^T G(Ue_j), and cap B=U0-g.
2. Construct all 2n flags in column order and their projective deduplication.
3. Evaluate every unique flag in first-occurrence order. Acquire both exact
   image ideals from the ORIGINAL module using the pinned Gaussian-basis
   core. Evaluate each single ray and the sharp orthogonal pair constant

       kappa_pair=Norm_F(eta_aa*eta_bb/4)/|g_a*g_b|^2.

   Preserve every failed test. Record powers r=1,2,4 of the same orthogonal
   Fock reference, but use the sharper direct constant for actual covers.
   No extra random pairs or small covector grid is added.
4. Only after the full bank is evaluated, choose the first passing cover
   in the fixed order (flag index, single a, single b, pair). Resolve all its
   children using the earlier exact saturation, determinant/grid bounds,
   then at most two unary calls with the SAME 25,000-node / 5-second caps.
   A node stop is UNKNOWN. No alternate-cover retry, recursive descent,
   archived shortest word or enlarged child budget is introduced.

A budget stop before the bank is complete records the completed prefix and
returns UNKNOWN with a valid incumbent; it is not a no-flag theorem. A
completed bank with no passing test is also UNKNOWN. Successful readout
requires complete coverage of all through-cap words and all selected
children resolved. All eight inputs remain in the report even if the new
bank loses a success of the old dictionary.

## Reuse, costs and fixed caps

Read the old saved data and pin source/data hashes. Do NOT call an earlier
optimizer/checker main or recompute its preparation. Reuse only exact core
utilities for field arithmetic, image ideals and child resolution. The
new checker may reuse pinned independent arithmetic/replay helpers, with
new direction, schedule and original-coordinate flag checks.

Report new acquisition/checking cost separately from inherited preparation.
Stored per-case GP preparation time is an exact recorded component. Chart
acquisition was not separately timed previously, so also report the full
old main-worker process time (18.914416 seconds) and fixture/seal time
(0.292569 seconds) as a conservative inherited-cost envelope. Do not claim
that merely reading U,C makes their original acquisition free. The old
independent-checker time is separate and is not rerun.

Use the SAME limits as the previous panel: 45 seconds per case including
imports/serialization, 100,000 Gaussian Euclidean divisions, at most two
5-second / 25,000-node unary calls inside the case, 90 seconds for the
independent checker, and 480 seconds aggregate. Atomic checkpoints retain
valid witnesses, full completed flag records and all failures. No new
arithmetic before protocol/source/checker review and sealing.

The regression's basis energies were already saved as
6,6,6,6,6,8,8,6. ALL eight columns are included; neither the energy8 columns
nor a known successful slope are singled out. No outcome is promised.

## Canonical unitary child recognition: current implementation gap

The existing
[factor-free theta DP](../../../../code/research-audits/global-unconditional-audit-2026-12-06/generic-unitary-theta/solver.py) accepts an acquired
rational coefficient basis B with B^T B=G_child and the correct scalar
action. It canonicalizes that ideal basis by HNF, but this does not acquire
a canonical metric embedding from an arbitrary marked G_child,J_child.
Its cost remains numerical in the intersection index.

The repository's small recognition examples use LLL proposals for an
orthonormal basis or `bnfisprincipal`, then verify exact field norms and
ideals. They explicitly substitute for, rather than implement, the general
Lenstra--Silverberg prescribed-generator routine; see
`experiments/hidden_band_metric_recovery.gp` (`try_model`) and
`experiments/frobenius_norm_completion.gp` (`prescribed_generator`).
A supplied energy1 word can certify a principal unitary model by its orbit;
this cannot recognize the nonprincipal U193 case whose minimum is3.

One can cheaply verify a proposed rational canonical embedding, and very
special scalar square metrics admit a direct one. General norm-one metric
normalization is still an acquisition dependency. Supplying the archived
U193 coefficient basis or its known minimum to an arbitrary child would
violate this input-only experiment. Therefore this fixed panel keeps the
same generic unary fallback and records the recognition gap without adding
an unpriced oracle. A future canonical recognition backend must first
acquire and price that embedding from the child input itself.
