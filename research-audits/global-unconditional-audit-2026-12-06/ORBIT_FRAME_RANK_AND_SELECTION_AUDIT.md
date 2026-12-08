# Orbit frames: finite line readout and a selection boundary

This note separates a sufficient branch-rank condition from acquiring
enough passing orbit products. Full rank of the passing covector span
does NOT imply that condition. A small canonical example proves this
failure and admits a concrete mixed-product repair. No experiment is run.

## A completely checked finite frame gives lines

Use the [orbit-product setup](EXACT_FOUR_BLOCK_ORBIT_PRODUCT_GATE.md):
E/F has dyadic degree h, the original source has E-rank r, and its
F-rank is R=rh. Suppose t=R-1 passed orbit products are acquired,
from covectors ell_1,...,ell_t. Every through-cap word satisfies one
of the h^t linear systems

    ell_i(J^(j_i)x)=0,  1<=i<=t,
    (j_1,...,j_t) in {0,...,h-1}^t.               (1)

If EVERY such row system has rank R-1, its kernel is an F-line.
Saturate each kernel in the original source. Simultaneous cyclic
increment of the labels corresponds to the actual J-isometry. This
action on label tuples is free, so at most h^(t-1) representatives
are needed; duplicate actual lines may reduce the count further.
For t>=R, full-rank systems give only zero and may be dropped.
A lower-rank branch can be dropped only with an independent
through-cap exclusion certificate, not merely a dimension assertion.

All tests and maps are exact linear algebra, source intersection and
integer HNF/Smith arithmetic. The branch count is h^O(rh). For fixed
r and polylogarithmic h this is quasipolynomial. Each surviving child
has rank one over the lower field, resolving the rank growth of a
single-product cut. Successive branch-count products remain
quasipolynomial if the block sizes stay polylogarithmic: after the
first cut each stage has r=1, and sum log h over the tower is O(log n).
As elsewhere, per-node acquisition and original-height control must
also be charged; branch counting alone supplies neither.

Given a FINITE acquired bank of P passing covectors, one can enumerate
all P^t ordered choices and verify (1) for each. This is an exact
quasipolynomial frame search when P is quasipolynomial and t polylog.
If a frame exists in that bank, uniform ordered sampling has success
probability at least P^(-t). This prices a finite search and its mass;
it does not prove existence of a frame in an input-derived bank.

## Complete passing-span rank is insufficient

Take E=Q(zeta_8), F=Q(i), h=2 and the canonical source O_E^2.
In its orthonormal F-chart write coordinates X_0,...,X_3, paired into
the two E-coordinates. The metric is sum_j |X_j|^2 and the cap is 1.
The rotation sends each pair (X_0,X_1) to (iX_1,X_0), and similarly
for (X_2,X_3).

Every F-covector can be scaled to a primitive Gaussian-integer row
a=(a_0,...,a_3), with image ideal A_ell=Z[i]. The two original-real-
field values u=2*beta*bar(beta) have average

    (u+tau(u))/2 = (sum_j |a_j|^2)/2.             (2)

This follows directly from beta=(a_0+a_1/zeta,a_2+a_3/zeta)/2;
the cross terms cancel under tau(zeta)=-zeta. The exact sharp gate
at cap 1 requires max(u,tau(u))<1. Equation (2) therefore forces
sum |a_j|^2<2. Nonzero primitive rows have integral squared length,
so ALL passing rays are precisely the four coordinate covectors.
They do pass, with u=tau(u)=1/2.

Their F-span is the entire four-dimensional dual. However, their J
orbits are only the two coordinate pairs. Any t=3 selected passing
rows repeat an orbit. Some branch rotates the repeated rows to the
same coordinate row, and therefore has rank at most two. No frame
satisfying (1) exists, even in the COMPLETE passing family.

More strongly, all passed orbit equations together are only

    X_0 X_1=0,   X_2 X_3=0.

Their common zero set contains four F-planes of dimension two.
Adding repetitions, J-rotations or same-variable powers cannot turn
this particular zero locus into a finite union of F-lines.

This is an UNISOLATED canonical example with an easy exact minimum.
It does not defeat cheap minimum certificates, deterministic isolation,
larger blocks or other polynomial banks. It disproves the specific
inference from a full passing covector span to the required branch-rank
frame. Arbitrary tiny rational perturbations are not a repair: after
primitive Gaussian normalization every noncoordinate direction has
squared length at least two and fails the strict gate here.

## A concrete sparse tensor repair

Enlarge the bank to the six mixed coordinate products X_i X_j, i<j.
Each has Gaussian value ideal Z[i], local Fock squared norm 1/2 and
sharp squared coefficient 1/4. At cap 1 each is a valid strict zero
certificate. Their common zero set is exactly the union of the four
coordinate F-lines: two nonzero coordinates would violate their pair
product. J puts these lines into two isometry orbits.

Thus sparse mixed products repair this specific frame failure; the
example does not obstruct compact tensor methods. What remains for
arbitrary inputs is an acquired certificate family whose checked
intersection has small enough dimension, together with a uniform
priced selection argument. Neither full linear span nor continuous
perturbation of a written direction supplies that conclusion.

Derived symbolically by the peer. Parent and independent auditor
completed full-text reviews, including the finite-frame processor,
scoped counterexample and mixed-product repair. See the
[combined audit](SPARSE_ORBIT_READOUT_INDEPENDENT_AUDIT.md).
No candidate arithmetic, source import or frozen artifact was used.
