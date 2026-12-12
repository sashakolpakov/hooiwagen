# Exact diagnosis of the remaining coupled graph

The one-shot [structural check](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-graph-structure/verify_once.py) passed in 0.010002 seconds
internally (0.147342 seconds for the recorded process call). Its saved
[result](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-graph-structure/result.json) binds the input panel and source by SHA256. It imports
no previous solver and performs no shortest-vector or quantum computation.

From the original G, J and the previously verified unimodular basis U it
recovers Q=8 and a graph chart y=H x+Q z. Full matrix identities verify the
chart, its marked action and the ambient metric

    q(x,y)=||(1+zeta)x||_c^2+||x+y||_c^2+||y||_c^2.

The reused U supplies a verified original-coordinate word of energy 48;
this is an incumbent, not a minimum certificate. The energy grid has
content one, so the exclusion cap is 47. The exact metric volume is

    V=8^16 * 65537.

The existing [frame-index theorem](../ORTHOGONAL_FRAME_INDEX_AND_CONTENT.md)
gives B^16/(2^16 V) as a lower bound on the sharp normalized pair score
over **every** rank-two orthogonal frame. At B=47 it is greater than one.
Consequently a better direction or a recomputed power of that same pair
cannot give a strict global-ball certificate at this threshold. This
does not cover mixtures, arithmetic-conditioned branches or other banks.

The check also tries all odd geometric sums of lengths 1,3,...,15.
Each multiplication matrix has determinant one. Selecting the least
sum of the two polynomial degrees gives

    U=1+X+...+X^6,
    U H=V_0=3+2X+4X^2+2X^3+3X^4  modulo X^16+1.

Thus the original congruence is exactly equivalent to
U y - V_0 x = 0 modulo 8. No denominator or extra solutions are introduced,
since U is an integral unit. All eight tested recurrences are retained in
the result; this is an acquired recurrence, not a supplied successful one.

A direct forward transfer retaining six previous y residues and four
previous x residues has 8^10=1,073,741,824 possible residue states before
energy and cyclic closure. No such transfer was run, and this count does
not establish a lower bound for alternative compressed representations.
The coupled case remains UNKNOWN. A sparse or algebraically compressed
transfer would need its own coverage and cost proof.

The subsequent [six-slot transfer](../COUPLED_GRAPH_SIX_SLOT_TRANSFER.md)
does give a smaller exact representation: six pending-check residues,
local elimination of the y lift, and a proved negacyclic closure condition.
It retains the unknown-boundary cost in its full search estimate. The
structural record here remains unchanged; neither note executes that search.

[Independent structural review](INDEPENDENT_REVIEW.md) checks the saved
identities with plain integer arithmetic and direct convolution, without
importing or rerunning the producer.

The timed check reuses the earlier U and does not charge its acquisition
as free: its saved provenance records the original case-process envelope
and metric-preparation component. The times above concern this new
structural calculation only, not a cold solver or the whole portfolio.
