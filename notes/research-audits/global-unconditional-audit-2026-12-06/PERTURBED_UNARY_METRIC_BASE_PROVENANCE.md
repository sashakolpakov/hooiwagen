# Saved base certificate for the perturbed unary metric

The original matrices are in exactly the same basis. The
[acquisition panel](../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/panel.json)'s second provenance
entry `source_original_input` equals the full `original_input` in
[saved unary case 3](../../../code/research-audits/global-unconditional-audit-2026-12-06/sparse-factor-unary-theta/run/case_3.json), id
`saved-unary-6`. That saved result is EXACT with minimum 3, and its
[independent all-coset record](../../../code/research-audits/global-unconditional-audit-2026-12-06/sparse-factor-unary-theta/run/independent_results.json)
certifies the same minimum and complete theta prefix `[1,0,0]`.

The [fixture source](../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/build_panel.py) constructs
G'=G0(3I+J+J^-1) without a basis change, retaining J. The saved
[acquisition checker source](../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/check_independent.py)
lines 544–568 binds both original matrices to the saved child and verifies the
exact perturbation. Its [saved PASS](../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/independent_results.json)
therefore supplies the construction identity without replaying it now.

For any nonzero original integer word x,

    q'(x)=q0(x)+q0((I+J)x).

The first term is at least 3. The second is a positive even integer: it equals
2q0(x)+2<x,Jx> for integral G0 and integral isometric J. It is nonzero because
J^32=-I excludes a (-1)-eigenvector. Hence it is at least 4, proving q'(x)>=7.
Together with the already checked original incumbent 9 this gives the separate
analytic interval 7–9. It does not prove attainment 7. The fixed h4 protocol and
its inherited 3–9 software record are unchanged.

This continuation only read saved sources/data and compared JSON identities and
hashes; no matrix/field/solver/checker computation was replayed. One optional
metadata report attempt reached a missing historical `INDEPENDENT_REVIEW.md`
path after its object/source-hash checks. The actual old review is
[POST_RUN_REVIEW.json](../../../code/research-audits/global-unconditional-audit-2026-12-06/sparse-factor-unary-theta/POST_RUN_REVIEW.json). No report
was published by that attempt; its failure is separately retained. Parent then
independently confirmed the exact JSON identity, so no duplicate report retry
is needed.
