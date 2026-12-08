# Independent acquisition and artifact review

The four acquisition cases were each executed once. Their saved outputs now
pass the separately versioned exact verifier. The original frozen run and
its verification failure are retained without alteration.

## Preserved verifier correction

The original checker passed integer coefficient columns to a reused RREF
helper whose contract requires `Fraction` entries. Its first division used
floating-point arithmetic, causing the rank assertion to fail. This was a
checker defect, not a certificate rejection by exact arithmetic.

The v2 checker has exactly two textual changes: convert the physical column
matrix to `Fraction` before RREF, and write to the exclusive
`independent_results_v2.json` path. It did not rerun acquisition, LLL,
selection, or any optimizer. Its source and saved inputs were frozen
separately in `verifier_v2_freeze.json` before this validation.

The original whole-process record remains nonzero at **43.8473 seconds**.
The corrected saved-artifact validation passed in **20.8781 seconds** under
its separate 35-second cap. These are separate costs; the original failure
is not relabeled as a successful first run.

## Verified outcomes

| Marked input | Canonical / circle / balanced relations | Exact readout |
|---|---:|---|
| Native algebraic anisotropy, cap 1 | 8 / 8 / 8 | Two conjugate E-lines covering all eight nonzero candidates |
| Dense chart transport of the same metric, cap 1 | 0 / 0 / 0 | Honest family miss; eight actual candidates remain |
| Dense degree-four modulus-four graph, cap 5 | 0 / 0 / 0 | Honest family miss; independent physical ball excludes nonzero candidates |
| Isotropic input, cap 4 | 0 / 0 / 0 | Predicted strict-floor decline; 1,712 nonzero candidates remain |

Every case's polynomial image has rank nine and every returned LLL basis is
exactly verified. The kernel check uses ambient inverse-Gram contractions,
independent of the producer's field-norm calculation. The full integer HNF
image lattice, all integer lifts, strict norm inequalities, real SOS
identities, two-way polynomial-ideal identities, real-root completeness,
and saturated original-coordinate line bases passed.

The complete physical references inspected 3,729 ordinary vectors for the
graph cap, 1,713 for the isotropic cap, and the two exactly classified
nine-point anisotropic balls. The graph reference also checked an explicit
word of energy six. Three deliberately corrupted norm, integer-lift, and
real-SOS records were rejected.

The same input isometry does not preserve the finite bank selected from a
fresh rational orbit chart. Its failure after the dense transport is
therefore a substantive recorded limitation of this acquisition rule.
Neither that failure nor the graph failure is presented as an impossibility
of other polynomial banks, tensor degrees, normalization, or quotient
closure. All three references produce the same relation counts in this
panel, so it establishes no observed separation between them.

The parent's subsequent whole-bank obstruction also checks directly from
the saved exact Gram--Schmidt pivots. Every nonzero integer combination has
squared norm at least the smallest pivot: take the last nonzero coefficient
in the ordered basis and its orthogonal component. The values of
`B^4*min(pivot)` are respectively **1**, **30625/4096**, and **256** for the
transported, graph, and isotropic declines. Thus no integer combination in
these fixed banks passes the balanced strict test. The other two reference
norms are larger. This strengthens the observed LLL-row declines without
performing any further search; it remains specific to the fixed bank and
reference.

## Provenance

All **15 original frozen hashes** were checked after the run and remain
unchanged. The v2 source difference and its bindings to the original saved
results were checked independently without executing a solver. The saved
results SHA-256 is
`76ba08757aa767280a250f306ecc48c3b4e44367ca7cb0884a92b0c228a42811`;
the corrected verifier SHA-256 is
`1e4bae6a68cf4fcb14b813ef87cc959b2253d1092e86c778bbd3a51be7e2545f`.

LLL operation totals, intermediate maximum bit heights and producer phase
times remain labeled producer instrumentation. Final exact bases, norms,
Gram--Schmidt data, and the stated count identity are independently checked.

This is a verified input-only relation-acquisition success on one fixed
anisotropic family, accompanied by its transported and unrelated declines.
It does not supply uniform relation capture or the unrestricted
quasipolynomial exact-SVP algorithm.
