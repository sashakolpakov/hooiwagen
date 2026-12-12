# Input-only norm-relation acquisition

The fixed experiment acquired eight exact relations and an algebraic two-line
cover from the native anisotropic metric alone. It acquired none on the
isometric dense chart, the archived graph with minimum six, or the isotropic
control. **This is a working input-only acquisition primitive, not a universal
bank-selection result.** The stronger balanced reference added no passing
vector on this panel.

All four optimizer workers completed in the single frozen run. The original
independent checker then failed because an integer matrix entered an
elimination utility expecting exact fractions. That failed execution and its
frozen source remain unchanged. The separately versioned correction checked
the saved outputs successfully; **the optimizer was not rerun**. See
[the correction record](VERIFIER_V2.md),
[original process record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/dual-gram-relation-acquisition/run/process.json), and
[corrected independent results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/dual-gram-relation-acquisition/run/independent_results_v2.json).

## Fixed outcomes

Inputs were only `G,J,B`; no relations, expected slope, short vector or
transport inverse entered the solver. Each rank-nine image lattice was
obtained from all 25 normalized norm columns with integer HNF lifts.

| Input | Cap | Relations: canonical / circle / balanced | Readout | Process seconds |
|---|---:|---:|---|---:|
| Native algebraic anisotropy, scale `2^64` | 1 | 8 / 8 / 8 | Two field lines | 7.795 |
| Dense integral chart of the same lattice | 1 | 0 / 0 / 0 | No family member | 13.471 |
| Archived dense degree-four, modulus-four graph | 5 | 0 / 0 / 0 | No family member | 6.185 |
| Isotropic lattice | 4 | 0 / 0 / 0 | No family member | 6.309 |

The native lattice is a declared easy anisotropic control, minimum one. Its
selector receives the acquired rank-eight space and obtains one quartic.
A coefficient-derived, exactly verified SOS reduction gives `b=0,a^2=2`.
The decoded cover contains all eight nonzero through-cap words. Relations
were not supplied as in the earlier
[selector-only fixture](../slope-family-selector/README.md).

The dense graph's minimum six is independently checked by its complete
through-five physical ball and a six-energy witness. Its covolume scale is
`det(G)^(1/8)=4`; that is not asserted to be a rank-two lower bound. This input
remains unresolved by acquisition. A family-search miss is not an exclusion.

## Exact fixed-bank diagnosis

For verified Gram--Schmidt squared lengths `d_i`, every nonzero integer
combination has squared norm at least `min_i d_i`: take its last nonzero
basis coordinate. A post-run diagnostic of the saved **balanced** Grams gives:

| Declined bank | `B^4 min_i d_i` |
|---|---:|
| Dense chart transport | `1` |
| Archived dense graph | `30625/4096` |
| Isotropic | `256` |

Thus **no nonzero integer combination in these three fixed unconditioned
image lattices** passes the strict balanced test. The larger canonical and
circle norms cannot pass either. This is stronger than failed LLL rows.
The [independent root verification](../../../../code/research-audits/global-unconditional-audit-2026-12-06/polynomial_relation_acquisition_verification.json)
recomputes these floors from the saved Gram and binds them to the corrected
PASS. It does not exclude other charts, banks, degrees or proved divisors.
Without an initial relation these banks also cannot start zero-lock closure.

## Work and verification

Acquisition processes totaled **33.800 s**, including startup and result
serialization. The original aggregate took **43.847 s**, retaining its `FAIL`
after the checker defect. Corrected saved-artifact checking took **20.878 s**
separately, within its 35-second cap. Fixture construction/hashing took
**1.042 s**. These separately timed phases sum to 65.768 s; review intervals
are not counted as algorithm time.

There were 100 physical norm expansions, 1,300 field-norm kernel evaluations,
four image HNF computations and four exact LLL calls. All LLL runs completed:
279 iterations, 133 swaps, 328 size reductions and 465 Gram--Schmidt
recomputations. Three reference comparisons shared each LLL basis; identical
selected spaces shared selector calls. The largest serialized rational height
independently observed was 816 bits, in the transport. Instrumented LLL Gram
height reached 773 bits. These measure written values and LLL states, not
every native-library temporary.

The checker imports no constructor or solver. It checks kernels by ambient
inverse-Gram contractions of four linear factors; verifies the full image,
LLL transforms and strict norms; replays real SOS and two-way ideal
certificates; checks complete real sampling; and verifies saturated lines in
original coordinates. It checks all nine through-cap words in each
anisotropic chart, 3,729 physical points for the graph and the 1,713-point
isotropic ball. Corrupted norm, integer-lift and real-SOS records were rejected.

The original 15-file freeze, optimizer results and failed check remain intact.
The correction has separate source/input hashes. Detail is in
[the frozen protocol](PROTOCOL.md), [original results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/dual-gram-relation-acquisition/run/results.json),
[corrected verification](../../../../code/research-audits/global-unconditional-audit-2026-12-06/dual-gram-relation-acquisition/run/independent_results_v2.json), and
[its process record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/dual-gram-relation-acquisition/run/independent_v2.process.json). The
[post-run independent review](INDEPENDENT_REVIEW.md) checks the retained hashes
and the exact two-line verifier correction without repeating acquisition.

## Scope

The constructor uses no numerical-energy or modulus scan. Cap dependence is
a strict rational comparison. This fixed-degree prototype handles arbitrary
written positive rational marked inputs in dimension eight, but its grid and
bounded real selector have no universal coverage. Explicit polynomial
expansion belongs to this finite quartic test; the general compact-kernel
theorem is separate. No quantum routine or child SVP solver was executed.

The kernel theorem is
[homogeneous product-reference acquisition](../HOMOGENEOUS_PRODUCT_REFERENCE_ACQUISITION.md).
The general framework is
[polynomial-lattice zero-lock](../ZERO_LOCK_POLYNOMIAL_LATTICE_ACQUISITION.md).
This experiment implements one unconditioned pass. Its failed isometric chart
and failed nontrivial graph remain evidence of the unresolved global bank and
normalization requirement.
