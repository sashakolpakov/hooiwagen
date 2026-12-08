# Read-only independent post-run review

PASS. The single sealed execution and its saved independent verification are internally consistent. This post-review read records and recomputed hashes only; it did not rerun the constructor, producer, LLL, field/ideal routines, checker, or reference ball. No frozen file was edited.

All 13 frozen source/input hashes match. Every entry in the initial inventory (31 files, 1,763,123 bytes) and final inventory (38 files, 1,772,417 bytes) matches its saved size and hash. Panel, seal, case, aggregate, independent-result, process, completion, and closed-log bindings check. All 25 immutable checkpoints remain present, and each final checkpoint agrees with its case result. There are no orphan temporary files. Every recorded process exited zero without a timeout or launch/wait error.

The outcomes remain distinct:

* The anisotropic input is **EXACT, minimum 3**. All eight coefficient rows were tested. Rows 0--3 pass only with full value normalization; all coefficient-only tests fail. The selected coefficient ideal has absolute norm 1/2 and its value ideal has norm 1. Its three saturated lines have lower bounds 3458764513820540928, 3050343582368125816, and 3. The saved original-coordinate word is `(1,1,0,-1,1,0,0,0)` with energy 3, verified against the original Gram by the sole independent checker run.
* The isotropic input remains **UNKNOWN for this bank**, with incumbent 1 and no passing row. The complete value-module spanning argument proves the stated whole-bank decline; it is not inferred merely from eight unsuccessful LLL rows. The obvious minimum of the identity lattice is not substituted for the protocol's acquisition status.

The selected coefficients, full-value scores, child data, counters and timing claims in README agree with the saved records. In particular the positive case has 53 LLL iterations, 25 swaps, 39 size reductions and 65 Gram--Schmidt recomputations; the negative case has 12 iterations, 3 swaps, no reductions and 4 recomputations. The independent checker replayed those operations from the original coefficient Gram, using independent field coordinates and kernel acquisition.

Across both cases the saved producer records contain 8 projective evaluations, 32 O-module generator columns, 64 coefficient-integrality constraints, 8 local kernel entries, 16 tested rows, 32 ideal acquisitions, and 3 child acquisitions. The independent result records 20 lower-simplex points, all 129 isotropic through-two words, full ideal/dual/saturation checks, and three rejected corruptions. Recorded output bit maxima are 434 and 9; these are not claims about peak memory or all intermediate heights.

| Saved timing scope | Seconds |
|---|---:|
| Constructor and pre-seal-publication bookkeeping | 0.292273042 |
| Producer internal | 0.397906333 |
| Producer process, including startup | 0.813135375 |
| Independent checker internal | 0.695049291 |
| Independent checker process, including startup | 1.150809208 |
| Panel wrapper | 1.970735625 |
| Outer wrapper | 2.076799750 |

These timings are nested. Outer plus the separately recorded prepublication seal time is 2.369072792 seconds; it excludes seal-interpreter startup and final seal publication as README states. No historical acquisition cost is hidden in the run: it imports no old producer/checker and receives no old witness or relation.

Hashes independently matched:

* Seal: `a44b1779b2d12367f1e5ba29b3d54b52a8fd63b2728c9a96b9b03d19be5999fd`
* Aggregate results: `660d60f355c0f934f8e41a0e4499f3cdafa8f2f6531c94d1ef4e5679f3239ae0`
* Independent results: `83dac95c166ef991aa096b59df4173d88375b08b9640fdc4ff394a22580fbd77`
* Final inventory: `5d86270462ff32101b0ff57e0285fd0eebcfe3347701cfd5188c8fb516a503c4`

This validates the declared fixed-degree, degree-four-field operation and its arithmetic-changing acceptance. Timeout, incomplete-LLL, and unresolved-child branches were not exercised. It does not validate arbitrary-conductor pseudo-HNF implementation, uniform useful-polynomial selection, or unrestricted quasipolynomial exact SVP.
