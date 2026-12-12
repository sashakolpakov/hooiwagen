# Exact nearest-neighbor transfer: degree-32 minimum 8

The single sealed run passed and established **exact squared minimum 8** for the original `perturbed_nonprincipal_degree32` input. All three fixed controls have squared minimum 3. The complete certificate and original-coordinate witnesses are in [results.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/run/results.json), [readout.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/run/readout.json) and the [independent result](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/run/independent_results.json). The separate [independent post-review](INDEPENDENT_REVIEW.md) and [read-only binding summary](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/POST_RUN_SUMMARY.json) both pass. No producer, checker, verifier or candidate arithmetic was rerun for either post-review.

| Input | Degree | Intersection index | Acquired representatives | Complete contexts | Transition offers | Squared minimum |
|---|---:|---:|---|---:|---:|---:|
| Integral control | 4 | 1 | 0 | 7/7 | 742 | 3 |
| Gaussian control | 2 | 5 | 0, 1 | 13/13 | 85 | 3 |
| Quartic control | 4 | 17 | 0, 1, 3 | 19/19 | 5,889 | 3 |
| Perturbed nonprincipal input | 32 | 193 | 0, 1, 2, 4 | 25/25 | 5,187,041 | **8** |

The main result comes from [context 49](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/run/context_0049.json), representative 1, first digit 0. Its original-coordinate word, in the exact supplied basis, is

```text
(-30, -35, -16, -11, -39, -45, -19, -40,
  -9, -24, -24, -37,  -9, -12, -40, -40,
  -9, -11, -21, -23,  -5,  -5, -12,  -8,
 -38, -42, -17, -17, -33, -50, -10, -43).
```

The authorized readout checked its integrality, membership through the supplied rational embedding, and energy 8 in the **original Gram matrix**. Its physical numerator word has denominator 193 and scaled energy 297,992; the full word is saved with the context. This post-run report copies those verified records and does not recalculate the energy.

The operation retained the coupled metric instead of selecting another norm-product direction. It freshly checked the saved embedding B and original marking J, the identities BᵀB=G0 and BJ=TB, and the perturbed metric Bᵀ(3I+T+Tᵀ)B. It acquired the full intersection lattice by the dual sum B⁻ᵀZⁿ+Zⁿ, retaining finite index, with an independent Smith-index check. The acquired main quotient action is λ=154 modulo 193, with orbit lengths 1,64,64,64. Neither the representatives nor an archived shortest word were decoder inputs.

Every representative and first digit was processed without partial-cost pruning. The physical box [-3,3] is complete because the metric dominates physical squared Euclidean norm and an original basis word has energy 9. The independent stream checked every Bellman inequality, predecessor attainment, tie condition and negative closing term. These conditions certify the saved tables without constructing a second optimization table. Together with the original-word readout, they establish this fixed minimum unconditionally. The earlier analytic interval 7–9 was not a pruning rule; older frozen UNKNOWN records remain unchanged. The [protocol](PROTOCOL.md), [schema](SOURCE_SCHEMA.md) and [transfer theorem](../NEAREST_NEIGHBOR_UNITARY_IDEAL_TRANSFER.md) specify the argument.

All **64 contexts** completed. The saved independent counts are:

| Certificate work | Count |
|---|---:|
| Transition offers / independently checked inequalities | 5,193,757 |
| Stored cells | 1,957,812 |
| Finite / unreachable cells | 855,018 / 1,102,794 |
| Predecessor attainments | 854,954 |
| Attained-edge tie checks | 985,622 |
| Initial-cell checks | 65,664 |
| Terminal checks / backtracked cells | 412 / 928 |
| Published payload / headers | 23,493,744 / 19,864 bytes |
| Complete table bytes | 23,513,608 bytes |

The main case accounts for 1,939,264 cells and 23,271,168 payload bytes. The observed totals stayed below the fixed 20-million offer cap and 32 MiB payload cap. The producer recorded 2,926,500 strict updates and zero predecessor tie replacements; these are instrumentation. The independent stream verified tie conditions even though the replacement branch was unused. Original readout checked 63 finite context-minimum words, with 26,064 original-Gram terms and 52,128 coordinate-matrix terms. Its repeated independent word checks total 126. Those counts do not estimate FLINT or Python library internals.

Context 10 in the index-5 control has no reachable nonzero terminal and correctly retains a null minimum/path. That completed empty context did not invalidate the full schedule. The checker also visited all 4,851 original-box control words: 2,401, 49 and 2,401. All four targeted corruptions were rejected: wrong index-5 syndrome, omitted index-17 orbit, altered nonwinning negative wrap, and zero accepted as a nonzero minimum. They used only two extra table-cell reads and two extra closure checks. No process failed or timed out. Hard-timeout, launch-failure, interrupted-prefix and operation-budget branches were not exercised.

The separate constructor/seal envelope took **0.369979042 s**; the new outer run took **6.582698834 s**. Their disjoint total is approximately **6.952678 s**, excluding inherited work and this read-only reporting audit. Both compilations, startups, source hashing, verification and cleanup are included in the corresponding run envelope.

| Run stage | Measured process envelope |
|---|---:|
| Fresh preparation | 0.423522375 s |
| Producer compilation | 2.029307167 s |
| Producer | 0.604956916 s |
| Original-word readout | 0.651934041 s |
| Independent checker, including its compilation | 2.654415209 s |

Nested times must **not** be added again: constructor 0.233870917 s and constructor/prepublication 0.294197500 s are inside sealing; preparation internal time is 0.205852417 s; producer core 0.138027 s; readout internal 0.466608042 s; checker internal 2.461579250 s. Inside the checker, compilation took 1.280625417 s, native process envelope 0.531474458 s and native certificate traversal 0.231420 s. The panel interval is 6.399747333 s; the outer interval additionally includes startup/source verification and final cleanup/inventory. Final inventory acquisition took 0.033466750 s. These are observed times, not complexity guarantees.

The [saved canonical-embedding acquisition](../sparse-factor-unary-theta/README.md) cost 1.948141916 s for its entire earlier eight-case run, including its 0.013410416 s fixture/hash phase. The main original child carries a separately recorded 1.762358750 s acquisition envelope. The other saved child envelopes, retained in the complete inherited ledger, are 0.233625875, 0.242367667 and 0.488659791 s; they are not new work here. Later unsuccessful trace-square, power and index-four outer runs remain charged separately at 35.210821750, 13.054707291 and 3.791010375 s. No overlapping or unrelated envelope is silently presented as a cold single-input total. All exact source records are preserved in `inherited_records` in the panel, results and summary.

The post-run binding audit checked all **138 sealed hashes**, all 64 context/table references, eight preparation/readout checkpoints, duplicated results, process/log bindings and input provenance. The initial inventory has **156 files / 24,446,644 bytes**; the final inventory has **175 files / 24,626,560 bytes**, acquired after whole-group cleanup. Its documented exclusions are the final inventory itself and the subsequently written outer/completion records. No orphan temporary remains. Maximum recorded numeric bit lengths are 65 for preparation and 25 for readout; these describe published payloads, not peak intermediate heights or process memory. The [summary](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/POST_RUN_SUMMARY.json) records this separate JSON/hash audit's cost and scope.

Exactly one seal and one run occurred, with no retries and zero historical executable replays. Parser, manifest-schema and metadata issues were corrected during static review **before** sealing, as recorded in [SOURCE_REVIEW.md](SOURCE_REVIEW.md). All sealed sources, protocols, theorem dependencies and run records remain unchanged.

| Immutable artifact | SHA256 |
|---|---|
| [Seal](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/freeze.json) | `9e04967cd7a7044cb6ac98685168a7049b56569824dba6609361b4ccc576a22a` |
| [Results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/run/results.json) | `096058b7d186cf59d10d5b60dfff278b80bfe7e670a7dfdf1f61af4c958e569f` |
| [Independent result](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/run/independent_results.json) | `16e0c2f33c2285ff7d613452c84678eb0ae948ef1769e8231b07a4a94d6ad308` |

This is a reusable certificate operation for an acquired canonical embedding and this local metric. Its O(C·n·p·A³) cost depends on the **numerical** quotient index and alphabet, and it does not acquire a canonical embedding for arbitrary input. The fixed degree-32 input is solved; the unrestricted global quasipolynomial goal remains open.

Root completed a full read of this README, the complete binding summary, independent post-review and aggregate/readout/checker results. The outcome, cost accounting and scope passed that final review. No additional execution or repeated hash audit was required.
