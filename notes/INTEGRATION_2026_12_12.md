# Repository integration — 12 December 2026

**Alexander Kolpakov — Advent 2026**

The user requested one main branch, a substantive directory reorganization, and an updated manuscript catalogue. All former local and remote branch tips were already ancestors of the reviewed manuscript head; their commit history is preserved. The three pending universal-status edits were committed before migration. Ten untracked peer research notes were copied byte-for-byte before changing links, with their original worktree copies and an external backup retained.

The current manuscript now states the universal same-rank Euclidean prime-kernel reduction, the squared accuracy needed for exact original recovery, the distinction between binary and numerical accuracy costs, normalized-minimum preservation, and the per-input success condition required of a proposed tractable output subset. It does not assert an optimizer for that target or a global exact-SVP theorem.

## Newly preserved peer notes

These are research sources, not additional unconditional manuscript theorems. The review states below record the peer's supplied evidence; a missing final-byte receipt is not silently upgraded to a full audit. All files are under [research-audits/dyadic-single-row](research-audits/dyadic-single-row/).

| Note | Review record at integration |
| --- | --- |
| [Approximate cofactor ideals](research-audits/dyadic-single-row/APPROXIMATE_COFACTOR_IDEALS_AND_RECOVERY_FROM_CORRUPTED_SPLIT_MASKS.md) | Final pinned full review, prefix `0221d59e` |
| [Perturbed metrics](research-audits/dyadic-single-row/PERTURBED_METRICS_ON_RECOVERED_SPLIT_MASK_IDEALS.md) | Final pinned full review, prefix `30a748ce` |
| [Quadratic-quotient class recognition](research-audits/dyadic-single-row/RECOGNIZING_UNITARY_IDEAL_CLASSES_FROM_QUADRATIC_QUOTIENTS.md) | Final pinned full review, prefix `9e8ebb36` |
| [Near-equality profile list](research-audits/dyadic-single-row/NEAR_EQUALITY_OF_THE_ORIGINAL_NORM_AND_ONE_AFFINE_PROFILE_LIST.md) | Root full read at prefix `88f34884` |
| [Bounded physical weight](research-audits/dyadic-single-row/A_BOUNDED_PHYSICAL_WEIGHT_FORCES_MIXED_RANK_IN_BOTH_HALF_FIELD_BRANCHES.md) | Identical mathematics to fully reviewed `6a8e0d86`, after link normalization |
| [Successive mixed siblings](research-audits/dyadic-single-row/DECODING_SPLIT_PRIME_MASKS_BY_SUCCESSIVE_MIXED_SIBLINGS.md) | Reviewed predecessor `906dc4ce`; final file differs in links and two lines |
| [Bounded multiplicative height](research-audits/dyadic-single-row/ORIGINAL_WORDS_AT_BOUNDED_MULTIPLICATIVE_HEIGHT_AND_HIDDEN_GENERATORS.md) | Reviewed predecessor `33949e2d`; later version differs in three text lines |
| [Joint profile differences](research-audits/dyadic-single-row/JOINT_DIFFERENCES_OF_PROFILE_ALLOCATIONS_AND_ORIGINAL_FIRST_SECTIONS.md) | Preserved source; no pinned full-review receipt located |
| [Projected profiles](research-audits/dyadic-single-row/PROJECTED_REAL_IDEAL_PROFILES_AND_WIDE_COMMON_AFFINE_TUBES.md) | Preserved source; no pinned full-review receipt located |
| [Unit twists](research-audits/dyadic-single-row/UNIT_TWISTS_AND_THE_ARITHMETIC_COST_OF_CENTERING_A_FIRST_PROFILE.md) | Preserved source; no pinned full-review receipt located |

## Layout and evidence

[REPOSITORY_LAYOUT.json](REPOSITORY_LAYOUT.json) records each former path, current path, and hashes before and after local-link relocation. Source notes, executable artifacts and authored papers now have separate directories. Cited immutable commit URLs and hash receipts retain their historical meaning. Frozen experiment data and code were not replayed or rehashed into new purported results. Live packaging and manifest-resolution tools received path-only updates.

[LIVE_PATH_CHANGES_2026_12_12.json](LIVE_PATH_CHANGES_2026_12_12.json) lists those live script exceptions and their exact preserved original copies under `code/frozen-source/`. The frozen acquisition manifests still match their source bytes, including the preserved protocol text.

The task-specific checkpoint LaunchAgent was unloaded and durably disabled before branch pruning, preventing its former branch from being recreated. Its script and plist remain available outside the repository. Old linked worktrees are retained in detached states rather than deleted; uncommitted work is not discarded.
