# Every shortest word on the remaining miss was reachable

Alexander Kolpakov

The archived holdout gave 24 successes, one miss and two unsupported rank-two cases. On the sole miss, fresh-nonfree-6, the raw menu gave 99 and Babai improved it to 92 against the certified minimum 90. **All 64 shortest words occur in nonzero quotient classes reached by the raw targets.** Across eight anchors, 250 of 8,192 anchor–target incidences represented a shortest word. Babai returned none. No shortest word lay in the zero class of any anchor. An exact ordinary CVP call on any of the 250 indicated cosets would attain 90. Finding one such coset from the public input or paying for all its exact searches remains a separate problem. [Frozen selector outcomes](../../../../../code/research-audits/dyadic-single-row/affine-orbit-holdout/results.json) · [Independent grades](../../../../../code/research-audits/dyadic-single-row/affine-orbit-holdout/grade_comparison.json) · [All exact class records and witnesses](../../../../../code/research-audits/dyadic-single-row/affine-orbit-diagnostic/holdout-misses/results.json)

| Anchor column | Orbit index | Distinct winning classes reached | Raw targets in winning classes | Least nonzero Babai energy |
|---:|---:|---:|---:|---:|
| 12 | 961 | 43 | 88 | 92 |
| 25 | 514 | 59 | 157 | 93 |
| 19 | 37,249 | 1 | 1 | 93 |
| 26 | 123,713 | 2 | 2 | 97 |
| 31 | 26,113 | 2 | 2 | 92 |
| 32 | 68,993 | 0 | 0 | 92 |
| 20 | 1,533,956 | 0 | 0 | 96 |
| 11 | 3,794,948 | 0 | 0 | 92 |

At each anchor the 64 signed minima occupied 64 distinct classes. Counts of classes across rows can repeat the same physical word. For column 19 the unique colliding target is the frozen difference b20−b25. For each common class the JSON supplies a target label, an index into the complete archived shell and an integer coordinate vector proving equality modulo the orbit lattice. All 64 minimum energies and marked-action images were checked, as were the eight orbit determinants and the eight archived least-energy results' witness prices. The full shell is supplied by the earlier independent exact enumeration.

The single worker took 0.501 measured seconds including startup, one ambient Gram-LLL reconstruction, 8,192 target classes and 512 reference classes. The exact residue lookup accounts for all 524,288 target–minimum comparisons. It needed no new Babai calls because the verified archived least nonzero Babai energy on every anchor already exceeded 90. The first comparison wrapper stopped on an incorrect archive field name before any case started. The exact same rule ran under a separately hashed corrected wrapper. [Protocol](PROTOCOL.md) · [Initial error](first-attempt.md) · [Corrected freeze](../../../../../code/research-audits/dyadic-single-row/affine-orbit-diagnostic/holdout-misses/freeze-v2.json) · [Completed blind ledger and comparison hashes](../../../../../code/research-audits/dyadic-single-row/affine-orbit-diagnostic/holdout-misses/completed-input-hashes.json)

The result SHA-256 is `c9137e584ffc47a0a38897a7ec188dc3251180c34ddaf04dac0d7a12c5f900d0`. The corrected manifest SHA-256 is `e16dd34f665ec1cf42d1262880c62440ffd2344abb94d1cb146d799a7f97dc2a`.
