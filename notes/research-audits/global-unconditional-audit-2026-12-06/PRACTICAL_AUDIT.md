# Executable evidence for the unconditional target

The targeted exact replays pass. They do not establish unrestricted quasipolynomial SVP, quantum execution, or practical performance at growing degree.

The [machine-readable record](../../../code/research-audits/global-unconditional-audit-2026-12-06/practical_checks.json) preserves commands, counts, environment and SHA-256 hashes of the checked sources. Existing frozen records were not modified.

## Independent checks run

1. `python3 -B research-audits/dyadic-single-row/check_half_prefix.py`: all 90 predeclared graphs agree with exhaustive original-residue enumeration, covering 109,221 residue tuples and 432 signed minima. The implementation prices 8,234 initial carry candidates, 1,721 solvable carries, and 1,512 coarse representatives. Exactly 44 graphs have only zero-carry minima, two have both kinds, and 44 have only nonzero-carry minima.
2. The [public degree-32 scalar-graph replay](../../../code/research-audits/global-unconditional-audit-2026-12-06/scalar_graph_replay.gp), copied from `SCALAR_GRAPH_FRAME_INDEX.md` with an added exact off-line separation assertion, reconstructs prime 193 and root 94 from the public multiplier, finds minimum 1286 and all 64 signed minima, and exhausts exactly 65 line words through its incumbent. The inequality `Q^2 > 527244770 * 1286` excludes every off-line word through that minimum, upgrading the line computation to a global answer for this input. This verifies a concrete unconditional example, not a uniform algorithm.

No executable error was found in these selected checks. The exact Gram enumerator checks its LLL transformation is unimodular, and uses rational square completion and integer square-root bounds. The carry implementation retains nonzero carries, midpoint ties, and infeasible-branch work as claimed.

## Polynomial does not yet mean practical

For a unit `K` and `S=M`, the current `carry_shell` initializes `best=2*M^2` and calls `integer_ball(n,4)`. The generator's radius is fixed at creation; later incumbent improvements do not shrink this outer traversal. Its exact number of leaves is

`1 + 4*n + 4*C(n,2) + 8*C(n,3) + 16*C(n,4)`.

| Degree n | Initial carry leaves |
|---:|---:|
| 32 | 617,153 |
| 64 | 10,507,649 |
| 128 | 173,452,033 |
| 256 | 2,818,921,985 |
| 512 | 45,456,468,993 |
| 1024 | 730,150,033,409 |

These are exact combinatorial counts, not observed timings. Each count includes zero, the signed single coordinates of magnitude one or two, and signed supports of sizes two through four. Loop overhead and lift pricing add work. The published polynomial bound remains valid; it is insufficient evidence of practical performance. The theorem's wider quasipolynomial regime has a still larger enumeration exponent.

A recursive bound updated after each incumbent improvement could skip some remaining subtrees, but the initial worst-case radius and the global acquisition problem remain. That engineering change would not satisfy the original target. A stronger practical algorithm needs a justified aggregate or subset rejection rule that avoids visiting those leaves, with an exact global certificate and all unsuccessful work counted.

## Consequence for the target

The latest tested implementation gives unconditional certified answers on its stated inputs. The uniform cost and practical efficiency demanded by the user are still unproved. Neither successful replay is evidence that the unrestricted target has been reached, and this audit introduces no conditional theorem as a replacement.
