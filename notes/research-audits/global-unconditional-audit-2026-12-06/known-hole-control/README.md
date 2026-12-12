# Exact supplied-hole inverse: one finite control

The one [frozen execution](../../../../code/research-audits/global-unconditional-audit-2026-12-06/known-hole-control/execution.json) passes every target in eight
explicit groups: 270 targets, with 152 recovered tuples and 118 exclusions.
Two additional controls remain unsupported: a failed coprimality condition
and a noninjective box. Neither is called an impossible target.

The [protocol](../../../../code/research-audits/global-unconditional-audit-2026-12-06/known-hole-control/protocol.json) and [source](../../../../code/research-audits/global-unconditional-audit-2026-12-06/known-hole-control/verify_once.py) were independently
reviewed before the [source seal](../../../../code/research-audits/global-unconditional-audit-2026-12-06/known-hole-control/freeze.json). The producer implements
generalized CRT, sparse cyclic integration and per-digit marginal queries
from the [known-hole theorem](../KNOWN_HOLE_CLASS_BOX_DECODER.md). Its decoder
receives only the target, group/box data and complete holes. A separate
direct-addition oracle enumerates the tiny boxes and compares every target.
It supplies the holes independently; it is not part of the theorem's
quantum acquisition algorithm.

| Group and box | Allocations | Missing classes | Targets checked |
| --- | ---: | ---: | ---: |
| C17, four binary digits | 16 | 1 | 17 |
| C19, four binary digits | 16 | 3 | 19 |
| C21, four binary digits | 16 | 5 | 21 |
| C65, six binary digits | 64 | 1 | 65 |
| C17, lengths 4 and 4 | 16 | 1 | 17 |
| C17, lengths 3 and 4 | 12 | 5 | 17 |
| C3 x C3, two binary digits | 4 | 5 | 9 |
| C3 x C5 x C7, three binary digits | 8 | 97 | 105 |

Including unsupported controls, acquisition explicitly visits 163 box tuples
and 296 group elements. The [complete result](../../../../code/research-audits/global-unconditional-audit-2026-12-06/known-hole-control/result.json) saves every
target answer, complete hole lists and operation counters. Generalized CRT
handles overlapping coordinate periods; the product groups also exercise
holes outside a target's cyclic coset.

The process took **0.063535 seconds** including startup, with
0.008961 seconds inside the verifier. The source seal took another
0.000548 seconds. The external hard deadline was 20 seconds, with no retry.
Result SHA256:
`a4c3dc21de3d594b7652cfe66529210eff015392050782afb3d64879dab00427`.

This validates the classical sparse inverse on supplied complete complements.
It executes no quantum routine, physical lattice decoder or prior solver.
The large-defect product control establishes formula correctness, not a
favorable asymptotic defect bound. The unrestricted lattice goal remains open.
