# Public line reconstruction with a general exact metric backend

The [current implementation](../../../../code/research-audits/global-unconditional-audit-2026-12-06/public-line-cone/solver_gp.py) takes only the public degree, modulus and graph multiplier. It recovers a rational line, computes its entire saturated ideal without assuming principality, optimizes the induced metric, and checks an exact global certificate. It certifies both tested degree-32 nonprincipal sources. The five earlier failed graph inputs still decline its preliminary gate.

This is practical progress in combining existing unconditional operations. It does not prove a uniform quasipolynomial running time, does not execute a quantum algorithm, and does not solve every input. The unresolved work remains exact optimization of the recovered metric, or acquisition when this candidate misses.

## Exact mathematical interface

Given a candidate slope rho, put U=(H-rho)/Q and let M_U be its coefficient multiplication matrix. For common denominator d, compute the column HNF C of [dI, d M_U^T]. The saturated first-coordinate ideal has basis

`B = d C^(-T)`.

Indeed it is the integral dual of `Z^n + M_U^T Z^n`, hence exactly `{x in Z^n : M_U x is integral}`. This permits arbitrary ideal classes. Its physical graph embedding is `F=[B; M_rho B]`, with exact Gram `G=F^T F` and marked action `B^-1 J B`. Every basis, integrality, graph-membership and isometry identity is checked.

The public wrapper proposes rho by coefficientwise nearest-rational reconstruction of H/Q with denominator bound floor(sqrt(Q)), as in [the existing rational-line theorem](../../../DYADIC_GRAPH_RATIONAL_LINE.md). It uses no supplied short vector, ideal basis or source class. A candidate with det(G)>=Q^n is declined before optimization. This is a conservative gate, not proof that no useful line exists.

Let mu be the exact minimum returned by a completed unary optimizer. The integer test

`mu^n * det(G) <= Q^(2n)`

certifies a global shortest graph vector. For any off-line vector w, its scalar orbit and the saturated line form a full-rank sublattice of the graph. The determinant bound gives `Q^n <= sqrt(det(G)) * ||w||^n`. Thus every off-line squared length is at least the tested threshold. Equality suffices for one global minimum; strict inequality excludes off-line ties. No reconstruction promise is required for the soundness of a passing certificate. A timeout supplies only a verified incumbent.

`solver.py` exposes `saturate_line` and `solve_candidate` for arbitrary rational candidates, including false candidates and boundary equality. `solver_gp.py` is the public-input wrapper with the faster backend.

## General exact backend

[gp_exact_search.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/public-line-cone/gp_exact_search.py) uses PARI/GP for integer LLL and rational square completion, then explicitly enumerates with exact integer-square-root bounds. It never calls qfminim. Python independently checks the proposed basis is unimodular, the full rational square-completion identity equals the reduced Gram, and the returned witness attains its stated energy.

The task needs one minimum, so this backend searches only for strict improvements over its computed basis-column incumbent. It returns one witness and does not enumerate the tied shell. Every recursion node is counted; node or subprocess time limits leave optimality unproved. The default post hoc comparison used 100,000 nodes and 20 seconds for GP, with a 25-second cap for the whole worker.

## Results and preserved failures

The first [protocol](PROTOCOL.md) fixed two public nonprincipal examples and five previously incomplete graph inputs. The selector received only n,Q,H. Source-ideal equality and known source energies were checked afterward.

| Public input | Modulus bit length | Recovered ideal index | Certified squared minimum | Exact search nodes | Whole worker time |
|---|---:|---:|---:|---:|---:|
| New prescribed-prefix graph, H=1+2X mod4 | 1,010 | 193 | 805,404,770 | 21,421 | 2.690s |
| Previously recorded rational-line graph | 101 | 193 | 1,286 | 90,875 | 5.053s |

Both recovered ideals equal the known nonprincipal ideal (193,X-94). Their returned first tracks have coefficient energy three. The input-only companion inverse-row selector declines the new prefix fixture with status `nonunit`; the class-agnostic saturation still succeeds. Full exact records and hashes are in [v3_results.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/public-line-cone/v3_results.json) and [v3_freeze.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/public-line-cone/v3_freeze.json).

The original Python orbit-cone backend hit its 10-second cap on both examples. Those [incomplete results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/public-line-cone/v2_results.json) remain intact. The GP comparison is explicitly [post hoc](V3_GP_PROTOCOL.md), on the same known inputs. Both backend and search objective changed: GP uses generic strict-improvement enumeration, while the old cone routine requested the full shell. These measurements are not a controlled attribution of speedup to one change.

The five previous failed inputs—dense n8/Q16, dense n16/Q4, Q8 and Q16, and the n16 half-prefix control—each declined the same covolume gate. They were not rerun or reclassified after the backend change. Their [original outcomes](../../../../code/research-audits/global-unconditional-audit-2026-12-06/public-line-cone/results.json) remain available. No general coverage gain on that failed panel is claimed.

Two implementation issues were preserved rather than hidden. The first degree-32 harness attempted HNF on an integer-valued matrix whose SymPy domain remained QQ; [the corrected harness](HARNESS_CORRECTION.md) explicitly converts verified integer entries. The GP validation initially compared Fraction values to flint.fmpz, whose equality is not interoperable; [the correction record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/public-line-cone/gp_validation_correction.json) documents conversion to Python integers. Neither change alters the mathematical search or its budgets.

## Independent checks

The [root's independent checker](../../../../code/research-audits/global-unconditional-audit-2026-12-06/public-line-cone/independent_results.json) covers 108 public small graphs: 45 exact global certificates and 63 retained covolume declines. It checks 16 arbitrary rational saturations and 1,609 exact finite-quotient membership decisions. A [separate peer check](../../../../code/research-audits/global-unconditional-audit-2026-12-06/line_certificate_checks.json) covers arbitrary wrong candidates, rational candidates and equality where off-line tied minima exist.

The [GP checks](../../../../code/research-audits/global-unconditional-audit-2026-12-06/public-line-cone/gp_checks.json) compare 16 exact Gram minima against independent rational enumeration, exercise 48 node-budget interruptions, and force a subprocess timeout. All returned incumbents remain valid. These classical exact checks establish the recorded finite answers; they are not quantum timing evidence or a uniform complexity proof.

The root also checked twelve fresh positive integral Grams against exhaustive
original-coordinate boxes bounded using the inverse Gram. All minimum and
witness comparisons passed. [Independent checker](../../../../code/research-audits/global-unconditional-audit-2026-12-06/public-line-cone/check_gp_independent.py) ·
[Results and source hashes](../../../../code/research-audits/global-unconditional-audit-2026-12-06/public-line-cone/gp_independent_results.json).

## Relation to the companion reconstruction

The companion inverse-row method is implemented and has saved large structured successes. Its recovered pair has unit ideal content, and the graph intersection changes that line only by a principal dyadic ideal. It therefore produces a principal saturated line. Prescribed-prefix compiler outputs can have all minima on a nonprincipal saturated line, so that specific reconstruction cannot acquire them. This is a structural exclusion of that method, not an impossibility theorem for global reconstruction. The [separate scope audit](../COMPANION_RECONSTRUCTION_SCOPE.md) gives the argument and credits the existing general rational-line theorem.

General rational reconstruction avoids that principality restriction, as the two public tests demonstrate. Its inner metric still carries unrestricted unary optimization. A compact line representation, correct saturation, or inexpensive point price does not establish the requested quasipolynomial algorithm.
