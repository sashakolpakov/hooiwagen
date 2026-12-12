# One shortest vector without enumerating the shortest shell

The original target requires one exact shortest vector. The new [search API](../../../code/research-audits/global-unconditional-audit-2026-12-06/global_graph_search_v2.py), `solve_search(H, Q, work_limit=..., time_limit=...)`, therefore keeps one verified witness and searches only for strict improvements. Its domain is the same arbitrary rectangular polynomial graph as the [global graph audit](GLOBAL_GRAPH_AUDIT.md). No low-prefix or conditioning promise is introduced.

A completed result supplies `minimum` and `witness=(x,y)` with `y=Hx mod Q`. An interrupted result supplies `incumbent` and an attaining `witness`, with `minimum=None` and `status="incomplete"`. It neither expands scalar orbits into every winner nor expands midpoint signs. The incumbent and its witness are updated before any budget check can interrupt the run.

## Why the smaller search is exact

All energies are integers. Given a witness of squared length `B`, an improvement has total energy at most `B-1`. The ordinary graph search therefore needs first-track energy only through `B-1`. When a verified modular inverse is available, search both orientations through `floor((B-1)/2)`: every improving pair has at least one track inside that bound. Pure `Q` axes already give the initial witness, and no zero-first-track word can improve it.

For each candidate first track, one independently centered second track attains the exact fiber price. A midpoint sign choice has no effect on that price, so one deterministic choice suffices. Returning a representative of a scalar orbit suffices as well. The existence proof is unchanged when some shortest vectors are omitted deliberately.

After a complete pass through input energies below the current grade, an improvement can reduce the required strict cap below that grade. The search then stops immediately: every first track that could improve the new witness was already tested. This avoids finishing an unnecessary tied boundary grade. The returned `certified_input_energy_through` records the last completed grade, and the early-stop branch asserts that it covers the new strict cap.

## Checks and post hoc measurements

The [independent regression record](../../../code/research-audits/global-unconditional-audit-2026-12-06/graph_search_v2_checks.json) checks exact minima and attaining words against complete original-residue enumeration on all 292 previous small graphs, including rectangular and noninvertible cases. All pass. A separate sweep over 1,200 small work limits confirms that every interrupted result retains a valid attaining witness; all pass.

The following [method comparison](../../../code/research-audits/global-unconditional-audit-2026-12-06/search_only_comparison_v2.json) uses three previously completed degree-eight inputs. It is post hoc, not a holdout or a success-rate estimate. Both versions returned the same exact minimum. Runtime includes each routine's preparation but excludes subprocess startup; measurements are single machine-specific runs.

| Input | Squared minimum | Full-shell priced representatives | Search-only priced representatives | Full-shell time | Search-only time |
|---|---:|---:|---:|---:|---:|
| dense-n8-q4 | 8 | 216 | 74 | 0.005605s | 0.001615s |
| dense-n8-q8 | 12 | 860 | 590 | 0.028025s | 0.015178s |
| sparse-n8-q16 | 4 | 18 | 4 | 0.000772s | 0.000398s |

The first search-only version and its measurements remain separately recorded in `global_graph_search.py`, `graph_search_checks.json`, and `search_only_comparison.json`. It was correct but completed the current grade even after its new strict bound made that work unnecessary. The recommended `global_graph_search_v2.py` includes the proved early stop. Prior frozen full-shell results and timeouts were not modified, and the expensive 13-case panel was not rerun.

This removes a requirement the goal never imposed: returning every tied shortest vector. It does not bound the remaining candidate search quasipolynomially, does not implement the arbitrary-Gram compiler, and does not execute a quantum algorithm. The global unconditional quasipolynomial and practical target remains unresolved.
