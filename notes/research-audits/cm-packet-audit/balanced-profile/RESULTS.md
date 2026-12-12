# Ordinary Gram-LLL on balanced binary gluings

The first Gram-LLL column was already a shortest vector on all three scrambled rank-64 inputs. Its cyclotomic line contained all 1,024 signed minima in each case. Passing from the word to its line recovered no additional successful case. The three cases share a degree-32 ideal, a metric and a glue construction. Their binary filters and basis presentations vary.

| Seed | Filter weight | Rejected masks | Shortest columns / 64 | Columns on winning line / 64 | Selected energy | Selector seconds | Whole case seconds |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2026120601 | 17 | 0 | 10 | 32 | 12 | 0.211 | 0.266 |
| 2026120602 | 15 | 2 | 18 | 32 | 12 | 0.206 | 0.262 |
| 2026120603 | 15 | 0 | 27 | 32 | 12 | 0.194 | 0.236 |

All 192 columns were priced and checked in the original Gram. Of those, 55 were shortest and 137 missed the minimum. Exactly 96 were on the winning line. Each public-input run returned a rank-32 orbit and the audit checked all 32 returned orbit rows. All three public Grams had 27-bit maximum entry size. All three determinant and Schur-complement checks passed. Local elapsed times include the failed mask draws. The single shared reference computation took another 8.449 seconds. There were no timeouts.

The reference used exact rational ball enumeration on the underlying degree-32 ideal U. For the glued input the energy decomposes as ‖2a+ub‖²+4‖b‖². Invertibility of u modulo two excludes ties with b nonzero. Thus the 1,024 signed ideal minima give the complete rank-64 shell on precisely one field line. The selector received only the scrambled Gram and action. The private change of basis identified which returned words and lines contained minima after selection. The relative sign symmetry also preserves each glued lattice, so the existing marked-automorphism method applies to these controls. This replay measures an inexpensive classical proposal and supplies no new worst-case coverage or quantum timing.

The pre-outcome manifest SHA-256 is `9b91f537e4af81077309c44a60027dc699fcab1d93b5357d0433aef53604420e`. The frozen sources, input generation and exact counts are available in the [protocol](PROTOCOL.md), [manifest](../../../../code/research-audits/cm-packet-audit/balanced-profile/manifest.json), [selector](../../../../code/research-audits/cm-packet-audit/balanced-profile/select.gp) and [complete result ledger](../../../../code/research-audits/cm-packet-audit/balanced-profile/results.json). To reproduce in an empty copy of this directory with the same repository-relative dependencies, retain the frozen sources and manifest, then invoke `python -B replay.py run` with python-flint and PARI/GP available.
