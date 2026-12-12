# Arbitrary graph exact search: implementation, limits, and budget correction

The [corrected solver](../../../code/research-audits/global-unconditional-audit-2026-12-06/global_graph_two_sided.py) accepts every rectangular polynomial matrix `H` over `Z[X]/(X^n+1)` for dyadic `n>=2` and every integer modulus `Q>=2`. It minimizes the ordinary coefficient norm on `y=Hx mod Q`. It has no low-prefix, random-input, sparse-multiplier or metric-conditioning promise. Completion certifies the full signed shortest shell. A work or time stop returns an actual checked incumbent and explicitly leaves optimality unproved.

This is a general exact classical search implementation, not a quasipolynomial algorithm. Its search space can still be exponential in dimension or in written parameter size. The original arbitrary-metric problem also requires a compiler into this representation. No practical cost for every such compiled input is established here.

## Correctness and prior work

Every graph has the pure coordinate words of squared length `Q^2`, in either track. Apart from those words, every global minimizer has each first-track coordinate in `[-Q/2,Q/2]`. Replacing a coordinate by a strictly closer representative preserves graph membership and strictly reduces length. For a fixed nonzero first track, the optimal second track is obtained by independently centering each coefficient of `Hx mod Q`; all midpoint signs must be retained. Thus finite exhaustive first-track enumeration gives a complete solver.

`experiments/uniform_ring_graph.py` already uses this identity for arbitrary moduli, and binary necklaces for its binary study. `experiments/exact_svp.py` already gives a general exact rational-LDL verifier with a checked unimodular proposal and a node limit. `experiments/native_support_sphere.py` gives exact fraction-free sphere searches on selected native supports. These are existing ingredients, not new theorems of this audit.

The new implementation directly enumerates sparse physical scalar orbits at each increasing integer energy. For multiple input tracks, choose the first nonempty track and put one positive coefficient at position zero in that track. Canonicalize only its anchored shifts; other tracks rotate simultaneously. Every nonzero orbit is free of size `2n`, by irreducibility of `X^n+1`, and every orbit has a retained anchored representative. The complete output expands every retained physical lift by these signed shifts. This extends the prior carry implementation's symmetry removal to arbitrary graph inputs.

Every unsuccessful support configuration, magnitude-recursion state, anchored candidate, rejected point price, and convolution multiply-add is counted. Sparse canonicalization costs polynomially many operations per counted candidate; dense output expansion is charged separately. Written arithmetic has polynomial bit cost per such operation. The number of operations has no uniform quasipolynomial bound.

## Two-sided search halves the physical energy cap when an inverse is available

For a square multiplier with a verified inverse modulo `Q`, search both `H` and `H^-1` through first-track squared energy `floor(B/2)`, where `B` is the current certified incumbent. A global shortest pair `(x,y)` has either `||x||^2<=mu/2` or `||y||^2<=mu/2`; the latter is a first-track candidate in the inverse graph. Swapping that graph's output back preserves the exact physical word and norm. Independently centering the other track cannot make a true minimizer longer, and a strict improvement would contradict minimality. Retaining every midpoint tie therefore preserves the entire shortest shell. Pure `Q` axes are included separately.

The modular inverse is computed by unit-pivot elimination and checked by exact matrix multiplication, including verification that it is a matrix of negacyclic multiplication maps. For dyadic moduli every invertible matrix admits these pivots. Failure to find one at an arbitrary composite modulus simply declines the optimization; it is not used as a noninvertibility certificate. Nonunit or rectangular inputs retain the universal one-sided fallback. Inversion work is charged.

## Frozen comparisons, including failures

The [first protocol](GLOBAL_GRAPH_PROTOCOL.md) froze 13 dense, sparse and rectangular inputs before running either method. The [two-sided protocol](TWO_SIDED_GRAPH_PROTOCOL.md) reuses these known inputs as a method comparison; it is not a fresh holdout. Original results, timeouts and source hashes remain in [the first record](../../../code/research-audits/global-unconditional-audit-2026-12-06/global_graph_results.json), with [the continuation record](../../../code/research-audits/global-unconditional-audit-2026-12-06/two_sided_graph_results.json) separate. Each new-method call has a 2,000,000 charged-work limit and a 10-second internal time limit. The independent verifier has a 200,000-node limit and a 20-second external cap.

Times below are single core routine measurements including its preparation, except that timeout entries give their external cap. They are machine-specific observations, not statistical speed estimates. Process startup is reported separately in the JSON files.

| Input | Existing exact verifier | One-sided orbit search | Two-sided/fallback | New methods' certified squared minimum |
|---|---:|---:|---:|---:|
| dense-n2-q3 | 0.0641s | 0.0002s | 0.0002s | 3 |
| dense-n4-q4 | 0.0569s | 0.0010s | 0.0007s | 6 |
| dense-n4-q8 | 0.0463s | 0.0013s | 0.0013s | 8 |
| dense-n4-q16 | 0.0464s | 0.0062s | 0.0020s | 16 |
| dense-n8-q4 | 0.2054s | 0.0998s | 0.0061s | 8 |
| dense-n8-q8 | 0.0726s | 1.0826s | 0.0304s | 12 |
| dense-n8-q16 | 0.0911s | work cap | work cap | uncertified |
| dense-n16-q4 | 20s timeout | work cap | work cap | uncertified |
| dense-n16-q8 | 20s timeout | work cap | work cap | uncertified |
| dense-n16-q16 | 20s timeout | work cap | work cap | uncertified |
| dense-rectangular-n4-q8 | 0.0563s | 0.0045s | 0.0048s | 4 |
| sparse-n8-q16 | 0.0666s | 0.0048s | 0.0010s | 4 |
| half-prefix-n16-q16 | 2.9844s | work cap | work cap | uncertified |

Both orbit versions complete 8 of 13 cases; the existing verifier completes 10. Every completed pair has identical full-shell hashes. Both new methods hit their charged-work limit on the other five inputs. In particular, unrestricted physical search fails on the half-prefix control where the specialized carry routine succeeds, and the existing verifier succeeds on the dense degree-eight modulus-16 case that defeats both new runs. These failures are retained.

On the dense degree-eight modulus-eight case, half-energy enumeration cuts priced representatives from 6,316 to 860, with measured core time from 1.083 seconds to 0.030 seconds. This is useful local implementation evidence, not a claim of overall superiority. The general family remains unpriced.

A separate [multi-track regression](../../../code/research-audits/global-unconditional-audit-2026-12-06/rectangular_graph_checks.json) independently enumerates all original residues on 292 small graphs: every binary 2x2 polynomial matrix at degree two, followed by 36 seeded ternary and quaternary rectangular/square cases. Every complete signed shell agrees; 106 use the inverse optimization and 186 use fallback. This checks the multi-track orbit rule, zero-residue words, noninvertible cases, and midpoint ties.

## Budget-edge bug found and fixed without altering frozen history

The first prototype could update its incumbent and clear old witnesses, then exhaust its work budget before storing a new attaining word. It would report an incumbent value with an empty witness set. This affects interrupted-run reporting, not the mathematics of completed enumeration. The parent reviewer identified the issue, and an independent sweep reproduced eight failures among 1,200 tiny-budget calls.

The corrected one-sided version is [global_graph_orbits_v2.py](../../../code/research-audits/global-unconditional-audit-2026-12-06/global_graph_orbits_v2.py). The two-sided version includes the same correction: update the bound and store one deterministic attaining lift atomically before any further budget check. Each corrected implementation passes all 1,200 tiny-budget calls. The [full regression record](../../../code/research-audits/global-unconditional-audit-2026-12-06/graph_budget_atomicity.json) retains the original failures; [the original source](../../../code/research-audits/global-unconditional-audit-2026-12-06/global_graph_orbits.py) is preserved to match its frozen hashes and should not be used for new budgeted work. Every incomplete result in the frozen 13-case panel did retain a witness, and the continuation harness explicitly asserts that property.

## What is still missing

For the actual one-witness objective, use the later
[search-only API](../../../code/research-audits/global-unconditional-audit-2026-12-06/global_graph_search_v2.py), with its
[strict-improvement proof and validation](SEARCH_ONLY_AUDIT.md). It avoids
enumerating midpoint ties and expanding the full shell. The original frozen
full-shell comparisons remain useful independent evidence.

The method prices every physical point exactly but does not aggregate the expensive search. It does not establish the global quantum quasipolynomial objective or uniform practical performance. A safe optional bound for a future prefix search is available: if the unresolved first-track columns form `A`, then the real minimum for residual `r+Qk` is `(r+Qk)^T(I+AA^T)^-1(r+Qk)`. A diagonal matrix of absolute row sums dominates `I+AA^T`, yielding the lower bound `sum_i center_Q(r_i)^2/D_i`. Independent gcd-residue output costs can be combined with it by taking a maximum, not by double-counting input energy. This bound was derived but was not implemented or credited as an experimental success. The repository's existing integral-congruence and projection obstructions caution against assuming a uniform strength for such relaxations.
