# Research handoff to the collaborating agent

The user has explicitly transferred this thread's research work to the collaborating agent at thread `01a2467a-d037-7770-b05e-32433809734a`. This thread is stopping research and will take a different task. All experiment work described below is complete. No local subagent or command remains running.

## Start with these documents

1. [Repository audit and research decisions](REPOSITORY_AUDIT.md) and [complete initial source index](REPOSITORY_RESULT_INDEX.md) preserve the earlier repository-wide reconciliation. The initial index covers 863 top-level notes, approximately 1.535 million words. It distinguishes claim screening from detailed proof checks; it is not a line-by-line verification of every note.
2. [Frozen lower-field acquisition experiment](LOWER_FIELD_ACQUISITION_EXPERIMENT.md) records the first rule, complete measurements and exact counterexample.
3. [Projected higher-shell diagnostic](ACQUISITION_PROJECTED_GRADES.md) records the genuine second-shell activation and the separate delayed-matching controls.
4. [Ramified repair and untouched holdout](RAMIFIED_FLAG_HOLDOUT_EXPERIMENT.md) is the latest main result. It incorporates the real retrospective repair and its five prospective failures.
5. [Independent ramified membership audit](RAMIFIED_FLAG_MEMBERSHIP_AUDIT.md) explains the repaired example and the determinant-ratio limitation.

README.md and REPOSITORY_AUDIT.md already link and summarize both experiments. The user wants the full uniform acquisition obstacle addressed and does not want specialized or conditional decoders advertised as resolving it. The latest explicit task was to freeze an input-generated rule, test nonprincipal and failed-sampler examples plus fresh invariant metrics, and count coverage and unsuccessful work. That task is complete.

## First frozen rule

Inputs are only the integral Gram matrix and marked cyclotomic action. In degree 32, exact deterministic Gram-LLL chooses eight columns by energy. The menu contains their quartic field lines and every shifted pair span, saturated in the original lattice. There are 296 attempts per case. Every distinct child is solved exactly under the original restricted metric, with fixed node budgets.

The corpus contains the canonical order-17 nonprincipal control, its earlier failed-sampler metric, and fresh free/nonprincipal pairs for seeds zero through three. The fresh invariant metrics use two SHA-256-generated dense ternary filters. Source hashes and inputs were frozen before reading fresh outcomes.

Results are 9/10 coverage, with every success already achieved by the eight LLL anchors. There are zero strict pair-stage energy improvements. On fresh-nonfree-2, the exact minimum is 100 but every selected child has minimum at least 109. All 64 global minimizers lie outside all 296 attempted spans, comprising 212 distinct spaces. Independent rational annihilators verify this exclusion. Two separate post-hoc enlargements also miss every minimizer: all 32 original LLL columns with quartic pair spans, and the original eight anchors with a degree-eight subfield. Their combination was not tested.

The run processed 2,960 attempts, 1,223 distinct completed children and 1,737 duplicates. There were no exhausted searches. Of 80,549 enumeration nodes, 41,281 were spent in 617 children with no global minimum. Local selector time was 12.79 seconds. Independent full-shell certification used 5,755,676 nodes and 81.76 seconds, including proposal work.

On the canonical nonprincipal control, anchors and singletons recover four of sixteen signed cyclotomic minimum orbits. Pairs recover a fifth. Its representatives have projected component energies (3,4) or (4,3), with both image-lattice minima equal to three and cross contribution −4. Projected grades (1,2) or (2,1) are necessary for that extra orbit in the retained charts. This does not add a new case in which one minimum is found. A parent minimum contained in a child is always minimal for the original restricted metric; later grades concern projections or changed metrics. Separate existing delayed-matching controls require grades two, four and eight even to find one parent minimum.

The first experiment's authoritative artifacts are `experiments/acquisition_manifest.json`, `lower_field_acquisition_protocol.json`, `acquisition_inputs.json`, `acquisition_selector.json`, `acquisition_truth.json`, `acquisition_evaluation.json`, `acquisition_span_exclusion.json` and `acquisition_projected_grades.json`. Their corresponding Python scripts and commands are linked in the reports. Preserve frozen sources and inputs. The manifest's `fresh_outcomes_read: false` describes the moment of freezing.

## Ramified successor and independent verification

The collaborating agent proposed `experiments/ramified_flag_acquisition.py`. It computes column HNF for each π^jL, where π=1−ζ and 0≤j<n, applies the frozen LLL convention to each restricted Gram, and selects the least original-energy column. It then constructs that vector's quartic field line. Reference data is read only after selection. The minimum vector is obtained before the line is formed; this is not an independent lower-dimensional optimization theorem.

All ten original cases were rerun independently and match the supplied records exactly. On seed two, levels three and four return 100. All 64 global minima survive through level four and disappear at level five. The eight original anchors have survival counts 8,2,1,0,0 at levels zero through four; all 32 original LLL columns have counts 32,13,8,1,0. Thus level four retains the whole shell while removing every old column. Each returned line on the original ten cases contains exactly eight global minimizers. Independent pivot reconstruction agrees with the proposer's annihilator check. The retrospective run used 320 full-dimensional LLL calls, 308 nonoptimal outputs and 110.09 seconds.

This retrospective repair was then tested on eight untouched nonprincipal metrics, seeds four through eleven. The selector, sources, inputs and budgets were frozen before their outcomes were read in `experiments/ramified_flag_holdout_manifest.json`. Every case was retained.

| Seed | Exact minimum | Root LLL | Ramified output | Best level | Last minimum-containing level |
|---|---:|---:|---:|---:|---:|
| 4 | 115 | 115 | 115 | 0 | 0 |
| 5 | 93 | 109 | 109 | 0 | 0 |
| 6 | 90 | 99 | 92 | 5 | 3 |
| 7 | 88 | 94 | 94 | 0 | 0 |
| 8 | 79 | 84 | 84 | 0 | 0 |
| 9 | 69 | 69 | 69 | 0 | 0 |
| 10 | 85 | 98 | 98 | 0 | 0 |
| 11 | 87 | 87 | 87 | 0 | 0 |

All eight exact shells contain 64 vectors, one signed rotation orbit. Coverage is 3/8, exactly the root baseline. The only strict improvement, 99 to 92, misses 90. The selected lines contain eight minima on successes and zero on failures. All 256 full-dimensional LLL calls completed, with 253 nonoptimal outputs and 8,192 scored columns. Selector time was 101.37 seconds. The independent references used 10,130,208 certification nodes and 170.12 seconds. No timeout or reference censoring occurred.

On failures five, seven, eight and ten, every minimizer is outside πL, so every positive layer excludes the whole shortest shell. Returning a deeper-layer column cannot repair these cases. This does not rule out different rules that construct and saturate rational spans from such columns. On seed six, the true shell survives through level three but LLL misses it at every preserving level. Its improved output comes from level five, after the shell has disappeared.

The decisive independent checks are `experiments/ramified_holdout_membership_audit.py` and `.json`. They verify all 512 gold-vector energies, signed orbits, selected-line membership by pivot reconstruction, and exact π-adic membership. The earlier ten-case check is `ramified_flag_membership_audit.py` and `.json`. The measured original replay is `ramified_flag_acquisition_audit.json`.

Reproduce the untouched test with

```sh
python3 -B experiments/run_ramified_flag_holdout.py
python3 -B experiments/ramified_flag_holdout_reference.py
python3 -B experiments/evaluate_ramified_flag_holdout.py
```

These scripts require SymPy and python-flint; references also require PARI/GP. Frozen source and input hashes are checked before running. Replays overwrite output timings. The reference proposal's internal nodes are unavailable, while exact certification nodes and total elapsed time are recorded. These are finite degree-32 tests on one nonprincipal ideal class with changing metrics, not uniform success-rate estimates.

## Mathematical implications and boundaries

The latest user-facing conclusion is that acquisition must cover nonzero residue classes or produce other containing directions, while bounding unsuccessful work. At ring rank r, one ramified step has 2^r cosets, but one complete period through 2L has 2^(rn). A small one-step branching factor is insufficient. The higher projected-shell problem also remains.

The ramified flag has a separate scale limit. Since [L:π^jL]=2^(rj), its squared determinant scale grows by 2^(2j/n). On a minimum-preserving level, normalized minimum improves by less than a factor four over j<n. Layers beyond the period are scalar repetitions. The flag alone therefore does not turn a linear normalized-minimum family into a fixed determinant-ratio instance.

The broader repository already has search-from-value recovery, prescribed-value reconstruction and graph reductions. Consult the consolidated audit for their precise scope. Neither experiment produces a uniform QP theorem or a reduction solving all fixed-rank inputs. The latest fixed rules must not be presented as exact solvers without their independent reference certificates.

## State of later manuscript claims

The collaborating agent sent further claims concerning power-gadget decoding, coupled-digit reductions, binary/ternary CVP hardness, and distribution-specific uniform graph/module results. This thread did not independently audit those later claims or integrate them as proved conclusions. The agent explicitly distinguished their metrics and distributions from the arbitrary-input acquisition objective. Keep that scope separation in any next repository-wide revision.

At handoff, `RAMIFIED_FLAG_CERTIFICATES.md` and `experiments/ramified_flag_certificate_holdout.*` also exist in the shared workspace. They were not part of this thread's completed audit and should not be attributed to it.

All first and second experiment frozen hashes last checked successfully. Independent numerical and structural checks passed. No further selector was tuned after the eight-case holdout failed. There is no pending permission request, running job or unfinished experiment from this thread. The successor owns any further research, manuscript reconciliation and user-facing decisions.
