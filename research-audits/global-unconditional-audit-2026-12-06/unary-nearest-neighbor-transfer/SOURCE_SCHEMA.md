# Source schema — fixed before arithmetic

Source preparation only. No source import, fixture, compiler, seal or run has occurred.
All JSON rational values are decimal integers or numerator/denominator strings.
The parameter and table formats below are version 1. Source paths are local to this directory.

## Preparation and exact inputs

`panel.json` has `cases` in indices 0,1,2,3, each with `index,id,B,G0,J,G,expected_index,expected_upper,inherited_lower`; `bindings` is a list of old path/hash records, `caps`, and separately charged `inherited_records`. Old minima are used only for the separate inherited lower bound. The native input is freshly acquired geometry, never old theta/coset/witness records.

`run/preparation.json`: `{status: COMPLETE, panel_sha256, cases, parameters_sha256, seconds}`. Each prepared case has `input,n,p,T,canonical_gram,B_inverse,G0_pivots,G_pivots,dual_generators,dual_sum,dual_sum_generator_coordinates,intersection_basis,intersection_inverse,intersection_original_coordinates,intersection_action,syndrome_row_index,syndrome,generator_column,generator,fractional_coordinate,euclid,lambda_value,action_difference_in_intersection,prime_trial_divisors,orbits,cosets,context_count,incumbent,input_grid,cost_absolute_bound,seconds`. The dual-sum HNF record is the copied exact helper's denominator/integer-basis/basis/batch evidence. Every coset has `index,representative,orbit,centered_numerators,integer_shift,target_syndrome,digits,numerators`. `incumbent` has `index,word,energy,physical`. Preparation checkpoints `prepare_case_i.json` bind each fully prepared input, even if a later case fails.

`run/parameters.txt` is ASCII whitespace separated:

```
NNIT1
case_count transition_cap table_payload_cap
case_index n p coset_count original_upper
syndrome[0..n-1]
coset_index representative target_syndrome
r_i digit_count_i z_i0 t_i0 z_i1 t_i1 ...   (n lines)
... remaining cosets, then cases
```

Coordinates are ascending digits; `t=r+p*z`; radius is fixed 3. Native CLI: `producer parameters.txt output_directory parameters_sha256`. Parameters are validated before use; the SHA is supplied by the wrapper and bound independently by the checker.

## Complete context tables

Contexts are ordered by case, coset, first digit index, all ascending. Global index begins at 0. A completed context publishes `table_NNNN.bin`, then `context_NNNN.json`, exclusively and atomically. Unpublished temporary files are retained as orphans. No growing prefix graph is serialized.

Binary table header, little endian:

* 8 bytes ASCII `NNTBL001`.
* ten 32-bit words: version=1, case index, coset index, first digit index, n, p, radius=3, layer count=n, signed first digit z0 in two's-complement, reserved=0.
* uint64 total cells, uint64 context transition offers.
* 64 ASCII bytes: SHA256 of the full parameters text.
* n uint32 layer digit counts.
* n+1 uint64 cumulative cell offsets, beginning 0, ending total cells.

Header bytes are `136+12*n`. Payload has exactly total-cells records `(int64 cost,uint32 predecessor)`, each 12 bytes. Layer i has `2*p*digit_count_i` cells, flat index `((syndrome*digit_count_i)+digit_index)*2+nonzero`. Offsets count cells, not bytes. `INF=9223372036854775807`, `NO_PREDECESSOR=4294967295`. INF is never used in arithmetic. Every layer-zero predecessor is sentinel; later unreachable cells also have sentinel; every finite later cell has a valid previous-layer index. Ties select the least predecessor flat index.

`context_NNNN.json` has `index,case_index,coset_index,representative,first_index,first_digit,table,payload_bytes,table_bytes,cells,transition_offers,finite_cells,strict_updates,tie_updates,terminal_costs,minimum,terminal_state,path_states,numerator_word,improves_incumbent`. Terminal costs are digit-ordered and include the negacyclic wrap, restricted to target syndrome and nonzero flag; JSON null denotes unreachable. A wholly unreachable terminal set has null minimum/state/path/word, but is a completed context. Every finite minimum has a complete state path and physical numerator word. Selected terminal is the least flat index among ties. Strict/tie update counters are producer instrumentation; transition/cell/finite counts are independently reconstructed.

`backend_result.json`: `{status: COMPLETE|BUDGET|ERROR, parameters_sha256, completed_contexts, expected_contexts, work, cases, frontier, error, seconds}`. `work` has `transition_offers,published_cells,published_payload_bytes,finite_cells,strict_updates,tie_updates`. Case summaries have `case_index,completed_contexts,expected_contexts,minimum,context_index,terminal_state`; minima concern completed contexts only. On a budget exit the current unfinished context is not certified and cannot raise any lower bound. `frontier` identifies case/coset/first/layer/previous_state/digit as applicable. `active_transfer.json` is mutable durable progress metadata, never a complete certificate. Native exits 0 complete, 3 budget, 2 error. No native wall-clock stopping is used: the externally measured producer envelope is 30 seconds.

## Original-coordinate readout

`readout.json`: `{status: COMPLETE|PARTIAL, panel_sha256, preparation_sha256, backend_sha256, parameters_sha256, cases, contexts, work, seconds}`. Each context reference has `index,path,sha256,table,table_sha256,table_bytes` and, when finite, `original_word,energy,physical_numerators`. Each case records `index,id,status: EXACT|UNKNOWN,lower,upper,word,physical,complete,completed_contexts,expected_contexts,minimum_context`; all words are validated directly against the original G and B. No unfinished schedule establishes a new lower bound. Exact status requires every prescribed context and a finite global minimizer. A separate `readout_case_i.json` checkpoint is exclusive. `work` records word/matrix/cell-header/hash accounting, not hidden library operations.

## Wrappers and bindings

`stage_worker.py prepare/readout` publishes phase outputs/checkpoints; a Python exception produces a separate `phase_failure.json` record and nonzero exit. These stages have no children. `run_panel.py` sequentially prepares, compiles producer, invokes producer, reads out, and invokes `check_independent.py`. The checker alone compiles/invokes `check_bellman` inside its 60-second envelope. All descendants inherit run_panel's one outer-owned process group. A hard timeout, launch/wait exception or compilation failure aborts the entire panel; no later stage or pre-checker inventory follows. The outer controller always kills the known group, even if its leader already exited. This closes child-launch registration races.

Each `*_process.json` contains stage/script/arguments/cap, start-aware elapsed time, exit code, timed_out, launch_or_wait_error and log names. Successfully joined stages also bind closed log hashes. Abort records may omit hashes until outer cleanup. `initial_inventory.json` is acquired only after all earlier children joined, excludes itself, mutable active metadata, future checker/aggregate/final files. `final_inventory.json` is acquired by the outer controller after group cleanup and closed logs; it includes results/checker/process/initial inventory and stable active metadata, excluding only itself and future completion/outer-final record as documented. Complete/partial/orphan inventories remain distinct from mathematical validity.

`results.json`: `{status: COMPLETE|PARTIAL|FAIL, panel_sha256, preparation_sha256, backend_sha256, readout_sha256, processes, case_statuses, seconds, inherited_records}`. The independent checker reads panel/preparation/backend/readout and every complete context/table; it does not import producer or copied producer arithmetic. It writes `independent_results.json` with PASS only if the full declared schedule and all certificate/control checks pass, PARTIAL for honestly incomplete verified prefixes, FAIL for a false assertion. `completion.json` is written last by the outer controller and binds results/independent/final inventory/outer process. A failed or timed-out run is never retried.

## Independent counters and negative controls

Positive table bounds are 2,443,336 cells and 17,103,352 offers; these are structural ceilings, not observed counts. Extra corruption-only work is capped at 64 cell reads and 64 edge/closure checks, separately counted and within the 20-million total checker offer ceiling. Independent original-box controls count exactly 4851 words. Four corruption outcomes identify the wrong syndrome, omitted orbit, altered nonzero wrap, and zero accepted as a minimum. Good fixture predicates are checked outside corruption catchers.
