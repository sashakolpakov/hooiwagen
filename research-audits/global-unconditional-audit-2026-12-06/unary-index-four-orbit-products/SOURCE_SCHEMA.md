# Stable source/output contract, unexecuted

All fractions and field coordinates use exact rational strings after `exact.encode`.
Field vectors are ascending powers of the corresponding zeta; ordinary matrices
are row arrays. A reference has `path`, SHA256 and recorded numeric-bit maximum.
No JSON fixture or output exists yet. The auditor owns `check_independent.py`.

## Input, stages and envelopes

`panel.json` will contain only the main `original_input={id,gram,action,cap}`,
its saved source path/hash, provenance `bindings`, inherited/source-envelope costs,
36 offer indices, four control recipes, and fixed caps. The constructor creates
canonical/transposed control matrices, not a candidate search. `freeze.json` will
bind sources, theorem notes, old provenance and current input, with constructor
and prepublication time separately.

Stage order is `prepare`5s, `controls`15s, `directions`60s, `readout`15s, then
checker120s, inside225s. Each stage has its own startup-aware process record and
closed stdout/stderr. Workers/checker inherit the outer known process group.
The outer always cleans that group, including after normal leader termination.

Every published mathematical record has `panel_sha256`, `source_sha256`, `phase`,
`inputs` (already loaded current artifact hashes), `max_recorded_numeric_bits`
and `result`. Final stage files additionally have `status=completed|failed`,
`checkpoint_count`, `internal_seconds`; a failure has its exception instead of
an invented result. References bind a file by basename and SHA. Exclusively
published checkpoints are named `checkpoint_PHASE_NNNN.json`. No replacement of
certificate files is permitted; only active process metadata is mutable.

## Preparation

`prepare.json.result` contains `main`, `roots` keyed by real degree `4` and `16`,
root work, inherited lower3, eligibility and internal seconds. `main` contains:

- Original G/J/cap, n, Fdegree=n/4 and m=n/8.
- `chart`: matrix C, inverse, determinant, original full orbit, permutation order,
  and ordinary four-block action. Source is C^-1 Z^n.
- `metric_element` c, `hermitian` H, `hermitian_inverse`, original positive pivots,
  original determinant/grid/lower and first least original basis incumbent.
- Explicit field-call counts. No claim about native matrix-operation internals.

Root records contain the monic Chebyshev polynomial, complete positive-scaled
Sturm certificate, every dyadic subdivision, all ordered isolating intervals,
odd-exponent labels, total root count and positive-root count.

## Offers and retained directions

`offer_NNN.json.result` stores raw and normalized coefficients, kind and original
basis index, pivot and normalizing coefficient, four normalized orbit candidates,
canonical lexicographic orbit key, retained-row index and retained boolean.
A duplicate additionally stores exact rotation and normalized/raw scales against
the first retained representative. The retained representative is never silently
changed to the canonical key. `directions.json.result.dictionary` binds all36
references, retained records and counts.

Each `row_NNN.json.result` contains index, first offer index, four F coefficients,
`image_ideal`, `gate`, `fock`, and cumulative work. Image data include all original
images, denominator, integer column basis W, fractional basis, HNF batch digest
records, integral image coordinates, integral F-action, norm and `value_ideal`
with kind `orbit_image_power`, exponent4, norm Norm(A)^4. This records the exact
J=A^4 identity without expanding a power or adding field basis constraints.

The gate stores beta and four verified trace-dual values, u, tau exponent,
three branch queries, all3m comparisons, selected embeddings/winners/values,
sharp max-product U, reduced score B^m U/Norm(A), gate element B^m U−Norm(A),
final query/sign, accepted boolean, status and internal time. Each comparison
records base a, prior incumbent j, challenger k, difference k−j mod4, raw and
real embedding exponent, isolating-interval index, endpoint sign lists,
variation difference and new incumbent. Tie retains the earlier index.

A query stores its exact E+ element, real polynomial and signed-chain certificate.
A nonzero chain records query denominator, integer query, initial quotient and
positive scale, all chain polynomials and quotient/next/positive-scale records.
The identities are p'*(den*g)=q*p+chain1/scale initially and
previous=q*current−next/scale thereafter; terminal remainder is zero. A zero
query has kind `zero`, empty polynomial/chain and sign0. Final sign is evaluated
at the largest-root interval; branch comparisons use all real intervals.

Fock records contain four rotated factors, the full4x4 covariance, all24 permanent
terms, kappa=permanent/24, its real-subfield norm, the normalized diagnostic score
and diagnostic pass boolean. Only the sharp gate accepts a direction.

Direction checkpoints retain the complete dictionary and the deterministic prefix
of row references/accepted indices. The field name `unstarted_rows` means rows
without a published complete record: the first such row may already be in flight
when a hard deadline arrives. It makes no zero-work claim. Wall time includes
that interrupted work; explicit counters cover only completed checkpoints.
Completion requires every retained row and an empty suffix. The wrapper authorizes readout only after all36 offers and all
retained rows plus all four controls complete, binding every referenced input.

## Controls

`control_i.json.result` contains index/id, exact constructor input/transport,
prepared original chart, acquired coefficient row, optional physical-map
transport, image ideal, sharp gate, Fock diagnostic, optional child readout,
optional canonical boundary witness, PASS and explicit work. `controls.json`
binds all four records in order. Controls1/2 (zero-based) acquire fresh children.
Control2 includes raw index257; control3 records mixed winner indices and all
four signed comparisons. Negative controls are independent-checker work only.

## Fresh rank-three readout

`readout.json.result` retains UNKNOWN/EXACT, lower/upper, original incumbent,
selected retained/offer index (or null), child certificate (or null), complete-gate
flag and elapsed time. Only the first passing retained row is selected.

Child data: pivot/free variables,4x3 F-kernel matrix, ordinary raw chart/original
matrices, saturation row-HNF, parameter basis D W^-T and integral basis B0;
W is a COLUMN basis of the INTEGER ROW lattice of D M. Smith primitivity,
representative Gram and integral J^4 action are explicit. Four child records
contain J^-j B0, rotated factor, original basis witness and common lower bound.
`raw_index` is stored when the raw matrix is integral. No integral-parameter
constraint is added. All four metric/kernel identities precede bound use.

Bounds include all Smith factors, product of the first d, its dth-root ceiling,
energy-grid rounding, and Gershgorin diagonal/radii/gap/support bound. Full child
determinant is never used as a unary floor. No LLL/search/theta is called. Every
improved word is checked against original G. All completed child data precede
any checkpoint that raises the global lower bound.

## Accounting and independent output

`results.json` binds panel/freeze, all stage processes and statuses, last valid
checkpoint references, final/partial readout, inherited costs and producer-envelope
time. `initial_inventory.json` excludes mutable active process metadata and
outer logs. The checker writes `independent_results.json` with PASS/PARTIAL/FAIL,
results/panel/freeze bindings, verified stages/rows/control counts, skipped
prerequisites, four fixed corruption results and its own work/timing scope.
`panel_results.json` combines process and checker status. Final inventory includes
stable stage/checker/result records, excluding itself and future outer outputs.
`outer_process.json` and `completion.json` bind the final run status.

No field-operation counter includes FLINT/Fraction internals. HNF call timings,
explicit generator/permanent/query counts, polynomial operand/result bit maxima,
and maximum RECORDED output rational bits are separately reported. Partial
streams preserve their records and cannot authorize a mathematical refusal.
