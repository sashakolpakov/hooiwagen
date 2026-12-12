# Same-variable powers of the saved unary quadratic bank

The single frozen run and independent check passed in **13.054707291 s**
of new outer-wrapper time. All **120** prescribed main tests completed;
none passed the strict norm test. The degree-eight input remains
**UNKNOWN, 6 ≤ μ ≤ 7**, and the perturbed nonprincipal degree-32 input
remains **UNKNOWN, 3 ≤ μ ≤ 9**. There was no new main word, line cover,
child lattice or search. Every failed score is retained.

This implements the exact same-variable tensor recurrence in
[EXACT_BINARY_QUADRATIC_POWER_KERNELS.md](../EXACT_BINARY_QUADRATIC_POWER_KERNELS.md),
using all 40 rows acquired by the
[preceding experiment](../unary-trace-square-acquisition/README.md).
It does not rerun that acquisition, its LLL, or its checker. The inputs,
old rows, image ideals and inherited bounds are hash-bound. The new
producer computes T₀ through T₈, tests powers 2, 4 and 8, and raises each
full value-ideal norm to the same power. The independent checker instead
expands the quadratic in diagonal coordinates and contracts ordinary
polynomial coefficients.

## Main outcomes

Acceptance requires the exact rational score to be strictly below one.
The displayed minima are rounded summaries of the saved rational values.
Indices are zero-based.

| Input | Power | Tested / passed | Least score | Rows attaining it |
|---|---:|---:|---:|---|
| Degree 8, cap 6 | 2 | 8 / 0 | 2.223498785 | 2, 3, 5, 7 |
| Degree 8, cap 6 | 4 | 8 / 0 | 2.546324966 | 2, 3, 5, 7 |
| Degree 8, cap 6 | 8 | 8 / 0 | 2.558155380 | 2, 3, 5, 7 |
| Degree 32, cap 8 | 2 | 32 / 0 | 1.171626091 × 10³² | 0 through 15 |
| Degree 32, cap 8 | 4 | 32 / 0 | 2.480906656 × 10⁶³ | 0 through 15 |
| Degree 32, cap 8 | 8 | 32 / 0 | 1.054854387 × 10¹²⁶ | 0 through 15 |

The exact minima and intermediate field values are in
[degree-eight row 2](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-powers/run/power_row_0_002.json) and
[degree-32 row 0](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-powers/run/power_row_1_000.json). The complete immutable row
lists and decisions are in [power case 0](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-powers/run/power_case_0.json) and
[power case 1](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-powers/run/power_case_1.json); final bounds are in
[case 0](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-powers/run/case_0.json) and [case 1](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-powers/run/case_1.json).
Both power phases finished before the
[readout authorization](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-powers/run/readout_authorization.json) was published.
Readout then returned `no_passing_power` for both inputs.

These observations concern these 40 rows and this fixed power menu.
They do not exclude other coefficient combinations, larger powers or
different arithmetic certificates, and do not establish uniform unary
coverage.

## Controls and independent validation

All four Gaussian controls passed their exact identities. Their scores
at powers 2, 4 and 8 were:

| Control | s = 2 | s = 4 | s = 8 |
|---|---:|---:|---:|
| 2x², value ideal (2) | 1 | 1 | 1 |
| xy | 1/6 | 1/70 | 1/12870 |
| x²+y² | 8/3 | 128/35 | 32768/6435 |
| x²+i xy+2y², coupled metric | 621/256 | 11829483/2293760 | 73932853325787/3070901616640 |

The first control exercises a nonunit ideal power and the strict
boundary. The third independently checks both roots +i and −i using
its actual constant coefficient. The fourth checks nonzero covariance
with κ = 27/16 and δ = 81/256. The
[independent record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-powers/run/independent_results.json) rejects all three
targeted corruptions: an incorrect recurrence coefficient, an incorrect
nonunit ideal exponent, and a missing root.

Before corruption replays, independent checking performed 3,564
coefficient-contraction slots, 8,448 convolution products, all 40 main
row checks, 132 score checks (120 main and 12 control), and one square-root
check. Including corruption replays, these counts were 4,050 slots,
9,600 products, 147 score checks and two square-root checks. These are
independent operation counts, not a restatement of producer instrumentation.

Main producer instrumentation records 280 recurrence updates, 120 real
field norms, 880 field multiplications, 116,125 coefficient products and
40 field inversions. There are 40 immutable row files and 48 compact
checkpoints. The largest recorded rational numerator/denominator bit
lengths are 182 and 2,561 for the two inputs; this is an output-size
measure, not peak memory or a complete intermediate-height bound.

No hard timeout, partial result, launch failure or retry occurred; every
process exited zero. The main nonempty-root, independent-row exclusion,
saturated-child, paired-isometry and child-search branches were not
exercised. Failure/checkpoint handling remains source-reviewed rather
than tested by a process failure in this run.

## Timing and provenance

| Measurement | Seconds |
|---|---:|
| Constructor/source-copy work | 0.007828250 |
| Constructor, hashing and prepublication envelope | 0.021378958 |
| New outer wrapper | 13.054707291 |
| Inner panel | 12.918656166 |
| Producer envelope | 2.572644375 |
| Degree-eight power process | 0.381991417 |
| Degree-32 power process | 1.545589666 |
| Controls process | 0.197517042 |
| Degree-eight readout process | 0.190524959 |
| Degree-32 readout process | 0.245197583 |
| Independent checker process | 10.333433208 |
| Independent checker internal work | 10.156324167 |

The nested times must not be added to the outer wrapper again. The
prepublication measurement excludes interpreter startup and the final
seal write. The combined power/readout process times were 0.572516376 s
and 1.790787249 s, within the fixed 30-second per-case limits. The
previous acquisition's 35.210821750 s outer cost remains separately
charged, with its 0.100704041 s prepublication envelope and earlier source
case envelopes of 0.242367667 s and 1.762358750 s recorded in the new
[panel](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-powers/panel.json). This is an incremental continuation, not a cold
end-to-end replay.

The [seal](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-powers/freeze.json) binds 49 files, including historical data and
source dependencies. The initial inventory contains 112 entries and
2,555,255 bytes; the final inventory contains 119 entries and 2,576,402
bytes, with open outer logs/future outer records excluded as documented
by the wrapper. Closed outer logs and completion are separately bound.

- Seal SHA256: `026cd184bdacff63068c75a7b4d9cb78f9e3ea84a574dfd14e91d287c04d8c15`.
- [Results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-powers/run/results.json) SHA256: `28c044e271db4af4910d04667d5c0c5c1c4bb26a1080484c14a9dada6f8376b6`.
- [Independent results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-powers/run/independent_results.json) SHA256: `e29d91e0aed2439457c9579ff61bfde32a98412804391c039258c3086400e779`.

The fixed [protocol](PROTOCOL.md), [source reviews](SOURCE_REVIEW.md),
[outer record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-powers/run/outer_process.json) and [completion](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-powers/run/completion.json)
preserve the once-only execution. The completed
[read-only postreview](INDEPENDENT_REVIEW.md) verifies the sealed hashes,
inventories, row/checkpoint bindings and reporting without replaying
the producer, checker or any field arithmetic.
