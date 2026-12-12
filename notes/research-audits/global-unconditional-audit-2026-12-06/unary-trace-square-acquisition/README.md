# Unary trace-square acquisition: two retained declines

The [single frozen run](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/outer_process.json) passed independent
verification in **35.210822 seconds**. It did not resolve either unary
input: all forty tested coefficient rows failed the strict norm test.
The degree-eight input remains between **6 and 7**; the new metric on
the degree-32 nonprincipal module remains between **3 and 9**.
These are bounds, not new exact minima.

| Input | Cap | Coefficient acquisition | Passing rows | Outcome |
|---|---:|---|---:|---|
| Previously unresolved saved unary child 4, degree 8 |6|Completed rank 8 LLL|0/8|UNKNOWN, 6–7|
| Saved nonprincipal child 6 with metric `G*(3I+J+J^-1)`, degree 32 |8|Valid partial rank 32 basis after fixed LLL soft limit|0/32|UNKNOWN, 3–9|

The [degree-eight scores](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/case_0.json) are `1165752/638401` for
four rows and `1173852/638401` for four rows, all greater than one.
The [degree-32 record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/case_1.json) retains every score and image
ideal. Its first sixteen scores are
`538095715894003963508981497856/23725150497409`; the remaining sixteen
are larger. No row passed, so neither main case acquired a line cover,
entered root readout, or invoked child search.

These declines concern the returned coefficient bases. They do not
exclude every combination in the full bank, and a completed LLL basis
is not an optimizer for the norm-based acceptance objective. In
particular, the degree-32 basis was not fully reduced.

## What was acquired and checked

The producer received only original G,J and a cap. It acquired the
fixed cyclic chart and recovered the subfield Hermitian metric. The
degree-32 chart was genuinely fractional. It evaluated the covariant
bank `(x^2+w*y^2,xy)` on every original basis word and pair sum,
acquired the full field-value module and its bilinear dual, and tested
the exact full-image-ideal correction for every resulting row. No
archived answer, word, profile, ideal basis, or target line entered the
solver. All older frozen experiments remain unchanged and were not run.

The two cases used 36/528 source evaluations, 144/8448 ordinary image
columns, and 32/512 coefficient-integrality constraints. All forty
image ideals and real-field norms were acquired. Across value, dual
and candidate-ideal construction, the two cases used 11 and 198
recorded HNF batches; the largest HNF input widths were 128 and 160. Those are
matrix dimensions and batch counts, not native HNF arithmetic counts
or a peak-memory measurement.

The primary LLL used 59 iterations, 28 swaps, 37 size reductions and
66 Gram–Schmidt recomputations in 0.035678 seconds. The higher-degree
LLL used 209 iterations, 107 swaps, 205 reductions and 313
recomputations, stopping at index 6 after 10.016700 seconds under its
10-second soft budget. Its unimodular transform remained valid and
all thirty-two rows were subsequently tested. No hard process cap was
hit. Maximum recorded numeric lengths were 36 and 310 bits; the LLL
Gram maxima were 21/78 bits and transform maxima 2/18 bits. These
figures do not bound every unrecorded intermediate or total memory.

The [independent checker](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/independent_results.json) imports no
producer or historical experiment. It reconstructs the complete
quadratic coefficient image, checks its index and dual, uses a separate
diagonal-coordinate Fock contraction and tower norm, replays all 510
LLL events, and binds all forty failed tests to original inputs. It
also checks all forty-eight immutable checkpoints and original bounds
and words. Producer field-operation counters are explicitly labeled
instrumentation; independent mathematical counts are separate.

## Four controls and limitations of coverage

All [four algebraic controls](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/controls.json) passed:

- `M=[2I4;0]` recovered the unrestricted parameter lattice `(1/2)Z4`
  and saturated original child `[I4;0]`.
- `(t-1)(t-w)` returned both nonaxis roots, while `w=zeta8` was
  correctly rejected as a square. The producer used six recursive
  square-root calls; independent checking used ten including the
  missing-root corruption replay.
- The ordinary rank-four identity-basis search found energy 2 from
  initial energy 3, in eight processed nodes and two leaves. The
  improvement occurred at node 5. The independent complete 81-word
  box confirms its minimum.

Corrupt value content, a missing root, and an incorrectly
integral-restricted parameter lattice were all rejected. There were
no process failures, hard timeouts, missing outputs or retries. The
single planned soft LLL stop is retained exactly.

The main paired-child isometry/readout and main child-search branches
were not exercised, nor was higher-degree field-root recursion. The
ordinary control checks the search mechanism separately. No generic
unary coverage, uniform relation capture, quantum routine or
unrestricted quasipolynomial SVP conclusion follows.

## Timing and artifact bindings

The constructor took 0.097191 seconds; construction, source copying
and hashing before final seal publication took 0.100704 seconds.
This separate figure excludes its interpreter startup and final seal
write. The new outer wrapper took 35.210822 seconds, versus 35.056807
seconds for its nested panel. The producer envelope was 15.938038
seconds and independent checking took 18.891793 seconds internally,
19.092741 seconds including its process startup and shutdown.

| Stage | Process seconds | Internal case seconds |
|---|---:|---:|
| Degree 8 producer |0.310832|0.190265|
| Degree 32 producer |15.434096|15.295523|
| Four controls |0.184058|0.068709|

Solver algorithm intervals were 0.114034 and 15.134428 seconds;
the controls' mathematical work took 0.002294 seconds. These intervals
are nested in the process and wrapper times and must not be added
again. The exact inherited source-case envelopes are
0.24236766691319644 and 1.7623587499838322 seconds, separately bound
to their old process records. They are not a cold replay and can
overlap other historical portfolio costs.

The freeze binds 23 files. The initial inventory binds 61 files totaling
23,478,398 bytes; the final inventory binds 68 files totaling
23,490,427 bytes. The final inventory deliberately excludes itself,
future outer records and still-open outer logs; the outer record binds
the closed logs. Source review preceded the one seal and one run.

| Artifact | SHA-256 |
|---|---|
| [Input panel](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/panel.json) |`b307eba949b600d46223fa46c7cc8534d5580e531928cf93b148bdb4ae4f989b`|
| [Seal](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/freeze.json) |`e502fdefb276c043ce5e06d144d984cf77e50d454caa0b1dc8c5f32a2ea77f31`|
| [Producer aggregate](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/results.json) |`40cb7721095daabd9ade7d93da9ba2d3726685a9f4ac8c324ce71e959d50b16d`|
| [Independent results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/independent_results.json) |`b69f4190d51797b457cd3525af1192a83cc138a60b389cfd42c20af3cc18372f`|
| [Outer record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/outer_process.json) |`87b7338843bd6cad7a9d73814e0e2abd8462fb0f1e9b039926b8c980d448e529`|

The [protocol](PROTOCOL.md), [design](PROPOSAL.md), and
[pre-execution review](SOURCE_REVIEW.md) distinguish the complete
arithmetic frontend from its unproved geometric capture condition.
The completed [read-only postreview](INDEPENDENT_REVIEW.md) passed all
23 sealed hashes, both inventories and saved outcome/cost bindings.
It repeated no producer, checker, field computation or search.
