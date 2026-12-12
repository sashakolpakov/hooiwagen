# Input-only unary recognition: one frozen run

The new backend resolved the previously stalled degree-32 nonfree unary child at minimum3. It received only its Gram and scalar-action matrices, acquired a sparse spectral factor and a verified canonical embedding, and computed the exact prefix `[1,0,0]` through energy2. No archived ideal basis, answer, short word or class order entered the solver.

The [one frozen run](../../../../code/research-audits/global-unconditional-audit-2026-12-06/sparse-factor-unary-theta/run/process.json) passed in1.948142 seconds, including construction, sealing, eight worker startups, and independent checking. All20 sealed hashes remained unchanged. The [independent checker](../../../../code/research-audits/global-unconditional-audit-2026-12-06/sparse-factor-unary-theta/run/independent_results.json) used0.429460 seconds internally. It imports neither the producer nor the pinned theta solver. There were no process failures or timeouts.

| Public input | Outcome | Acquired operation | Worker process seconds |
|---|---|---|---:|
| Saved unary child1, degree8 | Exact minimum3 | Dyadic local norm obstruction |0.114917|
| Saved unary child4, degree8 | Unknown | Least written diagonal7 exceeds fixed spectral budget3 |0.109452|
| Saved unary child5, degree16 | Exact minimum3 | Integral canonical embedding;512 signed coefficient words through2 |0.154068|
| Saved unary child6, degree32 | Exact minimum3 | Canonical unitary embedding; index193 exact theta transfer |0.347370|
| Gaussian I2 | Exact minimum1 | Integral embedding; empty positive strict prefix |0.126456|
| Gaussian3I2 | Unknown | Complete norm3 coefficient search has no word |0.127349|
| Degree8 local-obstruction control | Exact minimum3 | Dyadic local norm obstruction |0.118859|
| Degree32 local-obstruction control | Exact minimum3 | Dyadic local norm obstruction |0.156671|

For the degree32 child, the fixed first-factor search took142 tests and found `1-zeta^2+zeta^8`. This is output, not an input hint. The new basis identity and original scalar action were verified exactly; its maximum entry numerator/denominator bit length was9. The pinned transfer processed5534 states and16602 option transitions. Independently, all193 denominator cosets were reconstructed without the scalar-orbit shortcut:192 fail the continuous coefficient baseline already, and the integral coset transfer used5534 states and27670 transitions. Both computations give `[1,0,0]`. The original least-diagonal basis word attains3.

For the degree16 child,18 factor tests acquired `1-zeta+zeta^6`; the resulting basis is integral. The complete original coefficient shells contain512 nonzero test words through energy2, none in the acquired ideal. This continuation uses no numerical quotient index and no unary optimizer.

The local-obstruction controls validate a separate arithmetic certificate. They are not claimed to beat all previous bounds: for example, the degree8 control also has a determinant bound above2. Gaussian3I2 is deliberately retained as a spectral-recognition decline although its minimum is elementary. The backend is a fixed partial recognizer, not an all-purpose solver.

The four saved input children have inherited complete source-case process costs0.233626,0.242368,0.488660 and1.762359 seconds, totaling2.727012 seconds. These are conservative acquisition envelopes, recorded separately from new work; they include earlier hypotheses and unsuccessful search. The new fixture/hash phase took0.013410 seconds and is included in the1.948142 aggregate. Worker, internal algorithm and checker intervals overlap these aggregates and must not be added again. [POST_RUN_REVIEW.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/sparse-factor-unary-theta/POST_RUN_REVIEW.json) binds exact timings, counts, bit heights and artifact digests.

Source review and [protocol](PROTOCOL.md) preceded the run. The independent checker exhausts full signed shells to validate the phase-normalized factor search, verifies original-coordinate witnesses, and rejects altered factors, embeddings, prefixes, zero witnesses and an invalid action. Frozen sources and earlier experiments were not modified or rerun.

The [mathematical scope](../SPARSE_SPECTRAL_UNARY_RECOGNITION.md) remains explicit: sparse recognition costs `n^{O(K)}` and can fail on canonical metrics; the rational unitary transfer is polynomial in the numerical index, not its bit length. These successful new certificates repair specific unary calls. They do not establish unrestricted quasipolynomial exact SVP.
