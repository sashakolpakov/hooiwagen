# Stable certificate and stage schema

All rational values are exact strings. Each worker publication has
`panel_sha256`, `source_sha256`, `phase`, `inputs` (run-relative filenames
to hashes), `max_recorded_numeric_bits` of the payload, and `result`.
Final stage records additionally have
`status=completed|failed`, `checkpoint_count`, `internal_seconds`, and
an error on failure. All publications are exclusive and atomic.

Stages are `prepare.json`, `native.json`, `gates.json`, `readout.json`.
Their process files have script `worker.py`, one phase argument, caps
5/15/60/15, process/log bindings, startup-aware elapsed time and flags.
The native return is immediately also published as `native_return.json`.
Exact validation is separately `native_certificate.json`.

The prepared result contains original input/chart/H/kernel, the complete
value and dual bases, trace and integer Gram/scales, root isolation,
inherited incumbent/lower bound, and work. Main rows are `row_000.json`
through `row_031.json`; symbolic controls are `control_0.json` through
`control_3.json`. `controls.json` has its summary and four file refs.
Each reference is `{path,sha256}`. The completed gates result lists all
32 refs and passing indices, native-certificate/control refs and work.

`polynomials.py` defines the signed-chain schema. A nonzero certificate
records the reduced rational query, positive denominator, integer query,
initial quotient and positive scale, complete chain, and steps. For each
nonterminal step, `previous=quotient*current-next/positive_scale`.
The terminal step has `next=[]` and `positive_scale=null`. The initial
identity is `p' * integer_query=initial_quotient*p+chain[1]/initial_scale`.
Zero queries have kind zero and empty query/chain. Decisions contain
endpoint sign lists/variations and the resulting exact sign. Isolation
contains one Sturm certificate, bisection events and 16 decreasing
intervals. The first eight are the positive roots.

`gate.py` defines each row: coefficients/cap/ideal norm, beta/u/tau_u,
kappa/delta, one shared branch query, eight selected factors, product,
normalized score, final query/sign and acceptance. Main rows add index,
full value-ideal image and cumulative explicit-call instrumentation.
Control rows add id/index/ideal/generator and the fourth symbolic norm.

After every main row there is an immutable
`checkpoint_gates_NNNN.json` containing all completed row refs and
remaining indices. Controls/native records survive an earlier timeout.
`readout_authorization.json` is created only after all 32 completed rows
and four passing controls, and binds all prerequisite files. Readout
uses the original quadratics and saves root certificates, fresh original
child intersections, bounds, witnesses and J-pair map. Readout
checkpoints preserve partial original-coordinate information.

`results.json` binds all attempted stages and last checkpoints, skipped
stages, inherited costs and the latest readout if available. A resource
stop is PARTIAL and cannot create a row refusal. Successful execution
of the fixed schedule is PASS even if mathematical readout is UNKNOWN.
The independent checker runs once under its separate 90-second cap.
Initial inventory excludes mutable active metadata and open outer logs;
final inventory includes now-stable active metadata and all stage,
checker, result and initial-inventory files. It excludes itself and the
not-yet-final outer record/completion/logs, which the outer wrapper binds.

Instrumentation counts explicit calls in the written producer code;
native LLL/HNF internals and Fraction internals are not counted.
Recorded numeric bit lengths are output sizes. Polynomial observed
operand/result bit maxima cover that instrumented subsystem only.
