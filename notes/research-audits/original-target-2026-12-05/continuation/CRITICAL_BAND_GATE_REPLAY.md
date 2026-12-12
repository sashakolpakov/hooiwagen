# Exact finite-gate verification

The [16-case panel](../../../../code/research-audits/original-target-2026-12-05/continuation/critical_band_exact_gate_results.json) was fixed before execution, with the [source hashes](../../../../code/research-audits/original-target-2026-12-05/continuation/critical_band_exact_gate_manifest.json) recorded. The linear recurrence `C_j=A C_(j−1)−B²C_(j−2)` independently computes `B^(n/2) Ψ_n(A/B)`; the peer's determinant checker instead uses doubled-angle recursion. All comparisons below are integer comparisons. The panel took 1.16 local seconds and encountered no failure or timeout.

| Degree | Exponents `b` in `B=2^b` passing the interval gate | Passing the four-block trace gate at `17/10` | Tested values passing neither |
|---:|---|---|---|
| 512 | 76, 77, 78, 79 | 76, 77, 78, 79, 80, 102, 128 | 512 |
| 1024 | 142, 143, 144 | 142, 143, 144, 145, 146, 204 | 256, 1024 |

The coefficients `A` are the least odd integers at least `2Bcos(π/n)+1`, certified by the existing rational radical routine. Seven cases pass the interval gate; thirteen pass the trace gate. The `b=n/4` case passing at degree 512 and failing at degree 1024 is consistent with the strict *asymptotic* exponent bound; finite polynomial factors affect the exact test.

Both `b=n` cases also satisfy `g_H<1/2`. The [norm-transitivity obstruction](CRITICAL_BAND_EXACT_FOLD_AUDIT.md#iterating-relative-norms-does-not-enlarge-the-trace-range) then certifies that every total dyadic folding index fails the existing determinant test. This is not failure of every solver. The deterministic subexponential algorithm still applies.

These computations certify sufficient inequalities and, when the interval test passes, invoke the proved formula. They do not enumerate the parent balls and do not execute a quantum algorithm. A declined sufficient test makes no claim about the actual minimum. The subsequent [all-degree interval proof](CRITICAL_BAND_FINITE_INTERVAL.md) strengthens the theorem's dimension range without changing this frozen panel or its results.

The original [replay source](../../../../code/research-audits/original-target-2026-12-05/continuation/critical_band_exact_gate.py) refuses to overwrite a result ledger. To rerun, pass a fresh output path. The frozen degree-512-and-1024 proof version is also retained by its hash in the manifest; the all-degree proof is a separate addendum.
