# Input-only arithmetic-rounded product processor

The one frozen run passed independent verification. It certified three
minima and returned five UNKNOWN outcomes. This implements general marked
rank-two input handling, exact fractional image-ideal normalization, arithmetic
rounding and complete child readout under budgets. It does **not** establish
unrestricted quasipolynomial SVP or uniform success of the fixed dictionary.

The processor receives only G,J,n. No archived chart, relation, minimum or
short vector enters its input. See [protocol](PROTOCOL.md),
[source/input seal](../../../../code/research-audits/global-unconditional-audit-2026-12-06/arithmetic-rounded-products/freeze.json), [all results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/arithmetic-rounded-products/run/results.json),
[independent checks](../../../../code/research-audits/global-unconditional-audit-2026-12-06/arithmetic-rounded-products/run/independent_results.json) and
[read-only postreview](INDEPENDENT_REVIEW.md). Earlier frozen panels were
neither rerun nor edited.

## All eight outcomes

Cap means the strict improvement cap after the input energy-content rule.
For UNKNOWN, the displayed energy is attained but is not certified minimal.
Seconds are worker-internal elapsed time; process startup is accounted below.

| Input | n | Cap | Outcome | Energy | Seconds | Reason |
|---|---:|---:|---|---:|---:|---|
| Repaired graph regression | 4 | 4 | UNKNOWN | 6 | 0.205 | Fixed dictionary exhausted |
| Coupled free metric | 8 | 1 | EXACT | 2 | 0.074 | Single-ray cover; child determinant bound excludes cap |
| Fresh dense graph Q4 | 8 | 5 | UNKNOWN | 6 | 0.828 | Fixed dictionary exhausted |
| Fresh coupled dense graph Q8 | 16 | 47 | UNKNOWN | 48 | 3.289 | Fixed dictionary exhausted |
| P17 direct sum R, coupled metric | 8 | 1 | EXACT | 2 | 0.069 | Single-ray cover; child determinant bound excludes cap |
| P97 direct sum R, weights1,4 | 16 | 2 | EXACT | 3 | 0.323 | Single-ray cover; unary optimum verified in177 nodes |
| U193 direct sum R, weights1,8 | 32 | 2 | UNKNOWN | 3 | 1.555 | Valid single-ray cover; unary node limit |
| U193 direct sum U193 | 32 | 2 | UNKNOWN | 3 | 10.724 | Fixed dictionary exhausted; best pair score exactly1 |

The last two inputs use the exact archived fractional unitary ideal
U193=P193/bar(P193). Construction and checker both recomputed its integral
Gram determinant1. Its ordinary class has order17, so the two modules have
nontrivial Steinitz classes [U193] and [U193]^2; see the
[class and metric provenance](../EXPLICIT_DEGREE32_DESCENT_OBSTRUCTION.md).
The other congruence ideals are described as finite-index inputs without
inferring nonfreeness from their displayed index.

## What the run establishes—and what it misses

All eight rational orbit charts were acquired from the fresh metric basis.
The run checked44 image ideals, including31 with fractional coefficient
denominators, using Gaussian Euclidean column certificates and independently
verified real-lattice Smith indices. This exercised the all-degree
normalization on actual nonfree modules without a principal-ideal oracle.

There were78 hypotheses:38 single rays and40 pairs. Four single rays passed;
74 hypotheses failed. All four corresponding original-lattice children were
saturated and independently checked. Two were excluded by determinant/grid
bounds. Two invoked exact unary search:177 nodes gave the degree16 minimum3;
the nonfree child stopped at25,001 attempted entries, at most25,000 processed
nodes. Its attaining energy3 is retained, but neither the prior known unary
minimum nor an archived witness was used to turn this outcome into EXACT.

No tested pair passed. Eleven orthogonal pairs, including orthogonal sampled
pairs, supplied33 Fock diagnostics at powers1,2,4; none passed. These are
actual outcomes, not a refutation of tensor amplification for other banks.

The regression is an important miss. Its energy content2 correctly rounds
cap5 to4, but fresh GP reduction selects a different chart from the earlier
[successful repair](../ENERGY_ROUNDED_MIXED_PAIR_GRAPH_REPAIR.md). Both new
orthogonal flags have sharp score49/16 and Fock scores49/4,2401/36,
117649/100. The archived repaired flag has sharp score1/2 and Fock scores
2,16/9,1024/1225. No archived chart was supplied and no new chart was tuned.
Thus ordinary reduction plus this small dictionary does not reproduce even
every already-known certificate. The missing capability is useful bank
selection, in addition to the unresolved unary child optimization.

All GP preparation processes completed and emitted valid unimodular bases;
none timed out. Four emitted bases passed the explicitly checked size1/2,
delta3/4 LLL conditions and four did not. The latter are labeled
`lll_complete=false`, retained only as verified unimodular charts. No claim
of exact LLL conditions is made for them. The timeout fallback is implemented
as identity or a fully emitted verified basis; it exposes no intermediate GP
reduction state and was not exercised here.

## Cost and verification

The [wrapper record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/arithmetic-rounded-products/run/process.json) reports33.221542 seconds, including
the independent checker process. Main worker process time totals18.914416
seconds, including their imports and serialization; their internal times
sum to17.067693 seconds. Controls took0.133238 seconds and the checker process
12.518033 seconds (12.400355 internal). Remaining elapsed time includes
report construction and process management. Fixture construction and sealing
took0.292569 seconds, giving33.514110 seconds for those recorded intervals.
The two top-level interpreter startups are not independently timed. Child
startup is included, and no failed work is omitted.

Instrumented main-case arithmetic totals149,853 charged operations:
16,169 Gaussian Euclidean divisions,8,135 Gaussian column combinations,
194 relative field norms,156 local product bounds and two unary calls.
The largest observed rational numerator/denominator height was858 bits.
These counters do not count every native FLINT or GP operation; their elapsed
time is included. All cases stayed below the declared process/work caps.
The sole search stop was the nonfree child's node cap.

The independent checker imports no producer or optimizer. It verifies all
eight public input constructions, original energies/actions, chart and
Hermitian transports, exact image lattices/divisors, local bounds/Fock
ratios, primitive child columns, and both unary search trees including the
stopped tree. It rejected all three corruptions: image divisor, hypothesis
score and child witness. Zero search budget retained a valid witness;
invalid action was rejected. All18 sealed hashes were unchanged.

Rational-metric scaling and timeout recovery have reviewed implementations,
but this panel's metrics are integral and its processes did not time out.
Success here supplies neither a numerical-index-free generic unary solver
nor a probability bound for finding a useful product on arbitrary inputs.

Bindings:

- Freeze SHA256: `6c8ff7e0c56b2175a5f0798e011c0044c759db34640ea70830e6dc8aa6f83716`
- Panel SHA256: `116872eefb17b8cffb068965c6a1ec7ce9145384647634c6c44a4f34817e8888`
- Results SHA256: `aab0f01a738c9ebf7cf2cbc7be13f13118063689dfa5d5ddbef2ff3fdf02e0d3`
- Independent SHA256: `372a985b0862dd388b5ba04809804c632ad9efdb06cc190b278567d03baf49bb`
