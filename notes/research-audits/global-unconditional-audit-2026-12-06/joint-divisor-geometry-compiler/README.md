# Acquired sparse divisors improve a geometric certificate

The single frozen run passed in **1.154209167 seconds** including producer,
independent checker and orchestration. It certified two original marked
inputs and retained two `UNKNOWN` outcomes. This is an end-to-end arithmetic
normalization, geometric bound and line-readout control for a recognized
family; it is not a new hard SVP family or a global QP algorithm.

The compiler received only each original integer `G,J` and ID from
[panel.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/joint-divisor-geometry-compiler/panel.json). It recovered the family parameter, generated the
existing six-factor dictionary, tested every three-factor subset, acquired
two complementary value divisions, transported their tensor scale into an
exact compact kernel, and resolved the resulting six original-coordinate
lines. It received no relation space, divisor, partition, line or minimum.

## Fixed outcomes

Here `m=[E:Q(i)]`, the ring degree is `2m`, the real lattice dimension is
`4m`, and `M=2^64`. The candidate cap is the input-basis incumbent `2M`.

| Input | Dimension | Raw score | Acquired divided score | Compiler outcome | Producer case time |
|---|---:|---:|---:|---|---:|
| `sparse-triple-tensor-m2` | 8 | 16/9 | 4/9 | EXACT, minimum `2^65` | 0.006493 s |
| `sparse-triple-tensor-m4` | 16 | 256/81 | 64/81 | EXACT, minimum `2^65` | 0.014426 s |
| `sparse-triple-tensor-m8` | 32 | 65536/6561 | 16384/6561 | UNKNOWN, incumbent `2^65` | 0.045355 s |
| `valid-metric-mismatch` | 8 | — | — | UNKNOWN, incumbent `2^65+1` | 0.000556 s |

The strict acceptance rule is score `<1`. The first two raw certificates
fail, and the acquired value division makes both pass. The third input
acquires exactly the same valid division but fails the fixed geometric
test. The fourth is positive and correctly marked but outside this metric
recognizer. No alternate reference, power, retry or fallback was added.
See [producer records](../../../../code/research-audits/global-unconditional-audit-2026-12-06/joint-divisor-geometry-compiler/run/results.json) and [independent results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/joint-divisor-geometry-compiler/run/independent_results.json).

## What was acquired and checked

The six linear factors reduce to residue directions `x,y,x+y,x+y,x,y`.
All 6 singleton and 15 pair tests fail the first-layer vanishing test.
Among all 20 triples, exactly 8 vanish on all four source residue pairs;
they give four unordered complementary partitions. The compiler selects
the lexicographically first partition, without receiving one as input.
Each selected relative norm has a Gaussian value divisor `rho=1-i`.
Tensoring their divided norms gives `F/rho^2`, unit-equivalent to `F/2`,
and divides the squared norm bound by four.

The separate 16-point second-layer table confirms the product division.
The calibration `(x,y)=(1-zeta,1)` has exactly rho-valuation 1 in each chosen
triple and 2 in the whole product, rejecting division by 4. Gaussian gcd
acquisition on the binary coefficient restriction `f^m` returns a unit:
the value division is unavailable from physical coefficient content.
Only its `6m+1` coefficients are expanded, not a full physical tensor.
No maximal odd divisor is claimed.

The acquired local degree-six pairing is exactly `1/48`. Tensoring this
existing kernel and the verified original metric identity gives the raw
score `(4/3)^m`; the new arithmetic division changes it to `(4/3)^m/4`.
On a strict pass, Gaussian integrality forces the product to vanish.
All six factor kernels are constructed in original coordinates with
explicit unimodular completions, proving saturation. Their child Grams
are scalar canonical Grams. In factor order the exact minima are
`2M+1,2M,2M+1,2M+1,2M+1,2M+2`. The original word `e_0` has energy `2M`.
Thus the passing certificate finishes the minimum calculation.

Across the three recognized producer inputs, the saved work comprises
123 subset tests/492 first-layer evaluations (60 triple tests/240 triple
evaluations), 48 second-layer pairs, 18 field norm determinants with 930
elimination updates, 147 kernel entries/252 contraction terms/147 pairing
terms, 35 Gaussian gcd divisions, 87 restricted coefficients, and 12
completed child constructions. The valid unsupported input's validation
and incumbent acquisition are included in its time.

The independent checker imports no producer module. It computes field
norms by recursive quadratic elimination, rebuilds all 49 kernel entries
by diagonal-coordinate contraction, and checks every original marking,
word and child completion. Its main mathematical validation uses 306
independent field norms, including the actual six factor norms on all
16 quotient representatives for each recognized input. The complete
`{-1,0,1}^8` reference visits 6,561 words and finds 9 through the first
cap: the origin and 8 minima. Exact inverse-Gram bounds prove this box
contains the entire relevant ball. No higher-dimensional physical search
is performed.

All three corruptions are rejected: divisor 4, a kernel entry, and an
original-coordinate child basis. The two later corruption replays each
repeat 102 field norms, so **510** top-level independent norm calls are
performed in total; the 6,561-word reference runs only once. The checker
also repeats relevant prefix verification during those corruption tests.
All this work is included in the measured checker process. The listed
mathematical counters are not a complete machine-instruction count.

## Timing and preservation

| Measured scope | Seconds |
|---|---:|
| Source/input construction and hash acquisition, before seal publication | 0.002743208 |
| Producer internal work including case publication | 0.092567166 |
| Producer process, including startup | 0.201457500 |
| Independent checker internal work | 0.750786958 |
| Independent checker process, including startup | 0.871622000 |
| Panel orchestration | 1.078389250 |
| Outer wrapper, including source checks and child startup | 1.154209167 |

These nested timings must not be added together. The wrapper plus separately
measured pre-seal construction/hash time is 1.156952375 seconds; it excludes
the outer interpreter's own startup and final seal-file publication. No
old preparation, solver, checker or experiment was imported or rerun.
The fixed limits were 15 seconds for the producer, 15 for the checker and
35 overall; none was reached. All process exit codes were zero.

There are 13 frozen source/input hashes, 10 initial inventory entries
(500,892 bytes) and 16 final inventory entries (505,671 bytes). Inventories
have the explicit omissions documented in the [protocol](PROTOCOL.md).
The recorded numeric bit maximum is 66 on each recognized case and 130
on the unsupported metric's validation record. This is a serialized-record
statistic, not peak intermediate height or memory. There are no retries,
orphans, missing cases or changed frozen sources. Startup failure, timeout
and partial-publication branches were source-reviewed but not exercised.

Key SHA-256 bindings:

- [freeze.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/joint-divisor-geometry-compiler/freeze.json): `78a546ded7252727a81f8917d59cb7a4efb3e6470b3a50028658bcd495b9268a`
- [panel.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/joint-divisor-geometry-compiler/panel.json): `42695773b9c90a43c68dfbccedba3281e84f412935fd343204e1efcbd29872a5`
- [producer results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/joint-divisor-geometry-compiler/run/results.json): `c1fbc1d91a7a05c50592919484bff0f80ceafa8eab8885149b8a707e6ae462d7`
- [independent results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/joint-divisor-geometry-compiler/run/independent_results.json): `9585fffc5561e6303a8e40f38a493f69d738658ed6d2d013bb8fd401193318a1`

The separate [read-only post-review](INDEPENDENT_REVIEW.md) checked frozen
hashes, inventories, input/result bindings and saved original-word energies.
It did not rerun the compiler, checker, reference or field calculations.

## Scope and antecedents

[The six-factor family](../MIXED_SIX_FACTOR_ISOLATED_LINE_REPAIR.md) and its
SOS and same-variable power repairs already existed. Auxiliary even-energy
reasoning also solves these recognized metrics. The new implementation is
the complete small-subset acquisition of a value-only division, its exact
scale in the geometric kernel, and finished original-lattice readout.
[Two-layer norm linearization](../DYADIC_TWO_LAYER_NORM_LINEARIZATION.md)
justifies the complete finite quotient; [joint norm resaturation](../JOINT_NORM_RESATURATION_BOUNDARY.md)
and [relative norm acquisition](../RELATIVE_NORM_POLYNOMIAL_LATTICE_ACQUISITION.md)
explain the normalization/kernel context. The dictionary is family-specific;
there is no proof of capture for arbitrary metrics, charts or conductors.
The preserved `m=8` failure demonstrates that valid new arithmetic need
not make this fixed geometric reference strong enough. No quantum routine
was used, and the unrestricted global QP target remains open in this audit.
