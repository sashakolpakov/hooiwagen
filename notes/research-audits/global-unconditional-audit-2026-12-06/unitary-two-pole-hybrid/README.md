# Joint-syndrome aggregation of the degree-64 unitary examples

The frozen hybrid completed all three published nontrivial corners and matched
**every theta coefficient, integral coefficient and signed minimum count**.
It found and independently verified one minimum witness per corner, without
receiving short vectors or minima. The three-case executable took **0.956 seconds
wall time**, including process startup; its measured internal time was 0.456
seconds. Compilation took 1.653 seconds separately. The whole build, bounded
run and independent comparison took 2.613 seconds.

All original files and failed attempts remain unchanged. The isolated source
copy is [original_check.cpp](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-two-pole-hybrid/original_check.cpp), and the original output is
[original_check.out](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-two-pole-hybrid/original_check.out). The [protocol](PROTOCOL.md), modified
implementation and comparison runner were [hashed before compilation](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-two-pole-hybrid/freeze.json).
The executable had a 30-second whole-process limit. No fresh full-vector
baseline run was made.

## Exact outputs

The ideals are in R=Z[X]/(X^64+1), with p=257 and P_s=(257,X−s). The quartet
order is (9,248,200,57). UF has exponents (1,1,−1,−1), UE has
(1,−1,−1,1), and their product is (P9/P200)^2.

| Ideal | Cap | Theta coefficients from grade 0 | Integral part | Minimum | Signed minimum count | Internal seconds |
|---|---:|---|---|---:|---:|---:|
| UF | 4 | [1,0,0,2048,146304] | [1,0,0,256,4352] | 3 | 2,048 | 0.11737 |
| UE | 5 | [1,0,0,0,0,9344] | [1,0,0,0,0,4480] | 5 | 9,344 | 0.21806 |
| UF UE | 4 | [1,0,0,0,256] | [1,0,0,0,256] | 4 | 256 | 0.12020 |

The recovered witnesses are respectively

    X^31 + X^59 + X^63,
    X^9 − X^50 − X^61 + X^62 − X^63,
    X^14 + X^46 − X^57 + X^63.

The C++ implementation and separate Python comparison each verify their exact
energies and the defining valuations at every prime over 257. At all other
primes integrality follows from the written power-basis numerator and a
denominator that is a power of 257. The Python check uses integer Horner
evaluation at independently reconstructed Hensel lifts. All three witnesses
happen to be integral, but the fractional searches and counts were retained.

This output does not include the original prescribed-Hermitian-value census.
Those original profile checks remain valid in their archived replay. Its
11.94-second consolidated timing included that work and the R corner, so it
is not a matched speedup denominator for the narrower task here.

## What changed and why it is exact

Every envelope class is still acquired by the source's complete scalar-orbit
enumeration, with all cosets represented and all centered-bound failures
priced. For every nonzero class that passes, the original increasing-support
fractional DFS is retained, with the same positive marginal costs, ideal
syndromes and orbit multiplicities. The profile tests were removed from this
theta/minimum-only variant.

Only the zero class uses the new operation. Its integral ideals are P9*P248,
P9*P57, and P9^2. A coordinate-prefix DP stores energy and the **joint** full
syndrome: two residues modulo 257 for the first two ideals, and one residue
modulo 257² for the product. The last root is Hensel lifted before evaluating
the coefficient vector. There are 66,049 possible syndromes in each case.

At coordinate j, each integer u with e+u² at most the cap contributes the
previous count to energy e+u² and syndrome shifted by u times the appropriate
root powers. Equal (energy,syndrome) states have identical future transitions,
so their counts can be added. Reading syndrome zero after 64 coordinates gives
the exact integral theta coefficients. Every vector occurs exactly once as
its coordinate sequence. Coefficients ±2 suffice at caps at most 5; zero and
both signs are included.

This directly evaluates the product ideal's physical congruence. It does not
infer its minimum from separate numerical summaries of the two half-field
factors. Full syndromes also avoid assuming a splitting of Z/257² into two
independent mod-257 coordinates.

Alongside the first arrival at each state, the DP stores a packed witness.
At most five nonzero coefficients occur under these caps, and each coordinate
and coefficient fits in nine bits. The source state code is extended only
on a nonzero coordinate; decoding the first nonzero final grade supplies its
witness. Code storage, decoding and exact verification are included in the
recorded work and time. All count additions and witness-code shifts have
explicit overflow checks.

## Work accounting

The original zero-coset DFS cardinalities are computed independently by a
one-dimensional ordinary integer-ball generating function. Subtracting them
from the archived full DFS counts gives exactly the observed retained nodes.

| Ideal | Replaced zero-coset DFS nodes | Retained fractional DFS nodes | DP active source states | DP candidate transitions | DP energy rejects | DP count updates |
|---|---:|---:|---:|---:|---:|---:|
| UF | 10,507,649 | 109,310 | 3,788,234 | 18,941,170 | 13,178,810 | 5,762,360 |
| UE | 254,508,161 | 333,775 | 8,358,095 | 41,790,475 | 23,333,124 | 18,457,351 |
| UF UE | 10,507,649 | 120 | 5,173,199 | 25,865,995 | 16,440,284 | 9,425,711 |

Across the three cases the dense tables scan **67,634,176 cells**, and clear
the same number of destination count cells. They attempt **86,597,640**
transitions, including **52,952,218** energy rejects, and perform **33,645,422**
count updates. There are **17,763,055** first-state arrivals across all layers,
each with a stored witness code. The largest layer has 205,442 nonzero states.
Four dense arrays use at most 12,681,408 bytes for counts and witness codes,
excluding small orbit/task containers and runtime overhead.

The fractional searches retain **443,205** nodes and attempt **10,911,989**
children, including **10,468,944** cap rejects. Failed attempts are counted;
the node count alone understates that work. Preprocessing scans 66,049 residue
IDs and marks 66,049 orbit labels for each ideal, builds 517 representatives,
and evaluates 33,088 centered coordinates per ideal. The centered-bound pass
counts remain exactly 513, 18,945 and 1,025, including orbit multiplicities.
The JSON records additional syndrome, allocation and witness counters.

| Ideal | Preprocessing seconds | Integral DP seconds | Fractional DFS seconds | Exact witness verification seconds |
|---|---:|---:|---:|---:|
| UF | 0.003495 | 0.110551 | 0.003161 | 0.000160 |
| UE | 0.004391 | 0.199112 | 0.014390 | 0.000158 |
| UF UE | 0.002207 | 0.117808 | 0.000009 | 0.000173 |

The external subprocess wall time exceeds internal phase time because it
includes startup and process teardown. Timings are from one preregistered run,
depend on the machine, and are not repeated benchmark averages.

## Scope and reproduction

This is a practical improvement in aggregating physical choices for the given
joint ideal constraints. The integral DP has O(n(B+1)N sqrt(B)) arithmetic cost
and O((B+1)N) count storage, where N is the **numerical** integral quotient
index. Here N=257². Bit costs for counts must also be included in general.
The fixed-cap packed witness implementation is specific to B at most 5.
The retained fractional DFS still has no uniform quasipolynomial work bound,
and the envelope acquisition still depends on numerical index. This does not
resolve the large-prime coefficient-extraction gap or unrestricted SVP.

Run `python3 run.py` from this directory to check hashes, compile, execute
under the cap, and compare against the archived output. That command writes
new run records at the same names; copy the directory first if preserving this
particular timing sample is required. The frozen first-run records are
[results.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-two-pole-hybrid/results.json), [comparison.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-two-pole-hybrid/comparison.json),
[process.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-two-pole-hybrid/process.json), and [build.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-two-pole-hybrid/build.json).
