# Exact catalogs independent of multiplicity

The single preregistered run passed in **0.1290 seconds**, including process
startup, construction and independent verification. The constructor took
0.00119 seconds and the independent checker 0.02835 seconds. All five frozen
source hashes were unchanged. No old optimizer or checker was rerun.

| Fixed input | Catalog vectors | Recursive nodes | Maximum depth | Literal residues | Weight queries |
|---|---:|---:|---:|---:|---:|
| p=2: x,y,x+y | 3 | 10 | 2 | 64 | 32 |
| p=2: x,y,x+y,x-y | 4 | 20 | 3 | 256 | 87 |
| p=2: x,y,x+y,x+(1+2^1000)y | 3 | 10 | 2 | 256 | 87 |
| p=2: x,x+1 | 2 | 5 | 2 | 4 | 13 |
| p=3: x,y,x+y,x-y | 4 | 57 | 2 | 6,561 | 87 |

All **306** weight queries agreed with the independent exhaustive residue
oracle, and each minimum had an actual nonsaturated witness. Every query is
positive; the additional large weights have 201 bits. The nearly coincident
forms have 1001-bit coefficients but still require only two residue levels.
Three corruptions of a minimum, witness and input coefficient were rejected.

The recursion discards all-active residue branches and keeps a smaller catalog
than all possible valuation profiles. The independent checker enumerates every
residue modulo p^t, including those whose valuation reaches t. Its capped
minimum agrees with an uncapped catalog witness. Infinite-domain correctness
comes from the bounded-depth theorem, independently reviewed before freezing;
this finite control does not establish that theorem by experiment.

See [protocol](PROTOCOL.md), [freeze](../../../../code/research-audits/global-unconditional-audit-2026-12-06/weighted-content-catalog/freeze.json), [exact output](../../../../code/research-audits/global-unconditional-audit-2026-12-06/weighted-content-catalog/results.json),
[independent checks](../../../../code/research-audits/global-unconditional-audit-2026-12-06/weighted-content-catalog/independent_results.json) and [process record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/weighted-content-catalog/process.json).
The result hash is
`3a68cd10ebf3927b5fd803887ec50d043dfd0230cd860e2d2cb0c828eb7aa257`.

This validates compact weighted-content acquisition. It neither prints a
generator with exponentially many output bits nor proves an SVP coverage
theorem. No timing average or matched lattice speedup is claimed.
