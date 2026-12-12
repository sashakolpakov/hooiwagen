# Reduced-basis proposals at the width-one spectral boundary

Twelve of the 16 frozen inputs finished within 15 seconds. Two runs produced a word strictly shorter than every signed interval, both at $B=2^n$. These reproduce the known degree-32 and degree-64 controls. The other ten completed runs reached the interval incumbent. All four degree-256 runs expired before reporting a verified column. Of 896 checked columns, 33 beat the comparator, 24 tied it, and 839 cost more. The timeouts left 1,024 columns unchecked.

At degree 64, **only column 58** improved on the interval. Its energy was 30,780,441,186,918,806,560 against the interval's 34,093,779,347,715,371,267. At degree 128 and $B=2^{128}$, a column reached coefficient magnitude 301,402,401,624,470,424, but the least price still equaled the interval. Large digits alone did not identify a better vector.

## Complete panel

The ratio is least tested price divided by least signed-interval price. Peaks are maximum absolute coefficients. Times are local wall seconds with up to two concurrent cases. Exact energies, all column peaks and hashes, and the first best vector for each completed run are recorded. [Frozen inputs](../../../../../code/research-audits/original-target-2026-12-05/continuation/critical-band-frozen-proposals/cases.json) · [Complete ledger](../../../../../code/research-audits/original-target-2026-12-05/continuation/critical-band-frozen-proposals/results.json)

| Degree | α | log₂ B | Checked | Better | Ratio | First best column | Best word peak | Basis peak | Seconds |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 1/5 | 6 | 32 | 0 | 1.000000 | 1 | 1 | 1 | 0.122 |
| 32 | 1/4 | 8 | 32 | 0 | 1.000000 | 1 | 1 | 1 | 0.131 |
| 32 | 1/2 | 16 | 32 | 0 | 1.000000 | 4 | 1 | 13 | 0.114 |
| 32 | 1 | 32 | 32 | 32 | 0.478015 | 1 | 736 | 7,509 | 0.115 |
| 64 | 1/5 | 12 | 64 | 0 | 1.000000 | 1 | 1 | 1 | 0.122 |
| 64 | 1/4 | 16 | 64 | 0 | 1.000000 | 1 | 1 | 23 | 0.118 |
| 64 | 1/2 | 32 | 64 | 0 | 1.000000 | 1 | 1 | 4,365 | 0.127 |
| 64 | 1 | 64 | 64 | 1 | 0.902817 | 58 | 46,035,693 | 197,847,406 | 0.243 |
| 128 | 1/5 | 25 | 128 | 0 | 1.000000 | 1 | 1 | 47 | 0.158 |
| 128 | 1/4 | 32 | 128 | 0 | 1.000000 | 1 | 1 | 1,767 | 0.178 |
| 128 | 1/2 | 64 | 128 | 0 | 1.000000 | 1 | 1 | 88,611,089 | 1.647 |
| 128 | 1 | 128 | 128 | 0 | 1.000000 | 1 | 1 | 301,402,401,624,470,424 | 2.022 |
| 256 | 1/5 | 51 | 0 | — | — | — | — | — | 15.006 (timeout) |
| 256 | 1/4 | 64 | 0 | — | — | — | — | — | 15.007 (timeout) |
| 256 | 1/2 | 128 | 0 | — | — | — | — | — | 15.004 (timeout) |
| 256 | 1 | 256 | 0 | — | — | — | — | — | 15.007 (timeout) |

## Interpretation

For $G=AI-B(J+J^T)$, a signed rotation of an interval of length $1≤k<n$ costs $Ak-2B(k-1)$. At length $n$ the signed closing edge gives $An-2B(n-2)$. The least interval price is $A$ for $A≥2B$ and the length-$(n-1)$ price otherwise. The exact radical enclosure fixed the smallest odd $A≥1+2B\cos(π/n)$ before reduction.

The quantum bound uses $K=B/(A-2B\cos(π/n))$ and fixed exponents below 0.22420665. The denominator is at least one, so the α=1/5 family satisfies the exponential bound. At degree 32 that input has $A>2B$ and the elementary axis minimum. At degrees 64 and 128 LLL reached the interval price. Degree 256 timed out. Equality with the best interval gives no independent lower bound. The prior exhaustive degree-32, α=1 control independently certifies squared minimum 3,493,181,114 and 64 shortest words. The degree-64, α=1 result remains an upper bound. All runs used a supplied chart and a classical process. [Quantum range and classical exact bound](../CRITICAL_BAND_QUANTUM_RANGE.md) · [Previous exhaustive controls](../../../../ACOUSTIC_FIRST_SHELL.md)

## Reproduction

The source, rail routine, GP binary, case coefficients and protocol were hashed before evaluation. The manifest SHA-256 is `ab1c067a7cb5ce01f15942b9c8f1eeed4feabf2ca8e7cb35179c67c8664d9fdf`. PARI/GP 2.17.4 ran `qflllgram(G,0)`. Each reported column was checked for primitivity and priced separately by exact Gram and signed-adjacency calculations. The hard 15-second budget included startup, reduction, pricing and output. The four timeouts consumed their budgets and emitted no readiness marker. Summed wall time across all cases was 65.12 seconds, counting overlap.

To replay on the recorded installation, copy the directory and the hashed rail routine at its relative path, omit `results.json` in the copy, then run `python3 run.py --run` there. The driver verifies the frozen hashes and refuses to overwrite an existing ledger. [Source](../../../../../code/research-audits/original-target-2026-12-05/continuation/critical-band-frozen-proposals/run.py) · [Protocol](../../../../../code/research-audits/original-target-2026-12-05/continuation/critical-band-frozen-proposals/protocol.json) · [Manifest](../../../../../code/research-audits/original-target-2026-12-05/continuation/critical-band-frozen-proposals/manifest.json)
