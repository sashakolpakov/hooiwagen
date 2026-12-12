# The degree-64 raw targets reach no shortest-vector class

Alexander Kolpakov

**All 256 shortest vectors lie outside all 32,768 selected affine cosets, counting the cosets with their original proposal multiplicities.** Thus even exact CVP in every coset could not recover a shortest vector from this menu. The public Gram-LLL minimum was 47, the best of 4,032 signed pairs was 72, and the best of 32,768 nearest-plane residuals was 47. The independent complete shell has squared energy four. This is an exact failure of the prescribed eight anchors and 4,096 raw targets on one fixed presentation. The class of the ideal cannot descend from a proper subfield, although the ideal factors into two lower-field ideals. [Blind selector result](../../affine-orbit-degree64/RESULTS.md) · [Public Gram and marking](../../../../../code/research-audits/dyadic-single-row/no-descent-64/input.json) · [Minimum and class ancestry](../../HIGH_MINIMUM_BENCHMARK_INVENTORY.md)

| Anchor column | Anchor energy | Distinct classes among 4,096 raw targets | Distinct classes among 256 minima | Classes in common |
|---:|---:|---:|---:|---:|
| 60 | 47 | 3,974 | 256 | 0 |
| 58 | 67 | 3,976 | 256 | 0 |
| 42 | 79 | 3,992 | 256 | 0 |
| 43 | 84 | 3,991 | 256 | 0 |
| 27 | 85 | 4,007 | 256 | 0 |
| 22 | 88 | 4,012 | 256 | 0 |
| 29 | 89 | 4,005 | 256 | 0 |
| 26 | 89 | 4,008 | 256 | 0 |

At each anchor the zero class contained exactly one raw target and no shortest word. All orbit determinants, the original raw energy per target, all 32,768 archived corrected energy entries against their summaries, and the eight saved per-anchor witness prices checked. Every reference vector is integral in the supplied coordinates, has squared energy four, and belongs to the verified rotation-closed reference set. Shell completeness comes from the archived exact coefficient enumeration. The lookup compared 32,768 anchor–target classes against 2,048 anchor–minimum classes, accounting for all 8,388,608 target–minimum pairs. The diagnostic repeated one ambient Gram-LLL, with 7.770 seconds spent on public checks before opening the reference coordinates, and 10.307 seconds total. No Babai or SVP computation was repeated. [Protocol](PROTOCOL.md) · [Frozen inputs, sources and versions](../../../../../code/research-audits/dyadic-single-row/affine-orbit-diagnostic/degree64/freeze.json) · [Per-anchor determinants, zero counts and timings](../../../../../code/research-audits/dyadic-single-row/affine-orbit-diagnostic/degree64/results.json)

The diagnostic manifest SHA-256 is `ca62cfaf38e504d684d5b7704af8907bcc34cc25ac0da175aa444ae061def7cb`. The result SHA-256 is `9812e27928ca83c74f8fea170376257d2385b0b533f1a71d2f3c6ff3bc6705c6`.
