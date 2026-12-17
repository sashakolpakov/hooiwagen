# Packing guarantees for the three conductor-512 stock heads

After the matched projected updates, each 112-row stock sieve lattice provably contains a nonzero word of squared length at most **582,769,799 / 583,431,192 / 570,265,077** at seeds 0 / 1 / 2. Each falls below 601,161,490, the published same-input comparator on seed zero and a common numerical threshold on the two held-out seeds.

| Seed | Whole-basis BKZ head ceiling | Projected-block head ceiling | Decrease in unrounded ceiling | Measured decrease in returned squared length |
|---:|---:|---:|---:|---:|
| 0 | 1,098,505,176 | 582,769,799 | ≥46.94% | 55.88% |
| 1 | 1,107,536,442 | 583,431,192 | ≥47.32% | 57.38% |
| 2 | 1,110,731,190 | 570,265,077 | ≥48.65% | 50.41% |

For the literal first 112 rows B of a saved physical basis, let D be the positive integer determinant of BBᵀ. The spherical-code bound on squared minimum is the integer part of (2(1−s)/π)·((56! A)²D)^(1/112). The existing public rational Gegenbauer checker gives A = 29,879,666,350 at s = 321,985,671/1,000,000,000. At equal dimension and angle the ratio of unrounded bounds is exactly (D_projected / D_whole)^(1/112). Integer powers certify each percentage, and rational Machin bounds certify both adjacent integer inequalities for each absolute endpoint. These are retrospective guarantees for the paid heads. They use their original rows alone. They do not predict which word a time-limited sieve will emit or rule out a shorter vector in the comparison head.

With Python 3 and python-flint, run `python3 verify.py` after placing this directory alongside `rank256-cold/` and the published `packing_bound.py`. The checker accepts `--fixtures` and `--packing` for other layouts. It reuses the six full archived bases and the existing public checker from commit 2b5e27d3ebf321dac7090329a1e250a82375568c. Their hashes are pinned in the tool. It verifies membership in each evaluation ideal, recomputes all six physical Gram determinants, and checks the endpoints in **0.54 process CPU seconds**. This cost is for verifying the packing argument. The matched cold reduction and sieve costs are reported in the companion benchmark. [Verifier](verify.py) · [Signed result and clocks](../rank256-cold/README.md) · [Packing check output](checked.json)
