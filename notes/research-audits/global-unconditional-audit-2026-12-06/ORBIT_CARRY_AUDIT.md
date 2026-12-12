# Exact carry-orbit traversal: a measured implementation improvement

The new [audit-only implementation](../../../code/research-audits/global-unconditional-audit-2026-12-06/orbit_carry_check.py) avoids pricing scalar-rotation copies of the same carry. It returns the entire signed shortest shell, including all zero-carry winners and all ties. It does not change the original implementation or its parameter range. This is an unconditional computational improvement inside the existing half-prefix method, not an unrestricted quasipolynomial SVP theorem.

## Why one call per carry orbit is sufficient

For the scalar graph `y=(1+S K)x mod SM`, its carry is `z=(y-x)/S`. Multiplication of every polynomial by the same signed negacyclic shift preserves this relation and the coefficient norm. Hence the complete affordable fiber at a rotated carry is precisely the rotated fiber at the original carry. The best physical cost is constant on a carry orbit.

Every nonzero carry has exactly `2n` distinct signed shifts. Indeed `R` embeds into the field defined by the irreducible polynomial `X^n+1`; equality `X^j z=z` for nonzero `z` would force the primitive `2n`-th root to have order dividing `j`. Thus only `j=0 mod 2n` stabilizes a nonzero carry. The zero carry is treated separately.

A carry of support size `s` has exactly `s` signed shifts whose coefficient at zero is positive and nonzero. Enumerate these anchored candidates directly: put one positive coefficient at zero, choose the other support positions, positive magnitudes with total square within the bound, and their signs. Retain a candidate exactly when it is lexicographically smallest among its `s` anchored shifts. No nonzero orbit is omitted, and no orbit is retained twice. Canonical comparisons use sparse supports; only retained representatives become dense vectors for the existing exact fiber routine.

The existing routine then prices every representative and every lift tie. Expanding the winning fibers by all `2n` shifts recovers the complete physical shell. Zero-carry fibers are still exhaustively priced. The implementation deliberately reuses the already independently tested pricing logic by replacing only its integer-ball iterator within a separate loaded module; it restores that iterator afterward.

## Cost accounting

At any fixed radius, the number of nonzero dense carry inputs to the pricing routine falls by exactly `2n`. A support-`s` orbit generates `s` anchored candidates. Comparing all anchored shifts takes at most `O(s^2 log s)` sparse work per candidate, and constructing one retained dense vector costs `O(n)`. Consequently the generator itself is priced; this is not a claim that canonicalization is free. At fixed squared radius four, generation uses `O(n^3)` bounded-support candidates instead of enumerating `Theta(n^4)` full carries. Dense conversion, fiber work, and explicit output expansion remain charged. The implementation uses explicit full vectors for returned witnesses; it does not claim sublinear cost in output size.

Changing the traversal order changes incumbent-dependent pruning. Therefore measured speed ratios need not equal the orbit size. For large carry radius the number of orbits remains large; the unrestricted optimizer is still missing.

## Validation and timings

The [small-panel record](../../../code/research-audits/global-unconditional-audit-2026-12-06/orbit_panel.json) compares all 90 inherited graphs against both the original traversal and independent complete original-residue enumeration. Every entire signed shell agrees. The independent orbit-partition checks expand representatives and compare full integer balls for degrees 2, 4 and 8 at each squared radius from 1 through 6: all 18 pass, including non-unit coefficient magnitudes. The panel reduces initial dense carry visits from 8,234 to 1,613 and solvable carry pricing calls from 1,721 to 255. It generates 3,385 anchored candidates and rejects 1,862 canonically.

The larger fixtures were specified in the [protocol](ORBIT_PROTOCOL.md) before observing their results. Each implementation ran in a separate process with a 45-second cap, on `K=1+X+X^3, S=M=4`.

| Degree | Original | Orbit traversal | Result |
|---:|---:|---:|---|
| 16 | 4.200 seconds; 34,145 carry calls | 0.137 seconds; 1,068 carry calls | Identical complete 32-vector shell, squared minimum 32 |
| 32 | Timed out at 45 seconds | 4.913 seconds; 9,644 carry calls | 64-vector shell, squared minimum 32 |

The degree-32 variant generated 37,884 anchored candidates and rejected 28,241 canonically. Its baseline timed out, so that row is not an independent completed comparison. Its completeness follows from the orbit argument and exhaustive representative/fiber traversal, supported by the separate small-case checks. The [full timing record](../../../code/research-audits/global-unconditional-audit-2026-12-06/orbit_benchmark.json) includes shell hashes and source hashes. Process startup time is recorded separately. These are single classical timings, not a statistical performance study or a quantum benchmark.

This improvement addresses repeated work in an existing exact routine. It neither removes the half-prefix condition nor establishes the user's full global target. No conditional result is being substituted for that target.
