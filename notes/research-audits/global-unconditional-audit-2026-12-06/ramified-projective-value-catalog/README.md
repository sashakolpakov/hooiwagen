# Exact weighted dyadic divisors from a small projective catalog

The single frozen run **passed in 3.130881208 seconds**, including process
startup, construction, independent verification and orchestration. All ten
inputs and all 40 written weight queries passed. The constructor acquired
62 terminal valuation vectors using 105 tree nodes and at most four root
digits, without enumerating a local residue ring. No old runner, checker
or arithmetic module was imported or rerun.

This is an exact arithmetic primitive for binary products over the dyadic
local rings of Q(zeta8) and Q(zeta16). It produces a universal valuation
catalog and compressed divisor exponents, with actual original-coordinate
calibration witnesses. It does not solve SVP or establish geometric capture.

## Fixed inputs and results

Here n=[E:Q], t is the number of forms, and depth means the longest emitted
projective prefix. The full depth-b projective covers have
t=3*2^(b-1). The 1024-bit shear parameter produces actual original coefficients
up to 1027 bits; all weights are at most 129 bits.

| Input | n | t | Catalog entries | Tree nodes | Branches | Root digits acquired | Depth | Equal-weight exponent | Core seconds |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Full cover, b=1 | 4 | 3 | 3 | 4 | 1 | 6 | 2 | 1 | 0.001738 |
| Full cover, b=2 | 4 | 6 | 6 | 10 | 4 | 18 | 3 | 3 | 0.004179 |
| Full cover, b=3 | 4 | 12 | 12 | 22 | 10 | 48 | 4 | 7 | 0.013478 |
| Full cover, b=1 | 8 | 3 | 3 | 4 | 1 | 6 | 2 | 1 | 0.006070 |
| Full cover, b=2 | 8 | 6 | 6 | 10 | 4 | 18 | 3 | 3 | 0.017480 |
| Full cover, b=3 | 8 | 12 | 12 | 22 | 10 | 48 | 4 | 7 | 0.051245 |
| Sheared full cover, b=3 | 8 | 12 | 12 | 22 | 10 | 48 | 4 | 7 | 0.291988 |
| Mixed depths and row contents | 8 | 6 | 4 | 6 | 2 | 14 | 3 | 8 | 0.020890 |
| Lifted Gaussian six factors | 8 | 6 | 3 | 4 | 1 | 12 | 2 | 2 | 0.012840 |
| Missing first residue class | 4 | 4 | 1 | 1 | 0 | 0 | 1 | 0 | 0.000342 |

Every case uses four positive weight lists: all 1; all W; W+j+1 on row j;
and weights 1 on the first two rows / W elsewhere, with W=2^128. The 40 lists
contain 24,600 weight-magnitude bits. Their exact minima are summarized
below; the field degree does not change the full-cover results, and the
sheared cover agrees with the original b=3 cover.

| Type | All 1 | All W | Increasing weights | Skew weights |
|---|---:|---:|---:|---:|
| Full cover b=1 | 1 | W | W+1 | 1 |
| Full cover b=2 | 3 | 3W | 3W+5 | W+2 |
| Full cover b=3 | 7 | 7W | 7W+23 | 4W+3 |
| Mixed depths and contents | 8 | 8W | 8W+32 | 5W+4 |
| Lifted Gaussian six | 2 | 2W | 2W+6 | W+1 |
| Missing class | 0 | 0 | 0 | 0 |

The mixed case acquires row contents (0, 1, 2, 0, 1, 2). Its first query has
content 6 plus primitive excess 2. The skew query has content 5W+1 plus
excess 3, so it exercises a deeper cluster than the equal-weight minimum.
No weighted product, weighted norm, or exponentially large power of rho
is formed. See the [complete producer records](../../../../code/research-audits/global-unconditional-audit-2026-12-06/ramified-projective-value-catalog/run/results.json).

## Acquisition and independent proof

The constructor receives only the original zeta-basis rows and weights.
It removes each individual row's dyadic content and acquires its unique
local projective root, using exact field unit inversion. Three first
residue classes are followed by binary root-digit partitions. An empty
child has no larger valuation in any coordinate than occupied continuations;
otherwise both nonempty children are visited. Every emitted leaf is an
actual finite pi-prefix, evaluated against all original rows without
valuation truncation. The retained catalog serves all positive weights.

The checker imports no producer arithmetic. It uses the pi basis and
the independent relation (1-pi)^n+1, with exact pi division. Its complete
finite projective oracle at precision t+1 visits 37,728 points. Gray-code
updates avoid repeated field multiplications while preserving every point.
For EVERY capped original valuation vector it finds a catalog vector no
larger in any coordinate, with an actual uncapped witness. This proves
the catalog's validity for all nonnegative weights, not just the 40 queries:
every genuine source dominates its capped residue vector, and every
catalog entry is actually attained.

The finite oracle performed 447,312 row-valuation evaluations,
150,912 point/query comparisons, 1,789,248 weighted terms and 242,032
catalog-vector domination attempts. The producer performed 218 root-digit
offers, 66 local unit inversions and 568 actual calibration-row evaluations.
Its 40 queries required 248 catalog comparisons and 2,272 weighted terms.
The checker reconstructs all these mathematical counts. Its main uncapped
leaf checks evaluate 568 original rows; the wrong-minimum corruption adds
nine such row evaluations. The other corruption checks fail earlier.
Other normalization/root/prefix checks are also repeated during corruptions;
their costs are included in the checker time, and no oracle is rerun.

All three corruptions were rejected: an incorrect weighted minimum,
an altered terminal source word, and a changed root partition. There were
no missing cases, timeouts, errors, retries or orphan outputs. Partial and
startup-failure paths were reviewed but not exercised. Full records and
method bindings are in [independent_results.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/ramified-projective-value-catalog/run/independent_results.json).

## Cost and immutable bindings

The producer's arithmetic instrumentation records 2,540 field
multiplications / 125,456 coefficient products, 619 exact pi divisions,
444 rational-elimination pivots and 23,940 elimination-cell updates.
These counts include algebraic verification inside the constructor and
count operations on rational/integer values, not individual bit operations.
The checker reconstructs these counts and verifies local inverses by
exact multiplication. The recorded pivot values themselves are auxiliary
producer instrumentation; they are not independently replayed as pivots.

| Measured scope | Seconds |
|---|---:|
| Fixture construction and source/input hashes, before seal publication | 0.015396166 |
| Producer internal work including case publication | 0.442957209 |
| Producer process including startup | 0.577881041 |
| Independent checker internal work | 2.354350541 |
| Independent checker process including startup | 2.433746792 |
| Panel orchestration | 3.019865583 |
| Outer wrapper, including source checks/startup | 3.130881208 |

These are nested times, not additive stages. The outer wrapper plus the
separately timed fixture/hash work is 3.146277374 seconds, excluding the
outer interpreter's own startup and final seal-file publication. Fixed
limits were 30/60/95 seconds for producer/checker/outer process. None was
reached. All three process exit codes were zero.

The 12 sealed source/input hashes are preserved. The initial inventory has
16 entries / 2,120,677 bytes; the final inventory has 22 entries / 2,142,250 bytes.
Their exclusions are explicit in the [protocol](PROTOCOL.md): the initial
inventory omits the mutable active handle, and the final inventory omits
itself and the later completion/outer-process records. This is a fresh
run with no inherited numerical results or reused optimization cost.

- [freeze.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/ramified-projective-value-catalog/freeze.json): `b2888bde3d333e9feda9a302f416f887250c8e92c2b09ea5038055e3e0c458f2`
- [panel.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/ramified-projective-value-catalog/panel.json): `c5922def1feef84d9b72ad304921519b347671a7594b6a2690fd16112205cd88`
- [producer results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/ramified-projective-value-catalog/run/results.json): `b8889947c565f2dc247f518c72d452556de9a42e46c7e04853fe438ff3fcedc6`
- [independent results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/ramified-projective-value-catalog/run/independent_results.json): `ad365899ace390922e299daf2273d7bdddcb90f30f631399a00f4426e27e6f9a`

The completed [read-only post-review](INDEPENDENT_REVIEW.md) passed all
12 frozen hashes, both inventories, every input/case/aggregate binding,
process-record duplicates and saved query dot products. It reran no field
calculation, oracle, constructor or checker.

## What this adds, and what remains

[Weighted distinct-factor normalization](../WEIGHTED_DISTINCT_FACTOR_VALUE_NORMALIZATION.md)
already supplied the bounded-depth content theorem; the earlier
[weighted integer catalog](../weighted-content-catalog/README.md) tested
integer-residue forms and large weights. This implementation adds exact
number-field projective root acquisition, content removal, local inverses,
linear-size binary-root pruning and a universal catalog on the original
rows. The 1024-bit shear and nonzero-content fixture are acquired from their
written coefficients; their roots or witnesses are not supplied.
The precise universal pruning theorem is in
[the projective-tree note](../PROJECTIVE_TRIE_PRODUCT_VALUE_DIVISORS.md).
[Global binary product normalization](../GLOBAL_BINARY_PRODUCT_VALUE_DIVISORS.md)
separately prices the additional prime/image-ideal/local-basis/CRT work;
that broader construction is not implemented by this local control.

The producer's root tree has no loop over the local quotient or numerical
weight. The exhaustive finite quotient belongs solely to the independent
small-fixture oracle. Deep congruences and huge multiplicities do not
force deeper producer precision in these inputs. This validates a useful
local arithmetic primitive; it does not acquire global geometric banks,
solve number-field SVP, normalize other primes, or print a divisor with
exponentially many output bits. The result is the exact dyadic exponent
and calibration catalog on the supplied free source O_E^2. No quantum routine
was used, and the unrestricted
global QP goal remains unresolved.
