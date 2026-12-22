# Working theory: what Hooiwagen actually does on challenge lattices

**Alexander Kolpakov — 21 December 2026**

This note records the method that produced the accepted Ideal Lattice Challenge entries. It separates what is proved in the manuscripts, what is verified by the code, and what is only observed.

## The object

A challenge instance is a prime ideal Λ = (q, ζ_m - r) ⊂ R = Z[ζ_m], given by an HNF

    row 0: [q, 0, ..., 0]
    row i: [q_i, e_i],  q_i ≡ -r^i (mod q),  Φ_m(r) ≡ 0 (mod q).

The squared Euclidean length in coefficient coordinates is q(x) = Σ x_j^2. The ideal is closed under multiplication by ζ_m (a signed rotation), which is an isometry of q.

## What the manuscripts provide

- **Exact decoding for dyadic cyclotomic ideals with small cut width** (`notes/manuscript/src/dyadic-decoding/`). The block-profile theorem gives a deterministic decoder whose cost is 2^O(d) W_d^3 poly(β), where W_d is the cut width at block degree d. This applies when the ideal has a product structure over subfield primes that makes W_d small.
- **Limits.** For a single prime ideal of norm q, the cut width is q at every interior cut (`notes/LISTED_LATTICE_CUT_WIDTH.md`). So the cut-width decoder is infeasible on challenge lattices. The manuscript states the same regime boundary: "Even on a single completely split prime of size 2^Θ(n), the algorithm below gives only an exponential worst-case bound."
- **Rotation/phase structure.** Multiplication by ζ_m preserves q. For prime or twice-prime conductors the centered metric is an isometry of the physical metric and the orbit has a clean algebraic description (used by `live_phase_layout` and `read_phases` in `benchmark.py`).

## What the code does (the working pipeline)

The pipeline that produced the 121 accepted entries is `benchmark.py` + the C++ workers in `benchmark-runs/2026-12-17/stock-free-hall/`:

1. **Integral HNF addresses.** The lattice is kept as integer rows over the HNF. No floating-point coordinates enter the lattice membership test. `verify()` checks membership exactly against the original HNF.
2. **Staged modulus revelation (`prepare`).** The modulus q is revealed in increasing bit precision. At each stage the worker reduces the basis (Gram/LLL-style row operations) on the revealed prefix, then the result is lifted to the next precision. This keeps coefficients small while preserving the lattice exactly. The GMP worker (`gram_gmp_rows.cpp`) handles wide integers.
3. **Projected tour search (`search`).** The observer projects to a random/cyclic subspace, enumerates short candidates, and lifts them back. Candidates are verified exactly against the original HNF before being recorded.
4. **Exact phase grading (`read_phases`).** Every observed word is rotated through the cyclotomic orbit and the minimum-norm rotation is kept. For prime and twice-prime conductors this is an exact algebraic walk, not a heuristic.
5. **Centered metric.** On prime/twice-prime conductors (`--metric centered`) the search uses the centered embedding, which is isometric to the physical metric and exposes the orbit structure.

## Why it works on challenge lattices

The challenge lattice has one hard constraint (the prime congruence) and one large symmetry (the ζ_m-action). The cut-width decoder cannot exploit the congruence because q is huge. The working pipeline instead exploits the symmetry exactly and uses reduction/search to find short representatives. The rotation grading is the step that turns a merely short vector into a Hall-qualifying one: it prices the whole orbit for the cost of one vector.

## What is verified

- Every submitted vector passes `Basis.verify` against the original HNF (exact membership and exact squared norm).
- The 121 accepted submissions are recorded in `submission-events.jsonl` with organizer receipts.
- 419 minima are certified in `certified-minima/` with proof archives.
- The cut-width measurement (rank 256/512/1024, widths = q0) is reproduced by `block_profile.py` and matches the manuscript regression.

## What is not proved

- No theorem guarantees the projected-tour search finds the global minimum.
- No theorem gives a polynomial bound for this search on single-prime-ideal challenge lattices.
- The BKZ preprocessing (fplll) helps as a starting basis but did not beat the leader on rank 52 seed 246 in the tests run so far.

## The benchmark → theory → advantage cycle

1. **Benchmark:** run the pipeline, record exact vectors and timings.
2. **Theory:** explain why a vector is short (orbit structure, centered metric, phase grading) and what blocks progress (cut width = index for these lattices).
3. **Retained advantage:** keep the exact symmetry exploitation (rotation/phase/centered) and drop the dead end (cut-width decoding). Use BKZ/enumeration as preprocessing where it helps, but verify every result against the original HNF.

The cycle is honest only when step 2 can also say "this route is closed", as `LISTED_LATTICE_CUT_WIDTH.md` does.
