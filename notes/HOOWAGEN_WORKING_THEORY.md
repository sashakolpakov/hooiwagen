# Hooiwagen working theory: from the residue constraint to accepted solves

**Alexander Kolpakov — 21 December 2026**

This note states the theory behind the Hooiwagen pipeline as it actually worked on the Ideal Lattice Challenge: 121 accepted submissions, 419 certified minima. It is grounded in the manuscript sources in `notes/manuscript/src/` and in the implementation in `code/experiments/coefficient-prime-panels/darmstadt/submissions/`. Claims are labelled as proved, verified, or observed.

## 1. The object: one residue constraint (the primer lens)

The residue primer (`manuscripts/tensors-and-torsors/main.tex`, "What does a residue remember?") gives the right picture. A cyclotomic word is an integer polynomial expression in `ζ_m`; evaluation at a chosen root `r mod q` is a ring map into a residue field. The fiber over a residue value is a coset of the kernel ideal, and the allowed moves inside that fiber are exactly additions of ideal elements (a torsor). Finding a nearest representative in that fiber is the shortest-vector problem in the ideal.

The manuscript introduction (`dyadic-decoding/ideal-introduction.tex`) states the same constraint in decoder language: an integer vector must satisfy a congruence modulo `p`, and a single prime ideal can impose many such congruences; the question is how many states can still matter halfway through the calculation.

Every challenge lattice is exactly this object. For conductor `m`, rank `n = φ(m)`, ring `R = Z[ζ_m]` in power-basis coordinates, the instance is a prime ideal of residue degree 1 and norm `q`:

    Λ = (q, ζ_m - r),   q prime, q ≡ 1 (mod m),   Φ_m(r) ≡ 0 (mod q).

Its HNF is one congruence:

    row 0: [q, 0, ..., 0]
    row i: [q_i, e_i],   q_i ≡ -r^i (mod q),   i >= 1.

Equivalently `Λ = {x ∈ Z^n : x_0 + Σ_{i>=1} q_i x_i ≡ 0 (mod q)}`. The "weight table" is the single row `[1, r, r^2, ..., r^{n-1}] mod q`: one residue field state, degree 1. (Verified on rank 52/index 53/seed 5 and on the listed dim 256/index 512 lattice; the shape holds for every challenge HNF inspected.)

This is the "single split check modulo q" case named in the introduction. The introduction also states the boundary: "Even on a single completely split prime of size 2^Θ(n), the algorithm below gives only an exponential worst-case bound." The challenge lattices are in that regime (`q` has ~10n bits). The residue primer explains why: one congruence means one residue state to track, but the modulus `q` is astronomically large, so enumerating residue states is impossible.

## 2. Tower / tensor structure (primer: "What does a residue remember?")

The primer (`manuscripts/tensors-and-torsors/main.tex`) makes the residue-torsor structure explicit. For a tower Q(ζ_m) / Q(ζ_{m'}) with relative degree d = φ(m)/φ(m'), every word splits as

    w = Σ_{u=0}^{d-1} ζ_m^u * (Σ_k C_{u,k} ζ_{m'}^k),    q(w)=Σ_{u,k} C_{u,k}^2.

This is a coordinate regrouping (a tensor grid): rows = relative powers, columns = smaller-field coefficients. It preserves squared length and makes ring multiplication use ζ_m^d = ζ_{m'}.

For the challenge lattice the residue map is one row of weights [1,r,...,r^{n-1}] mod q (degree-1 residue field), so there is no residue-side tensor factorization to exploit. But the coordinate-side tower decomposition is still available whenever the conductor has a tower (composite or power-of-two conductors). The Galois automorphisms σ_j(ζ)=ζ^j give another torsor action (changing the root/weight row), which is the algebraic source of orbit/phase grading.

## 3. What the manuscripts prove (and where it stops)

**Proved, dyadic/small-width regime.** The ideal-product theorem (`dyadic-decoding/ideal-product.tex`) gives deterministic decoding in `2^O(d) X^O(1) poly(β)` when the ideal factors as `π^a (J R) Π P^{b_P}` over a dyadic cyclotomic tower, with cost controlled by the cut width `W_d` (`block_profile.tex`, `basis-trellis.tex`). The same source family includes polynomial-time cases for fixed numbers of small rational-prime factors and for ideals extended from small subfields.

**Proved boundary, relevant here.** The cut width is the coset count `|Λ / (prefix + suffix)|` at a coordinate cut. For a single-congruence lattice with prime `q` this count is `q` at every interior cut, in every coordinate order (`notes/LISTED_LATTICE_CUT_WIDTH.md`; measured on rank 52 and on the three listed power-of-two lattices, where the block-profile harness reproduces the manuscript's 843,217/49,601 regression). Therefore the cut-width decoder is infeasible on challenge lattices. This is not a conductor restriction; it is forced by the residue-field quotient `R/Λ ≅ F_q`.

**Proved symmetry (used by the pipeline).** Multiplication by `ζ_m` is an isometry of the coefficient norm `q(x)=Σ x_j^2` (`ideal-introduction.tex`). For prime or twice-prime conductors the centered embedding is isometric to the physical metric and the orbit is algebraic (`benchmark.py: live_phase_layout`, `read_phases`; verified by the accepted solves on prime/twice-prime conductors).

**Not proved.** No theorem here gives a polynomial bound for the projected-search pipeline on a single prime ideal of norm `q ≈ 2^(10n)`. The sparse-generator theorems do not apply to a challenge lattice given as `(q, ζ-r)` unless a sparse principal generator is recovered (and recovering one is itself the hard problem).

## 3. What the working pipeline does

Implementation: `benchmark.py` and `benchmark-runs/2026-12-17/stock-free-hall/{gram_gmp_rows.cpp, observed_tours_*.cpp}`.

1. **Exact integral addresses.** Rows are integer combinations over the HNF. Membership and squared norm are verified exactly against the original HNF (`verification.py: Basis.verify`). No floating-point lattice coordinate is trusted.
2. **Staged modulus revelation.** `prepare()` reveals `q` in increasing bit precision, reduces the revealed prefix with Gram/LLL-style row operations, and lifts (`lift()`) the reduced basis to the next precision. This keeps coefficients small while preserving the lattice exactly. The GMP worker (`gram_gmp_rows.cpp`, `mpz_class` rows, 64-bit projection, 65536-bit row limit) carries wide integers.
3. **Projected tour search.** The observer projects to a subspace, enumerates short candidates, lifts back, and the Python side verifies every candidate exactly before recording it.
4. **Exact orbit/phase grading.** Every observed word is rotated through the `ζ_m`-orbit; the minimum-norm rotation is kept (`read_phases`). For prime and twice-prime conductors the walk is exact algebraic (all-ones / alternating generator), not heuristic.
5. **Centered metric.** On prime/twice-prime conductors the search uses the centered embedding, isometric to the physical metric, exposing the orbit structure.

The reduction step is a heuristic basis improvement (BKZ/LLL-class). The verification step is exact. The orbit step is exact. The combination is: heuristic search, exact certificate.

## 4. Evidence (verified)

- **121 accepted submissions** in `submission-events.jsonl`, organizer receipts present.
- **419 certified minima** in `certified-minima/` with proof archives.
- **Registry method mix:** 3149 hooiwagen_method, 2015 stock_baseline, 86 public_derived, 424 public_reference, 23643 unresolved (`entries.sqlite3`).
- **Representative accepted solves (organizer receipt + `Basis.verify`):** rank 52 index 53 seed 5 `q=3154590` (Hooiwagen method); rank 128 index 510 seed 0 score 2864 (Hooiwagen, SVP hall); rank 160 index 187 seed 0 score 3250 (Hooiwagen, SVP hall); seed-246 rank 52 matched leader `q=2,981,515` by centered+phase grading (computed, not a Hall improvement).
- **What the pipeline exploited in these solves:** exact HNF membership, staged modulus revelation, projected-tour search, and exact rotation/phase grading. On prime/twice-prime conductors the centered metric + live phase walk is the decisive symmetry step.
- **Negative/limit evidence:** cut width = index on rank 256/512/1024 listed dyadic lattices and on rank 52 prime lattice (`LISTED_LATTICE_CUT_WIDTH.md`); `basis_decode` digit box is 10^156 at rank 52 cut 1 in natural/reversed/BKZ-40 orders (`TECHPLAN.md` S02); fplll SVP on rank 52 seed 246 raw basis did not finish in 600s; BKZ-20/40/50 preprocessing did not improve the rank-52 result over the GMP-staged preparation in the tested runs.

All vector claims above are backed by `Basis.verify`/organizer receipts; the limit claims are backed by command output recorded in `TECHPLAN.md`.

## 5. The benchmark → theory → advantage cycle

1. **Benchmark:** run the pipeline, record exact vectors, timings, and failures.
2. **Theory:** explain the short vector by the residue/orbit structure (one congruence, one isometry orbit) and explain the failure mode by the same structure (cut width = `q`).
3. **Retained advantage:** keep exact symmetry exploitation (HNF addresses, rotation/phase grading, centered metric, exact verification); discard the dead end (cut-width decoding on single-prime ideals); use stronger reduction only as preprocessing, never as a certificate.

The cycle is honest only when step 2 can also close a route. `LISTED_LATTICE_CUT_WIDTH.md` closes the cut-width route for challenge lattices. `PRIME_NORM_IDEAL_APPLICABILITY.md` records which manuscript results apply to this object and which do not.

## 6. Measured loop (tower/CRT coordinate permutation) — retained rule

**Baseline** = natural power-basis coordinate order (`j = u + k*d`, the tower row order). **Tower** = `--tower-order`, which applies a deterministic tail-column grid permutation during preparation only (column 0 fixed; cleared before search, so trace words verify in natural coordinates — see semantics note below). Both are isometries; only the preparation reduction order changes.

Tested `--tower-order` (tail-column grid permutation, keeps column 0 fixed, unpermute before verify). Fair A/B, same params (approx, gmp+wide, 30/42, 1 tour, 200k nodes, 300s), both orders verified by the pipeline:

| Input | m | Baseline q | Tower q | Δ | Winner |
|---|---:|---:|---:|---:|---|
| 220-253-0 | 11*23 | 6,327,952,247 | 5,368,594,844 | -15.2% | tower |
| 220-484-0 | 4*121 | 5,784,846,540 | 6,374,949,167 | +10.2% | baseline |
| 220-726-0 | 2*3*121 | 7,093,634,689 | 3,666,976,012 | -48.3% | tower |
| 222-223-0 | 223 | 5,105,521,440 | 5,919,710,669 | +15.9% | baseline |
| 222-446-0 | 2*223 | 5,374,704,338 | 6,351,789,720 | +18.2% | baseline |
| 224-339-0 | 3*113 | 7,016,006,100 | 7,016,006,100 | 0% | tie |

Two end-to-end try-both runs (run baseline, run tower, keep smaller verified q): 220-253-0 selected tower (5,368,594,844 < 6,327,952,247); 220-484-0 selected baseline (5,784,846,540 < 6,374,949,167).

**Why it varies (evidence):** the HNF rows are `[q_i, e_i]` with `q_i ≡ -r^i mod q` (geometric progression). A coordinate permutation changes the order Gram-Schmidt sees these residues. Natural order makes indices `i, i+1` adjacent (ratio `r`); a `d`-step grid makes `i, i+d` adjacent (ratio `r^d`). Neither is universally better because LLL is greedy and order-sensitive, and the useful ratio depends on the instance.

The implemented `--tower-order` applies a tail grid on `n-1` coords (3x73 for 220-dim, 13x17 for 222-dim). It is not the conductor tower grid; it is a deterministic reordering. The 726 case got a 3x73 tail grid and won by 48%; the same 3x73 grid lost on 253/484. So the effect is real but instance-dependent.

**Retained rule (validated by end-to-end try-both):** run baseline and at least one alternate order, keep the smaller `Basis.verify`-verified q. This is cheap, exact, and captures the -48% case. Block-aligned widths are secondary (one win, not consistent).

**Semantics and later measurements (23 Dec 2026).** The permutation is preparation-only: `prepare()` unpermutes worker rows before `lift()`, the permutation is cleared before search, and trace words verify in natural coordinates (an earlier committed version crashed in `lift` and was fixed; the fixed auto-step reproduction on 220-726-0 is bit-identical, `q=3,666,976,012`). `--tower-step D` (conductor relative degree) beats baseline on 4/4 tested inputs, beats the auto grid on 1/3 — retained as a try-both arm, not a default. Centered+live tightened trials: 1 win in 4, retained as try-both. Packet widths: one win (−19.5% on 220-726-0), one neutral. Details: `notes/benchmark-runs/tower-order-ab.md`, `notes/benchmark-runs/centered-live-tightened-2026-12-22.md`.

**Vacancy protocol proven (23 Dec 2026).** Rank 442-443-0 (Approx cutoff 204,790,902,469) was filled by the chain in `MANUAL.md` §10.4: cold preparation → BKZ-20 on the terminal frame → escalated widths 54→90 from successive checkpoints → qualifier `q=181,822,971,283` (exact phase), independently `Basis.verify`-checked, ingested, reviewed `hooiwagen_only`, and queued. Round bests: 7.11e12 → 2.14e12 → 1.50e12 → 9.20e11 → 5.37e11 → 3.64e11 → 2.77e11 → 2.07e11 → 1.82e11. Frame quality (BKZ + checkpoints), not tour count on a stale frame, was the lever. Operator procedure: `MANUAL.md` §§8.5–8.6, 10.1, 10.4.

## 7. Open, concrete

- Produce qualifying vectors for the 7 listed dims where Hooiwagen trails the Approx-SVP leader (220,222,224,226,228,238,512) — batch running with BKZ-then-fallback.
- Finish HW8/HW9 sweeps and ingest any qualifying vectors.
- Decide, from a small example, whether short non-power-of-`ζ` multipliers expose a useful ball (L1.3); only then generalize.
