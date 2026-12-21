# Hooiwagen plan: generalizing the ideal-lattice technology to beat the current Hall leaders

Started 21 December 2026. This file records the mathematical and strategic plan. `TECHPLAN.md` records the measured engineering work that supports it.

## Situation

The organizer's SVP and Approx-SVP Halls of Fame are led on many ranks by one entrant (HexStellar). On every rank where Hooiwagen has its own vectors, the comparison is:

| Rank | Leader q | Hooiwagen own q | Gap |
|---|---|---|---|
| 52 | 2,981,515 | 3,154,590 | 5.8% |
| 56 | 3,346,066 | 3,539,441 | 5.8% |
| 78 | 4,865,024 | 5,169,154 | 6.3% |
| 58, 64, 66, 60, 72, 88 | — | — | 14–33% |
| 196, 198 | — | — | Hooiwagen leads by 17–29% |

The published `benchmark.py` path prepares a basis by exact LLL in the HNF coordinates and then runs projected tours. On rank 52 it reaches 3,154,590 at best across 126 inputs, and no parameter change (widths, tours, nodes, window order, centered metric, live prime phase, shared search) moves it. Feeding a BKZ-20 or BKZ-40 basis from fplll through `--basis` gives the same 3,154,590. The search is not the ceiling; the coordinate frame is. The leader's vector lives on an input (index 53, seed 246) that the repository has never searched, and on the inputs we do have the LLL frame does not expose the leader's orbit.

## What the repository already proves

The manuscript establishes exact, factorization-free decoding of cyclotomic ideals from an ordinary basis:

- **Measured block width.** For a block degree d dividing n, the residual ramified exponent is r = v_pi(I) mod (n/d), and the largest cut index W_d in bit-reversed block order gives exact CVP/SVP in time 2^O(d) W_d^3 poly(beta). An ideal extended from degree O(log^2 n), any signed power of pi, and O(log n) signed prime factors decode in exp(O(log^2 n)) poly(beta). ([block profile](notes/manuscript/src/dyadic-decoding/block-profile.tex))
- **Dominant coefficients.** If one generator coefficient is at least the sum of the other magnitudes, the complete shortest shell is recovered in polynomial time at arbitrary support and height. ([dominance theorem](notes/manuscript/src/dyadic-decoding/dominant-svp.tex))
- **Uniform graph multipliers.** A uniform full-ring multiplier gives the complete shortest shell below a linear modulus threshold, and linear-time binary SVP for every multiplier. ([uniform graph](notes/manuscript/src/dyadic-decoding/uniform-graph.tex))
- **Live phase grading.** The benchmark already prices every observed rotation exactly on prime and twice-prime conductors (`read_phases`, `live_phase_layout` in `benchmark.py`). This is what turns a 3,268,970 physical word into a 3,154,590 phase on seed 5.
- **Centered metric.** On conductors with one odd prime factor the centered metric is an isometry of the physical metric (`--metric centered`), and it was used for the certified rank-16 and rank-32 shells.

The Darmstadt inputs are ordinary ideals of conductor equal to the rank (rank 52 is conductor 53, prime), given in power-basis HNF coordinates. Every theorem above applies to them directly. The published benchmark uses only the last two items. The first three have never been pointed at the Hall inputs.

## Plan

### P1. Recover the leader's input and search it exactly

- Fetch index 53, seed 246 (rank 52) and the leader's inputs on ranks 56, 58, 64, 78 from the organizer's online generator, with the same SHA-pinned capture used for the other fixtures.
- Run `block_profile.py` on each to measure the cut widths W_d for every block degree. Record them in the benchmark run directory.
- If the widths are small, run `ramified_decode.decode_ideal` for the exact minimum and compare with the leader's q. This either reproduces the leader's vector or proves it is not the minimum.

### P2. Replace the LLL frame with the block-profile frame

- The preparation stage currently LLL-reduces the shifted HNF. Change it to reduce inside the bit-reversed block order that the block-profile theorem uses, keeping the same exact HNF carry (`lift`, `prepare`) so the integral addresses are unchanged.
- Keep the projected-tour observer; it is a sound search once the frame is right. The frame change is in `gram_gmp_rows.cpp` (`Reducer::run`) and is independent of the integer-width work already done.

### P3. Price every input by its measured width before spending search

- For each of the 118 rank-52 inputs (and the same for ranks 56–112), compute the block profile once and sort inputs by W_d. Search the narrow ones first. The 126-input batch that reached 3,154,590 searched in directory order; a width-ordered search spends the same CPU where the exact decoder is cheapest.
- Record W_d per input in `inputs` so later sweeps skip wide inputs.

### P4. Dominance and uniform-graph checks on the generator polynomial

- Rank 52 has the all-ones generator (prime conductor), so the uniform-graph rule applies: the complete shortest shell is below the linear modulus threshold. Compare the shell it returns with the projected-tour result on the same input.
- For the twice-prime conductors in HW8/HW9 (ranks 624, 816), check the dominance condition on the generator before any search.

### P5. Submit what wins, certify what ties

- Any exact minimum below the leader's q is submitted through the existing `submit.mjs` workflow with the method credit set to Hooiwagen and the block-profile widths quoted in the note.
- Any exact minimum equal to the leader's q becomes a certified tie and is recorded in `exact_length_witnesses`; it is not submitted.

## Order and stopping rule

P1 first, because it decides whether the leader's q is the true minimum of its input. P2 and P3 run on the inputs we already hold while P1's captures are fetched. P4 is cheap and runs alongside. P5 is the same ingest, classify, validate, submit, reconcile and commit loop already in use.

Stop P2 if P1 shows the leader's input decodes exactly with small W_d: then P1 alone is sufficient and P2 is only a speed-up.

## Out of scope

The HW8/HW9 sweeps (ranks 624, 816) continue under their own configuration; they are listed-dimension work and are not part of this plan. Generator-dimension entries (ranks 4–48) stay archived under `GENERATOR-EXCLUSION.md`.
