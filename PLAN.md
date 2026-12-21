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

The Darmstadt inputs are ordinary ideals of conductor equal to the rank (rank 52 is conductor 53, prime) or twice the rank, given in power-basis HNF coordinates. The published benchmark uses only the last two items above. The block-profile and uniform-graph machinery has never been pointed at the Hall inputs, and it does not transfer as written: `block_profile` rejects rank 52 because it requires a dyadic degree (`n & (n-1)` must be zero). The measured-width theorem is proved for 2-power conductors. Its extension to prime conductors is the research item of this plan, not an application of a finished theorem.

## Plan

### P1. Recover the leader's input and search it exactly

- Fetch index 53, seed 246 (rank 52) and the leader's inputs on ranks 56, 58, 64, 78 from the organizer's online generator, with the same SHA-pinned capture used for the other fixtures.
- Run `block_profile.py` on each to measure the cut widths W_d for every block degree. Record them in the benchmark run directory.
- If the widths are small, run `ramified_decode.decode_ideal` for the exact minimum and compare with the leader's q. This either reproduces the leader's vector or proves it is not the minimum.

### P2. Generalize the block order to a prime conductor, then use it as the frame

- The dyadic proof removes the residual ramified exponent r = v_pi(I) mod (n/d) and orders coordinates by bit reversal. For a prime conductor q = n+1 there is no 2-power tower; the role of the subfield tower is played by the divisors of q-1 and by the Frobenius orbits of the q-th roots. Derive the analogous cut index W for each divisor of q-1, prove the running-time bound it gives, and record the proof in the manuscript under `notes/manuscript/src`.
- Only after that bound exists, change the preparation stage to reduce inside that order, keeping the same exact HNF carry (`lift`, `prepare`) so the integral addresses are unchanged. The change is in `gram_gmp_rows.cpp` (`Reducer::run`) and is independent of the integer-width work already done.
- If P1 shows that the leader's input decodes exactly under the dyadic-style recursion after this generalization, the generalized recursion is the decoder and the projected-tour observer is only a cross-check.

### P3. Price every input by its measured width before spending search

- Once P2 gives a cut index for prime conductors, compute it once for each of the 118 rank-52 inputs (and the same for ranks 56–112), and sort inputs by it. Search the narrow ones first. The 126-input batch that reached 3,154,590 searched in directory order; a width-ordered search spends the same CPU where the exact decoder is cheapest.
- Until then, the available ordering signal is the fplll BKZ profile of each input: the log-diagonal of the QR of a BKZ-40 basis. Record it per input as a stand-in and check after P2 whether it predicts the true width.

### P4. Dominance and graph checks on the generator polynomial

- The uniform-graph rule and the binary solver are proved and coded for power-of-two degrees only (`uniform_ring_graph.binary_shortest` rejects n = 52). Rank 52 is the prime conductor 53 with the all-ones generator. Derive the prime-conductor analogue of the uniform graph: the ring is Z[x]/(1 + x + ... + x^52), and the multiplier is the all-ones vector, so the analogue is a cyclic, not negacyclic, syndrome problem. If the analogue has the same linear-time rule, the complete shortest shell on rank 52 follows without search.
- For the twice-prime conductors in HW8/HW9 (ranks 624, 816) the degree is 2p and the generator alternates in sign; check the dominance condition and the cyclic analogue there as well.

### P5. Submit what wins, certify what ties

- Any exact minimum below the leader's q is submitted through the existing `submit.mjs` workflow with the method credit set to Hooiwagen and the block-profile widths quoted in the note.
- Any exact minimum equal to the leader's q becomes a certified tie and is recorded in `exact_length_witnesses`; it is not submitted.

## Order and stopping rule

P1 first, because it decides whether the leader's q is the true minimum of its input. P4 runs on the inputs we already hold while P1's captures are fetched, because a prime-conductor graph rule would remove the search on rank 52 entirely. P2 is the longest item and is not optional: the general rational decoder in supplied coordinates was measured on index 53 seed 5 and has a digit box of 10^156 at its first cut under every coordinate order tried, so exact decoding on these ranks exists only if P2 succeeds. P3 follows P2. P5 is the same ingest, classify, validate, submit, reconcile and commit loop already in use.

## Out of scope

The HW8/HW9 sweeps (ranks 624, 816) continue under their own configuration; they are listed-dimension work and are not part of this plan. Generator-dimension entries (ranks 4–48) stay archived under `GENERATOR-EXCLUSION.md`.
