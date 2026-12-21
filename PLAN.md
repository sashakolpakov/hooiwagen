# Hooiwagen plan: the listed Ideal Lattice Challenge lattices

Started 21 December 2026, rewritten the same day after two measurements. `TECHPLAN.md` records the engineering work that supports this plan. Mathematical notes are under `notes/`.

## Constraints established

1. Only lattices in the organizer's download menu can enter either Hall: 243 dimensions from 150 to 1024, 1,396 lattices. Everything at ranks 52 to 112, where the earlier draft of this plan aimed, is outside the menu.
2. Every challenge lattice is a single-congruence lattice whose index q0 is one large prime, at least on the two fixtures checked. Its cut width is therefore q0 at every interior cut, in every coordinate order and at every block degree. This is proved in [LISTED_LATTICE_CUT_WIDTH](notes/LISTED_LATTICE_CUT_WIDTH.md) and measured on rank 52 and on the listed rank-256 lattice. No decoder whose cost is governed by cut widths can run on a challenge lattice. This removes the dyadic block-profile decoder on the three listed power-of-two lattices, and it removes the planned generalisation of that decoder to prime conductors, because the obstruction does not depend on the conductor.

## Where Hooiwagen stands on the listed lattices

The registry credits a Hooiwagen-method vector on 10 of the 243 listed dimensions. On the Approx-SVP board:

| Relation to the leader | Dimensions |
|---|---|
| Equal to the leader | 196, 198, 256 |
| Behind the leader | 220, 222, 224, 226, 228, 238, 512 |
| No Hooiwagen-method vector recorded | the other 233 |

Line 1 and Line 2 below are the two routes to change this. Line 1 is mathematics, Line 2 is computation with what already works.

## Line 1: mathematics that does not use cut widths

The object is fixed and simple: Λ = ker(R → F_q) with q prime, R the ring of integers of the conductor's cyclotomic field in power-basis coordinates, and the map evaluation at one root of the cyclotomic polynomial modulo q. Λ is a single prime ideal of residue degree one.

- **L1.1 Read for this object.** Go through the notes and programs on split primes (`CERTIFIED_SPLIT_TOWER_SVP`, `CERTIFIED_SPLIT_TOWER_NEAR_LINEAR`, `LIVE_SPLIT_PRIME_TRELLIS`, `SINGLE_SPLIT_CHECK_PRICE`, `SPLIT_CHECK_ORBIT_SYMMETRY`, `SINGLE_CHECK_TERNARY_SHELL`; the programs `radix_prime_cvp.py`, `native_digit_slopes.py`, `semilinear_block_decode.py`, `single_check_window.py`) and record for each whether its statement is about one prime ideal of prime norm or about products of several primes. Output: a table in a new note, `notes/PRIME_NORM_IDEAL_APPLICABILITY.md`.
- **L1.2 Small examples first.** For conductors of small degree (at least 8, 16, 32 and a prime conductor) build Λ for several primes q, compute the exact minimum by enumeration, and keep the instances as fixtures. Any claim in L1.3 is tested on them before it is written down as a claim.
- **L1.3 One question at a time.** The first question: does multiplication by a unit of R, or by an element of short support, pair with the prime ideal to give a norm bound that the Gaussian heuristic does not? The rotation grading in `benchmark.py` already prices multiples by powers of x exactly; the question is whether other short multipliers give a closed ball that can be enumerated.
- **L1.4 Formal check where it is cheap.** Statements about finite rings and about the HNF shape are candidates for Lean. Whether a Lean toolchain is available on this machine has not been checked.

Stopping rule for Line 1: if L1.1 finds no result that applies to a single prime ideal of prime norm, Line 1 is a new research project and does not feed Line 2 in the near term. Say so rather than force a fit.

## Line 2: compute with the methods that already work

- **L2.1 Dyadic profile on the listed lattices.** Done and negative: the width is q0 on all three listed power-of-two lattices (dimensions 256, 512, 1024). Recorded in [LISTED_LATTICE_CUT_WIDTH](notes/LISTED_LATTICE_CUT_WIDTH.md).
- **L2.2 The seven dimensions behind the leader.** For 220, 222, 224, 226, 228, 238 and 512, record the leader's q and Hooiwagen's own q per lattice, and run the general search with exact rotation grading on each listed lattice of those dimensions that has not been searched. These are the only listed dimensions where a known Hooiwagen vector is close enough for search to matter.
- **L2.3 The 233 dimensions with no Hooiwagen-method vector.** Run the general search on them in increasing dimension, with the sweep parameters already in use, so that Approx-SVP entries exist where the board is thin. An Approx-SVP entry needs only a vector shorter than the organizer's Approx bound, not a record.
- **L2.4 HW8 and HW9.** The two sweeps in progress (dimensions 624 and 816) belong here and continue unchanged.
- **L2.5 Ingest, classify, validate, submit, reconcile, commit.** Unchanged from current practice.

## Corrections to earlier statements

- An earlier count of 44 listed lattices as candidates for the sparse-generator theorems classified the cyclotomic polynomial printed in each challenge file. That polynomial is determined by the conductor alone. The challenge files do not contain a generator of the ideal, so the sparse-generator theorems cannot be matched to listed lattices until a generator is recovered from the HNF. Recovering one on a small listed lattice is a cheap first step and is added as L2.6.
- **L2.6.** Recover a generator of the ideal from the HNF for one small listed lattice, and record the number of its nonzero coefficients. This decides whether the sparse-generator theorems are relevant to the challenge at all.

## Out of scope

Generator-dimension entries (ranks 4 to 48) stay archived under `GENERATOR-EXCLUSION.md`. The certified cutoff comments on unlisted dimensions stay archived for the same reason.
