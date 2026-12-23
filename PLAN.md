# Hooiwagen plan: the listed Ideal Lattice Challenge lattices

Started 21 December 2026, rewritten the same day after two measurements. `TECHPLAN.md` records the engineering work that supports this plan. Mathematical notes are under `notes/`.

## Constraints established

1. Only lattices in the organizer's download menu can enter either Hall: 243 dimensions from 150 to 1024, 1,396 lattices. Everything at ranks 52 to 112, where the earlier draft of this plan aimed, is outside the menu.
2. Every challenge lattice is a single-congruence lattice whose index q0 is one large prime, at least on the two fixtures checked. Its cut width is therefore q0 at every interior cut, in every coordinate order and at every block degree. This is proved in [LISTED_LATTICE_CUT_WIDTH](notes/LISTED_LATTICE_CUT_WIDTH.md) and measured on rank 52 and on the listed rank-256 lattice. No decoder whose cost is governed by cut widths can run on a challenge lattice. This removes the dyadic block-profile decoder on the three listed power-of-two lattices, and it removes the planned generalisation of that decoder to prime conductors, because the obstruction does not depend on the conductor.

## What the repository already proves (corrected)

The exact-decoding machinery in the manuscript is for dyadic cyclotomic ideals: power-of-two conductors, with cut widths bounded by valuation differences at subfield primes. The challenge lattices are single prime ideals of prime norm, and the cut width equals the index for all of them, as proved and measured in `LISTED_LATTICE_CUT_WIDTH.md`. The block-profile route, the general rational decoder in supplied coordinates, and the uniform-graph solver are all infeasible on these lattices. The general search, the centered metric on prime and twice-prime conductors, and exact rotation grading remain applicable and are what the benchmark uses.

## Towers, stated precisely (22 December 2026)

Three different objects are called a tower, and only the second helps on the listed lattices:

1. **Subfield tower as decoder structure.** For `m' | m`, coordinates regroup as `j = u + k·d` (`d = φ(m)/φ(m')`) into blocks over the subfield. This is an exact permutation and preserves `q`. It does **not** reduce the cut width on a single prime ideal: at every cut the quotient is `F_q0` (constraint 2 above; the proof is order-independent). The dyadic theorem's gain comes from stripping the ramified prime and grouping packets by subfield; a single prime ideal has no product of prime factors to strip, so there is no packet structure to align with. Tower-as-decoder is closed, same as the block profile.
2. **Tower order as search order.** A coordinate permutation fed to the reduction/search changes which residues Gram–Schmidt sees adjacently (`r^i` vs `r^{i+d}`); LLL-style reduction is greedy and order-sensitive, so the effect is real but instance-dependent. Measured fairly on six inputs (same schedule, both orders `Basis.verify`-verified): tower wins on 220-253-0 (−15.2%) and 220-726-0 (−48.3%), loses on 220-484-0, 222-223-0, 222-446-0 (+10% to +18%), ties on 224-339-0 (`notes/benchmark-runs/tower-order-ab.md`). Retained rule: try both orders, keep the smaller verified `q`. Note the implemented `--tower-order` grid is a tail grid on `n−1` coordinates from the smallest factor of `n−1` (column 0 must stay fixed for the HNF `lift`), **not** the conductor tower grid `d = φ(m₁)`; the −48% case used a 3×73 tail grid that has no conductor meaning. A conductor-step variant is S10 in `TECHPLAN.md`.
3. **Packet/bit-reversed order.** The block-profile proof orders blocks by reversed bits so subfield packets are contiguous. On a single prime ideal this ordering is again just a search-order variant (S12); it carries no decoder.

Pure-tensor descent is also closed by size: a word supported on one subfield block lies in the subfield ideal `(q0, ζ_{m'} − r^d)`, whose Gaussian-heuristic minimum is larger than the full minimum by a factor `≈ (n/(2n'))·q0^{1/n'}` in squared length (about `5·10^5` for 220-726-0 via the degree-110 subfield). Short vectors must mix blocks; mixing is the full search. See `notes/MANUSCRIPT_ALGORITHM_INVENTORY.md` for the full applicability table, including the measured closure of the power-gadget DP (evaluation root `r ≥ 2^1498` on all 47 held inputs, so the layer count is astronomical).

## Where Hooiwagen stands on the listed lattices

The registry credits a Hooiwagen-method vector on 10 of the 243 listed dimensions. On the Approx-SVP board:

| Relation to leader | Dimensions |
|---|---|
| Equal to the leader | 196, 198, 256 |
| Behind the leader | 220, 222, 224, 226, 228, 238, 512 |
| No Hooiwagen-method vector recorded | the other 233 |

## Line 1: mathematics that does not use cut widths

The object is fixed and simple: Λ = ker(R → F_q) with q prime, R the ring of integers of the conductor's cyclotomic field in power-basis coordinates, and the map evaluation at one root of the cyclotomic polynomial modulo q. Λ is a single prime ideal of residue degree one.

- **L1.1** Enumerate the split-prime notes and programs and record which ones apply to one prime ideal of prime norm. Output: `notes/PRIME_NORM_IDEAL_APPLICABILITY.md`.
- **L1.2** Small examples first. Build Λ for small prime conductors, compute the exact minimum by enumeration, and keep the instances as fixtures. Test any claim on them before writing it down.
- **L1.3** One question at a time. The first: does multiplication by a unit of R, or by an element of short support, pair with the prime ideal to give a norm bound that the Gaussian heuristic does not? The rotation grading in `benchmark.py` already prices multiples by powers of x exactly; the question is whether other short multipliers give a closed ball that can be enumerated.
- **L1.4** Formal check where it is cheap. Lean 4 is available at `/Users/sasha/.elan/bin/lean`. Statements about finite rings and HNF shape are candidates.

Stopping rule for L1: if L1.1 finds no result that applies to a single prime ideal of prime norm, L1 is a new research project and does not feed L2 in the near term. Say so rather than force a fit.

## Line 2: compute with the methods that already work

- **L2.1** Closed. The dyadic profile gives width q0 on all three listed power-of-two lattices. Recorded in `LISTED_LATTICE_CUT_WIDTH.md`.
- **L2.2** The seven dimensions where a Hooiwagen-method vector is behind the Approx-SVP leader (220, 222, 224, 226, 228, 238, 512). Record the leader's q and Hooiwagen's q per lattice, and run the general search with exact rotation grading on each listed lattice of those dimensions. These are the only listed dimensions where a known Hooiwagen vector is close enough for search to matter.
- **L2.3** The 233 dimensions with no Hooiwagen-method vector. Run the general search on them in increasing dimension, with the sweep parameters already in use, so that Approx-SVP entries exist where the board is thin. An Approx-SVP entry needs only a vector shorter than the organizer's Approx bound, not a record.
- **L2.4** HW8 and HW9. The two sweeps in progress (dimensions 624 and 816) belong here and continue unchanged.
- **L2.5** Ingest, classify, validate, submit, reconcile, commit. Unchanged from current practice.
- **L2.6** Recover a generator of the ideal from the HNF for one small listed lattice and count its nonzero coefficients. This decides whether the sparse-generator theorems are relevant at all.
- **L2.7** Vacancy protocol (added 22 December 2026). 138 listed Approx-SVP dimensions are vacant in the registry (`public_q IS NULL`, rank ≥150; smallest 442, then 444, 448, 460, …). Any verified qualifier below the organizer Approx cutoff fills a vacancy; no leader needs beating. Preparation is the binding cost at these ranks (442-443-0: 177 precision stages, 758 s under remote load, then ~256 s per width-30 stage), so the protocol is: cold run only to width-30 terminal basis, then relaunch with `--basis` and a long budget instead of repaying preparation. First cold attempts at 442-443-0 and 448-449-0 hit the 1200 s wall limit during width 42 with best verified words ~3000× above cutoff — an incomplete schedule, not a quality measure. Relaunched 22 December with `--basis` + 3600 s.
- **L2.8** Search-order variants beyond baseline/tower (added 22 December 2026), each adopted only on a fair A/B with verified `q`: conductor-step tail grid (S10), packet-aligned widths (S11), bit-reversed order (S12), BKZ preprocessing of the terminal frame (S13). Centered+live is measured (1 win in 4 tightened trials, `notes/benchmark-runs/centered-live-tightened-2026-12-22.md`) and stays a try-both variant, not a default.

## Corrections to earlier statements

- An earlier count of 44 listed lattices as candidates for the sparse-generator theorems classified the cyclotomic polynomial printed in each challenge file. That polynomial is fixed by the conductor. The files do not contain a generator of the ideal, so those theorems cannot be matched to listed lattices until a generator is recovered from the HNF. Recovering one on a small listed lattice is a cheap first step and is added as L2.6.

## Out of scope

Generator-dimension entries (ranks 4 to 48) stay archived under `GENERATOR-EXCLUSION.md`. The certified cutoff comments on unlisted dimensions stay archived for the same reason. Exact decoding on challenge lattices is closed by `LISTED_LATTICE_CUT_WIDTH.md` and is not re-opened without a new mathematical result.