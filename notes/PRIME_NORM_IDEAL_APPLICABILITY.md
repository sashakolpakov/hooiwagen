# Prime-norm ideal applicability (L1.1)

**Alexander Kolpakov — 21 December 2026**

This note records which results in the manuscripts and programs apply to a single prime ideal of norm q in a cyclotomic ring, which is the shape of every Ideal Lattice Challenge lattice (see `LISTED_LATTICE_CUT_WIDTH.md`).

## The object

R = Z[ζ_m], m a conductor, n = φ(m). A challenge lattice is Λ = (q, ζ_m - r) with q a rational prime, q ≡ 1 (mod m), r a root of Φ_m mod q. It is a prime ideal of residue degree 1 and norm q. The HNF is [q,0,...,0] and [q_i, e_i] with q_i ≡ -r^i (mod q).

## Applicability

| Result | Source | Applies to a single prime ideal of norm q? | Reason |
|---|---|---|---|
| Ideal-product theorem (Theorem in `ideal-product.tex`) | `notes/manuscript/src/dyadic-decoding/ideal-product.tex` | **Formally yes, but useless here** | The theorem allows a factor P (a prime ideal over an odd rational prime). It requires dyadic conductor (n a power of two). Cost is p(P)^O(1) poly(β) per factor. For a challenge lattice q is 2^500+ bits, so p^O(1) is impossible. The theorem is about structure, not this size regime. |
| Block-profile / basis trellis | `block_profile.py`, `basis_decode.py`, `ramified_decode.py` | **No (infeasible)** | `block_profile`/`ramified_decode` require dyadic degree. `basis_decode` accepts any rational lattice but its cut width is q (the full index) for a single-congruence lattice; measured as 10^156 at rank 52. See `LISTED_LATTICE_CUT_WIDTH.md`. |
| Classical DP on p partial sums (Forney) | cited in `ideal-introduction.tex` | **Formally yes, infeasible** | O(p*n) time. p = q0 is 2^500+ bits. |
| Single-check ternary shell (`SINGLE_CHECK_TERNARY_SHELL.md`) | `notes/SINGLE_CHECK_TERNARY_SHELL.md`, `code/experiments/single_check_ternary_shell.py` | **Yes, but only decides minimum 3** | Works for any split prime in any power-of-two cyclotomic ring. Gives a gcd test for whether squared minimum is exactly 3. Useless for beating Hall leaders (they need much shorter-than-random vectors, not minimum 3). |
| Split-check orbit symmetry | `SPLIT_CHECK_ORBIT_SYMMETRY.md` | **Yes** | Applies to the single-congruence row. Gives parity/structure constraints, not a short vector. |
| Single-split-check price | `SINGLE_SPLIT_CHECK_PRICE.md` | **No (wrong direction)** | Packs a rounded graph into one split-prime check; constructs instances, does not decode them. |
| Certified split tower SVP / near-linear | `CERTIFIED_SPLIT_TOWER_SVP.md`, `CERTIFIED_SPLIT_TOWER_NEAR_LINEAR.md` | **No** | Constructs families with certified minimum; does not decode an arbitrary given prime ideal. |
| Uniform graph / binary shortest | `uniform_ring_graph.py` | **No** | Power-of-two degree only; also requires uniform ring multiplier structure, not a single prime ideal. |
| Dominance / trinomial / two-vs-three shifts | `dyadic-decoding/*.tex` | **Not directly** | These are about sparse generators of ideals. A challenge lattice is given as a prime ideal (q, ζ-r), not as a principal ideal with a known sparse generator. Recovering a sparse generator from the HNF is itself a hard problem (it would solve SVP). |
| Rotation grading / centered metric / live prime phase | `benchmark.py`, `hall_assessment.py` | **Yes** | These are the methods that actually produced the 121 accepted entries. They work on any cyclotomic ideal. They are search heuristics, not exact decoders. |
| BKZ in mixed embedding (`orbit_fplll_ball.py`) | `orbit_fplll_ball.py` | **Yes, with adaptation** | Hardcoded to n=64 but the method (BKZ on physical+form embedding, then enumeration) is general. Needs adaptation for arbitrary rank. |
| fplll SVP/CVP enumeration | external tool | **Yes in principle** | Exact but exponential. Timed out at 600s on rank 52 raw basis; may finish with better preprocessing. |

## Conclusion

No manuscript result gives a polynomial-time or practically feasible exact decoder for a single challenge lattice (one prime ideal of norm q0 ≈ 2^(10n)). The results that apply are either structural (parity/gcd tests), constructive in the wrong direction, or infeasible at this size. The methods that work in practice are the search heuristics already in `benchmark.py` plus stronger lattice reduction (BKZ with larger block size, enumeration with good preprocessing). Line 2 (computation) is the only near-term route to better vectors.