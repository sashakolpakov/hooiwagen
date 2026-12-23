# Manuscript algorithm inventory: what applies to a listed lattice

**Alexander Kolpakov — 22 December 2026**

Read entirely for this note (focused editions under `manuscripts/`):

| Manuscript | Lines | Core algorithms |
|---|---:|---|
| `tensors-and-torsors/main.tex` | 820 | residue fiber/torsor, tower grid regrouping, Galois torsor, rotation pricing |
| `small-carries/main.tex` | 2692 | scalar/tensor gadget DP, trellis join, ideal-product theorem, block profile, packet shell, trinomial/dominant SVP, uniform graph |
| `random-principal-ideals/main.tex` | 685 | generator recovery via ratio `y=h/τh`, sum decoding, sparse ternary templates, enumeration cost `ab` |
| `cyclotomic-filters/main.tex` | 533 | value ideal `V=αIĪ`, filter `(A,B)` rational reconstruction, tower ascent |
| `code-lattices/main.tex` | 671 | Construction A cube recovery through hull `M=L+pL∨`, guarded fibers, LIP |
| `quantum-readout/main.tex` | 641 | Dürr–Høyer minimum finding, box coverage bounds (no classical algorithm) |
| `reference/main.tex` | 48877 | compilation: 47 working chapters + chapters 48–53 embedding the six focused texts above; opening chapter (established results, exact-search problem, practical evidence incl. Darmstadt intervals), Chapter 1 (Theorems A–E, coverage premise, tag readers, metric bank), Chapter 2 §§1–7 (integral duals, modulus-four lemma, Boolean projections/unimodular summands, marked lines, finite two-group) Chapter 3 §§1–6 (finite circuits, Gaussian mass/tails, coherent Gaussian preparation, class state with exact stabilizer, preparation without postselection), Chapter 4 (subgroup conversion by central-layer removal, recursive circuits/errors, binary Fourier sampling, unique lifts, copy count) and Chapter 5 §§1–5 (simultaneous parameters, always-valid summands, rational-coset embedding, rounding, strict half-radius decoder) read 23 Dec 2026; Chapters 6–47 not yet read line by line |

## The listed object

Every listed lattice held (47 inputs: `behind_inputs` + `missing_inputs` on the
remote host, ranks 150–512) was measured on 22 Dec 2026:

- HNF is geometric: `q_i ≡ −r^i (mod q0)` for all `i≥1` (47/47 verified).
- `q0` has `10·rank` bits; the evaluation root satisfies
  `r ≥ 2^1498` and `min(r, q0−r) > 10^7` on all 47.
- Hull test `Σ r^{2i} ≡ 0 (mod q0)`: false on all non-dyadic inputs;
  true on the four dyadic `512-1024-*` inputs.
- Cyclotomic polynomial is all-ones (prime conductor) or alternating
  (twice-prime) exactly on the prime/twice-prime inputs; centered metric
  applies there and only there (`benchmark.py` enforces this).

So Λ = `(q0, ζ_m − r)`, one prime ideal of norm `q0`, residue degree 1.

## Applicability, algorithm by algorithm

| Manuscript result | Applies to Λ? | Reason (measured where stated) |
|---|---|---|
| Scalar power-gadget DP (Thm `thm:scalar`) | **No** | Layers `≈(b+1)√(nS)/q0` with `b=r≥2^1498`, `S=Σr^{2i}`: astronomically many layers. Needs `r ≲ q0^{1/n} ≈ 2^10`. Closed by the root measurement above. |
| Tensor gadget (Thm `thm:tensor`) | **No** | Same layer count with block lattice `D`; subfield blocks do not shrink `S`. |
| Trellis / block profile (Thm `thm:profile`) | **No** | Cut width `= q0` at every interior cut (proved + measured; `LISTED_LATTICE_CUT_WIDTH.md`). |
| Ideal-product theorem | **Formally, useless** | Dyadic conductor only; cost `p(P)^O(1)` with `p(P)=q0≈2^(10n)`. |
| Packet shell (one missing evaluation) | **No** | Needs `k−1` of `k` fiber checks and child minimum `η<2k−1`; listed Λ has one check total, degree not a power of two in general. |
| Split-prime subsets via `(f)=PJR` + Lenstra–Silverberg | **Conditional, not practical** | Needs a principal factorisation with distortion `≤2^{−n−6}`; Λ is a single prime ideal, generally nonprincipal (S09: generator is `(q0,ζ−r)`, not sparse). No candidate `f` is available from the HNF. |
| Trinomial / dominant-coefficient exact SVP | **Conditional** | Needs Λ principal with a supplied trinomial/dominant generator. Not supplied; recovering one is SVP-hard in general. |
| Sparse ternary template search | **No** | Needs planted generator `f` sparse ternary in a dyadic ring; Λ's generator is dense/nonprincipal. |
| Random-principal acquisition (`y=h/τh` filtration + sum decoding) | **No** | Hypotheses: `n` a power of two, `I=fR`, `f` random bounded coefficients. Listed conductors are mostly non-dyadic and Λ is prime, not planted-principal. The closing section of that manuscript states the obstruction explicitly: for non-generator `x`, the unknown factor `CĈ` enters the ratio ideal. |
| Cyclotomic-filter reconstruction | **No** | Promised form `V=(f)W`, `f=A+B·(winding)`, dyadic tower `m≥16`. Λ is one prime ideal; the `(A,B)` box test has no passing branch to find. Would reject by its own checks. |
| Code-lattice cube recovery | **Coordinates already known; search still hard** | Λ is Construction A for the single-check code `C={x:Σr^i x_i=0}` over `F_{q0}`. Hull `h=0` (measured, non-dyadic) so `M` is the cube itself — but the cube coordinates are the HNF coordinates we already have. Remaining search is the one-check DP over `q0` states: infeasible. `(2N+1)^{p^2}` term with `p=q0` is vacuous. |
| Guarded fibers / Reed–Muller / Craig / Barnes–Wall | **No** | Constructed families with many checks / special codes; a single prime ideal has one check. |
| Uniform graph (two strings) | **No** | Dyadic `R^2` graph lattices, distributional. Listed Λ is rank-`n`, one string. |
| Dürr–Høyer / Grover / Shor (quantum readout) | **No classical algorithm** | Query-model bounds only; box `M=∏(2b_j+1)` is exponential here. The manuscript's own moral: coverage + pricing, not readout tricks, decide cost. |
| **Centered metric + live prime phase** | **Yes (prime/twice-prime)** | Centered embedding is isometric to physical metric exactly on prime/twice-prime conductors (small-carries, "Rotation can shorten a word…"; tensors §8). Implemented: `benchmark.py --metric centered --live-prime-phase`. |
| **Exact rotation grading** | **Yes (all conductors)** | Orbit of a word under `×ζ mod Φ_m` priced exactly (`read_phases`, general polynomial-correlation form in small-carries). |
| **Tower grid regrouping** | **Yes as search order** | Regrouping `j=u+k·d` (tensors §§2,6) preserves `q`; as coordinate order for reduction/search it is the `--tower-order` variant. Retained rule: try both orders, keep smaller verified `q` (`notes/benchmark-runs/tower-order-ab.md`). |

## Negative measurements recorded 22 Dec 2026

1. **Root/hull test (47 inputs):** geometric HNF 47/47; no small root
   (`min(r,q0−r)>10^7`, in fact `r≥2^1498` bits); hull 0 except dyadic 512.
   This closes the scalar/tensor gadget DP and the nontrivial-hull cube
   search on every held listed input, by measurement rather than by size
   heuristics.
2. **Offline rotation squeeze on the 21 behind-leader incumbent words:**
   rotating each qualifier word by `ζ^t mod Φ_m` for all `t` gives minimum
   at `t=0` on all 21 (0.00% gain). The pipeline's phase grading already
   extracted the orbit minimum; no free improvement remains there.

## Practical algorithms retained for hall entries

1. **Physical staged search** (`--gmp-rows --wide-search`, widths 30/42/54,
   tours 3, nodes 10^6): proven to produce verified qualifiers far below
   the Approx cutoff on ranks 220–238 (~500 s each).
2. **Centered + live phase, tightened cap** (`--approx-q-max = target−1`):
   forces the search past the first in-band word toward beating a named
   incumbent. Running 22 Dec on 226-454-0 (cap 664,004,987 = own entry −1),
   222-446-0 (508,773,448 = own entry −1), 228-458-0 (598,674,447 = HexStellar −1),
   238-478-0 (648,771,675 = HexStellar −1).
3. **Tower-order try-both** and block-widths as secondary variants
   (measured mixed; keep smaller `Basis.verify`-verified `q`).
4. **Vacancy filling:** 138 listed Approx-SVP dimensions are vacant
   (registry `hall_dimensions.public_q IS NULL`, rank ≥150; smallest 442).
   Any verified qualifier below the organizer cutoff fills the vacancy —
   no leader to beat. Running 22 Dec: 442-443-0 (physical) and
   448-449-0 (centered+live, prime conductor 449), both vacant, fixtures
   from the local registry `inputs/` (sha-named HNFs).

## Honest boundary

No manuscript theorem gives a feasible exact decoder for a single prime
ideal of norm `2^(10n)`. The exact-decoding, gadget, filter, acquisition,
and code-lattice results either need a planted/principal structure the
listed inputs do not have, or have cost governed by `q0` (cut width,
layer count, DP states), which the measurements above show is always the
full modulus. New hall entries must therefore come from the search
algorithms in (1)–(4), each verified exactly against the original HNF.
