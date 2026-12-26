# Tower recovery for q=3329 Construction-A planted vectors

## 1. The instance family

Let q = 3329 = 13·2^8 + 1 (prime), n = 256. Since 256 | q−1, x^256−1 splits
completely over F_q with roots r^j, r a primitive 256th root of unity.
For S ⊆ {0,…,255}, |S| = 128:

  Λ_S = { v ∈ Z^256 : v̂_j = 0 for all j ∈ S },   v̂_j = Σ_i v_i r^{ji} mod q.

Λ_S is a Z[x]/(x^256−1)-module of index q^128 in Z^256, with 2-generator
module basis {g, q}, g = ∏_{j∈S}(x − r^j) (centered lift). This is the
cyclic Construction-A family; the random-code family used in
`construction_a_plant.py` is its structureless sibling.

## 2. Why stock methods stall here (measured)

- Float LLL (fpylll double/long-double/MPFR, CLI proved+MPFR): Babai
  infinite loop at k=256/512, or (CLI) a reduced basis whose shortest row
  is q² = 11,082,241 — the planted vector (q² = 85) is not recovered.
  Root-Hermite diagnosis: planted/GH norm gap ≈ 24× at k=256 and k=512;
  LLL's practical root-Hermite factor δ_LLL^k ≈ 26× (k=256) sits exactly
  at the boundary. BKZ-β needs δ_β^k < 24, i.e. β ≳ 40 at k=256 and
  β ≳ 100 at k=512.
- CLI BKZ-30/BKZ-40 stages do not complete a single tour within 1800–3600 s
  on this basis (kept previous frame): block enumeration on the badly
  scaled RREF basis is the bottleneck, independent of precision.
- Exact rational LLL (`exact_lll.cpp`, no floats) recovers the plant at
  k=64/128 in seconds but times out at k=256 from the raw basis
  (27,507 swaps at k=64 already; k=256 needs ~10⁶ rational swaps).

## 3. Tower structure

Over Q, Z[x]/(x^256−1) ≅ ⊕_{t=0..8} Z[ζ_{2^t}] (cyclotomic packets by root
order). Over F_q the packets split further (q ≡ 1 mod 256 ⇒ Frobenius fixes
every root), so S can be any union of packet pieces. Module reduction
works in the ring itself: Gram–Schmidt with R-valued inner product
⟨f,h⟩_R (cyclic autocorrelation), μ ∈ Q(x), coefficient-wise rounding.
Every rounding decision is exact rational arithmetic — the Babai failure
mode (float Gram–Schmidt oscillation) is excluded by construction, and
reductions are accepted only on exact integer norm decrease.

Measured (module_lll.cpp, Jacobi size-reduction {g,q}): the initial module
basis is already Jacobi-reduced (norms 115,335,429 / 11,082,241 at n=256 vs
GH² ≈ 49,898) — no rounding step improves it. The shortest vectors of Λ_S
are module combinations a·g + b·q with general small polys a, b, not basis
vectors or single shifts. **Module LLL must therefore swap/enumerate at the
polynomial level** (like Z-LLL but with R-valued Gram–Schmidt), which is
the build in progress: exact R-arithmetic Gram–Schmidt + Lovász swaps +
packet-wise enumeration of small (a,b).

## 4. Planting with tower structure (design constraints)

- S a union of whole top packets ⇒ sparse structured short vectors exist
  (e.g. S = even roots ⇒ antipodal unit pairs e_i − e_{i+128} ∈ Λ, min² = 2):
  planted recovery is then trivial and meaningless.
- S random ⇒ no packet structure to exploit at the top level, but the
  module basis {g,q} still exists; recovery = module reduction + combo
  enumeration (Section 3).
- Planted-small cyclic instances: a {-1,0,1} vector v has v̂_j ≠ 0 for
  almost all j, so v cannot lie in a rate-½ cyclic kernel code with
  prescribed S. Tower-first planting must build v level by level:
  choose components in each Z[ζ_{2^t}] packet small, assemble via CRT
  (denominators are powers of 2; integrality couples the levels), and let
  S be the zero set of the assembled v̂, padded to |S| = 128 with roots
  where the assembled spectrum already vanishes by construction.
  Existence is a counting statement (components are independent over Q);
  the assembly is the remaining implementation work.

## 5. Recovery algorithm (target design)

1. Exact module Gram–Schmidt over Q[x]/(x^256−1) (no floats).
2. Module-LLL swaps on the R-valued Gram matrix (exact Lovász tests).
3. Packet enumeration: search small module combinations level by level
   (coarse packets first), pruning by component norms — the module
   analogue of Hooiwagen projected tours, with bitrev packet order.
4. Verify any candidate in coefficient coordinates against Λ_S exactly.

Success criteria: at n=256, recover a vector of norm² ≤ 200 from basis
{g,q} alone (planted scale), in minutes, with zero floating-point
decisions. Status: steps 1–2 partial (Jacobi prototype stalls, §3);
step 3 is the open build.

## 6. Enumeration as thinning (measured, Dec 2026)

Stock fplll enumeration is unusable here in this build: the CLI and the
Python `Enumeration` both abort with "dimension is too high" at k=256
(hard internal cap), and the `Pruner` constructor rejects the GSO object.
So the enumeration itself is ours: `ca_enum_custom.cpp` (Schnorr-style
recursion over the long-double Gram–Schmidt profile, candidates ordered
nearest-first, node budget, every candidate verified with exact GMP
arithmetic in original coordinates).

- k=64 random-code instance: planted vector (norm²=21) recovered in
  66 nodes on the exact-reduced basis (machinery validated end-to-end).
- k=256/512: launched on the exact-reduced bases with radius² = planted
  norm² (85 / 170) and a 4·10⁹ node budget. Gram–Schmidt profiles:
  Bmin ≈ 0.08 / 0.04, Bmax ≈ 1.2·10⁸ / 2.3·10⁸ — branching concentrates
  in the tail levels where B_i is small; plain radius pruning may explode
  there, which is exactly where packet-level (tower) pruning coefficients
  must be fitted next if the plain tree stalls.

## 7. Tower-order variants and pruning budgets (measured corrections)

- **Coordinate permutation is a no-op for enumeration.** Bit-reversing
  columns conjugates the Gram matrix by a permutation similarity; GS
  profile and tree are identical (verified: Bmin/Bmax unchanged). Tower
  order helps only through the *reduction path* (prep dynamics), i.e. by
  producing a different reduced basis — hence the δ=0.99 exact-reduced
  basis (ca256_red99) as a genuinely different enumeration input.
- **Mass-proportional pruning budgets are wrong.** Budgeting level i by
  GS-mass share starves the tail levels (B_i ≈ 0.08): trees for factors
  8/64/256 all exhausted at the same 3,667 nodes with the plant cut.
  Count-proportional budgets (share = assigned levels / n, slack factor
  F) behave: F=8/32 still recover the k=64 plant; F=32/128 hunts launched
  at k=256, F=32 at k=512.
- Row-reversed basis order gives a much worse GS profile (Bmin ≈ 4·10⁻⁸):
  order matters, and the LLL order is already the good one.

## 8. Log-complexity tower enumeration (design target)

Index 3329^k should cost ~const·log k tower levels, not exp(k) tree work.
The tower decomposition of the enumeration tree is by dyadic packets of
Gram–Schmidt levels: level t (t = 0..log2 k) groups the 2^t coordinates
whose GS indices lie in the t-th dyadic block (from the tail, where
branching concentrates). Per-packet pruning budgets are fitted from the
GS profile *per packet* (not per coordinate): packet t gets budget share
proportional to its coordinate count, with slack concentrated where the
profile is flat. Total work is then roughly the product of per-packet
branching factors — each packet contributes a factor near 1 when its
budget is fitted, instead of one global tree that explodes in the tail.

Measured prerequisites:
- Count-proportional budgets (Section 7) already recover the k=64 plant
  at slack F=8/32 in 66 nodes, and keep k=256/512 hunts alive past
  3·10⁸ nodes without the instant exhaustion that mass-proportional
  budgets caused. The packet version replaces the linear count share
  ((n−i)/n) by block shares ((assigned blocks)/(log2 k levels)) with
  per-block slack fitted on the k=128 instance (running: CLI-primed
  exact basis → pruned enumeration at radius²=42, F sweep).
- The δ=0.99 exact-reduced basis (ca256_red99) is the second input
  family: flatter GS profile ⇒ smaller packet branching at fixed radius.

Success criterion unchanged (§5): norm² ≤ 200 at n=256 from the exact
basis alone, zero float decisions. The packet-budget enumerator is the
next build on top of ca_enum_custom.cpp's count-budget skeleton.

## 9. k=128 recovered; k=256 Babai forensics (Dec 2026)

- k=128 planted instance: recovered by ONE BKZ-20 tour (4.1 s) on the
  CLI-primed exact basis — tour-1 basis contains the planted row
  (verified against the planted JSON). Per-tour BKZ driving
  (`ca_bkz_tours.py`, max_loops=1, save after every tour) is the fix for
  the CLI stage driver's all-or-nothing timeouts.
- k=256: stock BKZ segfaults in Babai at *every* float type (double,
  long double, MPFR) during tour 1 — before any save. The replacement is
  a projected-tour BKZ analogue in exact arithmetic (`ca_tours`, next
  build): window enumeration reusing the `ca_enum_custom` recursion on
  projected sublattices, insertions accepted only on exact norm
  decrease, GS recomputed from the exact basis each round. No float
  decision can crash or corrupt it; worst case is a wasted round.
- k=256: fplll BKZ (double and MPFR GSO) segfaults with
  `std::runtime_error: infinite loop in babai` thrown across the
  Cython/cysignals boundary — an uncatchable hard crash, not a clean
  failure. Our own stack cannot fail this way: `exact_lll.cpp` makes
  every decision in exact rationals, and `ca_enum_custom.cpp` is a
  finite budgeted recursion whose float GS only orders candidates
  (acceptance is exact). The grind path at 256/512 is therefore:
  exact δ=0.99 basis (running, slow: ~10⁶ rational swaps) → custom
  pruned enumeration; stock BKZ is used only where it doesn't crash
  (k≤128) and never trusted with progress it can't save per-tour.

## 10. Tower-ordered enumeration test (negative result, Dec 2026)

Interlacing tower order with enumeration by permuting basis *rows* into
bit-reversal order was measured at k=128 (planted norm^2=42 known):
GS tail collapses (Bmin 0.0023 vs 1.71 in natural order), enumeration
times out at 240 s without a hit, and exact re-reduction of the permuted
basis also times out. Row permutation destroys the GS profile the
enumerator depends on — the same reason column permutation was a no-op
(Section 7): enumeration sees only the GS profile, and tower order only
helps when it changes the *reduction path* (prep), not the search order.
The working interlace remains: exact reduction in natural order ->
packet (count-share) pruning budgets in the enumerator (Sections 7-8),
which is what the k=256/512 hunts run.

## 11. Improvements from the negative results (Dec 2026)

- Packet budgets shaped as (assigned fraction)^alpha in ca_enum_custom
  (alpha<1 spends more slack on the tail packets where branching
  concentrates; alpha=1 is count-proportional). k=64 plant recovered at
  alpha=0.5, F=2 and F=8 (66 nodes); k=128 A/B launched on the remote.
- exact_lll gained --towerrows input-row permutation (bit-reversal prep
  diversity): at k=64 swaps 26,728 vs 27,507 natural, plant still
  surfaces as a basis row - diversity is weak at small k and only useful
  as a second basis family at 256+.
- Approx-SVP gate measured (26 Dec): the server compares integer norms
  against the dimension leader, same as SVP. Record caps are therefore
  (leader_norm-1)^2 in both halls; a qualifier above that is archived
  but not submittable.

## 12. ca_tours: projected-tour enumeration in exact arithmetic (build spec)

Stock BKZ is unusable at k=256 in this build (Section 9: segfault at
every float type). The replacement keeps the BKZ *shape* — block
enumeration with insertion — but with exact acceptance:

- Basis: exact-reduced (delta=99/100 exact LLL output). GS profile in
  long double guides search order only.
- Tours: for each width w (30, 40, 50) and each dyadic window offset
  (bitrev order over window starts), enumerate the projected sublattice
  restricted to that window with the ca_enum_custom recursion (radius =
  current row norm in the window), collect every vector strictly
  shorter than the window's worst row, verify exactly (GMP), insert.
- Acceptance: a tour that inserts nothing stops that width (local
  optimum, cf. observed_tours_wide_rows.cpp). Partial progress is saved
  after every tour; there is no float decision anywhere in acceptance.
- Complexity per tour is the enumeration tree of one window (width
  <= 50 levels), not of the full rank: this is the block decomposition
  that makes BKZ-63-class work possible at k=512, with the tower
  packet budgets of Section 8 fitted per window from its GS profile.

Measured prerequisites: window enumeration at width 64 (full k=64
instance) recovers the plant in 66 nodes; at k=128 the full-rank tree
exceeds 10^8 nodes at every pruning shape tried (alpha=1 and 0.5),
while one BKZ-20 tour (stock, k=128 only) recovers it in 4.1 s -
evidence that block tours, not full enumeration, are the right shape
above k=128. ca_tours is the exact-arithmetic implementation of that
shape; it is the queued build after the delta=0.99 bases finish.
