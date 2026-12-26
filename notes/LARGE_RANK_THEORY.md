# Theory for ranks >100: the Gaussian-heuristic gap and reduction quality

**Alexander Kolpakov — 23 December 2026**

Companion to `MANUSCRIPT_ALGORITHM_INVENTORY.md`. Question: why does the
search stall far above the Gaussian heuristic (GH) at rank 442, and what
would the manuscripts' theory have to give to work at these ranks?

## The gap, measured

442-443-0: covolume root `det^(1/n) = 2^(4420/442) = 1024`. GH shortest
norm ≈ √(n/2πe)·1024 ≈ 5,209 (`q ≈ 2.7·10⁷`, near the SVP cutoff
30,402,078). Our organizer-accepted vector has norm 426,407
(`q=181,822,971,283`): 82× GH in length, 6,700× in `q`. The best frame
row (vac9 tour-3) has norm 684,993 (`q=184,993,402,233` donor event).

Reduction quality in root-Hermite terms: frame `‖b₁‖/det^(1/n) = 669`,
so `δ_frame = 669^(1/442) ≈ 1.0148`. GH corresponds to `δ ≈ 1.0037`.
Empirical BKZ root-Hermite factors (Chen–Nguyen, approximate):
`δ₂₀≈1.0128, δ₄₀≈1.0103, δ₈₀≈1.0088`. So even completed BKZ-80 would
not reach GH (δ 1.0088 ≫ 1.0037); sieving-class quality (δ→1.00x) is
what GH proximity would take. The SVP band on this input is therefore
a research-grade target, not an engineering one. The Approx band
(cutoff norm 452,537, δ≈1.0138 equivalent) is exactly the quality our
frame already exceeds — which is why the vacancy filled there.

Caveat on the empirics: our BKZ-20/30/40 runs so far were
*time-capped partial* tours. A capped BKZ returns a partially reduced
frame whose shortest row can be worse than a tour checkpoint's
(observed: BKZ-40 partial frame row 555,654,527,362 vs vac6 tour-4
checkpoint 471,437,566,977). Partial-BKZ comparisons measure cap
placement, not block size. Completed-tour BKZ-40 on the vac9 tour-3
frame is running (23 Dec) to get the clean number.

## Why the tour ladder stalls

The observer enumerates in windows of width `w` (54→102 in the 442
chain). Each tour is a local optimisation: it cannot use interactions
spanning more than the window, so improvement per tour decays as the
frame approaches a window-local optimum. Observed decay on 442:
round-best ratios ≈0.55–0.75× early, ≈0.85–0.95× late (vac7→vac8→vac9
events). Widening `w` helps superlinearly in cost and sublinearly in
gain. This is the classic reason BKZ (overlapping blocks + tours to
convergence) and sieving exist: they escape window-local optima by
reducing interactions the window cannot see.

## What the manuscripts give at rank >100 — and what they don't

- **Cut-width decoders: closed at every rank** (proved; `q0` states).
  No trellis/DP rescue exists via towers, packets, or orders.
- **Complete-ball lists (reference Thm C):** exact listing through
  radius `C·s₁` at fixed native rank — but `n` dyadic, mark required,
  quantum. For a single prime ideal at rank 442 there is no dyadic
  mark; `s₁` for the prime ideal is governed by integral subideals,
  and the ball we care about (`q≈10¹¹`) is ~7500× the GH ball. The
  theorem's radius is the obstruction, restated.
- **Certification: infeasible, and provably so in practice.** A
  certified minimum needs a complete enumeration the cut-width proof
  rules out for trellis methods, and Fincke–Pohst through
  `q=1.8·10¹¹` in 442 dims is not a computation anyone can finish.
  Lower bounds at this rank can come from projected-section
  enumerations (certify a subspace minimum, lift via Hermite bounds)
  — those bound sections, not the full lattice minimum. Honest
  labelling stands: verified qualifier ≠ certified minimum.
- **What does scale:** reduction quality. The gap above is a δ gap
  (1.0148 → 1.0037 target), and δ is bought with block size / sieving
  time, roughly exponentially in β for enumeration-based BKZ and
  `2^0.29β`-ish for sieving. At β=40–80 this is hours-to-days on the
  remote host class; at β≥150 it is a research allocation.

## Experiments launched 23 Dec 2026

1. Completed-tour BKZ-40 (not time-capped) on vac9 tour-3 frame;
   measure shortest row vs 684,993 (tour frame) — clean block-size
   signal at fixed frame.
2. vac10 tightened continuation (`q ≤ 181,822,971,282`, widths 90/102)
   from the same frame — the ladder baseline BKZ must beat.
3. fpylll on remote: `pip install fpylll cysignals` in the homework
   venv — imports OK (fpylll 0.6.4). Progressive BKZ strategies and
   enumeration API available for the next frame-quality test; CLI
   fplll 5.4.5 remains the completed-tour baseline in (1).

Decision rule: adopt large-block BKZ preprocessing for vacancy chains
only if a completed tour beats the tour-checkpoint frame it started
from. Partial (capped) BKZ results are recorded but not adopted.

## Addendum (23 Dec 2026): bitrev windows, tour convergence, tightened caps

Benchmarks: `notes/benchmark-runs/bitrev-ab.md`, vac9/vac10 rounds.

**Bit-reversed window order = multigrid.** A tour is a local search
over overlapping windows; order decides which scales equilibrate
first. Ascending order sweeps fine-to-coarse in one direction;
bitrev (van der Corput) visits coarse dyadic levels first — the same
bottom-up interval order the block-profile proof uses
(`D_{I∪J}` joins over dyadic intervals). Measured: −8.2% on 444
(shared frame), −68% in `q` on dyadic 512 (shared frame), −3.1%
smoke on rank 52. Interpretation: coarse windows fix long-range
frame defects early, so fine windows polish a better frame; this is
the practical residue of packet ordering at ranks where packet
*exclusion* is quantitatively dead (Addendum 2 of
`DESCENT_SPARSE_SUBLATTICES.md`).

**Tours converge; stop when they stop.** Tour insertion counts decay
to zero (rank-52 trace: 15, 20, 11, 7, 0). The observer now breaks
after a zero-insertion tour instead of burning the remaining tour
budget — free wall time returned to the next width/BKZ stage.

**Tightened caps focus the search.** vac10 (`q ≤ 181,822,971,282`)
found a shorter word in tour 1 where the untightened ladder had
plateaued at the incumbent: the worker's native cap prunes by the
tightened band, so enumeration effort concentrates below the
incumbent instead of re-finding it. Protocol: after any qualifier,
immediately relaunch tightened below it from the producing frame.

**Completed BKZ-40 vs tour frame (442):** shortest row
170,912,203,853 (BKZ-40, 5200 s cap flush) vs vac9 tour-3 frame
184,993,402,233 — completed BKZ beats its input frame by 7.6% in
`q`, the first clean block-size signal (earlier BKZ numbers were
cap-truncated partials). vac11 tests the BKZ-40 frame as a search
frame. `progressive_bkz.py` (fplll CLI per stage; fpylll MAX_TIME
aborts via cysignals in 0.6.4) automates escalating block sizes with
per-stage frames and honest capped flags.

## Reconciliation with classical BKZ theory (24 Dec 2026)

Classical statement: BKZ-β run *to convergence* (all tours, GSO
updated) returns a basis with `‖b₁‖ ≤ δ_β^{2(n−1)} det^{1/n}`
(worst-case Hermite bound), and on random-like lattices the
first vector heuristically satisfies
`‖b₁‖ ≈ δ_β^n det^{1/n}` with empirical
`δ₂₀≈1.0128, δ₄₀≈1.0103, δ₅₀≈1.010` — literature δ values are
for the *heuristic* scaling `δ^n`; mixing the two scalings is the
usual source of factor-2 confusion. Our measurements, in heuristic
scaling `δ_eff = (‖row‖/det^{1/n})^{1/n}`:

| Frame | shortest row norm | δ_eff |
|---|---:|---:|
| vac9 tour-3 (observer tours) | 684,993 | 1.0148 |
| BKZ-40 completed tours (5200 s) | 413,424 (q=170,912,203,853) | 1.0137 |
| vac11 best-approx (observer on BKZ-40 frame) | 343,782 donor word itself | — |

BKZ-40 completed sits at δ_eff 1.0137, still above the heuristic
δ₄₀≈1.0103 — because (a) tours were time-capped flushes, not full
convergence (auto-abort may also stop early), and (b) `det^{1/n}`
scaling assumes the first basis vector after full reduction, while
we measure the shortest *row*. Observer windows are heuristic
block enumeration (pruned, cap-bounded) — like BKZ blocks without
the convergence guarantee, which is why tour checkpoints sometimes
beat capped BKZ frames and sometimes don't.

Reconciled protocol (now the default chain):
1. Observer tours to a checkpoint (cheap, cap-pruned enumeration).
2. Progressive BKZ with *completed* tours per block size
   (`progressive_bkz.py`, caps ≥3600 s/stage, capped flag reported);
   adopt frame only if shortest row beats input frame.
3. Tightened observer search from the best frame (cap = incumbent−1).
4. Repeat 2–3 with β escalating (40→50→…) while gains persist.

Predicted next data point: completed BKZ-50 on vac11 best-approx
frame (`/tmp/bkzprog50-442`, launched 24 Dec, blocks 40/50 @3600 s).
Heuristic δ₅₀≈1.0105 predicts shortest row norm ≈1.0105⁴⁴²·1024
≈104,000 (`q≈1.1·10¹⁰`) *if* tours converge — a 10× improvement
over the current best row. If instead it lands near 170B again,
the cap/convergence explanation is wrong and block enumeration
cost at β=50 on this host is the binding constraint. Either outcome
is recorded; neither is assumed.
