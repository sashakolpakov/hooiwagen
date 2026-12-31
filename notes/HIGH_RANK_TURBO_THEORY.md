# High-rank search: filtration, densest lines, and enumeration barriers

Working note. Scope: what the gallery/manuscript theory proves, what it does
not give classical search, and the measured barriers at ranks 52--96 that
extrapolate to the 350+ regime. No instance-specific parameters are recorded.

## 1. The canonical filtration is trivial on rank-one ideals

With `nd(X) = det(X)^{1/rank X}` (covolume root; reference Ch.19),
semistability means `nd(A) >= nd(X)` for every saturated sublattice `A`.
For a rank-96 ideal lattice in `Q(zeta_360)`, viewed as a rank-2 module over
`O = Z[zeta_180]`:

- *Trace metric.* For every saturated `O`-line `S`, multiplication by
  `zeta_360` gives a second line of equal trace volume, and
  `vol_T(I) <= vol_T(S)^2`. Hence `delta_T(S) >= delta_T(I)` for all lines:
  semistable. (Verified numerically: trace volumes give
  `delta_T(S)/delta_T(I) > 1` by a wide margin on the test lattice.)
- *Coefficient metric.* The Schur/Oppenheim determinant step
  `det(H + D*HD) >= det(H) det(1 + D*D)` on `F`-lines `{(x,tx)}` transfers
  trace semistability to the coefficient metric, with the normalization
  caveat that the intrinsic `K`-trace form needs a `2^{-48}` factor relative
  to the direct-sum trace. Numerically `vol_coeff(S)^2 >= vol_coeff(I)`
  holds with orders of magnitude to spare.
- *One provisional constant was wrong:* the trace Gram matrix
  `(c_360(i-j))` has minimum eigenvalue about `9.589`, not `>= 12`; for the
  `8x8` Ramanujan block `G_15` the exact minimum eigenvalue is the small
  root of `X^3 - 21X^2 + 110X - 75` (about `0.799`), refuting `lambda_min >= 1`.

Consequence: the first canonical term `D(X)` equals `X`. The filtration
machinery (reference Ch.19--22, Ch.31) certifies this situation; it does not
select a distinguished submodule. Over the full ring the same holds by
irreducibility of the rational action. **Filtration is therefore not a
classical turbo button for these lattices.**

## 2. The densest line is a separate optimization problem

Minimizing `delta(S_v)` over saturated `O`-lines `S_v` (saturations of
`O`-spans of lattice vectors) is *not* implied by semistability.

- Bound (Minkowski): for a minimizing line `S*` and any initial line `S0`,
  `lambda_1(S*) <= sqrt(gamma_48) * delta(S0)` (certified constant about
  `2.67` in place of `sqrt(gamma_48)`), so enumerating lattice vectors up to
  that radius and forming saturations is an exact finite algorithm. At
  rank 96 this radius encloses an astronomically large candidate set, so the
  guarantee is theoretical only.
- Literature formulation: the projective Hermite constant
  `gamma_K^p = sup_H inf_x H[x] / (N(<x1,x2>) sqrt(det H))`
  (Chan--Icaza--Lauret for imaginary quadratic fields; Humbert/Icaza for
  general number fields; Coulangeon Voronoi theory). The ideal-norm factor
  `N(<x1,x2>)` is exactly the saturation content. Finiteness results are
  per-field; no uniform polynomial complexity in the field degree is known,
  and the exterior-power ambient dimension `C(96,48)` rules out naive
  exterior reduction.
- Practical pool method (tested): saturate `O`-spans of bench-accessible
  vectors (exact integer kernel via complement functionals + `matkerint`),
  rank by `delta`, then exhaustively enumerate inside the densest lines at
  the target cap (PARI `qfminim`, Gram input). On the test lattice the
  densest pool lines (delta about 20% below the elitist-line delta) still
  contained no vector below the target cap -- the elitist vector itself is
  the minimum of every pool line tested. Pool search remains cheap and is
  worth re-running on each new elitist frame, but no pool line has yet
  supplied a shorter vector.

## 3. Elementary modifications (reference Ch.31, section 3)

The manuscript's finder for filtrations modifies the lattice at a prime
ideal `p` of the coefficient ring: choose an `F_p`-subspace `S` of
`U/pU`, replace `U` by its preimage, and track how rank-degree points move.
Slope gaps are amplified by `log|F|` steps, and flag-lattice integral forms
`phi_g` on `L_{m omega_g}` certify the resulting polygon (deterministic
verifier, Lemma 1 of Ch.31). The *finder*, however, calls a Gaussian
sampling oracle; without it, classical search over modifications is a
neighbor-lattice search problem (choose `S` aligned with a reduced frame)
with no proven complexity. This is the most promising unimplemented
classical analogue of the quantum engine: small-prime modifications of a
bench-reduced frame, scored by resulting sublattice determinants.

## 4. Enumeration barrier at cap just below lambda_1

Measured exhaustive closures at cap `rho * lambda_1^2`, `rho` within 0.1% of
the incumbent minimum, on bench/seeded frames (Fincke--Pohst DFS over the
full lattice):

| rank | tree nodes to close |
|------|---------------------|
| 53   | ~2 x 10^6           |
| 58   | ~4 x 10^8           |
| 60   | ~1 x 10^9           |
| 96   | > 6 x 10^10 (budget stop, inconclusive) |

The cliff between rank 60 and 96 at the same relative cap is the
high-rank barrier in miniature: below ~60 exhaustive verification at the
crossing cap is cheap, at 96 it exceeds any plausible local budget, and at
350+ bench preparation itself fails (guard overflow) before enumeration
starts. Any high-rank method must therefore (a) work from FLINT-LLL frames
above ~350, and (b) replace exhaustive trees by randomized/pruned search
whose success probability, not completeness, is the currency.

Heuristic node estimate (local derivation; the maths oracle declined cost
derivations, supplying only the distinction that a Gaussian-heuristic
*leaf count* below 1 does not imply a small search *tree*). For a frame
with Gram--Schmidt lengths `b_1..b_n`, the expected number of partial
vectors at level `k` is of order the ellipsoid slice volume
`prod_{i>=k} (2R / (sqrt(2*pi) b_i))` (truncated below at 1), so total
tree size is governed by the top levels where `b_i` are smallest. The
Gaussian-heuristic leaf count at `R = rho * lambda_1` is about `rho^n`
(up to polynomial factors), which is `< 1` for any fixed `rho < 1` at
large `n`, yet the internal-node count is exponentially larger: measured
`log2(nodes)/n` at the closures above is roughly `0.39` (rank 53), `0.49`
(rank 58), `0.50` (rank 60), and `> 0.37` (rank 96, budget-stop lower
bound) at `rho` within 0.1% of the incumbent. Emptiness certification at
`rho` close to 1 is therefore exponentially harder than the leaf count
suggests already at rank 60, and no pruning-independent completeness
claim survives to rank 96 within local budgets. Randomized search trades
completeness for hit probability per trial; that trade, not tree
exhaustion, is the only scalable regime above rank ~100. The leaf-count
asymptotics are exact in expectation (Siegel mean value theorem):
`vol(B_n(R))/D ~ rho^n / sqrt(pi*n)` at the Gaussian-heuristic radius,
with finite-dimensional crossing `rho*(n) -> 1+`; and the Hermite bound
behind the densest-line radius is
`sqrt(gamma_48) <= sqrt(2/pi) * (25!)^{1/48} ~= 2.67` (likewise
`sqrt(gamma_96) <= sqrt(2/pi) * (49!)^{1/96} ~= 3.60`). Both were
confirmed by the maths oracle in textbook form (Q8); cost-derivation
forms (Q6/Q7) were declined there and are supplied by the measured
closures above instead.

Certification ladder (measured, rank-162 elitist frame): exhaustive
search at a cap 10% below the incumbent squared length still exceeds
`2 x 10^9` tree nodes (budget-stop, no vector found), i.e. a proven
10%-approximation to lambda_1 by plain DFS already costs more than the
full rank-60 closure by orders of magnitude, despite the expected leaf
count at that radius being ~10^-5. The internal-node exponent dominates
at every rung; ladder certification with plain DFS is therefore not a
viable route to lambda_1 proofs at rank >= 150, and randomized search
remains the only scalable regime (consistent with the paragraph above).
Second-moment refinement (Rogers, via oracle Q9): at fixed `rho < 1`,
`Var N(R) ~ 2 rho^n / sqrt(pi*n)`, so the relative variance
`~ 2 sqrt(pi*n) rho^{-n}` diverges -- there is no concentration, and
conditional on existence the count is 2 (one pair) with probability
tending to 1. Short vectors below the Gaussian-heuristic radius are
Poisson-like rare events, matching the ladder's empty large trees.
Deeper BKZ polish (block 40, two sweeps, 171 accepted insertions,
determinant preserved exactly) raised enumeration throughput by about
60% (11.5M vs 7.2M nodes/s) but a 3x10^8-node probe at the incumbent cap
still found nothing, and reversed-row ordering likewise budget-stopped
at 2x10^8 nodes with nothing found: neither polish nor ordering moves
the tree exponent at this rank.
Slice-volume calibration (corrected heuristic): expected nodes at level
`k` are of order `V_{n-k+1}(R) / prod_{i>=k} b_i` (ellipsoid slice volume
over the Gram--Schmidt product), not the independent-coordinate product
of ranges, which overestimates by ~150 orders of magnitude and is
withdrawn. The volume-ratio estimate calibrates against the measured
closures (rank 60: ~10^7--10^9 estimated vs 1.1x10^9 actual) and puts
rank-162 certification at ~10^34 nodes -- BKZ polishing of the elitist
frame (block 20, 79 accepted insertions, determinant preserved) left
the profile and a 10^8-node enumeration probe unchanged (inconclusive):
basis polish at this block size does not move the tree exponent.

## 5. Practical program (in order)

1. **Diversified bench inside ILS.** Rounds previously used one fixed
   widths/tours/nodes/delta configuration; per-round randomization of
   widths (up to full support), tours, node budgets and delta-ramps gives
   genuinely different basins per round. Testbed running on a mid-rank
   rollout lineage. Measured single-shot form: one deep diversified bench
   (widths to near-full support, 12 tours, 20M nodes, 420s) on a rank-178
   elitist frame tied the incumbent exactly -- no shorter combination
   found. Diversification at this depth does not by itself escape the
   incumbent basin. Campaign verdict (12 rounds, completed): **loss** --
   no round improved on the carry elitist, and every round reported the
   same non-elitist combination (diversified configurations never even
   reproduced the elitist combination from the inherited frame, a frame-
   regression effect), while standard-configuration continuations on the
   same lineage improved repeatedly. Per-round diversification as
   implemented is discarded; the retained form is the standard fixed
   configuration with fresh-seed ILS restarts. (Campaign completed
   subsequently: ILS_DONE with the elitist unchanged -- loss confirmed.)
2. **Pool densest-line sweep per new elitist frame** (section 2): cheap,
   exact inside candidates, occasionally decisive.
3. **FLINT-LLL frames above rank 350 + diversified bench.** Frame cost
   grows steeply (tens of minutes per lattice at 400); spend it only on
   weakest/vacant leaders.
4. **Sieving prototype** (pairwise reduction over a Gaussian/Klein pool):
   measured loss on a rank-162 elitist frame. Per-coordinate-width Klein
   samples (1,245 distinct pool vectors, median squared length about
   30x the elitist, elitist itself included) admitted **zero** accepted
   pairwise reductions in the first round: for near-independent pool
   directions the best cosine over ~10^6 pairs is about 0.41, below the
   1/2 threshold at which `||u-v|| < ||u||` becomes possible. Sieving at
   this dimension needs pools of size `2^{Omega(n)}` (or bench-correlated
   pools, which collapse to the bench attractor), so it is not a viable
   local route at rank >= 150 with feasible memory. The obstruction is
   the same attractor phenomenon as in bench basins, now quantified.
   Bench-correlated variant also measured loss: pairwise differences and
   sums of 179 distinct verified bench vectors from a rank-164 lineage
   (round bests + frame rows, elitist included) contain no nonzero vector
   below the elitist -- the only sub-threshold sums are exact
   cancellations `v + (-v)`. Even the second-shortest pool vector
   (within 0.08% of the elitist in squared length) makes an angle with
   cosine at most ~0.4 to it, again under the 1/2 reduction threshold.
5. **Elementary modifications / neighbor lattices.** Measured at rank 162
   (prime ell = 3): an ell-neighbor lattice was constructed from the
   elitist frame and verified exactly (Gram-determinant equality with the
   unmodified lattice, integrality of the neighbor Gram matrix), then
   enumerated in scaled integer form at 9x the incumbent squared cap --
   inconclusive beyond ~10^9 nodes / 240s with no coset vector found.
   Follow-up: Babai nearest-plane coset pairs are exactly degenerate
   (the second point is the negation of the first, by odd symmetry of
   rounding, in every basis order tested), with coset squared lengths
   2--7x the incumbent; the pairwise-difference route therefore requires
   *enumerated* short coset vectors, whose search at this rank is the
   same >10^9-node tree as the certification ladder. Closed negative at
   rank 162 with current enumerators. Note the bench itself rejects
   sublattice bases (determinant check), so modification search must go
   through the enumerator, not bench tours. The quotient/fiber embedding
   form (same index-3 split, Kannan embedding in dimension +1, cap at
   incumbent plus embedding weight squared) was also measured at this
   rank: budget-stop at 1.5 x 10^9 nodes with the best vector found lying
   in the sublattice itself and no coset vector below the incumbent in
   the explored portion -- inconclusive, same tree-size wall. Coset-first
   ordering (embedding row moved first so enumeration interleaves the
   coset branches) reproduced the identical budget-stop outcome and the
   identical best vector in the sublattice branch: ordering does not
   shrink the tree at this cap, because the sublattice branch alone
   already exceeds the budget. Pruned variant (embedding weight 1000,
   LLL-reduced embedding basis, cap at incumbent plus 10^6): budget-stop
   at 2 x 10^9 nodes with no vector found at all in the explored tree --
   certification remains out of reach at this rank even with the tighter
   cap and reduced basis. Centered coset enumeration (target-offset DFS
   in the sublattice, implemented by patching the production enumerator
   with Gram--Schmidt center initialization and validated on a rank-52
   lattice, where it recovers the coset minimum exactly in 10^6-scale
   nodes) at rank 162 in the elitist's own coset: budget-stop at
   2 x 10^9 nodes with no shorter coset vector in the explored tree --
   inconclusive, same wall. Centering changes the search *target*, not
   the tree size at fixed radius. Fresh-frame repeat at rank 178 (both
   nontrivial cosets; Babai coset minima within 0.03% of the elitist,
   i.e. the three cosets are near-isotropic here): budget-stops at
   2 x 10^9 and 10^9 nodes with no shorter coset vector found --
   inconclusive, same wall. Deeper BKZ polish (block 60, two sweeps, 164
   accepted insertions, determinant preserved) before centered
   enumeration on the polished sublattice: budget-stop at 9 x 10^8 nodes
   with nothing found -- polish does not move the centered tree either.
   Randomized pruned centered enumeration (uniform-sigma sampler,
   validated machinery from the centered enumerator) failed
   diagnostically: zero completed trials in 4.4 x 10^6 (rank-52
   validation, where the deterministic centered search succeeds) and
   3.7 x 10^7 (rank-162 polished), because the sublattice bases have
   degenerate Gram--Schmidt tails (last squared lengths ~10^-4--10^-2 of
   the median), under which uniform-sigma sampling overshoots the
   remaining budget at the first levels with probability near 1.
   Pruning requires an LLL-balanced sublattice basis and per-level
   pruning coefficients before retest; as implemented it is a loss,
   not an inconclusive.
   Larger-budget repeat (5 x 10^9 nodes, 323s): same budget-stop, no
   vector found in the elitist coset -- the centered tree at this cap
   exceeds 5 x 10^9 nodes even after deep polish. Retest of the pruned
   sampler with LLL-balanced sublattice basis and per-level coefficients
   `beta_i = sqrt((n-i)/n)` at overall scale `sigma = 0.15`: rank-52
   validation recovers the coset minimum (1 leaf in ~10^6 trials, exact
   q match); rank-162 at cap elitist-1 and at 1.5x elitist gives 0 leaves
   in 4.7M / 4.3M trials, while at cap 10x elitist it completes 15 trials
   in 0.7M and finds a verified coset vector at 1.7x elitist (its
   difference with the elitist is ~2.6x elitist). The sampler is therefore
   functional but its per-trial success probability collapses between
   radius ratios 3.2 and 1.2 at this dimension -- consistent with the
   second-moment scaling above -- and at rho near 1 it needs the proper
   rho-dependent per-level tables, not a uniform shape. Not adopted at
   rho near 1 in current form. Sigma sweep {0.15, 0.5, 1, 2, 4} (uniform
   sampler, balanced basis, cap 1.5x elitist): zero completed trials at
   every scale in 1.4 x 10^8 trials total, while cap 10x completes
   (15 leaves in 0.7M trials, verified coset vector at 1.7x elitist,
   difference to elitist 2.6x). Failure is localized to two regimes:
   quantization death at large-GS deep levels (rounding terms sum to
   ~10^8, above cap) and overshoot death at wide sigma. Closing this
   needs the published rho-dependent per-level tables, not a uniform
   shape; the pruned route is closed at rank >= 150 in current form. Grid calibration at rank 52 (20M-node
   budgets, balanced basis): most (sigma, alpha) shapes with
   alpha >= 0.5 complete trials (best sigma=0.5, alpha=1.0: 18,254
   leaves in 401,652 trials, coset minimum recovered exactly), while
   alpha=0 at sigma=1.0 gives zero leaves. The same best configuration
   at rank 162 gives 0 leaves in 5.1M trials (600M nodes) at cap
   elitist-1 -- leaf-rate collapse from 4.5% (rank 52) to <2x10^-7
   (rank 162), about 0.16 bits/dim, consistent with GNR exponent
   scaling. A 5x10^10-node background run at the calibrated
   configuration is the quantified next test: leaves there would
   either produce a shorter coset vector or bound the leaf rate
   below 10^-8, at which point the elitist is the coset minimum
   with high confidence. Sigma sweep on the balanced basis
   {0.3, 0.5, 0.8} x beta-shape: 0 completed trials in ~5.7 x 10^6
   trials at cap elitist-1 (20M trials across variants). Failure is
   localized: narrow sigma collapses to the Babai path (quantization
   death at large-GS levels, where the Babai partial sum exceeds the
   cap mid-tree), wide sigma dies by overshoot. Proper GNR per-level
   coefficients are rho-dependent tables; implementing them is the
   remaining step for this route, which is otherwise closed at
   rank >= 150 in current form. Fixed-radius sampler variant
   (sigma_i proportional to sqrt(cap)/b_i times ((n-i)/n)^alpha,
   grid-calibrated at rank 52: best leaf rate 6.9% with exact minimum
   recovery) still gives zero leaves at rank 162 at cap 1.5x elitist
   (0 in ~1.7M trials across the two best configurations): per-level
   survival decays from ~0.95 (rank 52) to <0.92 (rank 162), and no
   two-parameter shape family closes that gap -- the published
   per-level tables (dynamic-programming optimized, rho-dependent)
   are required before any retest. Sequential Monte Carlo variant
   (population resampling by survival, 8192 particles): median partial
   reaches the cap by level ~120/162 at every scale in {0.7, 1.0, 1.4}
   and the population goes extinct at levels 67--95 -- resampling cannot
   rescue a population whose partials concentrate at the boundary.
   The two death regimes (variance accumulation at top levels,
   quantization at deep levels) bound every sampler in this family at
   rho near 1; closing them needs the published per-level tables.
   A DP-optimized variant (backward induction on remaining-budget
   fraction under the continuous chi-square term model) degenerates to
   the smallest grid coefficient (predicted success 1.0) and gives zero
   leaves at both ranks -- the continuous relaxation ignores the
   quantization floor that kills the Babai path mid-tree. The published
   tables incorporate the discrete model; they remain the missing input.
   A success-per-expected-node DP retry (Lagrangian objective, discrete
   transition model) also degenerates: policies collapse to the
   deterministic Babai path (identical trial counts across the whole
   lambda sweep, zero leaves even at rank 52 where uniform shapes
   succeed), because the remaining-fraction state does not capture
   path-dependent fractional parts. Uniform empirical shapes remain
   best-known locally; the published tables remain required.
   A discrete-model DP retry (quantization floor included in the
   transition model, success-only objective) degenerates identically
   (nu at grid minimum everywhere, zero leaves at both ranks in
   36M/140M trials): the correct objective is success per expected
   node, not success alone -- with that correction the optimum is
   interior, matching the empirical grid. Uniform-shape samplers
   remain best-known locally; proper GNR tables still missing.
   Truncated-resampling variant (per-level feasibility rejection):
   completes trials at cap 1.5x elitist (1 leaf in 1.45M trials,
   verified coset vector at 1.47x elitist) but still zero leaves at
   cap elitist-1 (4.7M trials) and zero at the rank-52 validation cap
   where the plain sampler succeeds -- truncation trades overshoot
   death for deep-level infeasibility when the remaining budget falls
   below the quantization floor. Not adopted. DP-optimized radii
   (discrete model, success-per-node Lagrangian) degenerate identically:
   predicted success 10^-15..10^-106, zero leaves at both ranks, and at
   rank 52 the radii prune the target vector itself within 10^6 nodes
   (its partial curve is atypical versus the random-target model).
   Incumbent-adapted radii (previous paragraph) are the only radii that
   provably retain the target, and they do not shrink the rank-162 tree
   enough. Fixed-radius power-shape
   tables (beta load verified active in the enumerator) likewise give
   zero leaves at rank 162 at cap 1.5x elitist (0 in ~4.5M trials across
   two shapes), against 6.9% leaf rates at rank 52 for the same family:
   the pruned-sampler family is closed at rank >= 150 pending the
   published DP tables proper. Deterministic per-level
   radii pruning (cumulative bounds cap x (j/n)^alpha) also fails
   validation: at rank 52 it prunes the target vector within ~10^2
   nodes for every alpha >= 1 (power-shape radii too tight at early
   levels against actual partial growth), and at rank 162 it
   budget-stops at 6 x 10^8 nodes with nothing found. The GNR radii are
   DP-optimized against the Gram--Schmidt profile, not a power shape;
   without those tables the pruned route stays closed.

Deterministic radii pruning with incumbent-adapted radii (cumulative
bounds tau times the incumbent's own Gram--Schmidt partial-sum curve)
validates trivially at rank 52 (target survives by construction, tree
closes in ~10^2 nodes) but at rank 162 budget-stops at 6 x 10^8 nodes
for both tau = 1.25 and tau = 1.05 with nothing found (rate ~15M
nodes/s, faster than unpruned -- radii cut branches but the remaining
tree still exceeds budget). Incumbent-adapted radii therefore cut
constants, not the exponent, at this rank. Discrete-model DP retries
(success-only and success-per-node Lagrangians, quantization-aware
transitions) degenerate identically: policies collapse to the
deterministic Babai path (identical trial counts across the whole
lambda sweep, zero leaves at rank 52 where uniform shapes succeed;
predicted success 10^-15..10^-157 at rank 162), because the
remaining-fraction state does not capture path-dependent fractional
parts. Uniform empirical shapes remain best-known locally. The
published implementation (fplll 5.5 Pruner, locally patched for a
probability-underflow crash at n=162) likewise returns degenerate
tight coefficients at every target/preproc combination tried
(in-model success 10^-76..10^-92): its ratio objective is dominated
by the unreachable success probability at this radius. Pruned
enumeration remains closed at rank >= 150 pending a correct DP
implementation of the published formulation, not a patched optimizer
call. The
published implementation itself (fplll 5.5 Pruner, double and MPFR
instantiations) throws NaN in its target function at n=162 on both the
true and synthetic geometric GS profiles at every parameter combination
tried, so the tables are also unavailable locally at this dimension --
a tooling limitation on top of the theory gap. Discrete-model
DP with Dirichlet target increments and success-per-node Lagrangian
validates at rank 52 (all lambda retain the target; loosest policies
find it in ~60--5336 nodes vs 1.8M unpruned on the seeded frame) but at
rank 162 its predicted success underflows to ~10^-158 and the hunt
reduces to the unpruned tree (600M-node budget-stop, no find): the DP
cannot distinguish policies when every value is exponentially tiny.
Pruned route remains closed pending published tables proper. The
corresponding DP radii (adaptive cumulative bounds, log-success vs
log-node Lagrangian) likewise budget-stop at 6 x 10^8 nodes with
nothing found at rank 162 (in-model predicted success 0.02--0.4):
the model/reality gap persists through every formulation tried here,
and incumbent-adapted radii remain the only validated retaining form.
Combined DP-plus-incumbent radii (elementwise max bounds, guaranteeing
retention) likewise reduce to loose bounds at rank 162 (predicted
success underflows; hunt budget-stops at 6 x 10^8 nodes with nothing
found): every DP formulation tried here either prunes the target,
degenerates to the Babai path, or loosens to the unpruned tree.
Log-space reformulation (success carried as a log-probability with
analytic Beta-quantile transitions, superseding the underflow-driven
degeneracies of the linear-space DP above; the earlier sampler and
radii losses stand) is calibrated at rank 52: over a 24-lattice
ensemble, measured retention matches prediction (12/24 retained at
predicted mean 0.56; 1/24 at predicted 0.03), once a float-tolerance
artifact in the retention check is fixed. A state-independent variant
(scalar per-level bounds, ball-volume level costs, quantization-floored
increments) over-retains conservatively at its loosest setting tested
(22/24) and shows a genuine node win at rank 52: on both gated seeds,
pruned enumeration found a vector at least as short as the bench vector
within budget where unpruned enumeration budget-stopped, with roughly
4--5x fewer nodes on the paired seed. At the target rank-162 elitist
frame the same formulation predicts success of a few percent per tree
of roughly e^163 nodes (ball-volume estimate), and a 6 x 10^8-node hunt
accordingly budget-stops with nothing found: correctly implemented
cylinder pruning is measured insufficient at this radius and profile.
The lever for higher ranks is therefore the frame profile (the radius
ratio), not the bound shape. BKZ polish does not move the profile at
these block sizes: in-house BKZ tours degrade the volume prediction
(by 12 to 27 nats; one frame determinant-invalid), and a production
BKZ-40 single tour leaves it unchanged (+0.7 nats, determinant exact,
no descent row) -- the bench-tour elitist frame is already at local
BKZ profile equivalence. A BKZ-60 single tour ran over six hours
wall (about two hours CPU under load) with no output and was
abandoned; at that block size the polish cost itself exceeds any
plausible profile gain here, and the BKZ-40 measurement above stands
as the production-polish verdict. On the landed FLINT LLL frame
for the rank-408 catalog lattice, MPFR BKZ-40 improves the minimum
row only to norm 3.06e6 (Smith final 90963, his L2 checkpoint
~354000), and the slice-volume enumeration estimate at his cap
falls only from 10^715 (LLL frame) to 10^699 — roughly 690 orders
of magnitude of Gram–Schmidt flattening separate our frames from
enumeration-feasible ones. Rotation-weighted enumeration
(manuscript item: Fourier-mode weights on Gram–Schmidt directions)
is degenerate for prime conductors: Parseval over the complete
mode set forces Σ_j|v̂_j(k)|²=1 at every frequency, so the product
objective is maximized at uniform weights — measured node counts
confirm (160M weighted vs 164M unweighted nodes to exhaust at the
rank-52 cap), and the manuscript's gains are negacyclic-specific. Two sandboxed oracle consultations
(pure-math queries on prime cyclotomic ideals) fix the scale: for a
prime ideal of norm p in Q(ζ_ℓ), ‖α‖²_emb = ℓ‖α‖²_coef − (Tr α)²
exactly, covolumes are p (coefficient) and p·ℓ^{(ℓ−2)/2}
(embedding), and λ₁(coef)/λ₁(emb) is determined up to a factor √2
across primes above p (verified on posted vectors, saturating the
lower bound ℓ^{-1/2}). Further, a growing factor above the Gaussian
heuristic is impossible for prime ideals: λ₁ ≤ (√2+o(1))·GH
universally, successive minima stay within a constant factor of λ₁
(cyclotomic symmetry suppresses skewness), and the norm constraint
gives a matching-order lower bound p^{1/n}. Consequence: at catalog
dimensions where posted norms sit one to two orders of magnitude
above GH, drastically shorter vectors are guaranteed to exist; the
open problem is purely reduction quality (frame profile), not
existence or metric choice. Rejected by measurement or derivation:
Galois-orbit descent (posted vectors are orbit-optimal),
ring-multiple descent (quotients are non-integral), sublattice
restriction (covolume), adapted-frame reduction (pathological
profile), and embedding-balance (no signature in posted vectors).
The slice-volume enumeration estimate (direct profile sum) reproduces
exhaustive closure counts at ranks 52/58/60 to within 0.01 dex, and
its geometric-profile closed form to within 0.5 dex from profile
summary statistics alone; it is therefore a validated feasibility
estimator for enumeration on candidate frames at higher ranks. A
further oracle consultation on symmetry-forced profiles, verified
locally at small conductor and on posted vectors, gives: cyclotomic
ideal lattices are exactly well-rounded in the embedding metric
(all successive minima equal; verified at ℓ=5: embedding minima
5.099,5.099,5.099,5.099 vs coefficient minima spreading
2.449→3.162), because the Galois action is irreducible over Q even
though no irreducible real cyclic action exists above dimension 2.
Galois orbits of shortest elements can leave the ideal entirely
(verified on posted dim-408 vectors: all Galois images fail lattice
membership), multiplication orbits always span (condition number
~10³ on the tested posted vector), and symmetry gives no universal
LLL Gram–Schmidt slope improvement. Well-roundedness, semistability,
and conditioning are three distinct properties; only the first two
come from symmetry. Locally at ℓ=5 this is sharp: embedding
successive minima are all equal (5.099) while the LLL Gram–Schmidt
profile spreads 85x (1.27, 1.70, 1.95, 108.6), and oracle analysis
shows the spread can grow exponentially in dimension even at δ=1
with absolutely irreducible symmetry; only prefix products are
symmetry-constrained. Tensor powers concentrate rigorously: for
Λ^{⊗k}, every fixed-index successive minimum has normalized limit
α(Λ)=inf_k λ₁(Λ^{⊗k})^{1/k} and every fixed interior quantile has
limit β(Λ) (a determinant/geometric-mean quantity, α≤β in general,
α=β=λ₁ in the well-rounded case), with tails exponentially small;
entangled tensors can be strictly shorter than every pure tensor
(verified examples), so pure-tensor restriction is not always
lossless, and neither constant is determined by the successive
minima list of Λ alone. Residue relations Σa_iω^i=0 mod 𝔭 obey the
character-sum count N(B) = (2B+1)^{n}/p + O(1) (verified by brute
force at small conductor: counts match the main term within 1 at
every height, first nonzero relations appear exactly at the
heuristic threshold height (ρ−1)/2, ρ=p^{1/n}), and rational
irreducibility bounds every prefix product of Gram–Schmidt lengths
below by det^{k/n} (semistability) while individual lengths and
even the extremal spread (Θ_δ((δ−1/4)^{−(n−1)/2})) remain
exponentially free. Tensor-power descent was implemented and tested
at rank 96 (alternating minimization over rank-3 tensors in Λ⊗Λ
from an LLL pool): entangled tensors reach 0.42x the pure-tensor
minimum norm squared, confirming an entanglement gap in the
coefficient metric, but purification back to coefficient vectors
(dual-slice contractions and ray-CVP along singular directions)
recovers only pool vectors — the contraction step, not tensor
existence, is the obstruction. At the landed FLINT LLL frame for
the rank-408 catalog lattice, coefficient BKZ-40 (fplll double)
aborts in a Babai loop and embedding BKZ-40 (2 loops, jittered
Cholesky scaling) maps back worse than its input frame
(2.32e13 vs 1.84e13 squared) — implementation losses dominate at
this block size; MPFR-precision BKZ is the pending control. Bench
tours in this configuration never reduce (prep-stage frames have
4080-bit entries that overflow the double GS worker). From the
FLINT LLL frame, iterated bench tours (900s each, warm-started)
descend 1.84e13 → 9.38e12 (BKZ-40 MPFR) → 1.70e12 → 7.27e11 →
5.15e11 → 3.20e11 → 2.22e11 → 1.67e11 → 1.58e11 in squared length,
with per-iteration gains decelerating 5.5x → 1.06x; the chain
approaches but does not reach the L2-class checkpoint (~1.25e11)
that the rival engine reports in tens of seconds. Oracle contraction bounds close the
question: the minimum dual contraction satisfies m₊ ≥ λ₁(Λ) always
(with m₊ = F·λ₁(D*)/√r exactly at flat spectra), entangled descent
(‖w‖ < λ₁²) requires γ_r > √r and is impossible for tensor rank
r ≤ 43 by known Hermite bounds (Kitaoka regime), and near-subspace
search with tolerance below the projected lattice minimum provably
recovers only the ambient minimum. The measured rank-3 gain was
relative to pool pure tensors, not to λ₁².

## 6. Open mathematical questions

- Uniform complexity (in field degree) for minimizing `delta` over
  `P^1(F)` for binary Hermitian forms; projective Hermite constants beyond
  imaginary quadratic fields of small discriminant.
- Classical complexity of elementary-modification search without a
  Gaussian oracle.
- Enumeration tree exponents at `rho < 1` for LLL-profiled bases at
  `n = 200--400` (expected node counts, pruning success probabilities) --
  requested from the maths oracle in textbook form; operational forms were
  declined, so the derivation is left to the standard literature
  (Gama--Nguyen--Regev pruning heuristics) and local measurement.
