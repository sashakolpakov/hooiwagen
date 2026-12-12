# Preparing midpoint differences before the native filter

Fix an integer guide \(g\), a positive trial squared energy \(B\), and integer half caps \(E_L,E_R\). An allowed pair has \(x_i\in\{\lfloor g_i/2\rfloor,\lceil g_i/2\rceil\}\), \(f=x-y\), \(q(f)=B\), \(q(x)\le E_L\), and \(q(y)\le E_R\). The original native condition is \(\sigma(f)=0\). This preparation first removes redundant choices of \(x\) while retaining every represented physical difference. The original native filter can then run on that smaller source. [Canonical integral join](CANONICAL_MIDPOINT_PAIR_JOIN.md) · [Signed count on paired paths](MIDPOINT_ROUNDING_CONCENTRATION.md#signed-readings-on-the-entire-rounding-cube)

## Prepare each physical difference exactly once with one odd magnitude

Let \(u\) be the coordinatewise endpoint of least absolute value. An even guide entry is fixed. At an odd entry \(i\), the other endpoint is \(u_i+\operatorname{sgn}(g_i)\). Switching there costs \(|g_i|\) in left energy and saves
\[
       s_i(f_i)=2\operatorname{sgn}(g_i) f_i-|g_i|
\]
in right energy. If \(q(u)>E_L\), the guide is empty. Discard switches with nonpositive saving when solving feasibility, since dropping one both lowers the left cost and cannot raise the right cost.

Suppose all odd entries have one absolute magnitude \(a\), and put \(k=\lfloor(E_L-q(u))/a\rfloor\). If \(k=0\), test only \(x=u\). Otherwise the best right completion uses up to \(k\) largest positive savings. Ties can be resolved in physical order. This proves coverage without knowing \(f\). It also gives a disjoint partition of projected words that can be counted by a small resource transfer.

- If fewer than \(k\) savings are positive, use cutoff zero. The total minimum right energy is \(\sum_i ((u_i-f_i)^2-(s_i)_+)\), with saving zero at fixed sites. Count the positive savings and impose the strict cutoff.
- Otherwise guess the value \(t>0\) of the \(k\)-th largest saving. This guess is unique as a value even when the site is tied. Count the numbers strictly above and at least \(t\), demanding \(\#\{s_i>t\}<k\le\#\{s_i\ge t\}\). Impose the additive cost bound
  \[
  \sum_i\bigl((u_i-f_i)^2-(s_i-t)_+\bigr)\le E_R+kt.
  \]
  This includes exactly the tied and strict choices that can complete through the two original half caps.

Every local cost above is nonnegative. Retain one energy counter for \(q(f)\), one for the adjusted cost, and at most two small counting counters. There are at most \(2\lfloor\sqrt B\rfloor+1\) positive cutoff values. Bounds on affordable \(u_i\) and \(f_i\) make all these counters polynomial in \(n,B,E_L,E_R\), with no dependence on the prime size. All branch counts use the actual integer digit alphabet and upper and lower comparisons, including cutoff ties. If all entries are even, only the fixed endpoint is used.

Suffix counts give exact rank and unrank of the union by cutoff arm and then by physical digits. Each word appears in exactly one arm, so an index erases reversibly from its decoded word. This prepares a uniform pure state on the distinct feasible \(f\) to the requested synthesis precision. The best allocation is then a reversible function of \(f\) and can be attached or erased. An additive Fourier phase or an arbitrary factored digit mark multiplies these transitions without adding a native residue register. To mark the actual chosen bits at a cutoff tie, additionally select the last chosen site and count the ties in the appropriate physical prefix. Its value and site are uniquely determined by \(f\), and the additional controls are polynomial. At cutoff zero every positive switch is chosen.

If \(N\) words survive this physical preparation and \(M\) pass the original prime, the initial native probability is exactly \(M/N\). Given a controlled native test, amplification costs on the order of \(\sqrt{N/M}\) preparation and verification calls when \(M>0\). A capped search uses the \(M=1\) cost to test occupancy with bounded error without a supplied value of \(M\). The resource transfer controls the cost of each preparation. It leaves the native probability as a separate factor, and a small transfer width alone does not bound this factor.

## Prepare and erase class count choices for arbitrary guides

Group the odd sites by \(|g_i|\). For each class, fix a number of switches and take its largest savings, breaking ties in physical order. This is a minimum-right assignment for those class totals and preserves the entire feasible projected set. Drop nonpositive switches first if optimizing feasibility. One may also keep them in the canonical class count choices as long as every resulting pair still passes the actual caps.

Process the classes consecutively. At each class choose either no switch or the value and physical index of the last chosen site in the saving order. At the chosen site verify that its saving has that value. Select the other sites by comparison, then forget that class's control before moving to the next. There are \(O(n(1+\sqrt B))\) choices open at a time, since the saving range per class has that size even if the guide height is large. The global counters are the two half energies and difference energy. Thus counting these canonical pairs and preparing them uniformly have polynomial resource cost in the numerical caps. Several class count vectors can give a canonical pair for the same \(f\). Each vector gives at most one pair, and its controls can be reconstructed from the physical pair to erase the control register.

Let \(t(f)\) be the number of feasible canonical pairs for \(f\), and let \(T_j=\sum_f t(f)^j\). Given \(f\), sort the savings in each class and tabulate its two energies for each count. Joining the classes by the two energy counters computes \(t(f)\), and ranks or unranks the compatible count choices, in polynomial time. On the uniform canonical-pair state, a controlled acceptance with amplitude \(1/\sqrt{t(f)}\) makes every feasible difference have equal weight. The normalized conditional count-choice superposition can be erased by its inverse two-counter preparation using the known \(f\). The heralding probability for this conversion is \(|\{f:t(f)>0\}|/T_1\).

The input can certify a bound on the conversion cost before producing any \(f\). Use two synchronized copies of the canonical allocation transfer with the same physical difference digit on each transition. Their two local controls and their four half-energy counters remain separate. This prices \(T_2\) exactly without a residue register. Cauchy–Schwarz gives
\[
        \frac{|\{f:t(f)>0\}|}{T_1}\ge \frac{T_1}{T_2}
\]
when \(T_1>0\). Thus the overlap cost can be charged from an actual measured statistic instead of the product of the worst class sizes. A failed bound is detectable, but does not imply an original native cut. The one-class construction above avoids the conversion cost altogether.

## Finite cost and remaining selection

At \((n,p,\omega)=(16,4166689,3129791)\), use the strict improvement grade 14 from the input LLL incumbent 15 and half caps 7. The first four guide orbits have one odd magnitude each. The exact physical-count transfer across all cutoff arms has peak width 537 in every guide. The winning fourth guide uses 12,139 prefix-state visits and 84,973 transition tests. It contains 6,052,466 distinct feasible differences and one genuine native difference, independently checked by an original residue join. The original paired proposal has 25,873,876 paths through those same caps and grade. The smaller projected proposal has about 4.28 times the native probability here, leaving amplification alone with a large cost. The exact cap and count construction is also checked against direct finite enumeration for nonunit common odd magnitude and the zero-switch case. [Preparation replay](../code/experiments/projected_midpoint_preparation.py)

For exact native readout, the same input also admits an independently priced terminal-block deferral, including the three empty guide attempts. That route still uses residue-indexed prefixes and recovers the physical pair directly. An obstruction for such tables applies even on dense shells with a unique native difference. [Deferred exact join](PAIRED_RESIDUE_INTERVAL_FILTERS.md) · [Width obstruction](ROUNDING_BUCKET_WIDTH.md)

A correction box attached to the projected source can raise the native mass without enlarging its counter table. [Midpoint displacement aperture](MIDPOINT_DISPLACEMENT_APERTURE.md)
