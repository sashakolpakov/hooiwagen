# Gaussian proposal cost and rounded columns on the written degree-512 Gram

The original rank-1,024 public Gram certifies **fewer than 3.066 expected scalar-Klein proposals** at squared width 3,400. The proof uses its written basis directly. Separately, coordinatewise integer rounding of the triangular vectors used in the certificate produced 26 public words of squared length six. All 26 passed the hidden target check. Neither operation required another LLL call. The earlier fixed-stack failure and 120-second LLL timeout remain recorded. [Gaussian sampler argument](../UNIFORM_COSET_GAUSSIAN_PRECISION.md) · [Earlier LLL retry](../odd-graph-512-lll/stack-retry/RESULTS.md)

## What the product certifies

For squared Gram–Schmidt lengths $d_i$ and squared width $S$, write $R(S)=\prod_i\sum_{z\in\mathbb Z}\exp(-\pi S z^2/d_i)$. On a unimodular lattice this bounds the expected rejection trials, so $1/R(S)$ bounds the success probability of a trial from below. With $b=6$ and $S=200\lceil\log_2(112(D+1))\rceil$, the rank-1,024 enclosure is
\[
  1.61615305604<\log_2 R(3400)<1.61615305617,\qquad
  3.06556513009<R(3400)<3.06556513036 .
\]
The guaranteed acceptance probability exceeds 0.32620412794. For all nine completed lower-dimensional reduced bases, $0<R(S)-1<1.26\cdot10^{-274}$. These are proposal counts at wide widths, with $S>D$ on every listed input. No Gaussian samples or moment estimates were generated. The bound alone supplies no asymptotic narrow-sampling algorithm or practical shell readout. [All interval endpoints](../../../../code/research-audits/cm-packet-audit/klein-basis-overhead/acquire.json)

For the deterministic dual enumeration bound, let $F(S)=(D+1)e^{6\pi S}R(S)$. The last column encloses the global minimum of its base-two logarithm to within 0.00001 of the displayed rounded value. Optimizing this particular upper bound on rank 1,024 still gives a ceiling near $2^{1343}$. This does not provide a lower bound on the actual visited nodes. [Dual triangular enumeration](../../../DUAL_TRIANGULAR_SHELL_COST.md)

| Basis | Dimension | Sampling S | Certified upper bound for R(S)−1 | Trial S for minimizing F | Optimized log₂ F |
|---|---:|---:|---:|---:|---:|
| Original written, degree 512 | 1,024 | 3,400 | 2.065566 | 12.3071036 | 1342.98330 |
| Fresh 16, …1601 | 32 | 2,400 | 4.74e−819 | 0.6084990 | 36.15126 |
| Fresh 16, …1602 | 32 | 2,400 | 7.53e−1260 | 0.6271471 | 35.02693 |
| Fresh 16, …1603 | 32 | 2,400 | 4.74e−819 | 0.5954967 | 36.57900 |
| Fresh 32, …3201 | 64 | 2,600 | 9.72e−296 | 0.8626392 | 64.91512 |
| Fresh 32, …3202 | 64 | 2,600 | 3.30e−456 | 0.8938757 | 61.18911 |
| Fresh 32, …3203 | 64 | 2,600 | 1.26e−274 | 0.8962296 | 63.64861 |
| Prior 16, p=11 | 32 | 2,400 | 6.73e−1637 | 0.6412023 | 34.74302 |
| Prior 16, p=3 | 32 | 2,400 | 7.85e−1637 | 0.6191973 | 35.29409 |
| Prior 32, p=3 | 64 | 2,600 | 3.03e−375 | 0.8907271 | 62.85724 |

### Exact comparisons behind the numerical enclosures

An upper triangular trial matrix $T/2^{36}$ with exact unit diagonal gives rational energy bounds $u_i=T_i^tGT_i/2^{72}\ge d_i$. Floating Cholesky proposed $T$. The verifier uses the stored integer matrix and evaluates every energy with FLINT integer arithmetic. With $P=\prod_i u_i$, Hadamard gives $1\le\det G\le P<2$ for each positive definite integer Gram, hence $\det G=1$ and $u_i/P\le d_i\le u_i$. On the large Gram $P-1<2.26\cdot10^{-11}$. This controls every pivot without needing exact fractions for all leading principal determinants.

The scalar sum is increasing in $d_i$. The verifier bounds its logarithm at both endpoints, uses the one-dimensional Poisson identity when $S/d_i<1$, sums through $|z|=12$, and bounds the omitted positive tail by a geometric series. It uses 240-bit Arb intervals and log1p to preserve the very small positive differences in the table. For optimization a floating search proposes a rational center. Convexity of $\log F(S)$ follows from log-convexity of Laplace transforms. Two rigorously higher endpoint values trap a global minimizer. Secants then bound its value from below by twice the central value minus the larger endpoint value. The rank-1,024 minimizer lies in (12.3058728,12.3083344) and its base-two log cost lies in (1342.98329935,1342.98330116).

All ten acquisitions and all ten independent saved-witness verifications completed; there were no timeouts. Rank 1,024 took 6.74 seconds including witness construction and compression and 2.08 seconds to reverify. Each smaller case finished within 0.86 seconds. The witness verifier requires the existing public Grams, python-flint, NumPy and SciPy. Run the single-case verification path directly to avoid overwriting the archived batch ledger. [Verifier](../../../../code/research-audits/cm-packet-audit/klein-basis-overhead/check.py) · [Saved-witness replay](../../../../code/research-audits/cm-packet-audit/klein-basis-overhead/verify.json)

## Post hoc public-column diagnostic

Each rule generated exactly 1,024 columns. Every energy was computed in the written Gram before comparing to the sealed native sublattice. Target membership is exact. The native first track vanishes modulo three and the binary graph condition is preserved on division by three. Every proposed column is primitive in the written basis; membership therefore meets the one-word theorem's alternative hypothesis. [One-word recovery theorem](../../../ODD_GRAPH_WEAK_WORD.md)

| Proposal | Words in 3A | Cheapest public squared energy | Cheapest words in 3A / tied cheapest words |
|---|---:|---:|---:|
| Original input basis columns | 6 | 48 | 3 / 3 |
| Nearest-integer rounding of $T_i/2^{36}$, ties to even | 73 | 6 | 26 / 26 |
| Clear the dyadic denominator and divide by the entire coordinate gcd | 0 | 5,428 | 0 / 1 |

The original diagonal's nearest-rank 0, 10, 25, 50, 75, 90 and 100 percentiles were 48, 1,574, 2,534, 4,058, 6,414, 9,630 and 26,600. Three raw hits had energy 48 and three had energy 54. The 26 energy-six rounded columns are independent, since the entire rounded matrix is upper triangular with unit diagonal. Opening the native scramble shows **all 26 are coordinate axes on the second track**. Their signed rotations therefore stay on a single track. One qualifying word suffices for the theorem's two-component completion, but the accepted inputs alone do not exhibit an independently discovered full frame. This fixed seed still lacks a certified parent minimum; six is a verified upper bound. These are post hoc checks on one three-pass scramble. No acceptance frequency or uniform guarantee for hidden presentations follows. The three-list check took 2.19 seconds. [Column checker](../../../../code/research-audits/cm-packet-audit/klein-basis-overhead/column_check.py) · [All 3,072 energies and memberships](../../../../code/research-audits/cm-packet-audit/klein-basis-overhead/posthoc-columns.json) · [Axis locations](../../../../code/research-audits/cm-packet-audit/klein-basis-overhead/posthoc-minimum-axis-locations.json)

A separate post hoc check found that all six original raw hits and all 73 rounded hits had **exactly zero** integral first track. The first cheapest raw word (column 514, energy 48) and first cheapest rounded word (column 615, energy 6) were each passed alone to an explicit public $(G,J,z)$ calculation. The original archived LLL input supplied only $G$, so the audit first supplied the matching integral scalar marking $J$ from the construction in the same coordinates and verified $J^tGJ=G$. For each word, its 512 successive rotations modulo three span a 512-dimensional, stable, totally isotropic subspace $W$. The resulting full integer preimage has the explicit generators $[3I\mid\operatorname{lift}(W)]$. A separate native check showed all these generators in $3A$; both spaces have index $3^{512}$, proving equality. These two actual acquisitions took 4.67 seconds combined. No dimension-1,024 root search ran. [Post hoc proposal hashes and track counts](../../../../code/research-audits/cm-packet-audit/klein-basis-overhead/posthoc-first-track-leakage.json) · [Public-orbit source](../../../../code/research-audits/cm-packet-audit/klein-basis-overhead/public_orbit_check.py) · [Orbit ranks and validation](../../../../code/research-audits/cm-packet-audit/klein-basis-overhead/posthoc-public-orbit.json) · [Three fresh presentations](../rounded-gs-scramble-holdout/RESULTS.md)

**Later exact shell certificate and completion.** The original degree-512 parent has now been proved to have squared minimum six and exactly 2,048 signed minimizers. Thus the 26 energy-six rounded proposals above are confirmed parent minima. A subsequent frozen test used just the first of them, public column 615, with the written Gram and marking. Basis column 72 supplied a projected lift of energy six, and the two cyclotomic orbits gave the entire shortest shell in the public coordinates. The three later scrambled holdout presentations represent the same parent, regardless of their differing proposal outcomes. [Independent parent certificate](../../odd-graph-block-distance/PARTITION_CHECK.md) · [Public full-frame replay](../odd-graph-512-public-frame/RESULTS.md)
