# Selecting moduli from conditional divisor credits

[Local residue alphabets](ACTIVE_MODULUS_LOCAL_ALPHABETS.md) price a joint product before building its residue table. A later product can fit the width budget after earlier products fail.

Take a paid physical prefix source with nonnegative weight \(W\). Each record's additive integer mismatch is \(\Delta\), bounded by \(|\Delta|\le H\), and \(\Delta=0\) is the original native test on that record. A candidate raw carry can be part of the record. Start with distinct written primes \(\ell_j\) whose total product exceeds \(H\), and let \(b_j=\mathbf 1_{\ell_j\mid\Delta}\). The method uses individual conditional reports, so a failed exchangeable pass-count fit can still leave information about which primes to use next. [Pass-count fit](BALANCED_RESIDUE_POWER_ENVELOPE.md)

## Conditional factor credit and weighted defects

For a set of actively imposed reports \(S\), write
\[
                 M_S=\sum W\prod_{i\in S} b_i .
\]
Every genuine record survives every \(S\). A next-report price \(M_{S+j}\) is the same physical transfer with one additional modulus. If \(M_{S+j}=M_S\), then all its positive-weight records already pass \(j\). Call \(C\) the union of \(S\) and these exact implied reports. The product \(P_C=\prod_{j\in C}\ell_j\) can be counted in all arithmetic bounds. No counter for the implied factors is needed when preparing the \(S\)-conditioned source. If \(P_C>H\), that source contains only genuine records. If \(M_S=0\), the original source contains no positive-weight genuine record.

Let \(J\) be the remaining candidate reports and \(d_j=M_S-M_{S+j}\). For any possible foreign pass set \(R\subseteq J\),
\[
                           \prod_{j\in R}\ell_j\le H/P_C.
\]
Choose nonnegative rational \(\lambda_j\) with \(\sum_{j\notin R}\lambda_j\ge1\) for every such foreign set. Then
\[
           F=\prod_{i\in S}b_i\left(1-\sum_{j\in J}\lambda_j(1-b_j)\right)
\]
equals one on genuine records and is nonpositive on all others. It has exact measured value \(M_S-\sum_j\lambda_jd_j\). A positive value gives an original word by signed prefix descent. Sampling the unweighted conditional source instead has native probability at least \(1-\sum_j\lambda_jd_j/M_S\). In particular a cheap exact inequality can be enough even when the total signed value is small.

One choice is \(\lambda_j=1\) on a chosen set \(T\) with \(P_C\prod_{j\in T}\ell_j>H\). Choosing the cheapest such \(T\) minimizes \(\sum_{j\in T}d_j\). A second choice assigns equal fractional weights to all remaining candidates using a bound on how many a foreign record can pass. Their positive combinations use only the \(|S|+1\)-report prices. Individual factors may be much smaller than the product whose divisibility would give exact readout.

### An input-sized linear program for the weights

Use floor-log credits at an integer precision \(A\ge1\). Set
\[
            a_j=\lfloor A\log_2\ell_j\rfloor,\qquad
            h=\left\lfloor A\log_2(H/P_C)\right\rfloor .
\]
Compute them by integer power and comparison. Every foreign pass set has \(\sum_{j\in R}a_j\le h\). The relaxed constraint is sound for this whole knapsack, even if it also admits additional subsets.

The usual layered knapsack graph has skip arcs of value zero and pass arcs of value \(\lambda_j\). It has \(O(|J|(1+h))\) vertices. Require a potential of zero at its start, increasing by at least the arc value along every arc, and at most \(\sum_j\lambda_j-1\) at all terminals. These linear constraints are equivalent to the pass-set conditions on the relaxed budget. Optimize \(\sum_j\lambda_j d_j\) with \(0\le\lambda_j\le1\). Clipping larger nonnegative feasible weights at one preserves all the omission inequalities. If rounding admits the all-passing pattern, the weighted constraints are infeasible and the exact cardinality test below remains available. Increasing the integer precision tests sharper relaxations at explicitly charged sizes, with no guarantee that a given distinguishing margin survives the rounding.

The complete linear program costs polynomial time in the number of primes, \(A\log H\), and the written bit lengths. A failed unrounded linear test means the observed normalized marginal report vector is compatible with a distribution on the allowed foreign sets. This follows by convex separation from their down-closed convex hull inside the cube. Any negative coefficient of a separating report can be set to zero, since the hull is down-closed and the observed probabilities are nonnegative. Rescale the resulting positive gap in missed weight to one. The same interpretation applies to the relaxed set for a rounded test.

## Failed tests buy a measured reduction

Let \(r_S\) be the maximum number of remaining primes a foreign record could pass under the product bound \(H/P_C\). Compute it from the smallest remaining primes. With \(N\) the unknown native mass and \(\rho_S=r_S/|J|\), the mean of the \(M_{S+j}\) satisfies
\[
                           \overline M_S\le N+\rho_S(M_S-N).
\]
If \(\overline M_S>\rho_S M_S\), equal weights \(1/(|J|-r_S)\) already give a positive signed certificate. These weights are always available using the exact cardinality bound, including when the rounded knapsack test abstains. Otherwise the cheapest next prime gives \(M_{S+j}\le\rho_S M_S\). Select it and repeat. A zero next mass certifies emptiness under the original covered source.

After \(k\) failed rounds, the live mass is at most \(M_\varnothing (r_0)_k/(L)_k\), where \(r_0\) is the root maximum possible count, \(L\) is the bank size and the products are falling factorials. After \(i\) rounds the number of credited factors is at least \(i\). With \(c\) factors credited the ratio is at most \((r_0-c)/(L-c)\), which gives the displayed bound. If every present native record weighs at least a supplied \(w_*>0\), a live mass below \(w_*\) certifies absence. Thus the first \(k\) for which the falling-factorial bound drops below \(w_*\) pays for a sound stopping rule. The ratio \(M_\varnothing/w_*\) need not allow a polylogarithmic \(k\).

With depth cap \(k\), at most \(O(kL)\) individual root terms along the selected path are measured. Each uses a counter bounded by \((\max\ell_j)^{k+1}\). The chosen witness is evaluated on all charged digit-prefix tests, with no refit. One can additionally price all pairs \(M_{S+i+j}\) to test which extensions would inherit useful free factors before choosing one. This raises the number of tests per stage to \(O(L^2)\) and the maximal active degree by one. Splitting into written physical mark bins lets the selected factors vary by bin. All inspected, failed and empty bins must be charged. The same operation can run a bounded search over many small sets \(S\) when a single greedy path may miss an implication.

## Limit of adaptive low-degree pass reports

Fix any panel of \(L>d\) distinct primes at most \(Q\), with \(Q^d\le H\). For \(S\) of size at most \(d\) use the nonzero mismatch \(\Delta_S=\prod_{i\in S}\ell_i\), whose bank pass pattern is exactly \(S\). Put
\[
                  c_S=(-1)^{d-|S|}
                         \binom{L-|S|-1}{d-|S|}.
\]
Truncated Boolean Möbius inversion gives \(\sum_{S\supseteq I}c_S=1\) for \(|I|\le d\). For example, descending cardinality solves the triangular equations for these upper sums, and the alternating partial binomial sum gives the displayed coefficient.

The positive tape consisting of one unit at zero and \(-c_S\) units at the negative coefficients has the same moments of every conjunction \(\prod_{i\in I}b_i\), \(|I|\le d\), as the entirely foreign tape with the positive coefficients. The total mass has a bound \((2L)^{O(d)}\). This equivalence survives adaptive query choices, conditional-defect tests and fitted weights whose priced terms still use at most \(d\) reports in total. It is stronger than matching only the moments of the total pass count.

The construction can also match a paid bounded degree of raw powers. In each pattern choose \(u+1\) distinct mismatches \(P_S v_j\), where \(v_j\) is coprime to the panel and the values fit the range. Interpolation at zero replaces that pattern atom by signed rational masses reproducing raw powers through \(u\) at zero. Apply the Boolean coefficients to these signed masses, then separate positive and negative parts. This matches all mixed tests \(\Delta^j\prod_{i\in I}b_i\) for \(j\le u\), \(|I|\le d\). It uses neither conditioning on physical coordinates nor the rest of a source's geometry.

An unchanged uniform source on \(\Delta=0,1,\ldots,H\) gives a simultaneous obstruction for adaptive choices from all primes up to \(Q\). For each pattern of size at most \(d\), put corrections at mismatch values \(P_S q\), where \(q>Q\) is prime. Each such value has the intended pattern. The elementary lower bound \(\pi(x)\gg x/\log x\) supplies enough distinct values for the negative corrections when \(H/(Q^{2d+1}\log H)\) grows without bound. Each negative correction needs at most \(Q^d\) sites of the uniform source. Remove the native unit and apply the corrections, keeping the result nonnegative. One entirely foreign alternative then matches every degree-\(d\) report for the full panel, including all smaller banks chosen after pricing.

For the weighted linear test alone, condition this uniform source on active product \(P\), and set \(m=\lfloor H/P\rfloor\). An unused prime \(q\) has conditional pass probability at most \(1/q+1/(m+1)\). Every pass set of size at most \(\lfloor\log m/\log Q\rfloor\) is allowed by the remaining height bound. Their convex hull contains the cube vectors whose coordinate sum is at most that size. Therefore the weighted linear test cannot separate whenever the sum of the marginal upper bounds lies below that capacity. It also earns no implied factors, since the surviving mismatch \(P\) passes none of the unused primes. For \(\log H=\Theta(n)\) and polylogarithmic \(\log Q\) and active depth, these conditions eventually hold. This is an obstruction for the score-source model, without an assumption that such a uniform interval is supplied on the first native shell.

## Native finite checks

The same balanced synchronized source is measured by explicit scans of its finite grade records. Exact implication and positivity decisions use rational arithmetic. The finite code uses a floating-point LP only to propose weights and checks the resulting rational omission constraints and signed value exactly. The general proof uses the compact rational knapsack program above.

- At \(n=16,p=641,\omega=160,B=4\), the degree-one balanced fit has three first-digit bins. Price all bins with the bank \(2,3,5\) and range \(H=11\). In the selected \(f_0=0\) bin the equal-weight degree-one certificate fails. Input weighting selects \(\lambda_3=\lambda_5=1\) and \(\lambda_2=0\). This gives a certified native probability of .210111, with actual .395988. The two supporting terms use separate counters of sizes three and five, while the product fifteen enters only the proof. All 16 queried root terms across the three bins are charged. Signed descent gives a native word after 35 physical prefix prices.
- At \(n=16,p=1153,\omega=194,B=4\), scan all 29 attained bins of the first three physical digits with degree-zero allocation weight and bank \(2,3,5,7,11\). Eleven give a certificate. The selected \((0,-1,-1)\) bin retains actively imposed factors \(5,11\). Its other three pass reports are exact consequences on the positive conditional source. Thus the source needs only the active modulus \(55\). Its implied divisor product \(2310\) exceeds \(H=363\). The measured preparation is entirely native. It uses 309 root terms across all bins and 16 prefix prices on the chosen bin. The acquisition queries include the pair of imposed factors along with individual implied factors.
- The degree-zero root at \(n=16,p=47809,\omega=21588,B=8\) still needs degree five under this restricted bank and greedy rule. It buys the explicit sequence \(11,7,5,3\), then one separate report at \(2\). The scan pays 16 distinct root terms and 24 prefix prices. The active source before the last term has true mass .573736. This is a measured failure of earlier stages on a low-purity root.
- On the native input \(n=16,p=65537,\omega=2\), the 32,768 physical grade-19 words with \(f_{15}=2\) and every lower digit \(\pm1\) realize each even mismatch in \([-32768,32766]\) once at carry one. All have a fixed balanced allocation into grades ten and nine. Exactly one word is native. For bank \(3,5,7,11,13,17\), the code removes that unit and applies the degree-three truncated correction above, with negative units on distinct existing physical words in each pattern. The result is nonnegative and entirely foreign. All 42 report moments through degree three agree exactly. Degree four exposes a difference. This example concerns an attained exact physical grade above the shortest grade.

Separate native enumeration verifies the lifted words and excludes lower positive grades at the three readout fixtures. These examples test the selection rule and the failure boundary. They use finite path tables and give no timing comparison or general bound forcing small depth. [Exact replay](../code/experiments/adaptive_residue_factor_credit.py)
