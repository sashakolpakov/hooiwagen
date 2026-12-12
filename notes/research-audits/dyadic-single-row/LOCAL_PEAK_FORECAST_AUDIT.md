# Local Cayley forecasts: decoder coverage and input acquisition

Alexander Kolpakov

The local peak decoder has a priced reconstruction theorem. It does not yet give a uniform rule that produces sufficiently accurate site forecasts from an arbitrary marked Gram. This audit separates that acquisition problem from reconstruction, checks two concrete forecast rules, and records the available input-dependent replacement for scalar centering in a projected fiber. No new simulations were run.

## What the decoder establishes

The [local peak recovery theorem](JOINT_LOCAL_CAYLEY_PEAK_RECOVERY.md) packs a capped source word \(w\in L\subset R^r\) into a reversible scalar reading \(a(w)\in R\), and uses \(z_w=a(w)^{2n}\). An archimedean bound \(|\sigma z_w|\le A\) depends on the source cap and radix, not the subsequently programmed pencil.

At each split site \((p,\omega)\), a supplied list has at most \(l\) powered readings. Write \(M=\prod p\). A weighted agreement fraction \(\delta\) means
\[
 \frac1n\sum_{\text{matching }(p,\omega)}\log p
                    \ge \delta\log M.                    \tag{1}
\]
The ordinary polynomial lattice has rank \(n(k+1)\) and determinant root
\(A^{k/2}M^{l/(k+1)}\). Its nonzero LLL polynomial vanishes on every bounded \(z_w\) satisfying the strict norm inequality in the primary theorem. Distinct primes above the same rational \(p\) contribute separately to the field norm. Factoring the resulting polynomial and then \(X^{2n}-z\), followed by exact unpacking and membership tests, leaves at most \(2nk\) physical candidates.

For \(k+1\) of order \(l/\delta\), a sufficiently large
\[
 \log M=O\bigl((n+\log(2A))l/\delta^2\bigr)
\]
makes the required inequality hold. The finite split-prime supply, numerical prime sizes, CRT prescriptions, coefficient heights, LLL dimensions, factorization and failed candidate checks are priced polynomially at fixed rank when \(l\) and \(\delta^{-1}\) are polynomial. Their dependence is noncircular because the bound \(A\) does not include the programmed pencil height.

This proof was independently checked. Its completeness is conditional precisely on (1). It may also output verified words with lower agreement. Any claim that describes the output as *exactly* the high-agreement set must apply the explicit agreement filter.

The [degree-incidence theorem](CAYLEY_PEAK_AGREEMENT_DEGREE.md) was also checked. Its exclusions concern a common normalized table across conjugate sites, with the actual derivative height charged. Independently programmed site tables are outside that common-table condition.

## What the existing replay measured

The archived degree-four experiment uses \(g=128+\zeta\). Its targeted branch explicitly sets each local prescription from the known value \(g(\omega)\). It records 40 matching sites out of 40 and recovers all eight planted shortest words; the coherent branch matches 3 out of 40. The decoder receives the tables rather than \(g\), which tests programming and readout. The forecast generator does use \(g\). These figures do not measure prediction of an unknown minimum from the Gram alone. This distinction is stated in the script and its output. [Existing script](../../../code/research-audits/dyadic-single-row/local-cayley-peak-check/check.py) · [Archived output](../../../code/research-audits/dyadic-single-row/local-cayley-peak-check/result.txt)

## Reusing acquired words does not create new agreement

Suppose \(v_1,\ldots,v_t\) are already acquired capped source candidates, and every site forecast is selected from their powered readings:
\[
 Y_{p,\omega}\subseteq
       \{z_{v_1}(\omega),\ldots,z_{v_t}(\omega)\}.
\]
The candidates and sitewise selections may depend on the entire Gram. For a capped \(w\) with \(z_w\ne z_{v_i}\), the algebraic integer \(z_w-z_{v_i}\) is nonzero and all its conjugates have absolute value at most \(2A\). Every site where these two readings agree contributes a distinct prime ideal to its norm. Therefore
\[
 \frac1n\sum_{\substack{(p,\omega)\\
                z_w(\omega)=z_{v_i}(\omega)}}\log p
       \le \log(2A).
\]
Taking the union over candidates gives
\[
       \operatorname{agreement}(w)
       \le \frac{t\log(2A)}{\log M}.                       \tag{2}
\]
If \(z_w=z_{v_i}\), then \(a(w)=\eta a(v_i)\) for a \(2n\)-th root of unity \(\eta\). Balanced-radix injectivity, which commutes with signed coefficient rotation, gives \(w=\eta v_i\).

Thus when \(\delta\log M>t\log(2A)\), an agreement-filtered decoder fed this menu can recover only previously supplied rotation orbits. The lemma applies to a bank of LLL words or other approximate candidates, even with input-dependent selection of which bank entries to use at each site. It does not apply when the bank is sufficiently large for the inequality to fail.

More generally, a table contained in the reductions of \(t\) integral global values of conjugate size at most \(A_0\) forces any new bounded value's agreement to be at most \(t\log(A+A_0)/\log M\). This is a height-qualified statement. Every arbitrary site array has a CRT lift, but its height can grow with \(M\); calling that lift a coherent forecast does not make this bound useful. Independently programmed arrays therefore remain a genuine escape.

## Random projective forecasts and their failed trials

Consider a specific input-only proposal: at each site independently select a uniform \(l\)-element subset of the nonzero projective classes
\(\mathbb F_p^\times/\mu_{2n}\).
Fix the physical reading map before drawing these tables; it may depend arbitrarily on the source Gram. Suppose
\[
                       p-1\ge 8nl/\delta
\]
for all selected primes. There are \((p-1)/(2n)\) possible classes, so a fixed word matches a site with probability at most \(\delta/4\). A zero reading never matches.

Put \(L_{\max}=\max_p\log p\) and \(V=n\log M/L_{\max}\).
For a site with weight \(a=\log p/L_{\max}\le1\), let \(X=a\) on a hit and zero otherwise. The inequality \(2^a\le1+a\) gives
\[
 \mathbb E\,2^{\sum X}\le \exp(\delta V/4).
\]
Markov's inequality at the threshold \(\sum X\ge\delta V\) yields
\[
 \Pr\{\operatorname{agreement}(w)\ge\delta\}
 \le \exp\!\left[-\frac{\delta n\log M}{3L_{\max}}\right].  \tag{3}
\]
The original source has at most \(3^D\) shortest words. A union bound over them and \(T\) forecast trials gives
\[
 \Pr\{\text{some minimum reaches the required agreement}\}
 \le T\,3^D
       \exp\!\left[-\frac{\delta n\log M}{3L_{\max}}\right]. \tag{4}
\]
Fresh adaptive trials remain covered when, conditional on their history, the new site lists have the stated independent uniform law and the readings have been fixed before drawing them.

This charges the random proposal's unsuccessful agreement trials. It explains why an inverse-polynomial agreement threshold in the decoder does not by itself justify random forecasting while increasing the prime product. Equation (4) bounds covered minima, or actual success after the agreement filter. It does not exclude accidental below-threshold minima among the raw LLL outputs, and it does not bound a nonuniform Gram-informed predictor.

## Replacing scalar centering in a selected projection

For a chosen rational projection \(\pi\), its actual kernel lattice
\(K_0=L\cap\ker\pi\) and a lift \(a\in L\) of a supplied projected word are computable by integer normal forms. In the source metric let
\[
 t=P_{K_0}a,\qquad e=q(a-t).
\]
Then every word in that fiber has the exact decomposition
\[
                         q(a+k)=e+q_{K_0}(t+k),
                         \qquad k\in K_0.                 \tag{5}
\]
Thus the replacement for coefficientwise centering is an affine closest-point problem in the written kernel, without a scalar-basis assumption.

There is an actual complete algorithm at a measured cost. Compute an integral dual basis of \(K_0\) from its Gram and certify an upper bound \(T^2\) on its squared norms. Additional certified probes may improve the bound after retaining an independent subset, with their construction cost included. The [rounded-dual pairing search](../../PAIRING_SEARCH.md) lists every lift through cap \(B\) in
\[
 (2\dim K_0)^{O(1+(B-e)T^2)}
                 \operatorname{poly}(\text{written bits}),             \tag{6}
\]
when \(B\ge e\). A zero-dimensional kernel is checked directly. This includes empty fibers, ties and a large written affine representative. A work cap before completion does not certify an optimum.

All objects in (5) and the measured exponent in (6) come from the input and selected projection. No uniform polylogarithmic bound on \((B-e)T^2\) is known here, nor a priced rule selecting projections for which enough minimum-bearing fibers satisfy that bound. Scalar-kernel controls make this completion inexpensive; general projected kernels need this cost charged rather than absorbed into the forecasting step.

## A dyadic certificate for short two-track readings

A later exchange supplies a sharper completion bound on an actual dyadic graph; the [primary exterior-reading theorem](GAUSSIAN_EXTERIOR_FIBER_SEARCH.md) also treats every fixed-rank coefficient module with an explicit measured cost.
Here use \(\Gamma_H(Q)=\{(x,y)\in R^2:y-Hx\in QR\}\), \(Q=2^q\).
Take a nonzero integral pair \((a,b)\), put
\(A=q_0(a)+q_0(b)\), and use the reading \(d_0=ay-bx\).
Let \(\pi=1-\zeta\), \(v_\pi(\pi)=1\), \(\eta=aH-b\), and
\(t=\min(v_\pi a,v_\pi b)\). At a fixed reading, the full kernel consists of \((a,b)c\) with
\[
 c\in(aR+bR)^{-1}\cap(Q/\eta)R,
\]
where the second factor is \(K\) if \(\eta=0\).
In particular \(v_\pi c\ge c_0=\max(-t,qn-v_\pi\eta)\).
This inequality alone is not the full kernel condition; HNF and final membership checks retain the odd, possibly nonprincipal, constraints.

Both coordinates of every actual difference are divisible by
\[
 \gamma=(1+i)^{\lfloor2(c_0+t)/n\rfloor}.
\]
The explicit nonzero kernel word
\[
 w_0=\gamma_1(a,b),\qquad
 \gamma_1=(1+i)^{\lceil2\max(0,qn-v_\pi\eta)/n\rceil}
\]
has energy \(B_0\) satisfying \(B_0/|\gamma|^2\le2A\).
Here \(|\gamma|^2\) is its common squared absolute value at every complex embedding. This follows from \(v_\pi(1+i)=n/2\) and the one-step floor/ceiling inequality.

For a feasible HNF lift \(z_0\), normalize by \(\gamma\) and set
\(e=z_0/\gamma+\operatorname{round}(-z_0/\gamma)\), coefficientwise.
Every capped lift is \(e+\delta\), with \(\delta\in\mathbb Z^{2n}\), subject to the exact original equations. Since each coefficient of \(e\) lies in \([-1/2,1/2]\),
\[
 \|\delta\|_1\le\|\delta\|^2
 \le4\|e+\delta\|^2\le8A.
\]
Enumerating sums of at most \(\lfloor8A\rfloor\) signed coordinate units therefore lists every lift through \(B_0\) in
\((4n+1)^{O(A+1)}\operatorname{poly}(\text{bits})\).
It also certifies empty capped fibers. The zero reading needs an explicit nonzero check; \(w_0\) ensures a nonzero incumbent. No odd ideal factorization or principal-content hypothesis is needed.

The cap is essential. For \(Q=2,H=1,a=1,b=0\), the reading
\(y=\sum_{j=0}^{n-1}\zeta^j\) has fiber minimum \(2n\) and \(2^n\) closest lifts, whereas \(B_0=4\). Thus this argument is not unrestricted all-closest-point decoding of every named fiber. Its direct prior is the all-ties grid argument in [scalar carry pricing](HALF_PREFIX_AND_RANK.md), and its general rounding principle is the [dual-pairing ball search](../../PAIRING_SEARCH.md). The useful certificate here is the valuation-to-radius bound for arbitrary \((a,b)\).

The cost of acquiring readings can also be stated explicitly. Let
\(\ell=\min(v_\pi\eta,qn+v_\pi a)\) and
\(\delta_0=(1+i)^{\lfloor2\ell/n\rfloor}\).
Every reading lies in \(\delta_0R\). With
\(C=\|a\|_1^2+\|b\|_1^2\le A^2\), Young's convolution inequality gives
\[
 \|d_0/\delta_0\|^2
 \le C B_0/|\delta_0|^2
 \le 2AC|\gamma/\delta_0|^2=:R_{\rm read}.
\]
Enumerating all such integral readings, rejecting infeasible ones and using the capped fiber decoder gives the complete first shell in
\((2n+1)^{O(1+A+R_{\rm read})}\operatorname{poly}(\text{bits})\).
This is a measured all-branch cost, not a uniform quasipolynomial bound. A short pair with sufficiently small \(R_{\rm read}\) has not been supplied for every input. The valuation, cap, rounding and edge cases above were independently checked without new experiments.

The primary theorem also gives a uniform obstruction to selecting readings in increasing norm. Choose the compiled minimizing-line class and its inverse both satisfying the large-integral-reading bound. A vanishing reading would identify the inverse class with the integral coordinate ideal of the pivot, forcing the pivot's squared energy above a constant times \(n^{3/2}\). Below that scale, every winning reading remains large after full Gaussian content normalization. A nonzero attainable reading of squared norm at most \(2k\), multiplied by signed weight-\(m\) coefficient words, gives at least \(2^{m-1}\binom nm\) distinct cheaper attainable labels, where \(m=\min(n,\lfloor c_*^2n^{3/2}/(8k)\rfloor)\ge1\) when \(k\le c_*^2n^{3/2}/8\). For every fixed \(\epsilon>0\), all pivots of energy \(k\le n^{3/2-\epsilon}\) obey a super-quasipolynomial norm-prefix bound at sufficiently large degree. The labels need not have lifts below the parent cap; the count includes rejected bounded fibers. It does not exclude input-dependent jumps, joint pruning or combining readings, and its restriction is on pivot energy rather than support size alone.


## Remaining joint operation

The decoder removes the need to choose consistent local phases by hand. The open step is an input-generated sitewise prediction rule with guaranteed agreement on at least one minimum, or another joint operation that avoids that prediction task. Common native peak tables, recycled bounded word menus and the specified independent random forecasts do not supply that guarantee. The discussion has not produced an unrestricted exact-SVP algorithm. Published manuscripts were not edited.

