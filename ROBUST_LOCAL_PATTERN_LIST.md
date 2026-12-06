# Listing physical bit strings despite failed local windows

Let \(D\ge1\) and \(1\le k\le D\). For each \(k\)-subset \(S\subseteq[D]\), an input operation supplies a set of allowed bit patterns that omits at least one pattern on \(S\). The choice for a given \(S\) must be fixed across candidate prefixes; globally chosen random panels can be frozen first. Define \(v(x)\) as the number of sets on which \(x\in\{0,1\}^D\) fails the test. No assumption is made about the positions, separation, or independence of those failures.

For every \(0<\lambda\le1\),
\[
             \sum_x\lambda^{v(x)}
             \ \le\ \sum_{t=0}^D\binom Dt\lambda^{\binom tk},
             \qquad \binom tk=0\ \text{for }t<k .
\]
Delete each test independently with probability \(\lambda\), solely for the counting proof. A string obeys all the retained tests with probability \(\lambda^{v(x)}\). A coordinate set \(T\) can be shattered by the surviving strings only if every test indexed by a \(k\)-subset of \(T\) was deleted: any retained test forbids at least one projection. The probability of this necessary event is \(\lambda^{\binom{|T|}{k}}\).

For completeness, a finite binary class has at most as many members as shattered sets. This follows by induction on the number of coordinates. Write its two last-bit sections as \(A,B\); the class size is \(|A\cup B|+|A\cap B|\). Every set shattered by the union is shattered by the full class, and every set shattered by the intersection remains shattered after adjoining the last coordinate. These are disjoint families of coordinate sets. Apply induction, with the empty class shattering no sets. Taking expectations proves the displayed inequality.

## A deterministic prefix list

When \(e=0\), the number of passing strings is at most \(\sum_{t<k}\binom Dt\). For integer \(e\ge1\) let \(r\ge k\) be the smallest integer such that \(\binom rk\ge 2e\). If \(r>D\) the trivial bound \(2^D\) suffices. Otherwise take \(\lambda=(2D)^{-r/\binom rk}\). Since \(\binom tk/t\) is nondecreasing for \(t\ge k\), every term with \(t\ge r\) in the displayed sum is at most \(2^{-t}\); the earlier terms sum to at most \((2D)^r\). Also \(\lambda^{-e}\le(2D)^{r/2}\). Consequently
\[
             |\{x:v(x)\le e\}|\le 2(2D)^{3r/2},
             \qquad r\le k\left\lceil(2e)^{1/k}\right\rceil .
\]
The last inequality follows by selecting one site from each of \(k\) disjoint groups of the indicated ceiling size. The real parameter \(\lambda\) is used only in the proof.

At every prefix length \(j\), retain the two bit extensions precisely when at most \(e\) tests internal to that extension fail. Each such test is counted once when its largest coordinate is added. Applying the same expectation argument in \(j\) coordinates gives the same bound on every list, using the displayed \(\lambda\) with \(D\) throughout. For \(j<k\) there are only \(2^j\) possibilities. Thus the entire procedure uses at most \((2D)^{O(k+r)}\) elementary lookups and the actual costs of acquiring the \(\binom Dk\) panels. Every complete word with at most \(e\) failed panels occurs and can be tested in the original lattice and metric. The bound is quasipolynomial for polylogarithmic \(k\lceil(2e)^{1/k}\rceil\), even when the number of scattered failures is much larger than polylogarithmic. It does not require guessing failed panels or corrupt positions.

For the forbidden pattern consisting of \(k\) ones on every test, the violation count is exactly \(\binom{|x|}{k}\). Every weight-\(t\) string survives whenever \(\binom tk\le e\). This exhibits the growth in allowable support with \(e^{1/k}\) for local tests alone.

## Weighted or missing panels

For any independently indexed family \(\mathcal E\) of tests on sets \(S_h\), each with an omitted pattern, attach weights \(a_h\ge0\). Let \(v_a(x)\) be the total weight of its failed tests and set \(w(T)=\sum_{h:S_h\subseteq T}a_h\). Dropping test \(h\) with probability \(\exp(-u a_h)\) proves the more general bound
\[
          |\{x:v_a(x)\le e\}|\le
            \exp(ue)\sum_{T\subseteq[D]}\exp[-u w(T)]
            \qquad(u>0).
\]
The right side need not be enumerated if the acquired design provides a lower bound on \(w(T)\) in terms of \(|T|\); then a sum of \(D+1\) terms suffices. This includes coordinate sets where a panel is unavailable by omitting their tests altogether. The same upper bound applies automatically at every prefix: for a subset of the prefix, its internal test weight equals the original \(w(T)\), and the sum there runs over fewer nonnegative terms.

If the panels are random, the deterministic enumeration above applies after they are fixed. For any particular original minimizing word, \(\Pr(v(x)>e)\le\mathbb E v(x)/(e+1)\) uses only the sum of its marginal failure probabilities. This extracts a word when those input measurements have a guaranteed error budget on one common minimizer. It supplies no such error budget for arbitrary tower inputs.
