# Choosing prime windows by cost on a whole allocation tree

Let \(p\) be an odd prime, \(s(x)=\sum_i\omega^i x_i\pmod p\), \(q(x)=\sum_i x_i^2\), and \(\mu\) the minimum positive energy in \(\ker s\) on integral words. A balanced split sends each digit of \(w\) to its two rounded halves, in either order. Children add to their parent in the physical coordinates. In this note a window at a vertex tests the left child \(u\) by \(a s(u)+c\in I_j\), with arithmetic in \(\mathbb F_p\). The cyclic interval \(I_j\) is written in the ordinary order. The multiplier \(a\) is common throughout one tree.

At the first occupied grade, the input can **choose the cheapest of \(T\) placements at every vertex, even after looking at all placements in the tree**. With high probability one entire representation of a given minimum survives these choices, including both branches and all leaf caps. The cost of certifying or estimating a placement's price belongs to the algorithm. A second construction uses a few copies of the tree to exclude every foreign *physical parent* exactly. The copies may use different allocations. [Original nested coverage](NESTED_SHARED_WINDOW_COVERAGE.md) · [Exact test across copies](#the-same-parent-in-several-windows)

## Coverage under simultaneous choices

Fix \(0<\epsilon<1/2\), \(T\ge1\), an integer trial grade \(B\le\mu\) and a fixed physical word \(f\) with \(q(f)\le B\). Use \(h=\max(1,\lceil\log_2 B\rceil)\) and \(m=2^h\). Here and below one may use conservative integer upper bounds on the parameters. Put
\[
 S=\sum_{j=0}^h(8T)^j,\qquad
 t=\lceil\log(8S/\epsilon)\rceil,\qquad
 C=\lceil64TS/\epsilon\rceil,\qquad k=\lceil3t+3\rceil .
\]
The logarithm in the definition of \(t\) is natural. Enumerate one integer \(d_j\in[0,B]\) per internal depth, set \(o_j=d_j/2^j\), and take
\[
 b_j=\max(0,\lfloor o_j\rfloor-\lceil\sqrt{2o_jt}\rceil),
 \qquad \ell_j=\min(p,\lceil p C/2^{b_j}\rceil),\qquad I_j=[0,\ell_j).
\]
At the root one may use \(b_0=d_0\). The input chooses one uniform nonzero \(a\), then one list of \(T\) fresh uniform shifts per vertex, independent between vertices conditional on \(a\). Within each list uniform marginals suffice for coverage. Every vertex may use any one of its listed shifts. All choices may depend on prices elsewhere in the tree.

**Claim.** For the appropriate enumerated schedule, with probability at least \(1-\epsilon\), every selection of shifts admits a representation of \(f\) with all leaves in \(\{0,\pm1\}^n\) of weight at most \(k\). More precisely each recursively viable internal word reached in the proof has at least \(2^{\nu(w)}\ell_j/(4p)\) splits with two recursively viable children for each listed shift. Here \(\nu(w)\) counts its odd digits. All costs for the \((B+1)^h\) schedules and the \(m\sum_{i\le\min(k,n)}2^i\binom ni\) possible leaf entries are quasipolynomial when \(B\) is polynomial and \(T,1/\epsilon\) are quasipolynomial in the input length. The proof does not use prices, a chosen orientation, or a favorable tie-breaking order.

Choose each rounded allocation of every odd digit fairly for the proof. At any *fixed* vertex of depth \(j\), the digits are independent, supported on the two adjacent integers about \(f_i/2^j\), with that mean. The mean is preserved by halving, and halving either adjacent integer has the asserted support at the next depth. Consequently the odd count is a Bernoulli sum of mean \(o_j\) for
\[
 d_j=\sum_i\operatorname{dist}(f_i,2^{j+1}\mathbb Z)\le\|f\|_1\le B.
\]
The chance that \(\nu(w)<b_j\) is at most \(e^{-t}\) by the lower-tail Chernoff bound. At a leaf the expected number of unit digits is at most one, so \(\Pr[\mathrm{weight}>k]\le(e/k)^k\le e^{-t}\). The whole fair physical tree is independent of \(a\) and its shift lists. It is used to average the proof.

For a particular raw word \(w\), let \(L=2^{\nu(w)}\), \(\rho=\ell_j/p\). A collision between distinct left allocations has nonzero native difference of energy at most \(\nu(w)\le q(w)\le\mu\). Equality forces the two allocations to differ at every odd site. Each label occurs at most twice. For uniform \(a,c\), the number \(Z\) of passing allocations has mean \(L\rho\) and variance at most \(2L\rho\). Distinct labels have nonpositive acceptance covariance under a uniform affine permutation, and the sum of squared multiplicities is at most \(2L\). Thus at an eligible word, \(\Pr[Z<L\rho/2]\le8/C\). A full window succeeds identically. This bound averages over \(a\) once. The affine permutation is an instance of the universal hashing construction. [Carter and Wegman](https://doi.org/10.1016/0022-0000(79)90044-8)

Define viability backwards *using the actual lists*. A leaf must meet its cap. An internal word must be eligible and, for every shift on its list, at least \(L\rho/4\) of its splits must pass and have both children viable. Fix \(a,w\) and all descendant lists. Let \(b\) be the fraction of raw splits with a nonviable child. The expected number of these splits passing one fresh shift is \(b L\rho\), even for this fixed multiplier. If \(Z\ge L\rho/2\) but fewer than \(L\rho/4\) viable splits pass, at least \(L\rho/4\) deficient splits pass. Markov's inequality bounds the probability of the latter event by \(4b\).

Let \(e_v\) be the probability of nonviability at vertex \(v\), averaging the fair physical word there, the common multiplier, and the window lists. The fair split gives \(\mathbb E b\le e_L+e_R\). The two children may be dependent. The fair physical word is independent of the multiplier for the averaged bound on \(Z\). A union bound over the \(T\) shifts now yields
\[
 e_v\le e^{-t}+8T/C+4T(e_L+e_R),\qquad e_{\rm leaf}\le e^{-t}.
\]
Unrolling gives \(e_{\rm root}\le S(e^{-t}+8T/C)<\epsilon\). The definition of viability already quantifies over every placement choice. Following viable splits constructs the full representation. The computation choosing windows need not know any of those splits.

If a fraction \(\eta\) of placements at each input-visible stage admit a verifiable cost at most \(K\), independent proposals with \(T\ge\eta^{-1}\log(m/\epsilon)\) find such a placement everywhere except with probability \(\epsilon\), provided this quantile bound holds conditional on the earlier choices and the new proposals are fresh there. A cap \(K\) on each attempted computation charges the failures as well as the selected placement. Coverage holds simultaneously. A cost for a local statistic pays for downstream work only when the statistic bounds that work or the downstream calls are priced separately.

### A reusable shift list for arbitrary placements

There is also a choice that allows an arbitrary base center at every node, including centers reached after later costs are known. This version tests a union of translated intervals. Here is a separate proof because reusing the same list between parent and child would invalidate the fresh-shift argument above.

Use the fair rounded split tree first. Set \(\zeta=\epsilon/(8mT)\), \(\delta=\zeta/16\), \(A=1/\delta\). Take \(t\ge\log(128m A^h/\epsilon)\) and \(C\ge1024m A^h/(\epsilon\zeta)\). Given only the common multiplier, call an eligible word deficient if more than a \(\zeta/4\) fraction of all centers have fewer than \(L\rho/2\) passing splits. Its probability of deficiency under the random multiplier is at most \(32/(C\zeta)\) by the same variance estimate. Define a robust word recursively without using any shift lists. A leaf meets its cap. An internal word is eligible, is not deficient, and among all its splits at least \(1-\delta\) have two robust children. Averaging over the independent fair physical tree gives root failure at most
\[
       2m A^h\big(e^{-t}+32/(C\zeta)\big)<\epsilon/4 .
\]
Indeed, the indicator that more than a \(\delta\) fraction have a nonrobust child is at most \(A\) times the fair mean of the two child indicators. At a robust node at most \(\zeta/4\) of centers are deficient in total count. At most \(4\delta=\zeta/4\) of centers pass \(L\rho/4\) or more nonrobust splits, by Markov at the fixed multiplier. All remaining centers pass at least \(L\rho/4\) splits to robust children. The same construction applies to the legal whole-site root below after the stated changes of tail bounds and depth.

Let \(H_*\) bound the number of possible (word, depth, schedule) contexts. For the fair rounded scheme one may take \((h+1)(B+1)^h(2\lfloor\sqrt B\rfloor+1)^n\). If using two schedules or an explicit pivot, include all those choices as factors. Draw a single common list of \(K=T\lceil\log_2(4pH_*/\epsilon)+2\rceil\) independent uniform shifts. For each robust context and each base center \(c\), the chance that at least \(K/T\) of the translated shifts are bad is at most \((eT\zeta/2)^{K/T}\le2^{-K/T}\). A union bound gives simultaneous validity over every such context and center. Therefore any retained subset of at least \(K/T\) indexed shifts includes one good translation, even if the base placement and the subset are chosen after inspecting arbitrary costs. This list is reused at all depths. Choose any viable split at each encountered node. In a two-arm root test, enforce a common shift index within the selected union.

Only \(\log H_*\) enters the list length. Written intervals may be merged for testing membership; a root-to-node chain inherits at most \(K^{O(h)}\) interval components under addition or subtraction of cyclic intervals in the common order. That bound pays for the symbolic ranges. Physical histories leading to the same range can still have different effects at its parent.

## The same parent in several windows

At the root impose the same shifted interval test on **both** \(s(u)\) and \(-s(v)\). For a native \(f=u+v\) the tests agree on every allocation. For a foreign parent \(x=u+v\), any passing split forces
\[
                 |[a\,s(x)]_{\rm cen}|\le M,\qquad M=\ell_0-1,
\]
regardless of the placement or the physical split. This follows by subtracting the two representatives in the ordinary interval. For a union of intervals use a common component for the two tests.

If \(M=0\), one copy suffices. For \(1\le M\le(p-1)/3\), put
\[
 k_0=\lfloor(p-1)/M\rfloor-1\ge2,\qquad r=2+\lfloor\log_{k_0}M\rfloor .
\]
Use \(a_j=a k_0^j\pmod p\) in copy \(j=0,\ldots,r-1\). The input draws just one uniform unit \(a\). Each multiplier is marginally uniform. A passing physical parent has integers \(d_j=[a_j s(x)]_{\rm cen}\) with \(|d_j|\le M\). The integer \(k_0d_j-d_{j+1}\) is divisible by \(p\) and has magnitude at most \((k_0+1)M<p\). Hence \(d_j=k_0^j d_0\). Since \(k_0^{r-1}>M\), one obtains \(d_0=0\) and \(s(x)=0\).

This excludes **every** foreign parent, for **every** choice of the shift lists. It continues to hold if each replica chooses its allocation independently, as long as their assembled physical parent is identical. To preserve the fixed minimum, run the coverage construction at failure budget \(\epsilon/(2+\lceil\log_2 p\rceil)\) per copy. Choose the shifts from the lists after seeing all prices, including across copies. A union bound gives a single schedule with a full representation of that same minimum in every copy with probability at least \(1-\epsilon\). There is no probability of foreign leakage to amplify. The interval placements can differ between replicas. Deciding whether there is a common physical parent across their independently contracted trees is still a joint operation.

### Near a minimum, extra foreign words give a shorter difference

After the first \(j\ge1\) radix copies, every surviving parent has its discrepancy in the explicit list
\[
 \left\{a^{-1}d\bmod p:\ |d|\le\lfloor M/k_0^{j-1}\rfloor\right\}.
\]
This price counts discrepancies irrespective of how many reallocations are available in each copy. Consider any set of *distinct physical parents* certified to lie in one Euclidean ball of squared radius at most \(B/2\). The center may be real or unknown. Either there are at most
\[
        (2n+1)\big(1+2\lfloor M/k_0^{j-1}\rfloor\big)                 \tag{1}
\]
survivors in that ball, or two give a nonzero native difference of squared norm strictly below \(B\). To prove it, group by discrepancy. If there is no strictly shorter difference, distinct vectors in a group are at squared distance at least \(B\). Subtract the ball center. The nonzero vectors now have pairwise nonpositive inner products by polarization. Upon unit normalization their Gram matrix \(G\) satisfies \(\operatorname{tr}(G^2)\le2\operatorname{tr}G\), because \(g_{ij}^2\le-g_{ij}\) for off-diagonal entries and the sum of all Gram entries is nonnegative. Rank at most \(n\) then bounds their number by \(2n\). The possible center point adds one. A repeated identical physical word in different histories does not count.

This gives an explicit next placement rule before the minimum is known, and a shorter-difference exit at a looser cap. From one more than the bound in (1) exposed distinct words from that ball, compute the residues and compare same-residue pairs directly. The subtraction needs no center. At \(B=\mu\) the cardinality bound holds simultaneously for every ball, including one centered on a minimum. A priced enumeration of such parents or an input-certified covering of the residual population by few balls yields a search bound on that part. Formula (1) does not supply the covering or a distinct-word iterator on its own.

### Using support when few digits are odd

A whole-site first split gives root entropy measured by \(s_0=|\operatorname{supp} f|\), even for large even digits. One can also retain \(q(u),q(v)\le H=\lceil B/2\rceil\) at this split when \(q(f)=B\). The input permits at most one shared site with two digits of the original sign. To see the supply of splits, follow each whole-site assignment to its complement, toggling sites in physical order. If a legal whole assignment occurs, record it. Otherwise an edge crosses from one overweight arm to the other. Removing its changing digit of absolute size \(c\) leaves nonnegative integer capacities \(A,D\) whose sum is at least \(c^2\). Since \(\lfloor\sqrt A\rfloor+\lfloor\sqrt D\rfloor\ge c\), the digit splits legally. For the last inequality, if the sum of the floors were at most \(c-1\), then \(A+D\le(c-1)^2+2(c-1)=c^2-1\). A legal whole assignment occurs on at most \(s_0+1\) starting paths. A strictly split output determines the toggled coordinate, edge and at most two starting paths. Thus there are at least \(2^{s_0}/(s_0+1)\) distinct legal allocations. [Balanced split count](BALANCED_SPLIT_SHELL_COUNT.md)

Partition these outputs by shared-site pattern, specifying no shared site or its position and the absolute left portion. There are at most \(1+n\lceil\sqrt B\rceil\) patterns for fixed \(f\). One pattern gives legal splits of conditional probability at least \(1/C_0\) under independent fair whole-site choices off the pivot, where \(C_0=(n+1)(1+n\lceil\sqrt B\rceil)\). Use uniform legal choices of that pattern as the proof root law. The algorithm may admit all patterns. Its root entropy threshold can be \(b_0=\max(0,s_0-\lceil\log_2 C_0\rceil)\), because the chosen pattern has at least \(2^{s_0}/C_0\) distinct legal splits. Colliding choices give a native difference of energy at most \(q(f)\). Any collision must differ at every residual occupied site, so the multiplicity is at most two.

Follow this first split by \(h\) ordinary balanced levels. Before conditioning on legality, at depth \(l\) below either root child each nonpivot site is present on that side with probability \(1/2\) and then follows fair rounded halving. For the pivot portion \(g\) on that side use presence probability one. The odd-count mean is
\[
 {\sum_{i\ne *}\operatorname{dist}(f_i,2^{l+1}\mathbb Z)
       +2\operatorname{dist}(g,2^{l+1}\mathbb Z)\over 2^{l+1}} .
\]
Omit the pivot term when the chosen pattern has no shared site. All numerators are integers between zero and \(B+2\lceil\sqrt B\rceil\). Guess separate schedules on the two sides and the support size at the root. Expected leaf weight before conditioning is at most \(\|f\|_1/2^h\le1\). Conditioning on the legal root event costs at most \(C_0\) in all subsequent planted profile and leaf tail bounds. In the viability recurrence replace \(e^{-t}\) by \(C_0 e^{-t}\), use depth \(h+1\) in \(S\), and increase \(t\) by \(\lceil\log C_0\rceil\). The multiplier remains independent of the conditioned fair tree. All schedules, all root patterns if explicitly enumerated, and all leaves together still cost quasipolynomially under the preceding parameter bounds.

In particular \(M<p C/2^{b_0}\) whenever this width is nonfull. For \(s_0-\log_2(CC_0)\) larger than an absolute constant, the copy count is
\[
 r=O\!\left(1+{\log_2 p\over s_0-\log_2(CC_0)-O(1)}\right).
\]
In the native interval \(\log p=O(n)\), *every* linearly supported minimum therefore admits a constant-copy foreign-free comparison at polynomial energy, including after quasipolynomially many placements are offered at every node. Sublinear supports are covered by the displayed tradeoff when its denominator is positive. A support of polylogarithmic size can also be enumerated directly at polynomial energy. An unknown first grade and support size can be tried up to their input bounds.

## Which remaining tensor has to be priced?

In this construction the remaining test is physical equality of the assembled parents and consistency of each local split with the physical digits and grades. A separate existential price per replica could use a different parent in each. To obtain a native word one can use a common physical digit register, or count the synchronized nonnegative histories and descend on original digit prefixes when such counts are affordable. Distinct histories of one parent can contribute different weights. A positive witness needs one nonzero path. Preparing uniform *distinct* words also requires the physical normalization.

For a root-only product digit law one concrete joint price is available. At each site draw a common digit and its legal local allocations in all \(r\) copies from a written distribution, independently between sites (or use a bounded transfer for their joint characteristic function). The Fourier transform of the resulting probability law on all additive scores is a product of local transforms of magnitude at most one. The exact root and arm energies are additive across sites, and named energy equalities or literal digit pins have Fourier cost one. Each of the \(2r\) retained prime intervals has normalized Fourier \(\ell^1\) norm \(O(1+\log p)\) by the geometric-sum bound. Importance-sampling the dyadic majorants gives additive error \(\xi\) for the actual common-parent probability in \(O((1+\log p)^{O(r)}\xi^{-2}\log(1/\epsilon))\) evaluations of that transform. The common digit is chosen **once per site** inside each local factor. Extra bounded physical marks change the corresponding local factors. At constant \(r\) this is a polynomial-bit price for inverse-quasipolynomial additive accuracy, including placements anywhere on the circle. Empty measured signal below that accuracy does not prove emptiness. [Interval contraction and estimator](COINED_HALF_PACKET_JOIN.md)

For a separate child-convolution recursion with bounded normalized transforms, independently resampling each child's approximate message gives variance bounded at each depth. The product of interval costs is then charged along depth rather than over all vertices. Applying that argument to a synchronization of several physical allocation trees requires an efficiently priced joint child interface. A residue alone may be shared by distinct physical parents. Nor does existence of a represented minimum give it inverse-quasipolynomial mass under the product digit law. These are the outstanding costs for an unrestricted bound on the cycle search. [Recursive window prices](TREE_WINDOW_MARGINAL_PRICE.md)

## Independent parent records and a tolerant scalar link

To read a verified word from the **first copy**, there is a cheaper sufficient coupling. The other copies can have different physical parents, even foreign ones with different discrepancies. This also gives a contraction using bounded normalized characteristic functions.

Suppose both root arms in copy \(j\) lie in the same window of diameter \(M\), in the common order with multiplier \(a k^j\). Write \(d_j=[a k^j s(x_j)]_{\rm cen}\), where \(x_j\) is its own physical parent. Then \(|d_j|\le M\). Use
\[
 k=\lfloor(p-1)/(2M)\rfloor-1\ge2,\quad E=\lfloor(k-1)/4\rfloor,
 \quad k^{r-1}>4M .
\]
The singleton case was already exact. Between neighboring copies impose only
\[
          |[k a k^j s(x_j)-a k^{j+1}s(x_{j+1})]_{\rm cen}|\le E.
\]
Because \((k+1)M\le(p-1)/2\), this is the ordinary inequality \(|k d_j-d_{j+1}|\le E\). Telescoping yields
\[
       |d_0|\le {M\over k^{r-1}}+ E\sum_{i=1}^{r-1}k^{-i}
                    <\tfrac14+\tfrac14<1 .
\]
Thus **every accepted tuple has a native first parent**. The error tolerance \(E\) can be exponentially large. A common true parent covered on each tree supplies one passing tuple by existence, and each individual discrepancy in that tuple is zero. The online or offline choice of placements is immaterial to soundness. For an affine target replace \(s(x_j)\) throughout by its discrepancy from that target. On full paired frames use their packed residual. The stronger exact same-parent test is only needed when information from several copies is being asserted about one specific physical word.

A terminal reading also selects the next intervals without guessing a common parent. Since \(E<k/2\), an observed \(d_{r-1}\) permits at most one preceding integer \(d_{r-2}\): round \(d_{r-1}/k\) to the nearest integer, then check the error. Repeat to the root. Every passing trajectory consists of those literal scalar targets. Queries for their physical lifts can be independent between copies. If a priced terminal source has mass \(\eta\) on readings whose backward targets all have affordable verified lifts, this gives an expected \(O(1/\eta)\) terminal trials with their named-query costs. The arithmetic condition alone bounds neither the probability of such a terminal reading nor the cost of its first physical lift.

### All geometric windows in a single bounded Fourier average

One can retain the viable core of each window while eliminating the multiplicative Fourier cost of sharp interval endpoints. On \(\mathbb F_p\) use the triangular weight
\[
              F_L(t)=|\{0,\ldots,L-1\}\cap(\{0,\ldots,L-1\}+t)|/L .
\]
For \(2L<p\) its support is \(|t|_{\rm cen}<L\), its value at zero is one, and on its support its value is \(1-|t|_{\rm cen}/L\). Its normalized Fourier coefficients are nonnegative and sum to one: coefficient \(h\) is \(|\sum_{u=0}^{L-1}e_p(hu)|^2/(pL)\). Thus a translate is the expectation of a unit-modulus character with its known phase. The frequency can be sampled to any specified total-variation tolerance in polynomial bit cost. For example majorize its probabilities at nonzero \(h\) by \(p^{-1}\min(L,p^2/(4L|h|_{\rm cen}^2))\) and use the corresponding dyadic-shell maxima. The envelope has bounded total mass by summing separately below and above \(p/L\). The zero frequency is given its exact mass. Finite-precision sampling errors add over the number of factors. [Frequency construction](COHERENTLY_SHIFTED_PRIME_WINDOWS.md) · [Fejér kernels and their triangular Fourier coefficients](https://www2.math.upenn.edu/~gressman/analysis/08b-summability.html)

Let \(N\) bound the number of tested prime windows across the entire tensor; one may use twice the number of tree vertices times \(4+\lceil\log_2(4p)\rceil\) before choosing \(k,r\). A core interval in the coverage theorem lies within radius \(R\) of a computable integer center. Replace its indicator by the translate of \(F_L\) with \(L=\lceil8N(R+1)\rceil\), using the constant one instead at internal vertices if \(2L\ge p\). Use the diameter \(M=2(L-1)\) of the resulting outer root interval in the tolerant radix proof; this construction requires \(k\ge2\) there. On the dense calibrated charts, the extra \(O(\log N)\) root bits leave the constant copy bound intact. Inside each chosen core the weight is at least \(1-1/(8N)\). Hence the entire product of geometric weights is at least \(7/8\) on every represented tuple meeting the original cores across the copies. At each tolerated scalar link use \(F_{E+1}\) centered at zero (the singleton delta when \(E=0\)). The link weights equal one on the zero-discrepancy tuple. Every tuple with positive weight still has an exactly compatible first parent.

Suppose a separate single-copy transfer evaluates the bounded normalized joint characteristic function of its additive score readings for all vertex frequencies, with any desired physical mark on its own word. Take **independent** physical sources in the copies. Draw one frequency for each triangular factor. On the links the exponent is linear in two neighboring discrepancies, so distribute its two terms to the respective copies. The product of the separate single-copy transforms, times known placement phases, has magnitude at most one. Its expectation is the desired marked mass of the whole tolerance test. Independent repetitions cost \(O(\xi^{-2}\log(2/\epsilon))\) transform tuples for additive accuracy \(\xi\). The number of windows enters the cost of a single tuple and its required precision, not its variance bound.

For actual rounded digit trees a normalized transfer is available on a product digit law with independent random local splits and polynomial grade counters at the root. At each site multiply the phase factors on the tree using the scalar recurrence conditional on its incoming digit; then combine across sites. A central integer split with a polynomial digit bound has polynomially many local choices. This prices all the geometric weights even with the two halves of a word dependent and every copy independent. Written original energy tests, or exact leaf caps absent from this factored law, require their own transfer if imposed inside the expectation. Accepting more leaf histories is sound for the first parent's compatibility; the coverage proof still supplies light-leaf representations. [Actual site recurrence](TREE_WINDOW_MARGINAL_PRICE.md)

The result is a positive tensor with zero foreign weight on the first physical parent. The \(7/8\) lower bound is **conditional on a viable tuple of histories**. It does not assert that a normalized history source lands on such tuples with appreciable probability. For a nonnegative starting law the measured mass cannot exceed its initial probability of a compatible first parent. Under signed or coherent preparation the relevant price is the attainable signal of that particular transfer. Consequently the positive window test and its normalized numerical contraction leave the all-input preparation cost open.
