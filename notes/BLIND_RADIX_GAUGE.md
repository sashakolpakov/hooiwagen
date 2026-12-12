# Blind scalar selection for a prime check

Consider a native check on bounded integer digits

\[
             \sum_{i=1}^d r_i x_i=t\pmod p,\qquad |x_i|\le A .
\]

Here \(p\) is an odd prime and the nonzero \(r_i\) can all have additive order \(p\). The same construction handles a translated target \(t\). Closed, zero-residue coordinates may be inserted at any specified positions in the processing order and charged to its graph width. The bounds below use \(d\) for all digits. All input orders and tie rules are fixed independently of a solution.

For a nonzero multiplier \(b\bmod p\), write its nonzero centered coefficients as

\[
   g_i=\operatorname{center}_p(br_i)=2^{j_i}c_i,\qquad
   c_i\text{ odd},\qquad \ell_i=\operatorname{bitlength}(|c_i|).
\]

Give digit \(i\) the closed bit interval \([j_i,j_i+\ell_i-1]\). Its width \(W\) is the maximum number of intervals crossing a gap between successive bit positions. A one-bit coefficient crosses zero gaps. Order digit introductions by \((j_i,i)\). If there is also a layered input graph in the original digit order, let \(J\) be the maximum number of original path edges between introduced and unintroduced digit positions. Each layer has at most \(E\) states. Local transition tables must be available at the stated cost. For physical counting and uniform preparation assume a unique accepting parse per word.

**Acquisition theorem.** Suppose some unknown multiplier has widths \(W,J\). Set \(L=\lceil\log_2 p\rceil\) and \(K=40(W+1)(1+\lceil\log_2 L\rceil)\). An input-only procedure finds a multiplier of widths at most \(W+K,J+2K\) using \((d+1)^{O(K)}\operatorname{poly}(d,L)\) bit operations. With no graph take \(J=0,E=1\). Given budgets one tests the resulting widths directly. One may also run increasing joint budgets or enumerate the undominated measured width pairs. For this statement, zero-residue digits, if any, have a fixed insertion key in the introduction order. The proof only changes the keys of omitted nonzero digits.

### Exact preparation at a tested multiplier

Put \(t_0=\operatorname{center}_p(bt)\). Enumerate the integers \(k\) with \(|t_0+kp|\le A\sum_i|g_i|\), of which there are \(O(Ad+1)\). Each accepted word has exactly one \(k\). Represent the signed integer target \(t_0+kp\) by its sign times its ordinary binary digits \(t_j\). For bit \(j\) let \(v_j\) be the sum of the participating digits times \(\operatorname{sign}(g_i)\), using the ordinary binary bits of \(|g_i|\). Starting at zero carry, require

\[
       c+v_j-t_j\in 2\mathbb Z,\qquad
       c'=(c+v_j-t_j)/2.
\]

Through the last bit of both sides require a final zero carry. The carry has magnitude at most \(Ad+1\). At a bit, first contribute old digits, then introduce new digits one at a time. Keep each value until its last bit. Only \(W\) values cross a gap and at most \(2W\) nonsingleton lifetimes meet a bit. Arbitrarily many new singleton digits require one ordinary subtotal of magnitude at most \(2Ad+1\). On digit introduction impose its original transition on the two adjacent graph vertices and retain the states on the exposed original path boundaries. Endpoint states and at most two current states suffice beyond the \(J\) boundary states.

Dynamic programming therefore costs

\[
       (2A+1)^{O(W)}E^{O(J+1)}\operatorname{poly}(S,Ad+1),
\]

where \(S\) includes the written input, local alphabets and graph, and any explicitly maintained budget states. Local additive costs support min-plus with counts, even for large binary integer costs. A nonzero flag removes the zero word when required. Sum the optimal counts over the disjoint accepting carries and unrank by conditional counts. This describes a normalized initial state on actual optimal compatible words by preparing a uniform integer below the total, running reversible unranking and erasing the integer by ranking. Fixed precision state error adds the usual logarithmic precision cost. The preparation presumes the true objective has the paid local representation, or that one wants all words in the paid physical window. A general dense quadratic objective needs its own price. If several charts overlap, weighting the chart counts prepares a state of chart records and their physical outputs must be accounted for separately.

At a supplied multiplier there is also a linear-algebra option. At each bit operation restrict the rows of the unfinished signed-binary incidence matrix to the already introduced digits. If these rows have rational rank at most \(r\), store the evaluations of a basis of *original rows*, each in \([-Ad,Ad]\), together with the carry. Every unfinished row evaluation on the past digits is recovered by exact rational elimination. On each digit introduction rebase the new chosen rows on their old restrictions and add this digit's contribution. At bit completion use the current row evaluation, or keep one bounded subtotal until its completion. This gives a \((2Ad+1)^{O(r+1)}\) transfer with the same graph factor. Subdeterminants have polynomial bit length. The blind theorem below certifies lifetime width.

### Finding a multiplier

If there is a singleton coefficient at the unknown multiplier, the multiplier itself occurs among \(\pm2^j/r_i\) for \(0\le j<L\). Try these input candidates. Otherwise all intervals have length at least two, and their **inclusive overlap** is at most \(2W\) because each interval through a bit must cross an adjacent gap.

Guess one shortest interval, its index \(0\), its length \(\ell_0\), and its start \(j_0\). Changing the global sign allows \(c_0>0\). For every other index \(i\), try all starts \(j<L\). Among all starts take one feasible representation with least \(|a|\), using any fixed tie rule, of

\[
 \frac{a}{d_i}\equiv 2^{j_0-j}\frac{r_i}{r_0}\pmod p,
 \qquad a,d_i\text{ odd},\quad
 1\le d_i\le\min(p-1,2^{\ell_0}-1),\quad |a|\le(p-1)/2.
\]

For the true guess the fraction \(c_i/c_0\) is feasible at \(j_i\), so the chosen \(|a|\le |c_i|\). A minimizing fraction is reduced because a common odd factor could be cancelled. For each trial ratio \(\kappa\), write \(d_i=2y+1,a=2x+1\). Then \(x\equiv\kappa y+(\kappa-1)/2\pmod p\). Two ordinary floor sums over the eligible interval of \(y\) give the number of pairs in any candidate interval of \(x\). Binary search the least \(|a|\), then test the two signs and recover the denominator by inverse multiplication modulo \(p\). This is polynomial in \(L\), including when the possible numerators or denominators are large.

For the true guess call a column bad if either its chosen start or its rational fraction is wrong. For a wrong start \(j\), clearing denominators gives a nonzero integer divisible by \(p\) which is a difference of two products, precisely one of them multiplied by \(2^{|j-j_i|}\). It is nonzero since the other product is odd. Both unshifted products have magnitude less than \(2^{\ell_i+\ell_0}\). Consequently

\[
       |j-j_i|\ge L-\ell_i-\ell_0-2 .
\]

Thus \(j_i\) lies within \(2\ell_i+2\) positions of one endpoint of the \(L\)-bit range. Group indices by \(h\le\ell_i<2h\) for dyadic \(h\). The entire intervals of the bad starts in this group lie in the union of the first \(6h+3\) and last \(4h+3\) positions. Counting occupied positions with multiplicity at most \(2W\), and charging at least \(h\) per interval, gives at most \(32W\) per group. A wrong rational fraction at the correct start gives \(0\ne a c_0-c_i d_i\in p\mathbb Z\), whence \(\ell_i\ge(L-2)/2\). Total interval occupancy is at most \(2WL\), giving at most \(8W\) more bad columns for \(L\ge4\). Small primes can be checked directly. The number of bad columns is at most \(K\).

Enumerate omission sets of size at most \(K\), retaining the anchor as \(1/1\). For each set compute \(c'_0\), the least common multiple of retained reduced denominators. Try the multiplier

\[
                    b'=2^{j_0}c'_0/r_0\pmod p .
\]

Failure at an incorrectly guessed anchor or omission set is detected by the direct width computation. For the set of bad columns, \(c'_0\) divides \(c_0\) and \(c_0/c'_0\) is an odd common divisor of all retained \(c_i\), including the anchor. The new centered coefficients there are exactly the old ones divided by this divisor. They keep their starting positions and can only shorten. Omitted columns increase width by at most \(K\). The retained introduction ordering is identical. At any new prefix match its retained portion to an original prefix. The two subsets differ in at most \(K\) positions, changing at most \(2K\) original path adjacencies. This proves the claimed bounds. Even at a false guess the lcm has at most \(dL\) bits. One can reject if it vanishes modulo \(p\).

The algorithm covers any input admitting a sufficiently cheap scalar and original graph frontier. With polylogarithmic widths and alphabet bit lengths the combined acquisition and transfer have quasipolynomial bit cost. An unrestricted upper bound on these widths for native minimum windows is open. For native prime checks this addresses a different regime from the equal-residue pair source. [Residue pair preparation](RESIDUE_PAIR_PREPARATION.md)

### Native control

The executable scrambles all check coefficients of \((n,p,\omega)=(16,65537,2)\) by the input scalar 317. It tests 32 distinct singleton-derived gauges and selects 11991, reducing gap width from 16 to zero. The native word \(X-2\) gives an input-derived incumbent of five, so digits of magnitude at most two suffice. Three carry lifts, 663 cached states and 750 digit trials give 32 distinct native words, all of energy five. The normalized source is uniform on those 32 words. At translated residue three, three carry lifts, 746 states and 890 digit trials give both energy-two minimizers. Independent enumeration of all 174,881 words through five, including zero, verified both entire output sets.

On a controlled five-column example with no one-bit hidden coefficient, 68 modular fraction tests recover a width-one gauge. A second controlled instance at \(p=251\) produces fitted denominators \(7,5,1\) for one anchor guess. Trying every single omission gives widths \(2,4,4\) from an initial four. The omission giving width two removes a genuine endpoint misfit. Additionally, 5,212 floor-sum fits agree with exhaustive small-prime fractions. Run `python3 experiments/blind_radix_gauge.py`. [Executable](../code/experiments/blind_radix_gauge.py)
