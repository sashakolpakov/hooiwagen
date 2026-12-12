# A two-level interval search for the native split-prime minimum

For a power of two $n$ and a prime $2^{n/4}\le p<2^{n/4+1}$, let $\omega$ have order $2n$ modulo $p$. Write $\sigma(x)=\sum_j x_j\omega^j\bmod p$ and $q(x)=\sum_j x_j^2$. The search returns a shortest nonzero integer vector in $\ker\sigma$, with probability at least $1-2^{-\lambda}$. The bounds are
$$
 2^{(.14086+o(1))n}\operatorname{poly}(S,\lambda)\quad\text{gates},
 \qquad 2^{(.10314+o(1))n}\operatorname{poly}(S,\lambda)
 \quad\text{bits and qubits}.
$$
Here $S$ is the input length. The search uses explicitly built tables and fixed sorting networks. The exponential bounds cover every prime and root in this family.

## Splitting a minimum twice

Use the certified [native energy cap](FINITE_HARMONIC_JOIN.md), $U\le .067600n$ for all sufficiently large $n$, and its finite fallback. Exhaust the ball up to $n^{2/3}$ first. For each integer $n^{2/3}<B\le U$, try every odd-coordinate count $0\le\nu\le B$. Analyze $B=\mu$ and fix a minimum $f$ with this count. Split $f=g+h$ by independent floor/ceiling choices on odd coordinates and exact halving on even ones. Write $s=\lceil\sqrt B\rceil$ and set
$$
 Q=\lceil(B+\nu)/4\rceil+2s,\qquad T=\lceil Q/2\rceil+2s.
$$
At least half of the $2^\nu$ choices satisfy $q(g),q(h)\le Q$ and each of $g,h$ has at least $\nu/2-2s$ odd coordinates. Indeed the two energy errors are opposite and the error variance is at most $B/4$. On the odd positions of $f$, the number assigned an odd value in $g$ is binomial with variance $\nu/4$, and $h$ receives the complement. Two applications of Chebyshev give total failure at most $1/8$. Distinct choices at one $g$-syndrome have multiplicity at most two, since their difference has energy at most $\nu\le\mu$, and equality requires every sign to change.

For each such $g$, split again as $g=a+b$. At least half its parity choices give $q(a),q(b)\le T$, by the same variance bound and $q(g)\le Q<B$ for large $B$. Their $a$-syndromes are distinct since differences of choices have energy at most $q(g)<\mu$. The same conclusions hold for $h=c+d$. No disjointness between $a$ and $b$, or between $c$ and $d$, is required.

## Three translated intervals

Let $M=2^{\max(0,\nu-8)}$ and $H=2^{\max(0,\lfloor\nu/2\rfloor-2s-16)}\le M$. Use intervals $J_0,J_1,J_2$ in the cyclic group of respective sizes $\lfloor p/M\rfloor,\lfloor p/H\rfloor,\lfloor p/H\rfloor$. A denominator of 1 uses the whole group. Choose a common uniform $A\in\mathbb F_p^*$ and independent uniform shifts $u,v,w\in\mathbb F_p$. Test
$$
 A\sigma(g)+u\in J_0,\quad -A\sigma(h)+u\in J_0,\quad
 A\sigma(a)+v\in J_1,\quad -A\sigma(c)+w\in J_2 .
$$
The root tests agree on the same $f$. They imply the corresponding leaf tests $A\sigma(b)+u-v\in J_0-J_1$, $ -A\sigma(d)+u-w\in J_0-J_2$. These difference intervals have at most $2p/H$ elements. Build the four complete leaf tables passing these tests and $q\le T$.

For $M>1$, select in the analysis exactly $16M$ distinct good $g$-syndromes with one representative each. There are at least $2^{\nu-2}\ge16M$. The count passing the root test has mean at least eight and variance at most its mean by two-transitivity of the affine permutations. Thus the chance that none passes is at most $1/8$. For any fixed representative $g$, $H>1$ gives at least $2^{\nu/2-2s-1}\ge 2^{15}H$ eligible distinct $a$-labels. With the independent leaf shift and uniform multiplier, the chance that none passes is at most $2^{-14}$ by the same second moment. This also bounds failure to find a $c$ for the associated $h$. A denominator $H=1$ has zero failure. Conditional on the multiplier and both leaf shifts, the independent root shift makes the root acceptance probability at most $1/M$. Consequently the expected number of passing representatives having either leaf failure is at most $16M\cdot 2^{-13}/M$. Constant probability remains for a common witness. This argument does not condition the multiplier on an already selected root. When $M=1$, $H=1$ and every representation passes.

## Building the leaf tables

Fix $t=1/116$. Let $D(t)=1+2t+2t^4/(1-t^5)\ge\Theta(t)$ and $V=\lceil D(t)^n t^{-T}\rceil$. This integer bounds the entire leaf ball. The expected number of retained vectors in any leaf is at most $2V/H$, without a balance hypothesis on any syndrome.

For each leaf use the [heavy-coordinate and cyclic-half enumeration](REPRESENTATION_JOIN.md) at threshold $T$. There are $K=2^{o(n)}$ choices of a heavy vector and a cut. In a pattern each coordinate half-list has size at most $D(t)^{n/2}t^{-T/2-O(\sqrt{n\log n})}\le 2^{o(n)}\sqrt V$. Generate interval-passing pairs by sorted endpoint sweeps of these two lists, compute the actual full leaf energy, and discard vectors outside the ball. Each raw pair passes with probability at most $2/H$ even when its energy exceeds $T$. Sum the bounds over patterns, then deduplicate the resulting leaf vectors. Concretely, cap the aggregate raw emissions per leaf at 256 times $\sum_{\rm patterns} \lceil 2L_1L_2/H\rceil$, using the actual two half-list sizes, or their computable pattern bounds. Cap each deduplicated table at $l=\lceil512V/H\rceil$. Markov gives total abort probability at most $1/32$ for these eight caps. Expected sizes are used only to establish survival. The caps give worst-case gate and space bounds $2^{o(n)}(\sqrt V+V/H)\operatorname{poly}(S)$. The four tables represent all passing leaf vectors on a nonaborted trial.

## Root ranks and repeated pair representations

Rank the raw records $g=a+b$, $h=c+d$ with transformed root keys in $J_0$. Each fixed pair from the full leaf ball passes its root and first leaf tests with probability at most $1/(MH)$ by independent translations, irrespective of the common multiplier. Thus the expected raw count per side is at most $V^2/(MH)$. Compute exact counts by the [sort-and-scan rank circuit](QUANTILE_JOIN.md), and abort above $256\lceil V^2/(MH)\rceil$ per side. Root ranks use no energy filter at this stage. The two count caps lose at most $1/128$ in success probability.

At $B\le\mu$, the following bounds apply to every key.

* A single leaf syndrome occurs at most three times for large $B$. Distinct leaf vectors of that syndrome are separated in squared distance by $B$, and all have energy at most $T\le B/4+O(\sqrt B)\le B/3$. Summing pairwise squared distances proves multiplicity at most $B/(B-2T)\le3$.
* Consequently a fixed key has at most $3l$ raw pair records on each side. Once $a$ and the key are fixed, $b$ is sought at one syndrome. The leaf tables contain distinct vectors.
* After checking $q(g),q(h)\le Q\le B/2+2s+1$ and deduplicating by the side and vector, the number per side per key is $F=2^{o(n)}$. For an explicit bound one may take $F=100U\,2^{\lceil 1000(n+1)/\lfloor\sqrt B\rfloor\rceil}$ for sufficiently large $B$. To see it, lift the ball to the sphere of radius $\sqrt Q$ in dimension $n+1$. If $Q<B/2-1$, the pairwise-distance bound gives at most $B$ points. Otherwise a cap of cosine $\sqrt{(Q-B/2+1)/Q}=O(B^{-1/4})$ lies in a ball of squared radius $B/2-1$, containing at most $B$ points. For a uniform direction obtained by normalizing independent standard Gaussians, the first coordinate in $[2s'\sqrt{n+1},2s'\sqrt{n+1}+1]$ and the remaining squared norm at most $2(n+1)$ suffice for cap membership at cosine $s'\le1/2$. These independent events have probability at least $.01 e^{-3(n+1)(s')^2}$ for large $n$. Averaging over the cap center gives the stated bound.

Set $L=\max(l,F^2)$. For all sufficiently large dimensions $L=l$, since $B>n^{2/3}$ makes $F=2^{o(n)}$ and $D(t)^n$ supplies a positive exponential factor in $V/H$. Split the combined raw ranks into chunks of $c_0=\lceil L/F\rceil$. Binary search prefix counts for the two endpoint keys. Report all raw records in the key interval, including entire endpoint groups. There are at most $c_0+12l$ such records. Compute full-vector energies and deduplicate before root pairing. The interior key groups together have at most $c_0$ raw records and hence at most $c_0 F$ opposite partners in total after deduplication. The two endpoint groups require at most $2F^2$ cross-pairs. Check nonzero output, congruence and actual $q(g+h)\le B$ on each. All counting, sorting, reporting, validation, pair expansion and uncomputation take $O(L)\operatorname{poly}(S)$ gates and workspace per chunk by batched sorting. Enforce each size and multiplicity cap even after the first feasible $B$. Distinct subleaf representations of an equal eligible $g$ can be discarded because the final test uses only $g,h$.

The capped number of chunks is $O(1+V^2F/(MHL))=O(1+VF/M)$. One marked chunk yields a verified vector. Bounded quantum search and extraction therefore cost
$$
 2^{o(n)}\max\{\sqrt V,V/H,V^{3/2}/(H\sqrt M)\}\operatorname{poly}(S,\lambda)
$$
gates and $2^{o(n)}\max(\sqrt V,V/H)\operatorname{poly}(S,\lambda)$ space. All probability losses above total less than $1/4$ before quantum search. Repeating independently $O(\lambda+1)$ times suffices at the true threshold and correct odd count. An incorrect minimum requires missing this threshold.

Both $\log_2(V/H)$ and $\log_2(V^{3/2}/(H\sqrt M))$ are maximized in their linear upper bounds by $\nu=B=.067600n$, since $\log_2(116)/8>1/2$ and $3\log_2(116)/16>1$. Then $n^{-1}\log_2 V\le .140561949+o(1)$, giving unpadded exponents .14325 and .10677. All finite geometric checks can fall back to ordinary enumeration for bounded $n$.

## Padding the two child splits

Use the preceding unpadded algorithm when $B\le .064n$ or $\nu\le .85B$. Otherwise take $j=\lfloor .0017n\rfloor$. For each fixed good $g$, in addition to its parity choices choose $j$ zero coordinates and put opposite unit entries on the two leaves there, in either order. Apply this independently to $h$. The resulting $a$ vectors are distinct, and the number of eligible $a$ choices gains a factor of at least
$$
 D_{\rm in}=2^j\binom{n-Q}{j}.
$$
Their exact squared distances from $g/2$ are $o_g/4+j$, with $o_g$ the number of odd entries of $g$. The squared distance between two choices is at most $o_g+4j\le Q+4j<B$. Hence all their syndromes remain distinct. Each leaf gains energy exactly $j$ and the intermediate energies do not change.

Increase $T$ by $j$, multiply $H$ by $D_{\rm in}$, and use $t=1/106$. Before doing so, require the old $H>1$, $HD_{\rm in}\le M$, $Q+4j<B$, $T+j\le B/3$, and $n-Q\ge j$, using the unmodified values in these tests. A failed test selects the unpadded fallback. All these tests pass uniformly for large $n$ in the active range. In particular the upper entropy rate for $\log_2 D_{\rm in}/n$ is at most $.0017+H_2(.0017)<.020$, while $\nu/(2n)>.0272$. The leaf survival, table generation, raw-key and distinct-intermediate bounds hold with the updated parameters.

For large $n$, $n-Q\ge .9661n$, so $\log_2 D_{\rm in}/n$ is at least
$$
 .0017+.9661 H_2(.0017/.9661)-o(1)>.01970626-o(1).
$$
Using this conservative lower bound, the upper bounds for the padded rates increase with both $B$ and $\nu$. Set $B=\nu=.067600n$, and let $v=\log_2 D(1/106)+(.067600/4+.0017)\log_2(106)$. The gate exponent is at most $1.5v-.067600-.01970626<.14086$ and the workspace exponent is at most $v-.067600/2-.01970626<.09861$. These dominate the half-list generation exponent $v/2$. In the unpadded ranges the two extreme pairs $(B/n,\nu/n)=(.064,.064),(.067600,.85\cdot .067600)$ suffice by monotonicity. Their largest gate and space rates are below .140345 and .10314, respectively. This proves the opening bounds. The [certificate and exact tied-key replay](../code/experiments/nested_interval_join.py) check the numerical ledger and the raw-rank predicate.
