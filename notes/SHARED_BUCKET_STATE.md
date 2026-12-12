# Preparing a native state from a shared residue interval

At the native split write $f=a(X^2)+Xb(X^2)$, $\theta=\omega^2$, with $\omega$ of order $2n$ modulo $p$. Let $X_L,X_R$ be finite sets of physical child words with fixed membership and ordering rules. Use labels $s_L(a)=a(\theta)$ and $s_R(b)=-\omega b(\theta)$ in $\mathbb F_p$. Put
\[
 A=s_L(X_L),\quad B=s_R(X_R),\quad U=|A\cup B|,\quad J=|A\cap B|.
\]
For each shared label $r$, let $a_r,b_r$ be the first word of each child with that label. A common random interval gives a preparation within trace distance $\sqrt\delta$ of the physical state
\[
 |\Phi\rangle=J^{-1/2}\sum_{r\in A\cap B}|a_r(X^2)+Xb_r(X^2)\rangle
 \qquad (J>0).
\]
Every heralded output satisfies the original prime congruence. The amplitudes here give equal weight to shared **labels**, including when their physical fiber sizes differ. If the two child energies are positive and sum to the original minimum, every output is a mixed shortest word.

## The child operation and the acceptance cost

On a supplied $t\ne0$, $b_0\in\mathbb F_p$ and integer interval $I\subseteq[0,p)$, the child operation returns the first physical word with $[t s+b_0]_p\in I$, or an empty flag. Here brackets take values in $[0,p)$. Require the same child order for every call. Equivalently, an implementation may choose a feasible label in the interval and then run a separate canonical point solver at that label, charging both operations. The coherent version must include controlled calls, inverse calls and clearing work registers. The bound below charges the largest runtime on its entire queried input family. A prescribed-label CVP alone does not price an interval. A certified low-rank interval inverse can provide the operation on the supports and scales it covers. Wider calibration intervals require their own coverage or an alternative bound on $U$. [Single-interval inverse and its certificate](NATIVE_INTERVAL_INVERSE.md)

Suppose first $U\le U_0\le12U$ is known, $U>0$ and $0<\delta\le1/2$. Take $T$ to be the largest power of two at most $1+\lfloor\delta(p-1)/U_0\rfloor$. Partition $[0,p)$ into $N=\lceil p/T\rceil$ consecutive disjoint intervals of width $T$, truncating the last. Then $N=O(1+U/\delta)$. Prepare uniform registers for a hash $h(r)=[tr+b_0]_p$, with $t$ uniform nonzero and $b_0$ uniform, and a common interval index $j<N$. Compute both canonical child answers. Accept when both exist and their recovered labels agree. Uncompute the interval index by $j=\lfloor h(r)/T\rfloor$ and retain the hash for now. Both labels can be uncomputed from the physical words. The even and odd interleaving is a bijection.

For a fixed hash, a successful bucket gives exactly one canonical pair at one shared label. Distinct successful buckets give distinct labels. Let $S_h\subseteq A\cap B$ be that set of labels. If $r$ is alone in its bucket among $A\cup B$, both solvers select it. A bucket with several labels can also succeed. Returning the first word ensures it is the canonical representative of its own label even in a crowded bucket.

For two distinct labels their hash values form a uniform pair without replacement. The probability that they share a bucket is at most $(T-1)/(p-1)$, also at the short final interval. Consequently
\[
 \mathbb E_h |S_h|\ge J\left(1-(U-1)\frac{T-1}{p-1}\right)\ge(1-\delta)J.
\]
The squared norm of the successful branch is $P=\mathbb E_h|S_h|/N$. Its normalized amplitudes are equal on precisely the incidences $(h,r)$ with $r\in S_h$. Its inner product with $|\mathrm{uniform\ hash}\rangle\otimes|\Phi\rangle$ is $\sqrt{\mathbb E_h|S_h|/J}$. Undoing the uniform hash preparation therefore clears that register to trace error at most $\sqrt\delta$. This calculation accounts for the coherence between different dither choices. Measuring and discarding a successful interval label without clearing it would generally lose coherence between physical pairs.

With child cost $C$ for the two interval operations and their inverses, one joint trial costs $C+\operatorname{poly}(n,\log p)$ up to gate precision. The cost to herald a positive instance is $O((C+\operatorname{poly}(n,\log p))\sqrt{N/J})$ in expectation using amplitude amplification with unknown success probability. A bounded-error emptiness test can instead budget $O(\sqrt N\log(1/\xi))$ trials and inverses for failure probability $\xi$, since $J\ge1$ gives $P\ge(1-\delta)/N$. For a preparation with a coherent inverse, a constant-factor estimate of positive $P$ supplies the lower bound for fixed-point amplification. Charge estimation at order $1/\sqrt P$ with confidence amplification, then $O(\log(1/\epsilon)/\sqrt P)$ coherent calls. Finite gate and child-oracle errors add over those calls, so request accuracy $O(\epsilon)$ divided by their number per call. Taking $\delta=O(\epsilon^2)$ charges the $1/\epsilon$ dependence from the bucket count as well. [Unknown-success search](https://arxiv.org/abs/quant-ph/9605034) · [Fixed-point amplification](https://arxiv.org/abs/1409.3305)

## Estimating the union without writing its labels

An upper bound from explicit child counts can be used directly, with $U_0$ in the cost if it is loose. To obtain a constant-factor upper bound using child queries, first check whether either child is empty. For each width $W=1,2,4,\ldots\le p$, use independent affine hashes and test whether either child meets $[0,W)$. If $X$ counts union labels in that interval and $\lambda=WU/p$, sampling two labels without replacement gives $\mathbb E X=\lambda$ and $\mathbb E X^2\le\lambda+\lambda^2$. Thus
\[
 \frac{\lambda}{1+\lambda}\le q_W=\Pr[X>0]\le\min(1,\lambda).
\]
Estimate all $q_W$ to additive $1/16$ with failure probability at most $\xi$. Hoeffding's inequality and a union bound use $O(\log p\log((1+\log p)/\xi))$ calls in total. For each $q^+=\widehat q_W+1/16<1$, the quantity $\lceil p q^+/((1-q^+)W)\rceil$ upper-bounds $U$. Take the smallest of these bounds and $p$.

To see the factor guarantee, take the largest tested width with $\widehat q_W\le1/4$. The largest dyadic interval exceeds $p/2$ and meets any one fixed label with probability above $1/2$, so the next width exists. At $W$, $q^+\le5/16$; at $2W$, $q_{2W}>3/16$ implies $U>3p/(32W)$. The resulting bound is below $12U$ including rounding. If there is no such $W$, already $U/p=q_1>3/16$. Thus calibration costs polylogarithmically many interval searches, even for a numerical prime of exponential size, provided those searches themselves are affordable. No prime-indexed histogram is required.

## Cost on unrestricted child shells at the true minimum

There is an upper bound on the success probability of this preparation on almost every prime of the native interval $2^{n/4}\le p<2^{1+n/4}$. It concerns the full physical child shells at a true mixed energy split. Restricted child sets can have a much larger shared fraction.

Write $m=n/2$, let $E=\mu(P)$ and fix positive child energies $e+f=E$. Put $b=\lfloor E/2\rfloor$. In the more energetic child, fix four coordinates representing its excess energy above $b$ as four integer squares. On its other $m-4$ coordinates take every ternary word of weight $b$. For two members of one native child-label fiber, the fixed four coordinates cancel. Their remaining words have equal squared norm $b$ and squared distance at least $E$ because any nonzero difference in the child kernel gives a native parent word. Hence their inner products are nonpositive. There are at most $2m$ such words in a fiber by the Gram rank bound (for $b=0$ there is just one). In particular
\[
 U\ge \frac{2^b\binom{m-4}{b}}{2m}.
\]
This holds on each sufficiently large prime with $\mu(P)=E$ throughout the stated short-shell range. [Obtuse-set bound](NATIVE_TARGET_SELECTION.md#selection-without-a-table-indexed-by-the-prime)

Conversely $J$ is at most the number of compatible physical pairs. For fixed $e,f$, each pair from the ordinary shells specifies a nonzero integral cyclotomic word $x$ with $q(x)=E$. Its field norm has absolute value at most $E^{n/2}$ by Parseval and AM–GM. Each prime on which the pair is compatible divides that nonzero integer, regardless of the primitive root chosen. Thus the sum of $J$ over the interval primes is at most the ordinary pair count times $O(1+\log E)$. For $\beta=E/n$, $z=\beta/(2(1-\beta))$ and $H_2$ the binary entropy, the ordinary pair count is at most
\[
 z^{-E}\left(1+2z+\frac{2z^4}{1-z^5}\right)^n.
\]
The first three terms of the one-dimensional integer theta series are $1+2z+2z^4$, and successive exponents after four are separated by at least five. The corresponding ternary bound $z^{-E}(1+2z)^n$ equals $2^{n(H_2(\beta)+\beta)}$. For $0<\beta\le.06731$, $z<.0361$ and the correction to the base-two exponent per coordinate is below $.000005$. The binomial lower bound for $U$ has exponent $n(H_2(\beta)+\beta)/2-O(\log n)$, uniformly including the four reserved coordinates.

There are $2^{n/4-o(n)}$ interval primes in the requisite progression, and $E\le .06731n$ for sufficiently large $n$ by the signed-shell bound. The average over primes of $\mathbf 1_{\mu(P)=E}J/U$ is consequently at most $2^{-.038n+o(n)}$, since $(H_2(.06731)+.06731)/2+.000005<.212$. Markov's inequality and a union bound over $O(n^2)$ energy pairs give $J/U\le2^{-.03n}$ simultaneously at every true mixed split for all but an exponentially small fraction of the primes. The calibrated width satisfies $N\ge U/(1+\delta)$, and $P\le J/N$, so the heralded branch of this particular full-shell preparation has exponentially small mass there. This calculation uses neither uniqueness of a shortest orbit nor an independence assumption on its two halves. [Prime count](RAMIFIED_BLOCK_TRANSFER.md) · [Signed-shell energy bound](SIGNED_JOHNSON_JOIN.md)

## Exact small replay

On the previously studied input $n=4,p=73,\omega=10$, take positive exact child energies four and five. The selector uses the first lexicographic word in each interval, found by enumerating the two-coordinate child shell. It draws affine hashes and buckets without building a table indexed by the prime. The fixed-seed run obtained $U_0=12$, chose width four at $\delta=1/2$, and returned $(-2,-2,0,-1)$ after two classical sampling attempts. Calibration and those two attempts used 12,996 child calls and tested 51,532 individual child words.

An independent exhaustive calculation after selection found $U=8,J=4$ and certified global minimum nine. Summing all affine hashes gives exact branch probability $13/73$ and squared overlap $247/292$ with the uniform-hash, canonical-physical-pair product before clearing the hash. The sum includes 2,808 successful hash-label incidences in buckets with more than one union label. This last enumeration verifies the finite circuit probabilities; it is not part of the preparer's query cost. The chosen input and energies exercise a known mixed minimum. [Run the standard-library replay](../code/experiments/shared_bucket_state.py)
