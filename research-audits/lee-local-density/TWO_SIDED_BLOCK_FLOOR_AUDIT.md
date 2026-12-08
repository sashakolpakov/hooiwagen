# Independent audit of the two-sided prime window

The [two-sided construction](TWO_SIDED_BLOCK_FLOOR.md) retains the parity blocks, monomial readout and tagged decision threshold of [the original reduction](BLOCK_FLOOR_FIRST_MINIMUM.md). This audit proves uniform control of sparse tag evaluations and checks how much room is needed for both error probabilities. All lengths below are squared coefficient lengths unless specified otherwise.

## Few zeros of a bounded integral tag

Let $n$ be dyadic, let $\omega$ have order $2n$ in a finite field of odd characteristic $p$, and let $y=\sum_{i=1}^s c_iX^{a_i}\ne0$ have distinct sites $0\le a_i<n$, nonzero integral coefficients, and $\sum_i c_i^2\le R$ for a fixed integer $R\ge2$. Among any $k$ consecutive indices $j$, the fraction of zeros of $y(\omega^{2j+1})$ tends to zero uniformly as $p,k\longrightarrow\infty$. No split-prime or generic-position assumption on the tag is needed.

Here is an elementary quantitative proof. Set $u=\binom R2$ and $D=2^R(u+1)$. An upper bound for the zero fraction is

$$\min\{1,32[\min(k/4,2\log p/\log R)]^{-1/D}\}.$$

To prove it, suppose the zero fraction is $\delta>0$ and take the least dyadic $H\ge(16/\delta)^{2^R}$. Among the $u+1$ disjoint intervals $(H^j,H^{j+1}]$, $0\le j\le u$, one contains no order of a ratio $\omega^{2(a_i-a_{i'})}$: there are at most $\binom R2$ different pair orders. Write its left endpoint as $T$. If $k\ge4H^{u+1}$ and $2\log p/\log R\ge H^{u+1}$, choose a class of indices modulo $T$ on which the zero fraction is at least $\delta$. It has length at least $H$ and $p>R^{T/2}$.

On this progression merge sites having equal bases $\omega^{2Ta_i}$. The coefficient of any merged term is nonzero. Indeed within a group the dyadic integer $N=n/\gcd(n,\{a_i-a_{i_0}\})$ divides $T$ (use $N=1$ for a singleton). Factoring off the first monomial, the group sum at the initial odd evaluation is the reduction of a nonzero element of $\mathbb Z[\zeta_{2N}]$ at a primitive $2N$th root. Its coefficient sites are distinct modulo $N$ and their squared norm is at most $R$. The absolute algebraic norm is at most $R^{N/2}$ by Parseval and AM–GM. Vanishing in the finite field would force the rational integer norm to be divisible by $p$, which exceeds this bound. Distinct merged bases have ratios of order greater than $H$: the original orders are dyadic, and every ratio order larger than $T$ exceeds $TH$ by the gap choice.

A set of density $\delta$ in an interval of at least $H$ consecutive integers contains points of the form $j_0+\sum_{i\in S} h_i$ for all subsets $S$ of a set of $s'-1$ indices, with $1\le h_i\le H$, where $s'\le R$ is the number of merged bases. For an elementary proof, if the current density is $\tau$, partition the interval into blocks of length $B=\lceil8/\tau\rceil$. Provided the interval length $N'\ge B$, there are at most $2N'/B$ blocks. Cauchy–Schwarz on their populations gives at least $N'B\tau^2/8$ unordered pairs from the set in the same block. Some positive difference $h<B$ then gives overlap density at least $\tau^2/8$ between the set and its translate. Repeat on the intersection, always measuring density in the original interval. After $j$ steps density is at least $8(\delta/8)^{2^j}$, so $H$ suffices at each step and the last intersection is nonempty. The subset sums need not be distinct.

Write the sequence on the progression as $\sum_{i=1}^{s'} b_i\beta_i^j$. On this cube of zeros apply the commuting difference operators $\prod_{i<s'}(\mathrm{shift}_{h_i}-\beta_i^{h_i})$ at its initial point. All terms except the last disappear. Its value is nonzero because $b_{s'}\ne0$ and each surviving ratio $\beta_{s'}/\beta_i$ has order larger than $H$. This is a contradiction, including the case $s'=1$ of an empty product. Hence $H^{u+1}>\min(k/4,2\log p/\log R)$; since $H\le(32/\delta)^{2^R}$ the asserted estimate follows.

## Optimizing the price and accounting for NO draws

Write $A=\log_n p$. For any fixed $\epsilon>0$ with $1\le A\le\sqrt2-\epsilon$, choose the squared tag price $a=\lceil\gamma d\rceil$ so that, with fixed positive slack,

$$\frac{2-A}{2+A}<\gamma<\min(1/2,3-2A).$$

The left endpoint is at most $1/3$ and exceeds $3-2\sqrt2>1/6$. The gap to $3-2A$ is positive precisely for $A<\sqrt2$ in this range. Compactness gives uniform slack. If exact implementation is needed, use a fixed finite rational mesh for $A,\gamma$ and test the corresponding bounds on $A$ by integer-power comparisons. Take enough polynomial degree padding, and $s_0/d$ small enough (where $s_0$ counts payload vertices), depending only on $\epsilon$. Let $e=1$ in the split case, $e=2$ in the reciprocal case, and $\ell=ek$ the least such multiple with $2\ell\ge d+a$. The zero-tag and odd-tag arguments are unchanged. The only affordable nonzero even tag grades are $2,4,6$, since $a>d/6$ and $7a>d+a$.

For a fixed nonzero even tag $y$, every residual $x$ through the base cutoff $d+a$ has $\|x\|_1\le\|x\|^2\le d-a$. With a uniform syndrome $b\in\mathbb F_{p^e}^k$, the event $S(x)=bS(y)$ has probability at most $p^{-\ell(1-o(1))}$: at each nonzero evaluation of $y$ it fixes a different independent component of $b$. The preceding bound gives the $o(1)$ uniformly with $R=6$. There are at most $(2n+1)^6$ tags and $(2n+1)^{d-a}$ residuals by padded signed-unit encodings. The union-bound exponent to base $n$, divided by $d$, is therefore at most

$$1-\gamma-A(1+\gamma)/2+o(1)<0.$$

The strictly negative margin is uniform in the chosen interval for $A$. Thus the probability that any even tag interferes is $n^{-\Omega_\epsilon(d)}$. The union bound is unconditional on other events. It replaces deterministic rejection by two-sided error. On the complementary event, the integer score and the small real-operator perturbation separate every NO instance exactly as in the original proof. A valid YES witness survives irrespective of extra competitors.

For YES, use the same coset Fourier bound and $\ell$-slot Parseval calculation as in the original proof, with $f=d-s_0$ filler slots. With sufficiently large degree padding the relative variance exponent to base $n$ is at most $(A-2)f+\ell+o_\epsilon(d)$, where the padding error can be made an arbitrarily small fixed multiple of $d$. This is strictly negative since $\gamma<3-2A$ and $s_0/d$ is sufficiently small. A union bound over $2^{s_0}$ assignments is harmless. Together these estimates give a two-sided conditional reduction for primes through $n^{\sqrt2-\epsilon}$. They do not establish a supply of split or reciprocal primes with this bound at the required input sizes.

## When one norm-two tag actually gives a false YES

The same mixing proof detects a lower obstruction to making $a$ too cheap. Fix the tag $y=1-X^Q$, where the primary layout has $Q=O(d^2)$ divisible by $d$. Its refined parity vanishes and all evaluations $S(y)$ are nonzero. Let $t$ be the largest even integer at most $d-a-1$. In each of $t/2$ distinct residue classes modulo $Q$, choose two independent signed sites, one from the even and one from the odd subsequence of its exponent coset. The two physical supports in a class are disjoint because $n/Q$ is even. Consequently every resulting $x$ has squared cost $t$ and $D_Q(x)=0$. The combined grade $t+2a$ is at most $d+a-1$.

The $t$ independent slots each have $n/Q$ choices from a full multiplicative coset. For $t\ge\ell$ their syndrome obeys exactly the previous variance estimate with $f$ replaced by $t$. It therefore covers $1-n^{-\Omega(d)}$ of uniform syndromes when, at fixed positive slack and sufficiently large degree padding,

$$ A<2-\frac{1+\gamma}{2(1-\gamma)}.$$

Since $bS(y)$ is uniform, in this range the single tag gives a vector a full base grade below the decision cutoff with probability $1-n^{-\Omega(d)}$. With the original perturbation the vector stays below the decision threshold, even on a NO graph: its energy changes by less than $1/4$, and the threshold differs from $d+a$ by less than $1/4$. This is a lower bound on actual erroneous vectors for the unfiltered construction in the stated parameter range. It is separate from the sufficient union bound and is compatible with the optimized price above.
