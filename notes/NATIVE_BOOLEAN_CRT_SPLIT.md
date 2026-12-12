# Recovering first-shell signs by small-prime representation splits

Suppose the support and all positive coefficient magnitudes of one native shortest word are supplied. A randomized classical algorithm recovers a verified signed word of those magnitudes in time
$$
  2^{2\log_2(9/8)s+O(\log^2 L+s/\log L)}\operatorname{poly}(L)
$$
with probability at least $2/3$, where $s$ is the support size and $L\ge 16$ is the bit length of the input plus $s$. The assumptions are a single odd native prime and the ordinary squared coefficient norm. The exponent is $0.339850003s+o(s)$ when $\log^2 L=o(s)$, in particular for $L=\operatorname{poly}(s)$. There is a simpler one-level construction with leading exponent $\tfrac12 H_2(1/4)s=0.405639063s$. All modulus factors have numerical size $2^{O(\log^2 L)}$. Both algorithms can instead use factors of size $\operatorname{poly}(L)$ and incur an arbitrarily small fixed additional coefficient of $s$ in the exponent.

The underlying time exponent already follows from the bounded-concentration subset-sum theorem of Austrin, Kaski, Koivisto and Nederlof. It gives $O^*(2^{0.3399s}\beta^4)$ for maximum raw subset-sum multiplicity $\beta$. Shortestness gives $\beta\le 2$ here, as proved below, and only $O(s)$ ordinary targets need testing. Their algorithm uses modular representations, building on Howgrave-Graham and Joux. The proof here gives an implementation with products of small odd primes and pays their effect on retention at both levels. Acquiring the magnitudes or certifying they come from a minimum is a separate problem. [Austrin et al., *Subset Sum in the Absence of Concentration*](https://doi.org/10.4230/LIPIcs.STACS.2015.48) · [Howgrave-Graham and Joux, *New generic algorithms for hard knapsacks*](https://eprint.iacr.org/2010/189)

## The integer target and the promise

Write $p$ for the native prime, $\omega$ for the input root, $i_j$ for the supplied sites and $d_j>0$ for their magnitudes. Put $w_j=\operatorname{center}_p(d_j\omega^{i_j})$, $W=\max(2,\sum_j|w_j|)$, and $B=\sum_j d_j^2=\mu(P)$. A positive-sign set $S$ satisfies
$$
    2\sum_{j\in S} w_j\equiv\sum_{j=1}^s w_j\pmod p .
$$
Either orientation may be returned. Try every cardinality $k\le\lfloor s/2\rfloor$ and every integer $T\in[-W,W]$ satisfying this congruence for the subset sum. There are $O(s+1)$ targets since $p$ is odd and $|w_j|<p/2$. Test $k=0$ directly.

If $U,V$ are distinct, equality of their subset sums modulo $p$ produces a nonzero native word with squared cost $\sum_{j\in U\triangle V}d_j^2$. It follows that distinct subsets with $U\triangle V\ne[s]$ have distinct residues, hence distinct raw integer sums as well. A collision partner must therefore be the exact complement, giving maximum raw-key multiplicity two. In particular all subset sums inside one planted $S$ are distinct. This also bounds the number of partners in the final exact join, where the prospective subsets need not be planted. We can enumerate signs directly for $s<8$.

Use two physical lanes $A,C$. For each cyclic interval $A$ of length $\lfloor s/2\rfloor$ in the supplied site order, let $C$ be its complement. For some interval the hidden counts equal $a=\lfloor k/2\rfloor$ and $b=k-a$. Indeed the mean count in $A$ is $k\lfloor s/2\rfloor/s$, counts move by at most one, and $a$ is one of the floor or ceiling of the mean. Hence one of the $s$ tries balances the fixed $S$. Every complexity below pays for all $(k,T,A)$.

When splitting a subset of prescribed lane counts $(c_1,c_2)$, its first child takes $\lfloor c_i/2\rfloor$ sites on lane $i$ and the second takes the rest. The number of different first children of any such parent is
$$
   N(c_1,c_2)=\prod_{i=1}^2\binom{c_i}{\lfloor c_i/2\rfloor},
   \qquad 2^{c_1+c_2}/(s+1)^2\le N(c_1,c_2)\le2^{c_1+c_2}.
$$
Every first child of a fixed parent has a different raw integer sum.

## Occupied residues of one family

Take $Q=2^{\lceil\log_2 L\rceil^2}$ and sample from the odd primes in $[Q,2Q]$. Their list can be sieved once in $Q\operatorname{poly}(\log Q)$ bit operations. There are at least $cQ/\log Q$ primes for an absolute $c>0$, by the prime number theorem. Any nonzero integer $|d|\le2W$ has at most $\log(2W)/\log Q$ different prime factors in this interval. For a product $M$ of $r$ independent sampled primes,
$$
 \Pr[M\mid d]\le (D/Q)^r,\qquad D=\max(1,c^{-1}\log(2W)).
$$
Sampling with replacement is allowed. The join uses the product including prime powers. A repeated factor only makes the divisibility event smaller than the event that each sampled prime divides $d$.

Take $N$ distinct raw integers of absolute value at most $W$. Set $r=\lfloor\log_{2Q}N\rfloor$ and $m_*=(2Q)^r$, so $Q^r\le M\le m_*\le N$. Let $C_M$ count ordered pairs of the $N$ keys equal modulo $M$, including the diagonal. Then
$$
  \mathbb E C_M\le N+N(N-1)(D/Q)^r,
  \qquad
  \mathbb E C_M \le K N^2/m_*,
  \qquad K=1+(2D)^r .
$$
The second estimate uses $m_*\le N$. It holds also if $r$ was chosen smaller than $\lfloor\log_{2Q}N\rfloor$. Given $M$, at least $N^2/C_M$ residues are occupied by Cauchy-Schwarz. A uniform target residue therefore hits with unconditional probability at least
$$
    \frac{N^2}{m_*}\mathbb E(1/C_M)\ \ge\ 1/K .
$$
Equivalently this is the second-moment lower bound for the number of planted representations in the sampled bucket, with the possible modulus sizes handled explicitly. The case $r=0$ uses $M=1$ and always hits. There is an implementation bound $\log_2 K=O(s/\log L)$ for every family below, since $D=O(L)$ and $r\le s/\log_2(2Q)$. The floor in $r$ costs at most $\log_2(2Q)+r$ bits of modulus size compared with $N$.

## One representation level

For $(k,T,A)$ put $N_1=N(a,b)$. Form $M$ with $r=\lfloor\log_{2Q}N_1\rfloor$ and draw $R$ uniformly modulo $M$. Build the two tables of candidate subsets $U,V$ of their prescribed lane counts with subset sums $R,T-R$ modulo $M$. To build either table, enumerate the two independent physical-lane sublists of the requisite cardinalities. Sort by residue modulo $M$ and emit only matching pairs, retaining their uncentered integer sum and their physical masks. The final join looks up $T-\sum_Uw_j$ as an exact integer in the $V$ table, checks disjointness, and verifies the original congruence. Every candidate $V$ has size at most $k/2+1$, so two distinct candidates have proper symmetric difference for $s\ge8$. There is at most one $V$ per exact key. Lookup and disjointness therefore cost at most a polynomial factor times the sizes of these tables.

On the correct $(k,T,A)$ the $N_1$ representations of $S$ give distinct raw first-child sums. The occupied-residue bound gives success probability at least $1/K$ in that arm. Define $x=k/s$, $H=H_2$ and $D_L=\log^2 L+s/\log L$. The base-two log of the largest physical sublist is at most $sH(x/2)/2+O(\log s)$ by the binomial bound. A full candidate table before its modular filter has size at most $2^{sH(x/2)+O(\log s)}$. Each entry is retained with probability $1/M$ conditional on $M$. Using $\log_2 M\ge k-O(D_L+\log s)$ shows that its expected filtered size is at most $2^{s(H(x/2)-x)+O(D_L+\log s)}$. On $0\le x\le1/2$, the maxima of the two leading coefficients are
$$
   H(1/4)/2=0.4056390622\ldots,\qquad \log_2(5/4)=0.3219280949\ldots .
$$
This prices actual matching pairs including false preliminary modular matches. No array indexed by $M$ is needed.

## Two representation levels

Split each of $U,V$ again, balancing the same two physical lanes at each split. For their prescribed counts let $N_U,N_V$ denote their respective numbers of representations. These numbers depend only on lane counts and satisfy $\log_2 N_U,\log_2 N_V=k/2+O(\log s)$. Take
$$
 r_1=\lfloor\log_{2Q}N_1\rfloor,\qquad
 r_2=\lfloor\log_{2Q}\min(N_U,N_V)\rfloor .
$$
Here $r_2\le r_1$ by monotonicity of central binomial coefficients. Draw $r_1$ independent primes. Write $M_1$ for their product and $M_2$ for the product of the first $r_2$. Draw $R_1$ uniformly modulo $M_1$, and independently $R_U,R_V$ uniformly modulo $M_2$. The two quarter groups of $U$ use residues $R_U,R_1-R_U$ modulo $M_2$. Those of $V$ use $R_V,T-R_1-R_V$. Join their resulting pairs with total residues $R_1,T-R_1$ respectively modulo $M_1$. Test disjointness within each pair and deduplicate the physical $U$ and $V$ before the same final exact integer join. Deduplication matters since a half has many quarter-group representations.

**Simultaneous retention.** Fix a true balanced $S$ and consider all its $N_1$ root representations. For each representation examine the two collision counts of its children at the common $M_2$. Call its child bad if its collision count exceeds $64K N_i^2/(2Q)^{r_2}$, where $K=1+(2D)^{r_1}$. For every fixed child, the probability of being bad is at most $1/64$ by the preceding moment bound. Therefore the expected fraction of root representations where at least one child is bad is at most $1/32$. With probability at least $15/16$, at least half of the representations have both children good. The root collision count is at most $8K N_1^2/(2Q)^{r_1}$ with probability at least $7/8$. These two conditions occur together with probability at least $13/16$. This uses the marginals of the nested prime products.

Under those conditions, Cauchy-Schwarz on the good half of the root representations gives at least $(2Q)^{r_1}/(32K)$ occupied good residue buckets. The root target hits one with probability at least $1/(32K)$. Choose any good planted representation there for the analysis. Its two sets of quarter representations each occupy at least $(2Q)^{r_2}/(64K)$ buckets. The two independent child draws both hit with probability at least $(64K)^{-2}$. Thus a fixed correct arm succeeds with probability $\Omega(K^{-3})$ in one trial. Dependence among children, between the two modulus levels, and between work and success is allowed.

**List and join work.** Write all bounds below as base-two exponents up to $O(D_L+\log s)$. We have $\log_2 M_1\ge k-O(D_L+\log s)$ and $\log_2 M_2\ge k/2-O(D_L+\log s)$. Building a quarter by a physical-lane join requires at most $sH(x/4)/2$ for a raw lane list, and $s[H(x/4)-x/2]$ for the expected number of matching physical pairs. Each of the four quarter targets is marginally uniform modulo $M_2$ given the moduli. The largest of these two coefficients through $x=1/2$ are $H(1/8)/2=0.27178222\ldots$ and $H(1/8)-1/4=0.29356444\ldots$.

At a half join, allow every possible ordered pair of quarter subsets of the required sizes, including overlaps. There are at most $2^{2sH(x/4)+O(\log s)}$ such pairs. For any fixed pair to reach the half join, its summed integer key must prescribe $R_1$ modulo $M_1$ and its first quarter must prescribe $R_U$ or $R_V$ modulo $M_2$. Conversely these prescriptions impose the second quarter congruence since $M_2\mid M_1$. Conditional on the moduli the probability is exactly $1/(M_1 M_2)$. Hence every emitted pair, including repeats and immediate disjointness rejections, is charged within the expected exponent
$$
  s[2H(x/4)-3x/2]\le 2s\log_2(9/8)=0.3398500029\ldots s .
$$
The maximum occurs at $x=4/9$. Sorting allows each join to skip incompatible pairs. The final exact join still has at most one deduplicated partner per key. This proves the expected one-trial work bound even when the arm contains no solution.

## Stopping and bit costs

For the one-level algorithm take a constant multiple of a common upper bound for $K$ independent trials per arm. For the two-level algorithm use a sufficiently large constant times the cube of that bound. The correct arm misses with probability at most $1/12$ by increasing the constant. Count all arms, including failures. By linearity their aggregate expected work is bounded by the stated time with suitably chosen absolute constants. Cap the **whole** batch at twelve times this work bound. Its probability of overrunning is at most $1/12$ by Markov's inequality, regardless of dependence between long lists and exposure of a solution. This gives success probability at least $5/6$ after truncation. Independent bounded batches reduce the failure probability further. Every returned word is checked exactly. An exhausted batch reports a miss. On the promise, repeating bounded batches until a verified word is obtained also gives a Las Vegas expected-time algorithm.

All table and sorting operations use integer sums of bit length $O(L)$, moduli with $O(s)$ bits, and $s$-bit physical masks. Sorted lists and output-sensitive range scans suffice. The number of distinct counts and lanes tried is polynomial in $s$. Uniform integers can be sampled by rejection with expected polynomial bit cost, included in the batch budget. Sieve work and storage are covered by $2^{O(\log^2 L)}$. With $Q=\lceil L^c\rceil$ at a fixed sufficiently large $c$, the modulus-size loss is $O(c\log L+s/(c\log L))$ and $\log_2 K\le O(s/c)$, with an absolute implied constant; choosing $c$ for a desired slack gives the polynomial-factor-size variant when $\log L=o(s)$.

## Degree-32 check

The replay takes only the original prime $2^{96}+347265$, its root and the coefficient magnitudes of the previously certified energy-190 word. Its 22-site support has nonunit magnitudes. For this test we rotated the published magnitude vector by 22, chosen so that both orientations have eleven positive sites. This exercises a genuine second modular level on the finite input. The algorithm tries all $k$ up to eleven, all 22 lane positions and all eleven raw targets. It uses $Q=3$, primes 3 and 5, and one seeded randomized attempt in each arm. [Independent minimum certificate](AFFINE_CHART_RENEWAL.md#a-strict-comparison-at-degree-32)

The 2,904 arms generated 126,082 physical-lane records and visited 14,618,196 compatible modular pairs, including overlaps and duplicate partial representations. The 23 successful arms returned both orientations. Every hit used $M_1>M_2>1$. A complete two-list control with 2,048 subsets per half confirmed those were exactly the two signed solutions. The complete control is cheaper on this finite input. Run `python3 experiments/native_boolean_crt_split.py`. [Exact replay](../code/experiments/native_boolean_crt_split.py)
