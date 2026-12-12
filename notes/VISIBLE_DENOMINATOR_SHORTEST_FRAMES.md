# Hidden shortest frames near linear normalized minimum

Let $n$ be dyadic, $K=\mathbb Q(\zeta_{2n})$, $R=O_K$, and $q_0(x)=\operatorname{Tr}(x\bar x)/n$. Write $J$ for multiplication by $\zeta_{2n}$. There is an explicit distribution of ideals $I_0=(AH)^{-1}$ with the following properties, as $n\to\infty$. Write $L=\log_2 n$ and $s=\lfloor\log_2 L\rfloor$.

* With probability $1-\exp(-\Omega(n/L^3))$, the entire first shell of $(I_0,q_0)$ consists of the $2n$ signed coefficient axes. Its squared minimum divided by $(\det G)^{1/n}$ is $(1+o(1))n/L^6$.
* From any marked Gram presentation of an unknown positive rational multiple $\lambda q_0$, a zero-error expected quantum $n^{O(\log n)}\operatorname{poly}(S)$ procedure finds a verified word of Hermitian value $\lambda$ and its $2n$ rotations. On the stated first-shell event this returns every shortest vector. $S$ is the input bit length. Every mask has a solution with the required phase bounds. For a rare mask the recovered norm value need not be its minimum.
* There are $2^{\Theta(n)}$ distinct marked isometry classes with this conclusion, at any fixed common squared scale. The conjugation-stable ideal $H$ is visible in the input. Even for a typical fixed $H$ there are $2^{\Theta(n/\log n)}$ distinct good marked classes with a common Hermitian value ideal. The remaining hidden factor $A$ has $s$ uncertain conductor levels and $(NA)^{1/n}=(1+o(1))(5/4)^s$, which grows as a power of $\log n$.

## A distribution with bounded defect at every hidden level

Take disjoint rational primes $n^4\le p\le n^C$ completely split in $K$, with a sufficiently large absolute $C$. A polynomial-time deterministic construction supplies more than $n$ such primes. For example use the distinct odd residue classes $1+2nj$ modulo $2nM$, where $M$ is a power of two greater than $2n^4$. Linnik's theorem supplies a polynomially bounded prime in each class; fewer than $n^4$ classes can be occupied by primes below $n^4$. One may simply scan the progression $1\pmod{2n}$ with exact primality tests. Finding primitive roots of order $2n$ by trial is polynomial at this numerical scale. Fix the prime order and the root choices before sampling any bits. [Xylouris, *On Linnik's constant*](https://arxiv.org/abs/0906.2749)

At each degree $d_j=n/2^j$, $0\le j<s$, assign new primes in order until their product first reaches $(5/4)^{d_j}$. A fresh fair bit at each assigned prime selects a degree-one prime $P$ in $K_{d_j}=\mathbb Q(\zeta_{2d_j})$ or its complex conjugate. Extend the selected prime to $R$. Let $A$ be the product of these extended factors and put
$$
       \delta_j=\left(\prod_{p\text{ assigned to }j}p\right)^{1/d_j}.
$$
The overshoot in $\log\delta_j$ is $O(\log n/d_j)$. Consequently $5/4\le\delta_j<4/3<\sqrt2$ for large $n$, and $M_A=(NA)^{1/n}=\prod_j\delta_j=(5/4)^s(1+o(1))$. The number of assigned bits is $\Theta(n/\log n)$, by summing $\Theta(d_j/\log n)$ over the levels.

For $H$, assign further top-level primes. At each $p$, fix two disjoint conjugate pairs of sites, e.g. the roots $\{r,r^{-1}\}$ and $\{-r,-r^{-1}\}$ for one primitive $2n$-th root $r$ modulo $p$. A fresh independent fair bit selects one pair; put both its primes in $H$. Thus $H=\bar H$, and a selected pair has norm $p^2$. Stop when $M_{\rm tot}^2=(N(AH))^{2/n}$ first reaches $n/L^6$. This rule only uses the assigned rational primes. A single prime overshoots in $\log M_{\rm tot}^2$ by at most $4C\log n/n$, so $M_{\rm tot}^2=(1+o(1))n/L^6$. As $\log M_A=O(\log L)$, this stage needs $\Theta(n)$ bits. The lower bound $p\ge n^4$ ensures fewer than $n$ primes in the complete construction for all sufficiently large $n$. All products, comparisons and HNF bases have polynomial bit complexity. The displayed allocation is an asymptotic construction.

## Extracting the visible part and finding a word

A rational cyclic basis for $J$ presents the input as $(I,q_\alpha)$ with $q_\alpha(y)=\operatorname{av}(\alpha y\bar y)$. The form and ideal are computable by rational linear algebra. There is an unknown $v\in K^\times$ with $I=v(AH)^{-1}$ and $\alpha v\bar v=\lambda$. Form the intrinsic pairing ideal $V=\alpha I\bar I$. Then
$$
    V=\lambda D^{-1},\qquad D=A\bar A H^2,\qquad V\cap\mathbb Q=\lambda\mathbb Z.
$$
Indeed each rational prime has some site of valuation zero in $D$. At an $A$-prime the two opposite fiber choices give the same $A\bar A$, and together occupy $2\cdot 2^j<n$ sites. At an $H$-prime only the two selected top sites occur. Thus $D^{-1}\cap\mathbb Q=\mathbb Z$. Compute $\lambda$ as the positive generator of the intersection, then $D=\lambda V^{-1}$. The valuation-two part, with its exponents changed to one, is precisely $H$. The valuation-one part contains the hidden assignments only in conjugate pairs. Factoring $ND$ and splitting its prime ideals has expected polynomial quantum bit cost with verification; here the sampler's polynomial prime bound also permits classical trial division.

The target for the prescribed Hermitian-norm solver on $HI$ is $v\bar v=\lambda/\alpha$. For the true $v$ the integral cofactor $(v)/(HI)$ is $A$. At each step of the standard quadratic conductor tower the child cofactor is the greatest extended ideal divisor, obtained from the gcd with its sign translate since all support is odd. All factors born farther down the tower are extended and persist. Every factor born at the current level has exactly one site above its contraction, disjoint from its sign translate, and drops out. The normalized phase defect at this step is precisely $\delta_j$; the cofactor at all subsequent levels after level $s-1$ is one. Run asymmetric phase completion with the fixed bound $4/3$ and verify the field equation and membership of every proposed word. Repeat until a nonzero word passes. Every epoch has a constant success probability on every generated input. Multiplying a passing word by the powers of $J$ gives $n$ mutually orthogonal vectors of squared length $\lambda$ together with their negatives. [Phase-completion theorem, bit cost and verification](ASYMMETRIC_COFACTOR_PHASE_COMPLETION.md)

## Probability of a nonintegral word through one

All probabilities in this argument include the randomness of $H$. Label the independent bits by $i$. Their two alternative squarefree ideals have disjoint supports and the same norm $e^{w_i}$. At level $j$ of $A$ the weight is $2^j\log p$. For $H$ it is $2\log p$. Hence
$$
 W=\sum_i w_i=n\log M_{\rm tot}=O(n\log n),\qquad
 w_* = \max_i w_i=O(2^s\log n).
$$
Each nonintegral $y\in(AH)^{-1}$ with $q_0(y)\le1$ has denominator ideal $T=((y)+R)^{-1}$ dividing $AH$. The denominator-energy inequality gives $\log NT\ge (n\log2)/4$. At any rational prime in $T$, at least one pole specifies the bit uniquely because its two alternative supports are disjoint. No one bit supplies more than $w_*$ to $\log NT$. Thus a prohibited word forces at least $k_0=(n\log2)/(4w_*)$ bits. [Sharp dyadic denominator-energy inequality](SHARP_DENOMINATOR_ENERGY_GAP.md)

Generate a uniform full mask and, independently, erase each bit with probability $\theta=1/L$. Retain the unerased values. The partial mask specifies an envelope ideal $E$ by keeping each prescribed alternative and including *both* alternatives at every erased bit. It gives $(AH)^{-1}\subseteq E^{-1}$ and
$$
        \log NE=W+Z,\qquad Z=\sum_i w_i\,1_{\{i\text{ erased}\}} .
$$
Here $\mathbb E Z=\theta W=O(n)$. For a sufficiently large absolute $C_0$, $\Pr[Z>C_0 n]\le\exp(-\Omega(n/w_*))$. Indeed convexity gives $e^{w_i/w_*}-1\le(e-1)w_i/w_*$; independence then gives $\mathbb E\exp(Z/w_*)\le\exp((e-1)\theta W/w_*)$. On the typical envelope $(NE)^{1/n}\le e^{C_0}M_{\rm tot}$.

The coefficient ideal lattice $L_E=(NE)^{1/n}E^{-1}$ is determinant-one and stable. To see stability, take the maximal-rank sublattice minimizing covolume to the reciprocal rank power, saturated in its span. The sublattice determinant inequality for intersection and sum makes its span unique. Multiplication by $\zeta$ preserves this span and has irreducible characteristic polynomial $X^n+1$, so the span is full. The reverse Minkowski theorem bounds $\sum_{x\in L_E}\exp(-\pi t^2\|x\|^2)\le3/2$ at $t=10(\log_2 n+2)$. Consequently a typical envelope contains at most
$$
  \#\{y\in E^{-1}:q_0(y)\le1\}
       \le \tfrac32\exp(\pi t^2(NE)^{2/n})
       =\exp(O(M_{\rm tot}^2 L^2))=\exp(O(n/L^4))
$$
possible words. [Regev and Stephens-Davidowitz, *A reverse Minkowski theorem*](https://annals.math.princeton.edu/2024/199-1/p01) · [Ideal stability and the volume inequality](manuscript/src/dyadic-decoding/uniform-graph.tex)

If a full mask is bad, select one prohibited word by a fixed ordering, before erasure. The number of its forced bits that are erased is binomial with at least $k_0$ trials. With probability at least $1-\exp(-\theta k_0/8)$ it has at least $\theta k_0/2$ erased forced bits. In the opposite order, condition just on the partial mask. For each typical-envelope word forcing that many erased bits, the remaining independent fair choices place it in the actual ideal with probability at most $2^{-\theta k_0/2}$; incompatible words have probability zero. A union bound over the above word list therefore gives
$$
 \Pr[\text{bad}]\,(1-e^{-\theta k_0/8})
 \le e^{-\Omega(n/w_*)}
     +\exp\big(O(n/L^4)-\Omega(n/(2^s L^2))\big)
 \le \exp(-\Omega(n/L^3)).
$$
Since all integral words through one are zero or signed monomials, and $R\subseteq(AH)^{-1}$, this proves the first-shell assertion. The coefficient covolume equals $1/N(AH)$, so the $\lambda$-scaled Gram has $(\det G)^{1/n}=\lambda/M_{\rm tot}^2$. This proves the stated normalized minimum.

## Number of marked classes and scope

If two good models were marked-isometric at scale one, the isometry would be multiplication by a scalar in $K$ and send $1$ to a signed monomial. Multiplying an ideal by that monomial leaves it fixed. The two ideals would therefore be equal; their prime divisors recover all mask choices in native coordinates. Thus the good fraction of the $2^{\Theta(n)}$ masks gives distinct marked classes. After the joint probability estimate, Markov's inequality shows that, outside a fraction $\exp(-\Omega(n/L^3))$ of the visible $H$ values, the conditional bad fraction of $A$-masks is also $\exp(-\Omega(n/L^3))$, with potentially smaller constants. For each such fixed $H$, the $A$-masks give $2^{\Theta(n/\log n)}$ distinct good marked classes; $A\bar A$ and the Hermitian value ideal are then constant. The proof counts marked isometries and makes no assertion about how many ordinary isometry classes remain after forgetting $J$.

The visible factor accounts for most of the normalized determinant ratio. Its assignments remain random in the shell argument although the algorithm reads them from the pairing ideal. The hidden part has growing determinant and growing tower depth. A separate construction puts the full growth into hidden tower orientations and reaches every fixed exponent below $2/3$. [Hidden tower orientation theorem](HIDDEN_TOWER_ORIENTATION_SVP.md)

The search guarantee concerns these sampled families and the stated first-shell event; arbitrary invariant metrics and arbitrary ideal classes are outside its hypotheses.

## A larger range by changing the erasure probabilities

There is an absolute constant $a>0$ for which the visible-prime stage can instead stop at $M_{\rm tot}^2\ge a n/L^4$. Its overshoot is $1+o(1)$, all acquisition and class-count statements persist, and the probability of a nonintegral word through one is at most $\exp(-\Omega(n/L^2))$. Only the auxiliary probability argument changes; the generating masks still consist of independent fair bits.

Set $\theta_i=w_i/(K_0 L^2)$ with a fixed $K_0$ large enough that every erasure probability is at most one half. The $H$ bits contribute $O(nL^2)$ to $\sum_i w_i^2$. At level $j$ of $A$, there are $O(n/(2^j L))$ weights of size $O(2^jL)$. Summing their squares over levels gives $O(nL2^s)=O(nL^2)$. Take $C_2$ with $\sum_i w_i^2\le C_2 n L^2$ uniformly for all $0<a\le1$ and all sufficiently large $n$ (for fixed $a$). This is possible because the visible-prime stage has $O(n)$ bits uniformly. The constants $C_2$ and $K_0$ depend only on the fixed prime-supply exponent and the hidden level budget. Hence $\mathbb E Z\le C_2 n/K_0$. As before,
$$
 \mathbb E e^{Z/w_*}\le\exp((e-1)\mathbb E Z/w_*).
$$
Take $C_0=1+(e-1)C_2/K_0$. The probability of $Z>C_0 n$ is at most $\exp(-n/w_*)=\exp(-\Omega(n/L^2))$, and on its complement the squared normalized envelope norm is at most $e^{2C_0}M_{\rm tot}^2$.

For any fixed full sample and selected prohibited word, its forced bits have total weight at least $(\log2)n/4$. The mean number of erased forced bits is now at least $b n/L^2$ with $b=(\log2)/(4K_0)$. Chernoff's inequality for independent indicators with unequal means shows that at least $b n/(2L^2)$ are erased except with probability $\exp(-\Omega(n/L^2))$. For large $n$ the stopping overshoot gives $M_{\rm tot}^2\le2a n/L^4$, and $t=10(L+2)\le20L$. The logarithm of the typical-envelope count is at most
$$
     \log(3/2)+800\pi e^{2C_0} a n/L^2 .
$$
Any fixed positive rational $a<b(\log2)/(6400\pi e^{2C_0})$ makes this at most $b(\log2)n/(4L^2)$ for all sufficiently large $n$. The survival probability $2^{-b n/(2L^2)}$ yields the claimed error bound. This choice prices the constant envelope amplification without optimizing $a$.
