# A native tensor source made from strictly cheaper foreign intervals

For every dyadic degree $n\ge4$, there is an odd split-prime family in which every minimum is a sum of at most three input-computable foreign words. Each summand has strictly smaller energy than any nonzero native word. Two independent interval registers and a signed-coordinate register suffice to prepare a normalized state on physical native words with ground probability at least $(1+2n(n-1))^{-2}$. The bound holds before choosing a winning interval or measuring an energy.

## The input and its energy bound

Use $R=\mathbb Z[X]/(X^n+1)$ with its coefficient norm. Take **any** input prime $p\mid 2^n+1$, put $\omega=2\bmod p$, and let $P=\ker(x\mapsto x(\omega)\bmod p)$. The order of $2\bmod p$ divides $2n$ and does not divide $n$. Since $2n$ is a power of two, the order is $2n$. In particular $p\ge 2n+1$ and the $2n$ signed powers $\pm\omega^i$, $0\le i<n$, are distinct. Such a prime exists for every indicated $n$. Membership of a supplied $p$ in the family is testable by modular exponentiation.

Write $D=1-X$. The supplied rotation-invariant metric and the nonzero native minimum are

$$
 q_b(x)=\|x\|^2+b\|Dx\|^2,\qquad
 b\in\mathbb Z,\quad b>n+3,\qquad
 \mu=\min_{0\ne x\in P}q_b(x).
$$

For $W=1+X+\cdots+X^{n-1}$ one has $DW=1-X^n=2$ in $R$ and $W(2)=2^n-1\equiv-2\pmod p$. Thus $x_0=W+X\in P$, with

$$
 \|x_0\|^2=(n-1)+4=n+3,\qquad
 Dx_0=2+X-X^2,\qquad
 q_b(x_0)=n+3+6b<7b .
$$

For any nonzero $x\in P$, the derivative $y=Dx$ is nonzero, lies in $P$, and has even coefficient sum. The parity assertion follows by evaluating $D$ at $1\bmod2$. Hence $\|y\|^2$ is a positive even integer. Energy two would give two signed units at distinct sites with sum zero at $\omega$, contradicting the signed-power order. Therefore $q_b(x)\ge 1+4b$. Every minimizer satisfies

$$
                 \|Dx\|^2\in\{4,6\}.
$$

## All minima are in affine joins of foreign intervals

For $0\le i<j<n$, $\epsilon,\eta\in\{1,-1\}$, define

$$
 t=\epsilon X^i+\eta X^j,\qquad z_t=D^{-1}t=\tfrac12 Wt.
$$

Each shifted $X^iW$ has entries in $\{1,-1\}$, so $z_t$ is integral with entries in $\{0,1,-1\}$. In fact it is supported on an interval or its complement in the cyclic coordinate order. Its residue is nonzero because $D(\omega)=-1$ and $t(\omega)\ne0$. There are $2n(n-1)$ such templates and

$$
                     q_b(z_t)\le n+2b<4b<\mu.
$$

A native derivative of energy four must have four distinct signed units, since its only other shape is a single $\pm2X^i$, foreign at odd $p$. A derivative of energy six has six distinct signed units or three nonzero entries of magnitudes $2,1,1$. In the latter case pair the two copies of the doubled site separately with the two singletons. In every case $y$ is a sum of two or three distinct-site pairs. Applying $D^{-1}$ expresses $x$ as the corresponding sum of foreign templates. Adjoin the antipode of any one summand. The resulting affine span contains zero as the midpoint of a template and its antipode, hence contains their full linear span. This works over both the rationals and $\mathbb F_p$. In the latter description $\|x\|_\infty\le3<p/2$ also gives its unique centered physical lift. The bank can thus cover every minimum with affine joins having at most four members.

## Exact normalized physical preparation

Use a pair alphabet consisting of the $2n(n-1)$ two-site polynomials $t$ and one zero padding symbol, of size $A=1+2n(n-1)$. A fixed deterministic parser takes an attained derivative of the shapes above to its ordered two or three pairs. For single-unit coefficients, sort the sites and pair consecutive sites. For shape $(2,1,1)$, pair each copy of the doubled entry with the next singleton in increasing singleton-site order. Within each pair put the smaller site first. Prepend a zero padding symbol when there are just two pairs. The parser outputs $(t_1,t_2,s,s')$, where the last pair is written as its two signed monomials $s,s'$.

Prepare two independent uniform pair symbols $t_1,t_2$ and one independent uniform signed monomial $s$. This gives exactly $M=2nA^2$ equiprobable codes. Construct the dictionary of $2n$ signed powers at $\omega$ from the input. For each code look up

$$
                -t_1(\omega)-t_2(\omega)-s(\omega)\pmod p.
$$

There is at most one signed monomial $s'$ at that residue. Accept when it exists, $y=t_1+t_2+s+s'$ has one of the allowed native shapes, and parsing $y$ gives exactly $(t_1,t_2,s,s')$. On acceptance return $x=D^{-1}y$, which belongs to $P$ because $D(\omega)\ne0$. Every minimum has exactly one accepted code. Any accepted code is recovered from its output by applying $D$ and the parser.

Give codes distinct zero-based ranks $0\le r<M$. A rejected code returns the physical native word $p(r+1)$ on the constant coordinate. Each fallback has squared energy at least $p^2(1+2b)>7b$. The accepted outputs have coefficient sup norm at most three, so the disjoint fallback outputs also have an explicit inverse. Write $F$ for this injective physical labeling. Reversibly computing $F$ and erasing the code using its inverse prepares the pure state

$$
             |\Psi\rangle=M^{-1/2}\sum_{r=0}^{M-1}|F(r)\rangle,
             \qquad \Pr_{\Psi}[q_b=\mu]=\frac{\#\{x\in P:q_b(x)=\mu\}}{2nA^2}
             \ \ge\ \frac{1}{A^2}.
$$

The last bound uses the $2n$ distinct rotations of each nonzero word. Indeed $X^j-1$ is nonzero in the field for $0<j<2n$. The formula uses the ideal uniform states on known finite intervals. Their amplitudes can be approximated to error $\varepsilon$ in time polynomial in $\log(M/\varepsilon)$; choosing trace distance below $1/(2A^2)$ preserves at least half the displayed lower bound. The lookup can scan its $2n$ written entries reversibly. All arithmetic, parsing and inversion have bit cost polynomial in $n,\log p,\log b$, and the requested precision. Sampling requires zero postselection. Direct enumeration of the same $M$ codes also recovers and certifies the exact minimum in polynomial time.

## Transfer from a supplied incumbent

For an arbitrary odd native prime and root $\omega$ of exact order $2n$, the same derivative $D=1-X$ is invertible modulo $P$. Suppose $b>n/2$ and a verified incumbent gives an integer bound $U\ge\mu$. Every minimizer satisfies $\|Dx\|^2\le m=\lfloor(U-1)/b\rfloor$, since $\|x\|^2\ge1$. Its derivative has even signed-unit count $\|Dx\|_1\le m$. Pair the individual units. If two copies at a site $i$ form a pair, replace $2\epsilon X^i$ by $(\epsilon X^i+X^j)+(\epsilon X^i-X^j)$ for any other site $j$. This gives at most $m$ distinct-site pairs, each with a foreign interval lift of energy $\le n+2b<4b<\mu$. Consequently every minimum lies in an affine join of at most $m+1$ written templates, and scanning their ordered sums costs $A^{O(m)}\operatorname{poly}(n,\log p,\log U)$. A polylogarithmic derivative bound suffices for quasipolynomial cost. The bound follows from the supplied metric and incumbent and can be tested prior to search.

The degree-growing family above makes $m\le6$ by an explicit input-derived word. Its primes may fall outside the dense hard interval, and its metric includes the derivative term. Applying the same preparation to arbitrary coefficient-metric native inputs would require an additional bound or another supplier. A related exact cut controls the occupied conductor slots of a transformed word. [Sparse conductor channels](SPARSE_CONDUCTOR_CHANNELS.md)
