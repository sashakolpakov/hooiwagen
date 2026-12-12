# Exact search with joint syndromes and suffix energy tests

Let

$$
 \sigma:\mathbb Z^D\longrightarrow G,\qquad
 \sigma(x)=\sum_{i=1}^D x_i g_i,
 \qquad q(x)=\sum_i x_i^2,
$$

where $G$ is the **actual finite image group**, supplied in Smith coordinates, and $D\ge1$. Simultaneous congruences are retained together; dependent constraints are compressed by integer linear algebra, not dropped. Put

$$
 \mu=\min\{q(x):x\ne0,\ \sigma(x)=0\}.
$$

Fix the coordinate order and, at every stage $j$, at most $k$ additive characters $\chi^{(j)}:G\to(\mathbb Q/\mathbb Z)^{k_j}$ with $k_j\le k$. Characters and their rational suffix lifts may differ between stages, but are determined by the input before all threshold calls. The deterministic algorithm below returns an exact minimum in

$$
 2^{O((k+1)\log(k+2))}(1+W(\mu))\operatorname{poly}(S).
 \tag{1}
$$

Here $S$ includes the complete congruence and character descriptions. The intrinsic, filtered width $W$ is defined below. It is not assumed known or quasipolynomial. The algorithm uses an actual bounded-dimensional convex integer algorithm, not a suffix-SVP oracle. In particular, (1) is a quasipolynomial theorem when $k\log(k+2)$ and $\log(1+W(\mu))$ are polylogarithmic in $S$. No uniform such width bound is asserted for native primes.

## A necessary joint suffix test

After coordinate $j$, retain the exact subgroup

$$
 V_j=\langle g_{j+1},\ldots,g_D\rangle\subseteq G.
$$

At stage $j$, choose rational lifts $a_i^{(j)}$ of $\chi^{(j)}(g_i)$ for $i>j$, and write $A_j=(a_{j+1}^{(j)},\ldots,a_D^{(j)})$. These lifts need not be balanced: their specified values determine the real relaxation. They have polynomial bit descriptions. For a prefix syndrome $s$, choose a balanced rational lift $\theta_j(s)$ of $\chi^{(j)}(s)$. An integer suffix completing $s$ to zero must satisfy

$$
 s\in V_j,\qquad A_j y=z-\theta_j(s),\quad z\in\mathbb Z^{k_j}.
$$

For $v\in\operatorname{im}A_j$, the least squared norm of a real solution of $A_jy=v$ is

$$
 v^{\mathsf T}P_jv,\qquad P_j=(A_jA_j^{\mathsf T})^+.
$$

The pseudoinverse, its image and all image equations are rational and computable by exact linear algebra. Rank deficiency is allowed, including $A_D=0$. Define

$$
 \Phi_j(s)=\min_{\substack{z\in\mathbb Z^{k_j}\\z-\theta_j(s)\in\operatorname{im}A_j}}
 (z-\theta_j(s))^{\mathsf T}P_j(z-\theta_j(s)),
 \tag{2}
$$

with value infinity if the set is empty. Changing the lift only translates $z$. There is no need to tabulate (2) or compute its value separately at every syndrome.

For a threshold $B$, call an integer prefix $x_1,\ldots,x_j$ **eligible** if at every $i\le j$, writing $s_i=\sum_{\ell\le i}x_\ell g_\ell$,

$$
 s_i\in V_i,\qquad
 \sum_{\ell\le i}x_\ell^2+\Phi_i(s_i)\le B.
 \tag{3}
$$

Let $\mathcal S_j(B)$ be the syndromes and nonzero flags attained by all such eligible prefixes, and let $\widehat\delta_j^e(s;B)$ be their least energy. The flag $e=0$ means the prefix is identically zero. Put $W(B)=\max_j|\mathcal S_j(B)|$, including the initial zero prefix. This is the complete **uncapped** state definition, independent of an implementation's stopping budget. Each fixed path eligible at $B$ stays eligible at every larger threshold, so these supports and $W(B)$ are monotone. False positives of the suffix relaxation remain permitted.

**Safe dominance.** Among eligible prefixes with the same syndrome and flag, keep only the cheapest. Replacing one by a cheaper eligible prefix preserves every subsequent syndrome and flag and lowers every subsequent accumulated energy. It therefore preserves all subsequent tests, even when their characters differ. Induction proves that the dynamic program computes exactly $\widehat\delta$ and $\mathcal S_j(B)$. It need not compute the unrestricted prefix minimum, which could have failed an earlier stage test. Every actual full solution of energy at most $B$ has an eligible path, since its actual integer suffix witnesses every necessary test. Characters and lifts may be stage-dependent; changing them with the threshold or capped search history would require a new monotonicity argument.

## Sparse cyclic updates with all orders retained

Let $g=g_j$ have exact order $d$ in $G$. On one orbit $r+\langle g\rangle$, write its old records at positions $u\bmod d$. An added integer coordinate gives

$$
 F'(r+tg)=\min_u\{F(r+ug)+\operatorname{dist}(t-u,d\mathbb Z)^2\}.
 \tag{4}
$$

For $0\le t<d$, (4) is the lower envelope of the parabolas

$$
 F(r+ug)+(t-u-hd)^2,\qquad h=-1,0,1.
$$

There are at most three parabolas per old record. Sorting their centers and maintaining the lower envelope uses a monotone hull; intersections and integer endpoints are exact rational arithmetic. Missing old records have infinite cost. Each winning interval has a single prefix-cost formula $\varphi(t)=w+(t-c)^2$. No array of length $d$ is scanned.

Exact membership $r+tg\in V_j$ either rejects the orbit or restricts $t$ to one arithmetic progression

$$
 t\equiv t_0\pmod a,\qquad
 a=\operatorname{ord}_{G/V_j}(g)\mid d.
 \tag{5}
$$

Smith reduction computes (5), orbit keys and cyclic coordinates using additive congruences and generalized CRT. No integer factorization or multiplicative discrete logarithm is required.

On a winning interval intersected with (5), set $t=t_0+ah$. Accept precisely those integer $t$ for which some $z\in\mathbb Z^k$ satisfies

$$
 \begin{aligned}
 v&=z-\theta_j(r)-t\widetilde\chi^{(j)}(g)\in\operatorname{im}A_j,\\
 \varphi(t)+v^{\mathsf T}P_jv&\le B.
 \end{aligned}
 \tag{6}
$$

Here $\widetilde\chi^{(j)}(g)$ is a balanced rational lift. Reduction of $\theta_j(r)+t\widetilde\chi^{(j)}(g)$ modulo one is absorbed into $z$. This is a convex quadratic integer-feasibility problem in at most $k+1$ variables, with rational linear image equations and a bounded interval for $h$.

It is bounded also in $z$: feasibility gives $\|v\|\le\|A_j\|\sqrt B$, while $t<d$. If $L_j\ge1$ bounds the absolute entries of the specified $A_j$, then $|z_i|\le d+2+\lceil L_j\rceil(D+B+2)$ is safe. All these bounds have polynomial encoding length, even if $d$, $B$ or the lift magnitudes are numerically huge. Clearing denominators gives bounded convex quadratic integer feasibility. [Hildebrand and Köppe, Theorem 1.1](https://arxiv.org/abs/1006.4661) supplies deterministic cost $2^{O((k+1)\log(k+2))}\operatorname{poly}(S)$ per test. Linear equalities can be eliminated by integer linear algebra; alternatively their two rational inequalities can be cleared and encoded exactly.

Test an interval for feasibility, discard it if empty, otherwise bisect until its accepted integer values are isolated. If it contains $N$ accepted values, this takes $O((N+1)\log(d+1))$ tests. Across all hull intervals, the number of initial intervals is linear in the number of old records. Thus the stage cost is linear in old plus accepted new states, up to the displayed dimension factor and polynomial bit overhead. It never enumerates all possible integer vectors $z$.

The nonzero flag is essential. Updates of a nonzero prefix remain nonzero. From the all-zero prefix, activate a nonzero coordinate separately: for nonzero residue position take its nearest representative modulo $d$, and at residue zero take $x=\pm d$, of cost $d^2$, rather than the forbidden zero coordinate. This is the same cyclic envelope with one exceptional position. At that position compare against the old nonzero-prefix envelope; never retain the forbidden zero activation. Merge competing records before counting distinct states. Backpointers retain an actual integer prefix; ties can be resolved deterministically.

At stage $D$, $V_D=0$. The accepted flag-one state at syndrome zero is therefore exactly a nonzero solution of energy at most $B$. The algorithm verifies its original congruences and energy. A prescribed affine target $h$ uses $h-s\in V_j$ and replaces $-\theta_j(s)$ by $\theta_j(h)-\theta_j(s)$ throughout.

## A total bound at the optimum

For budget $T$, stop a threshold call after it has emitted $T+1$ distinct accepted states at any stage. Return `CAP`; otherwise finish and return an actual `YES` witness or a completed `NO`. All hulls have $O(T+1)$ seeds. Interval bisection stops after $T+1$ accepted outputs, so a capped call costs

$$
 2^{O((k+1)\log(k+2))}(T+1)\operatorname{poly}(S).
$$

For the complete, uncapped sets (3), its non-`NO` predicate is exactly

$$
 (B\ge\mu)\quad\text{or}\quad(W(B)>T).
 \tag{7}
$$

It is monotone. An upper bound $U=\min_i\operatorname{ord}(g_i)^2$ has polynomial bit length and a known nonzero kernel witness. For $T=1,2,4,\ldots$, binary-search the first non-`NO` threshold $b\in[0,U]$, treating `CAP` as true. Accept only an actual witness at $b$ together with a completed `NO` at $b-1$. Otherwise double $T$. Once $T\ge W(\mu)$, the first true threshold is exactly $\mu$ and the search succeeds. Summing the geometric budgets proves (1), without paying $W(2\mu)$, guessing a width parameter, or relying on a successful high-threshold run.

All arithmetic, subgroup tests, stored witnesses and integer-program bounds have polynomial bit length in the input and $\log U$. The exact replay checks the sparse cyclic envelope and its finite output cap; it does not implement the general bounded-dimensional integer algorithm. [Sparse-transform replay](../code/experiments/joint_syndrome_sparse.py)

For a native split prime, $G=\mathbb F_p$. Until the last coordinate, every remaining nonzero generator spans the entire residue group. On a dense family, exponentially many prefixes survive even if each prefix chooses its next coordinate and tests a subexponential number of centered projections of sublinear trace. The bound allows a common integer suffix witnessing all these tests. [Adaptive width bound](JOINT_PROJECTION_BOUND.md#adaptive-coordinate-orders-and-prefix-dependent-tests)

Using the full remaining energy changes the result on the degree-64 fixture with $p=67073$ and $\omega=1266$. At its squared minimum of four, the largest number of surviving states is 112 in natural order and 128 in even–odd order. Each run computed 4,359,745 suffix-table entries. The exact squared-distance transform recovers a shortest vector and the count of 128 minimizers. Its $O(np)$ computation still pays for the numerical modulus. [Exact suffix replay](../code/experiments/joint_suffix_width.py)

For a dense metric first apply the [exact coefficient reduction](COEFFICIENT_REDUCTION.md).

## A proved radix family

Let $a\ge2$, $D\ge2$, and let the integer modulus $p\ge2$ divide $a^D+1$. Put $h=(a^D+1)/p$, and consider

$$
 \sigma(x)=\sum_{j=0}^{D-1}a^j x_j\pmod p.
 \tag{8}
$$

The modulus need not be prime. Since $a$ is invertible modulo $p$, every nonempty suffix has full image. Use increasing coordinate order. At stage $i$, after $x_0,\ldots,x_{i-1}$, use the single character $\chi_i(s)=a^{-i}s/p\pmod1$, with the specified suffix lifts

$$
 A_i=(1,a,\ldots,a^{D-i-1})/p.
 \tag{9}
$$

They are the actual character values modulo one and have polynomial bit length. In particular they are not replaced by balanced lifts in the real suffix relaxation.

Fix a target residue represented by $t$. For an accepted prefix let $u=\sum_{j<i}a^jx_j$ be its actual integer value. At threshold $B$, put $C=\sqrt{B/(a^2-1)}$. Cauchy--Schwarz gives

$$
 |u|\le C a^i.
$$

The suffix test supplies a real suffix of norm at most $\sqrt B$, whose lifted sum differs from $a^{-i}(t-u)/p$ by an integer. Since $a^{-i}\equiv-a^{D-i}\pmod p$, the same Cauchy--Schwarz estimate gives, for some integer $k$,

$$
 \left|u-t-k\frac{p}{a^{D-i}}\right|\le C.
 \tag{10}
$$

At the final stage the exact suffix test is stronger, and still implies (10). The centers in (10) whose intervals meet $[-Ca^i,Ca^i]$ number at most

$$
 1+\frac{2C(a^D+a^{D-i})}{p}\le1+4Ch.
$$

Each interval contains at most $1+2C$ integers. Thus the complete path-eligible state sets, including their possible extra zero flag, satisfy the **proved**, target-uniform bound

$$
 W(B)\le1+\min\{p,(1+4Ch)(1+2C)\}.
 \tag{11}
$$

No assumption about earlier prefixes passing is needed for this upper bound: every actually retained prefix passes its own stage test and has an actual integer $u$. Distinct syndromes require distinct such integers.

For nonzero kernel search, $(-a,1,0,\ldots,0)$ gives $\mu\le a^2+1$. At this cap $C^2\le5/3$. Equations (1) and (11), with $k=1$, give deterministic exact SVP in

$$
 \operatorname{poly}(S)\bigl(1+\min(p,h)\bigr).
 \tag{12}
$$

For **any prescribed affine target**, take its representative in $[0,p-1]$. Values below $a^D$ have a length-$D$ base-$a$ expansion, of energy at most $D(a-1)^2$. The only possible endpoint $t=a^D$, when $p=a^D+1$, is represented by $-1$. Consequently every target has a witness at that cap, where $C\le\sqrt D$, and (12) again holds after absorbing polynomial factors in $D$. Zero is permitted for affine minimization. This is a bound for each prescribed target, not a claim to print all $p$ answers in sublinear output time.

There is an explicit exponential separation from raw prefix width at the actual optimum. Set $p=a^D+1$, so $h=1$. Let $J$ be the signed cyclic shift with $J^D=-I$. Its integer image $(aI-J)\mathbb Z^D$ is exactly the kernel in (8): inclusion follows by evaluation, and both indices are $a^D+1$. For $y\ne0$,

$$
 \|(aI-J)y\|^2
 =(a-1)^2\|y\|^2+a\|(I-J)y\|^2\ge a^2+1.
$$

Indeed $(I-J)y\ne0$ and its coefficient sum is even, so its integer squared norm is at least two. A coordinate unit gives equality. Hence $\mu=a^2+1$ exactly. Choose $a=\lceil\sqrt D\rceil$. All binary words on the first $\lfloor D/2\rfloor$ coordinates have energy below this optimum and give distinct integer values smaller than $p$. There are $2^{\lfloor D/2\rfloor}$ raw prefix syndromes, while (11) bounds the filtered width by an absolute constant. The conclusion is unconditional for these integer moduli; it does not assume that infinitely many $a^D+1$ are prime.

The degree-64 replay at $a=8$ gives minimum 65 with a maximum of six retained states. There are at least $2^{32}$ distinct raw midpoint labels from binary prefixes. The replay also compares every affine target of the degree-four, modulus-17 example with exhaustive search. [Radix replay](../code/experiments/joint_syndrome_radix.py)

For the benchmark $D=n$, $2^{n/4}\le p<2^{n/4+1}$, every integer representative $a$ of a root of order $2n$ has $|a|\ge2$. Hence $(a^n+1)/p>2^{3n/4-1}$. Even the best choice among the conjugate roots leaves the numerical bound (12) exponential there. Even adaptive coordinate orders retain exponentially many labels under the centered low-trace tests on a dense family. [Joint projection bound](JOINT_PROJECTION_BOUND.md)
