# Generating the affordable halves of a conductor split

An integral conductor split reduces exact search to ordinary homogeneous shortest-vector calls at half the field degree. The algorithm below generates its own list of possible components. Its cost depends on the number of vectors within a slightly larger squared norm. A separate dyadic argument can use the count at the original threshold. [Separated dyadic shells](AFFORDABLE_CONDUCTOR_CUTS.md)

## Listing a ball with a scalar tag

Let $F=\mathbb Q(\eta)$ be dyadic cyclotomic of degree $m≥2$, with integer ring $S$. Let $A$ be a projective $S$-lattice of ring rank $r$ with positive rational root-invariant squared norm $Q$. Put $d=\min_{x\ne0}Q(x)$ on $A$ and $N_A(T)=\#\{x\in A:Q(x)\le T\}$. Give the tag ring $S$ its standard coefficient squared norm $q_0$. Choose an integer $k≥2$ and a rational cap $C>0$. One ordinary SVP call gives $d$. Return an empty nonzero list if $C<d$. Otherwise set

$$
 \lambda=C/(k-1),\qquad T=C+\lambda,\qquad
 U=(2m+1)^k,\qquad H=2+m+k+U+N_A(T).
$$

**Listing theorem.** All nonzero words through $C$ can be returned with $H^{O(r+1)}$ ordinary SVP calls over $S$ of ranks at most $r+1$. Additional bit work is $H^{O(r+1)}\operatorname{poly}(S_{\rm in})$, where $S_{\rm in}$ is the written input length. The algorithm needs no supplied residues or list-size estimate.

For nonzero $y\in A$, let $J=A\cap Fy$. The minimum of $J$ is at least $d$. Minkowski in integer dimension $m$ gives $\operatorname{covol}(J)\ge(d/m)^{m/2}$. The $m$ root rotations generating $Sy$ have squared norm $Q(y)$, so Hadamard gives

$$
 [J:Sy]\le (m Q(y)/d)^{m/2}. \tag{1}
$$

For a degree-one prime ideal $\mathfrak l$ above $\ell$, membership $y\in\mathfrak l^jA$ implies $y\in\mathfrak l^jJ$. Indeed $A/J$ is torsion-free and projective, hence $J$ is a direct summand. Therefore $\ell^j\mid[J:Sy]$.

Find a prime $\ell\equiv1\pmod {2m}$ with a degree-one ideal $\mathfrak l$ satisfying

$$
 \mu_Q(\mathfrak l A)>T,\qquad \mu_{q_0}(\mathfrak l)>k. \tag{2}
$$

Scan the primes in order. Trial division and a scan for a residue of order $2m$ suffice at the numerical cost below. One lift per prime suffices. Test the first inequality by ordinary SVP. For the second test enumerate the nonzero coefficient words through $k$. There are at most $U$, since their coefficient $\ell_1$ norm is at most $k$, and each is a sum of $k$ signed coordinate units or zeros.

By (1), at most $N_A(T)(m/2)\log_2(mT/d)$ rational primes have any lift excluded by the first test. The second excludes at most $U(m/2)\log_2(mk)$ by the same argument on the unit lattice. The sum is $H^{O(1)}$, since multiples of a shortest vector give $N_A(T)\ge2\lfloor\sqrt{T/d}\rfloor+1$. For the size estimate take a power of two $b$ strictly larger than this sum and at most twice its ceiling plus two. The $b$ classes $1+2mi\pmod{2mb}$ for $0\le i<b$ are distinct and coprime to the modulus. Linnik's theorem gives a prime in each class of size $(2mb)^{O(1)}$. Thus the first acceptable prime occurs by $H^{O(1)}$. The scan itself never computes $b$. [Xylouris, least prime in an arithmetic progression](https://arxiv.org/abs/0906.2749)

Start with all nonzero residues $u\bmod\mathfrak l A$. At depth $j$ test

$$
 M_u=\{(y,t)\in A\oplus S:y-tu\in\mathfrak l^j A\},
 \qquad Q'(y,t)=Q(y)+\lambda q_0(t). \tag{3}
$$

Use any representative of the prefix $u$. Run ordinary SVP in (3), retaining a minimizing witness when its energy is at most $T$. A true word $x$ through $C$ has nonzero initial residue by (2) and gives the witness $(x,1)$ at every prefix. Conversely every successful probe has $t\ne0$ by the kernel test, and $q_0(t)\le k$. The tag test makes $t$ an $\mathfrak l$-unit. A nonzero initial residue now forces $y\ne0$. Since $q_0(t)\ge1$, we have $Q(y)\le C$. Such a pair determines its prefix uniquely by division modulo $\mathfrak l^j$. This charges every positive prefix at each depth to one of at most $N_A(C)U$ pairs. Each has exactly $\ell^r$ extensions by local freeness.

Stop at the first $j\ge1$ with

$$
 \ell^{2j}>[m C(1+mk)^2/d]^m. \tag{4}
$$

If an actual $x$ through $C$ has this prefix then $y-tx\in\mathfrak l^j A$. The triangle inequality and the scalar isometry give $\|tx\|_Q\le\|t\|_1\sqrt C\le\sqrt{mkC}$. A nonzero difference would violate (1) and (4). Thus **any** returned shortest witness must have $y=tx$ on a terminal prefix containing a true word. Try $y/t$ by rational algebra and check membership and squared norm in $A$. Other terminal prefixes can give fractional quotients. For $k=2$ every positive probe has a root tag, since $q_0(t)=2$ would exhaust the budget without $y$.

Compute residue lifts, multiplication and kernels by integer matrices. For the scalar action $J_0$ and the chosen root $w\bmod\ell$, construct $\mathfrak l^j A$ directly using the $j+1$ operators $\ell^{j-i}(J_0-wI)^i$ and HNF. Representatives can be reduced against this HNF. The index is $\ell^{jr}$ and (4) gives $j\log\ell=O(m\log(mkC/d)+\log\ell)$. This bounds the depths and bit lengths for rejected as well as successful probes. Rational Gram matrices can be cleared before a call. Under the polynomial bound on $\ell$ in $H$, the initial scan, prefix extensions and exact verification have the stated cost.

The Gaussian and quartic replays call an ordinary homogeneous SVP solver on every tested prefix. They list eight and 32 affordable words, respectively. Direct enumeration checks every positive prefix and verifies the strict bound on the terminal kernel. These finite tests use a smaller exact terminal depth when direct kernel SVP certifies it. [Exact prefix and lifting replay](../code/experiments/affordable_component_listing.gp)

## The degree-halving algorithm

At degree $2m$, use field coordinates $x=a+\zeta b$ in $F^r+\zeta F^r$, with $\eta=\zeta^2$. Multiplying by $\zeta$ sends $(a,b)$ to $(\eta b,a)$, so the two projections of the input lattice coincide. Compute that lattice $A$ by projection and HNF. Use a positive root-invariant form $Q$ on $A$ satisfying $Q(a)+Q(b)\le q(x)$ on the rational span. A choice can always be made from the input. Take the restriction of $q$ to the first coordinate and scale it down by a power of two until the block inequality passes an exact positive-semidefinite test. The same restriction holds on the second coordinate by the scalar isometry. For orthogonal blocks the original restriction passes. The first successful dyadic exponent has size polynomial in the written Gram description, by rational eigenvalue bounds. One can find it by doubling and bisection on the exponent.

The two pure sublattices are isometric via $\zeta$. One exact degree-$m$ SVP call on the pure sublattice with its original restricted metric supplies a squared incumbent $B$. Any better verified incumbent may replace it. A mixed minimum has two nonzero components, each of $Q$-energy at most $C=B-d$. If $C<d$ the verified incumbent wins. Otherwise list the components by (2)–(4). For every pair of listed components check **original membership and original energy** and compare with the incumbent. Thus the returned minimum is exact. The original congruence may link the components arbitrarily.

This is also a finite algorithm if the same procedure implements every SVP call. Each call halves the field degree; rank increases by at most one. At degree two the ordinary dimension is at most $2(r_0+\log_2 n)$ for original rank $r_0$ and field degree $n$. Use exact LLL and enumeration there. Conditional total cost is quasipolynomial if $k$ and $\log(2+N_A(T))$ are polylogarithmic in the original input at **every** visited listing, including descendants of rejected prime and prefix probes. Indeed there are quasipolynomially many calls at each node, the depth is logarithmic, and the pair checks cost at most $N_A(C)^2$ per node.

For the height calculation, field bases can be chosen from current input columns by expanding root orbits. The restricted Gram, projection lattices and inclusions use a bounded number of rational matrix operations and HNFs. Clear common denominators at each operation. Determinant, rational solve and HNF entry bit bounds multiply the parent bit height by polynomial factors in the dimensions and in the number of scalar powers used. Upper bounds from basis vectors and lower bounds from the inverse Gram bound the bit lengths of $d,B$ and their witnesses by a polynomial in dimension times the current bit height. For (4), $\log(C/d)=O(\log(2+N_A(T)))$ on every listing branch. Build every probe directly in the current parent coordinates. Thus the bit-height factor per edge is quasipolynomial under the same condition; multiplication over logarithmically many levels still gives quasipolynomial bit cost. A large intermediate list outside that condition incurs its actual cost. [Related recursive direction search and height bounds](CONDUCTOR_DIRECTIONS.md)

In the usual coefficient chart of a native split-prime ideal, $A$ is the entire lower ring and $d=1$. When the parent minimum is linear in the field degree, the lower-ring ball through $\mu-1$ contains exponentially many sparse coefficient words. This split therefore exceeds the target bound on the dense family. The outstanding selection problem is to retain a minimum while avoiding that full component list. [Dense prime family](RAMIFIED_BLOCK_TRANSFER.md)

## Allowing a few levels to keep both halves together

An exact alternative at any node is to retain the same lattice, Gram matrix and integer basis and use the square of the current scalar action. This halves the field degree, doubles the ring rank and preserves every compatibility condition. Run this alternative alongside the component algorithm or the [metric-selected cut](CONDUCTOR_METRIC_SELECTION.md). Give the alternatives alternating elementary steps and return the first certified exact answer. An unsupported cut supplies no answer. The unconditional alternative terminates by induction on the field degree.

Suppose there is a recursive choice of these alternatives using at most $b$ such rank doublings on each root-to-leaf path. Other edges increase rank by at most one, so the ring rank anywhere on this choice of tree is at most
$$
                       2^b(r_0+\log_2 n_0).
$$
Count **all** children of the chosen algorithm at a node, including the lower-degree minima used for separation and the prime tests. The hypotheses on that tree must hold for the exact witnesses returned, or uniformly over tied minima. If the local work, branching and written heights on it are quasipolynomial in the original input, and $b=O(\log\log S_{\rm in})$, the leaves at degree two have polylogarithmic integer dimension. Exact enumeration after LLL at the first reduced basis length costs $2^{O(d_{\rm leaf}^2)}$ times a polynomial in the written leaf size.

The algorithm need not locate the inexpensive alternative in advance. For two alternatives a node uses at most twice the work of the designated one, including time spent waiting on its children. Induction charges the extra scheduling factor at most $2^{1+\log_2 n_0}$ over the tree. The same argument for a constructed menu of $M$ alternatives per node gives a factor $M^{1+\log_2 n_0}$, with menu construction charged separately. Ordinary step interleaving can use separate machine states with polynomial bookkeeping in total simulated work. This still gives quasipolynomial time in the full input under the stated conditions. It allows isolated failed levels without assuming they can be detected cheaply. Proving a small rank-doubling budget together with affordable succeeding levels on every input remains open.
