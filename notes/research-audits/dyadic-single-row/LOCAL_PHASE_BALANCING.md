# Optimizing one-prime-pair phase changes of a lattice word

Alexander Kolpakov

Let $R=\mathbb Z[\zeta_{2n}]$ with $n\ge2$ dyadic, and let $L$ be a torsion-free marked $R$-lattice with an invariant positive definite metric of squared norm $q$. For a given nonzero $w\in L$, compute the fractional ideal $I=(L:w)=\{u\in K:uw\in L\}$ in $K=\mathbb Q(\zeta_{2n})$. It contains $R$. A phase is an element $\gamma\in K^\times$ with $\gamma\bar\gamma=1$, so $q(r\gamma w)=r^2q(w)$ for rational $r>0$.

**Theorem.** There is an expected quantum polynomial-time algorithm for finding a minimum-cost word $r\gamma w$ when $\gamma$ ranges over arbitrary products of phases each supported, as a fractional ideal, on one conjugate pair of primes. This search permits all rational primes, all exponents and arbitrary rational rescaling. Given the prime ideal factorizations of $C_w=I^{-1}$ and of the rational primes dividing its norm, all remaining operations take deterministic polynomial time.

## The local search

Put $c_P=v_P(I)\le0$. On a non-self-conjugate pair $(P,\bar P)$ the possible exponents of a phase supported on that pair form the subgroup
$$
 H_P=\{h\in\mathbb Z:(P/\bar P)^h=(\eta),\quad\eta\bar\eta=1\}.
$$
This set is closed under subtraction. Test $h\ge1$, with reconstruction of a witness, by looking for a marked isometry from $R$ to the polarized invertible ideal $(P/\bar P)^h$, both with canonical trace metric. An isometry is multiplication by the image $\eta$ of 1. Metric equality implies $\eta\bar\eta=1$ by the nondegeneracy of trace pairing. Surjectivity gives the required ideal. Lenstra–Silverberg performs this test in deterministic polynomial time. A phase has valuation zero at every self-conjugate prime. [Lenstra and Silverberg, *Testing isomorphism of lattices over CM-orders*, Theorem 1.3](https://arxiv.org/abs/1706.07373) · [Polarized ideal tests](../../WITTPIC_ALLOCATION.md)

For an odd rational prime $p$, every $P\mid p$ is unramified. On a conjugate pair the least permitted $v_p(r)$ for exponent $h$ is
$$
 m_P(h)=\max(c_P-h,c_{\bar P}+h).
$$
At a self-conjugate $P\mid p$ it is $c_P$. Every $h$ with $m_P(h)\le m_P(0)$ lies between 0 and $c_P-c_{\bar P}$, in either order. Thus it suffices to test $1\le j\le |c_P-c_{\bar P}|$ for membership in $H_P$. If any test succeeds, the least successful $j$ generates $H_P$. Evaluate the allowed multiples in the indicated interval, taking a negative power of the witness if necessary. If every test fails, use zero. Equal input valuations require no test.

Choose one minimizing exponent per pair above $p$ and take the maximum of these minimized bounds and all self-conjugate bounds. This is exactly the least exponent $z_p$ of a common rational rescaling because the permitted pair phases can be multiplied independently. At the unique prime $P_2$ above 2 set $z_2=\lceil c_{P_2}/n\rceil$. Outside the rational support of $C_w$ the best exponent is zero. Such a prime has conjugate constraints $\max(-h,h)\ge0$ or a self-conjugate bound of zero, and phase one attains zero everywhere above it. The optimal scale is $\prod_p p^{z_p}$. Multiplying the reconstructed phases, this scale and $w$ gives a witness in the original lattice. Additional pair changes can tie the same rational maximum.

The linear system defining $I$ uses the ordinary columns $w,Jw,\ldots,J^{n-1}w$ and has polynomial written size. Quantum factoring of the integer norm $NC_w$, followed by verified finite-field polynomial factorization, gives the required prime ideals in expected polynomial time. The sum of $|c_P|$ is at most $\log_2 NC_w$. This bounds the number of group tests, their numerical exponents and the bit lengths of their ideal bases. Products and powers of the reconstructed elements also have polynomial written height at these exponents. Direct substitution checks the output. Finite-field factoring can be done in randomized classical time polynomial in the prime bit length and the degree once the rational primes are known.

## Coupling can matter at just one rational prime

Take $n=32$, $K=\mathbb Q(\zeta_{64})$, and $p=193=7^2+12^2$. For $P=(193,\zeta_{64}-94)$ the ordinary class of $P/\bar P$ has order 17. In particular a phase supported on this pair has its exponent at $P$ divisible by 17. [Class certificate](../../WITTPIC_ALLOCATION.md) · [Exact verification](../../../code/experiments/nonfree_class.py)

Let $a=7+12i$, $u=a/\bar a$, and take the rank-one lattice $L=(u/p)R=(\bar a)^{-2}R$ in the canonical metric with $w=1$. At every conjugate pair over $p$ the valuations of $I=L$ are $0,-2$ in some order, since $a\bar a=p$ and $(a),(\bar a)$ are the two distinct Gaussian primes extended to $R$. At all other primes the valuations are zero. For the full group of phases a rational exponent $z_p=-1$ is the pair-average lower bound, and attaining it fixes the phase valuation at each site to the unique value $+1$ or $-1$ required by its pair. All other rational exponents have lower bound zero. The single phase $u$ attains every bound simultaneously, so the global optimum is $r=1/p$ with squared cost $1/p^2$. In fact $(u/p)\,\{\pm\zeta_{64}^i:0\le i<32\}$ is the entire original shortest shell by similarity to $R$.

The named pair alone obstructs this optimum for the subgroup in the theorem. Valuation $\pm1$ is impossible there, so the best subgroup scale is $1$, attained by the original word. Thus fixing the rescaling and all phase valuations outside one rational prime still permits a genuine class cancellation *between the primes above it*. In this example the jointly optimal allocation is unique at its local lower bound. Once those joint exponents are determined, a single polarized ideal isometry test on their product correctly recognizes the cancellation. At a general floor several pairs can have slack, so that test only prices a specified allocation. [Broader class-conditioned allocation question](CLASS_CONDITIONED_READOUT.md)

For one specified odd rational prime there is also an exact search allowing all joint cancellations. Require the phase to have zero valuations outside $p$ and optimize the rational scale globally. The other rational exponents are then fixed at their local minima. Since phase one is feasible, the optimum has $z_p\le\max_{P\mid p} c_P\le0$. In each conjugate pair the exponent $h$ consequently lies in $[c_P,-c_{\bar P}]$. Enumerate these integers on pairs where at least one $c$ is nonzero, taking zero on other pairs. Test their joint fractional ideal by one polarized isometry call, price the minimum common $z_p$ of every successful allocation, and retain the least. For $k$ active conjugate pairs this costs at most $(1+\log_2 NC_w)^k\operatorname{poly}(S)$ given the prime decompositions. In particular it is quasipolynomial if $k$ is polylogarithmic in written size, even when each pair separately gives no improvement. Since $k\le n/(2\operatorname{ord}_{2n}p)$, large residue degree suffices. This count charges every rejected joint allocation.
