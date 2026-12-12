# Two native ideals cover every isometric conductor intersection

Let \(K=\mathbb Q(X)\), where \(X\) has order \(2n\) and \(n\ge4\) is a power of two. Write \(R=O_K\), let \(\sigma X=-X\), and put \(\beta=\sigma\circ\mathrm{bar}\). Suppose \(p\) is an odd prime and \(\omega\in\mathbb F_p\) has order \(2n\). The four distinct primes \(P,\sigma P,\bar P,\beta P\) are the kernels of evaluation at \(\omega,-\omega,\omega^{-1},-\omega^{-1}\), respectively. Each has norm \(p\).

In the coefficient metric, suppose \(T=c\sigma\) is an involution and an isometry on \(K\). Its admitted lattice is \(M_c=P\cap c\sigma P\). Then
\[
  \bigcup_c M_c\ \subseteq\ P\,\sigma P\ \cup\ P\,\beta P.
\]
Both ideals on the right are given by two evaluations from the input. Every admitted nonzero word \(f\) therefore satisfies \(p^2\mid |N_{K/\mathbb Q}(f)|\). Here a *simple* \(p\)-factor means that the integer absolute norm has \(p\)-adic valuation exactly one. At a split prime this entails both valuation one at \(P\) and valuation zero at every other prime over \(p\). In particular, if every shortest word has a simple \(p\)-factor, every originally isometric conductor intersection misses the first shell, including intersections chosen after learning the shell. Maps made isometric by averaging the metric have a separate admission test. [Intersection fold](ISOMETRIC_INTERSECTION_FOLD.md)

## The four local valuations

More generally use \(q_\alpha(x)=\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x)/n\) with totally positive \(\alpha=\bar\alpha\). For an involutive isometry one has \(c\sigma(c)=1\) and \(c\bar c=\sigma(\alpha)/\alpha\). The second identity follows by polarization and the nondegenerate trace pairing. Put
\[
   t=v_P(c),\qquad d=v_{\sigma P}(\alpha)-v_P(\alpha).
\]
The normalized valuations of \(c\) at the four primes are \(t,-t,d-t,t-d\), in the order above. Intersecting fractional ideals takes their coordinatewise maximum. This gives the following exponents of \(M_c\).

| Prime | \(P\) | \(\sigma P\) | \(\bar P\) | \(\beta P\) |
|---|---:|---:|---:|---:|
| Exponent in \(M_c\) | \(\max(1,t)\) | \(\max(0,1-t)\) | \(\max(0,d-t)\) | \(\max(0,t-d)\) |

Hence \(p^{|t-1|+|t-d|}\) divides \([P:M_c]\). A simple \(p\)-factor in any admitted word requires \(d=t=1\). The coefficient metric has \(d=0\). In that case \(t\le0\) forces \(M_c\subseteq P\,\sigma P\), and \(t\ge1\) forces \(M_c\subseteq P\,\beta P\). These two cases exhaust the integer \(t\). A proposed reweighting that retains an isometric conductor mate of a simple word must introduce the specified valuation difference in its metric weight.

## When two folds suffice for the whole family

Return to the coefficient metric. The choice \(c=1\) gives exactly \(P\,\sigma P\). There is also a polynomial-time test for whether a single \(M_c\) equals \(P\,\beta P\). Put \(E=K^\beta\), \(Q=P\cap O_E\), and \(I=Q/\bar Q\). The test asks for a generator \(c\) of \(I\) with \(c\bar c=1\).

Indeed the two isometry equations imply \(\sigma(c)=\bar c\), so \(c\in E\). If \(M_c=P\,\beta P\), its local exponents force \(t=1\). At every prime outside the distinguished four, a nonzero valuation of \(c\) would force a positive one on its \(\sigma\)-orbit, producing an extra divisor of \(M_c\). Consequently
\[
        (c)R=\frac{P\,\beta P}{\bar P\,\sigma P}=IR .
\]
Contracting to \(E\) gives \((c)O_E=I\). Conversely a prescribed generator gives this ideal equality. On \(E\), \(\sigma\) acts as conjugation, so \(T=c\sigma\) is an involutive isometry. Direct intersection gives \(M_c=P\,\beta P\).

Compute \(O_E=R^\beta\) by integer linear algebra and \(Q\) by the original evaluation. Since \(I\bar I=O_E\), the deterministic prescribed-generator algorithm applies with target \(1\). When it succeeds, the displayed union is an equality. The least energy obtainable by any originally isometric intersection then equals the smaller of the minima of these two explicit intersections. Each reduces by the exact conductor theorem to one rank-one child over \(K^\sigma\). The cost of solving those children depends on the subsequent tower edges. If the test fails, the two-ideal upper cover and the simple-factor exclusion still hold. [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373) · [Exact conductor fold](CONDUCTOR_FOLD.md)

For a small example take \(n=4,p=17,\omega=2\). Then \(s=X-X^{-1}\) satisfies \(s^2=-2\) and \(E=\mathbb Q(s)\). The element \(w=3-2s\) has \(w\bar w=17\) and reduces to zero at \(P\). Hence \((w)O_E=Q\), and \(c=w/\bar w\) gives the second intersection exactly. Enumerating the integer coefficient box \([-4,4]^4\) through squared energy 17 gives minimum five in \(P\) and 17 in each of the two intersections.

## How much reweighting can admit a minimum?

Write \(q=q_1\) for squared coefficient length, \(\mu=\min_{P\setminus 0}q\), and \(D=\max_\tau\tau(\alpha)/\min_\tau\tau(\alpha)\). If \(T=c\sigma\) is isometric for \(q_\alpha\) and \(f\in M_c\) has \(q(f)=\mu\), its mate \(g=Tf\) lies in \(P\) with \(q(g)\le D\mu\). For a distinct mate \(g\ne\pm f\), the native parity bound gives \(q(g)\ge\min(3\mu,n-\mu)\). This uses \(c\sigma(c)=1\) and the original memberships and coefficient energies. In particular, if \(\mu\le n/4\) and \(D<3\), every admitted original minimum satisfies \(Tf=\pm f\). [Native parity bound](ISOMETRIC_INTERSECTION_FOLD.md)

For such a fixed or negated word write \(H=f\bar f\). Necessarily \(c=\pm f/\sigma f\). Its isometry equation is exactly \(\alpha H=\sigma(\alpha H)\). Conversely, if this equation holds for a physical word \(f\in P\), the choice \(c=f/\sigma f\) fixes \(f\) and preserves \(q_\alpha\). This is an existence test when \(f\) is given. At any finite prime \(A\) the equation requires
\[
 v_{\sigma A}(\alpha)-v_A(\alpha)=v_A(H)-v_{\sigma A}(H).
\]
At the archimedean places define \(D_*(f)=\max_\tau \tau(H/\sigma H)\). Every such \(\alpha\) has \(D\ge D_*(f)\), since the conjugates of \(H/\sigma H=\sigma\alpha/\alpha\) are ratios of conjugates of \(\alpha\). Equality is attained by \(\alpha=1+\sigma H/H\). Its maximum and minimum are \(1+D_*(f)\) and \(1+1/D_*(f)\), respectively.

## Exact native example

At \(n=64,p=67073,\omega=1266\) the 128 minima have squared energy four and form the signed rotation orbit of \(f=-1-X^{18}-X^{41}+X^{44}\). Exact polynomial arithmetic gives
\[
 |N(f)|=6543611965442=2\cdot67073\cdot48779777.
\]
The simple \(p\)-factor excludes this entire shell from the two-ideal cover. Each of the two odd rational primes splits completely and occurs at exactly one prime of \((f)\). If \(A\) is that prime, then \(v_A(H)=1,\ v_{\sigma A}(H)=0\). A reweighting admitting a fixed or negated minimum must therefore have the specified imbalance at **both** odd primes. [Full shell and resultant verification](GALOIS_UNIT_ARM_JOIN.md) · [Exact replay](../code/experiments/galois_unit_arm_join.py)

Here even an arbitrary reweighting of distortion strictly less than three misses every minimum. A signed rotation leaves \(H\) unchanged. The rational lower bound on \(D_*(f)\) from its average over the embeddings is
\[
 \frac{1}{64}\operatorname{Tr}_{K/\mathbb Q}(H/\sigma H)
   =q(f/\sigma f)=\frac{35827749491871}{3271805982721}>10.
\]
To reproduce the value, invert \(\sigma f=-1-X^{18}+X^{41}+X^{44}\) modulo \(X^{64}+1\) over \(\mathbb Q\), multiply by \(f\), reduce, and sum the squares of the 64 coefficients. A fixed or negated minimum violates the distortion bound, and every other mate requires \(D\ge3\) by the parity inequality. Larger metric changes and conductor moves that allow a more expensive mate require separate selection arguments.
