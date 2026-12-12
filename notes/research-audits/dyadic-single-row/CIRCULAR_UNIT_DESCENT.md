# A principal ideal where every circular-unit direction increases the squared length

In the canonical coefficient norm, a generator of a degree-16 cyclotomic ideal has squared length \(23\). Its shortest generators have squared length \(19\). From the supplied generator, every nontrivial power of every individual circular ratio, including its Galois conjugates and the ratios from proper dyadic subfields, costs at least \(31\). The example extends to every dyadic degree \(N\ge16\).

## The physical input

Let \(R=\mathbb Z[Y]/(Y^{16}+1)\), let \(q\) be the sum of squares of the sixteen power coefficients, and give the ideal \(gR\) by its generator
\[
 g=2Y^3-2Y^4+Y^6+Y^7+Y^8-Y^9-2Y^{10}-Y^{11}+Y^{13}-Y^{14}+2Y^{15}.
\]
Then \(q(g)=23\) and \([R:gR]=303534689\). Consider all ratios \((1-Y^a)/(1-Y^b)\) in which \(a,b\) have the same 2-adic valuation and neither factor vanishes. They are units because the two factors generate the same power of the unique dyadic prime. Up to a root of unity, all nontorsion ratios have representatives
\[
 U(b,t)=\sum_{j=-(t-1)/2}^{(t-1)/2}Y^{bj},
 \qquad 1\le b<16,\qquad 3\le t<16/\gcd(16,b),\quad t\ {\rm odd}.
\]
Indeed, after removing the common power of two, the odd denominator exponent is invertible modulo the remaining conductor. Changing either exponent's sign changes the ratio by a root. Choose the representative \(t\) of the numerator-to-denominator exponent ratio up to sign, and center the resulting geometric sum. The omitted case \(t=1\) is torsion. Swapping the exponents includes all inverse directions.

Exact negacyclic multiplication gives the following costs.

| Conductor of \(Y^b\) | Distinct squared-absolute-value directions | Least \(q(gU)\) | Greatest \(q(gU)\) |
|---:|---:|---:|---:|
| 32 | 56 | 31 | 769 |
| 16 | 12 | 35 | 265 |
| 8 | 2 | 37 | 101 |

The same lower bound holds for **all nonzero integer powers**. With \(\sigma\) running over one embedding from each conjugate pair, the real function
\[
 F_U(t)=\frac18\sum_\sigma|\sigma g|^2\exp\bigl(t\log|\sigma U|^2\bigr)
\]
is convex and agrees with \(q(gU^t)\) at integer \(t\). Its increments across consecutive integers increase. The table and inverse closure give \(F_U(1),F_U(-1)\ge31>F_U(0)=23\). Moving farther in either direction can only increase the cost.

## The full shortest shell

Two elementary ratios together give the unit
\[
 u=U(2,5)U(7,11)=1+Y+Y^3+Y^4+Y^7-Y^9-Y^{12}-Y^{13}-Y^{15}.
\]
In physical coordinates
\[
 gu=-1+Y+2Y^2-2Y^3-Y^7-2Y^{11}-2Y^{15},\qquad q(gu)=19.
\]
To certify optimality, form the integral multiplication matrix \(M_g\), whose \(j\)-th column is the coefficient vector of \(gY^j\) for \(0\le j<16\). Exact rational ellipsoid enumeration for the Gram \(M_g^{\mathsf T}M_g\) through \(19\) gives zero and exactly the 32 points with multipliers \(Y^j u\), \(0\le j<32\). The check compares the complete sets of coordinate vectors and computes every multiplier's absolute field norm. Every nonzero multiplier in the ball has norm one. Thus all shortest words generate their input ideal, and finding even one of them from this generator requires leaving the strictly decreasing single-ratio search.

Run the PARI/GP replay from the repository root.

~~~sh
gp -fq research-audits/dyadic-single-row/check_circular_unit_descent.gp
~~~

It reconstructs the exact Gram, verifies the mark, and checks all 70 directions and their inverse closure. After a verified unimodular basis reduction, the ball routine uses rational triangular entries and integer square roots at each node. [Replay](../../../code/research-audits/dyadic-single-row/check_circular_unit_descent.gp) · [Exact ball routine](../../../code/experiments/exact_gram_ball.gp)

## Every larger dyadic degree

Let \(N=16s\) be dyadic, write \(R_N=\mathbb Z[X]/(X^N+1)\), and substitute \(Y=X^s\). The canonical lattice \(g(X^s)R_N\) is the orthogonal sum of the \(s\) copies \(X^i gR\), \(0\le i<s\). Its complete shortest shell consists of the \(2N\) root multiples of \(g(X^s)u(X^s)\), all generators. Consider any nontorsion elementary ratio \(U(b,t)\) at degree \(N\), with the same representative convention. If \(s\mid b\), the ratio is from the base and has cost at least \(31\). Otherwise its consecutive exponents \(bj\) occupy at least two residue classes modulo \(s\). All are distinct modulo \(N\), since \(t<N/\gcd(N,b)\), so neither block cancels. Each nonzero block of \(g(X^s)U(b,t)\) belongs to a copy of \(gR\) and costs at least \(19\). Every new direction therefore costs at least \(38\). Inverse closure and the same convexity argument cover every power at every larger degree.

The example also survives normalized-minimum amplification. In the single-mask construction every mixed word has idealized squared cost at least \(3/2\) times the winning pure cost. The exact multiplier preserves all pure costs after normalization and retains at least \(7/8\) of each mixed cost. Thus every new elementary direction costs at least \((21/16)19>23\). The several-mask version gives the same conclusion with gain \(\Omega(s/\log^3s)\): request a lower restricted isometry constant \(15/16\) and round with relative lower factor \(63/64\). For two through \(K\) occupied blocks its idealized mixed bound is \((2+5B/4)19\), against the pure winning cost \((1+B)19\). For more than \(K=2B\) blocks the baseline is at least \((2B+1)19\). After normalization both exceed \(23\), since \((63/64)(5/4)>23/19\). These relative margins persist at each application. The amplifier's scalar multiplier keeps the resulting ideal principal in the canonical metric. [Fourier amplification](FOURIER_AMPLIFICATION.md) · [Exact rational multiplier](CANONICAL_AMPLIFICATION_MULTIPLIER.md)

## Scope of the descent test

An individual physical line search is affordable. For a nontorsion integral unit \(v\), each of \(\max_\sigma|\sigma v|^2\) and \(\max_\sigma|\sigma v^{-1}|^2\) exceeds two. Otherwise every conjugate of the nonzero algebraic integer \(v\bar v-1\), or the corresponding integer for \(v^{-1}\), has absolute value at most one, with at least one strictly smaller. This contradicts its nonzero integral norm. The case \(v\bar v=1\) would make \(v\) a root of unity. Let \(d\) count conjugate pairs and \(h_\sigma>0\) be the physical weights of the supplied word, including the original metric. Every exponent improving its energy \(q_0=d^{-1}\sum h_\sigma\) satisfies
\[
 |j|\le\log_2\!\left(dq_0/\min_\sigma h_\sigma\right).
\]
For explicitly written field data the right side has a polynomial upper bound in degree and input bit size, by bounding all conjugates from above and their nonzero norm from below. Exact consecutive trace comparisons compute the optimum on this interval. In the counterexample that optimum occurs at exponent zero on all 70 directions.

The known reduction domain for totally positive unary forms allows facet units, which can be composite circular units. Its general bound on the number of facets grows faster than quasipolynomially with degree. The earlier nearest-log example tests a different rule for selecting a generator. Here the search evaluates the physical squared length itself at every step. A larger, input-derived menu could include the displayed product \(u\). [Porter, Bali and Leibak, *On Pisot Units and the Fundamental Domain of Galois Extensions of \(\mathbb Q\)*](https://arxiv.org/abs/2302.00505) · [Earlier nearest-log example](../../ARAKELOV_GLOBAL_METRIC_PRICE.md#an-exact-global-nearest-log-test)
