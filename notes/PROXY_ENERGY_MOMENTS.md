# Reading original energies on a tied proxy shell

On the native lattice at \(n=8,p=17,\omega=3\), a diagonal auxiliary metric has 32 shortest words. Its lexicographically first shortest word misses the original minimum. Five integer moments on the proxy transfer distinguish the two original energies and give uniform index access to all 16 actual minima. A growing affine family below has \(2^n\) proxy minimizers in one dyadic module of ring rank one, with original couplings at every allowable cyclic lag.

## Padded paths and observable energies

Let a finite keyed tree describe physical words uniquely and let its proxy energy \(Q\) be additive. Price the actual compatible edges. At a state of proxy optimum \(v\), give an edge of local cost \(e\) and child optima \(v_j\) the nonnegative excess \(e+\sum_jv_j-v\). These excesses telescope to \(Q-\nu\) on a complete path, where \(\nu\) is the root optimum on the permitted domain. A homogeneous problem must carry its nonzero requirement through the minimum transfer.

Given a certified \(G\ge cQ\) and an original incumbent \(U\), set \(H=U/c-\nu\). For \(H>0\), take \(\delta=H/(2N)\), where \(N\) bounds the number of local excesses on any path. Charge each edge the floor of its excess divided by \(\delta\), keeping total charge at most \(\lfloor H/\delta\rfloor\). This keeps all \(G\)-affordable words and every retained word has \(Q\le\nu+3H/2\). When \(H=0\), keep just zero-excess edges. The replay uses \(N=2n-1\), including for a sequential implementation that has fewer terms. The width of the resulting state table and the cost of obtaining its transitions still enter the price. [Auxiliary metric windows](PROXY_SHELL_WINDOWS.md)

Suppose this DAG prices the actual power moments \(m_j=\sum_x h(x)^j\), with \(h\) the original energy or a known injective affine rescaling of it on the padded support. For \(k=1,2,\ldots\), fit a monic degree-\(k\) polynomial \(P\) orthogonal to \(1,h,\ldots,h^{k-1}\) using the moments. Until \(k\) reaches the number of distinct values, the corresponding Gram matrix is positive definite. At the first \(k\) with \(\sum_x P(h(x))^2=0\), the roots are precisely all attained values. Moments through \(2k\) suffice. Vandermonde inversion gives the positive integer multiplicities. For a root \(u\), the polynomial equal to one at \(u\) and zero at the other roots gives the count at \(u\) after any physical prefix by applying it to prefix-marked moments. These counts give rank and unrank. This argument uses the entire padded path distribution. Its cost includes the moment oracle and the tested degree, which can both grow.

A known short interval for the rescaled integer spectrum also suffices. For \(0\le z\le D\), the binomial moments \(\sum_x\binom{z(x)}j\) through \(j=D\) determine all counts via triangular inversion. When \(z\) is a shifted additive quantity, propagate its truncated polynomial \(\sum_x(1+t)^{z(x)}\) by local shifts. A known offset can be removed by multiplying by the truncated expansion of \((1+t)^{-b}\). The executable packs nonnegative coefficients into an integer with a proved carry-free digit width and keeps only the required degrees. These are exact integer computations.

### Pricing choices in an affine coset

For a local fixed-key coset \(a+\Lambda\), use the squared minimum \(\lambda^2\) of its **direction lattice** \(\Lambda\) in the proxy metric when bounding distances between choices. The affine minimum can be much larger than this distance. Write \(a_\perp\) for the perpendicular component to the direction span. At cap \(T\), a negative \(T-Q(a_\perp)\) excludes the key. Otherwise set \(R^2=T-Q(a_\perp)\). Disjoint radius-\(\lambda/2\) balls about the feasible points give at most \((1+2R/\lambda)^d\) choices in direction rank \(d>0\). When \(R^2\le\lambda^2/2\), the vectors about the projected center have pairwise nonpositive inner products. The nonzero vectors number at most \(2d\) by the Gram bound. If the center itself is present, it is then the sole point. Rank zero is checked directly.

These are cardinality bounds. A supplier must also generate the actual choices, price empty keys, and bound intermediate work. In the odd-coordinate fixtures each one-dimensional direction lattice is \(2\mathbb Z\) in the coefficient chart. Four explicit local digits suffice by the global padded proxy bound and the unit lower cost of the other coordinates. Across the full affine coset the ratio between its proxy minimum and its direction minimum grows with \(n\). The examples use the priced local digit sets and a compressed transfer over them. Applying a homogeneous light-list bound with the affine minimum as separation would give an incorrect estimate.

## A native minimum missed by a single proxy choice

Let \(J\) be signed rotation and \(A=2^{85}+1\). On the degree-eight native prime use \(Q=A I\) and

\[
 G=A I+\sum_{j=1}^{3}j(J^j+J^{-j}).
\]

Each row has six nonzero off-diagonal entries and absolute off-diagonal sum 12. Thus \(c=(A-12)/A\) is valid. Min-plus transfer on the actual mod-17 residue and the nonzero flag gives \(\nu=3A\) and the lexicographic proxy minimizer \((-1,-1,0,0,-1,0,0,0)\) at original energy \(U=3A+8\). Since \(\nu<4A\), ternary digits suffice for the global proxy minimum. Since \(\nu+3H/2<4A\), they also suffice for the complete padded root.

For \(h=G-3A\) on that root, the solver expands powers of the written cross terms into physical monomial marks. Ternary powers reduce to exponent zero, one or two, and a mark on more than three distinct sites vanishes by the padded energy bound. A weighted transfer gives each distinct mark. The positive moment test at orders through four finds \(h=-4,8\), with 16 words at each level. The degree-one projector for \(h=-4\) gives all physical prefixes needed to unrank the 16 original minimizers. There were 4,823 distinct marked transfers including prefix calls. An independent \(3^8\)-word audit agreed. The original optimum is \(3A-4\).

## Affine ring rank one with a dense original metric

Let \(n\ge16\) be dyadic, \(R_n=\mathbb Z[X]/(X^n+1)\), and take the affine coset \(\sum_{j<n}X^j+2R_n\), so every physical digit is odd. For a positive integer scale \(L\) set

\[
 A=n-2+\left\lfloor\frac{3n(n-2)}{20}\right\rfloor,\quad
 Q=LAI,\qquad G=L\left(AI+\sum_{j=1}^{n/2-1}(J^j+J^{-j})\right).
\]

There are \(n-2\) off-diagonal interactions per row. Their absolute row sum gives \(c=(A-n+2)/A>0\). All \(2^n\) unit sign patterns minimize \(Q\), with \(\nu=LAn\). The canonical all-negative pattern has original energy \(U=L(An+n(n-2)/2)\). Alternating signs, repeating across the two halves, have energy \(L(An-n)\). In particular the first proxy minimizer misses for every member of the family.

Here \(H/(LA)=3n(n-2)/(2(A-n+2))\), between 10 and 11 for these degrees. The padded cost accepts every unit sign pattern and all words with exactly one digit of magnitude three. Each such digit costs eight proxy units above its local optimum. Two of them exceed the floor budget, since \(\delta/(LA)\le11/(2(2n-1))\) and their combined charged excess in proxy units exceeds \(16-2\delta/(LA)>11\). Magnitude five costs 24 and is excluded even by the padded upper bound. The padded population is exactly \((n+1)2^n\). Reducing a magnitude-three digit to the same unit sign saves \(8A\) diagonal units, whereas the possible change in the cross terms is at most \(4(n-2)\). Thus the original minimizers have only unit signs.

Write \(u_i=x_i,\ v_i=x_{i+n/2}\). As pair \(i\) arrives, the off-diagonal energy divided by \(L\) increases by

\[
 2\left[(u_i-v_i)\sum_{j<i}u_j+(u_i+v_i)\sum_{j<i}v_j\right].
\]

This follows by expanding the negacyclic Gram. Equal-half pairs have coefficient \(+1\); a cross-half coefficient is \(+1\) or \(-1\) according to its order and vanishes at equal indices. Tracking the two prefix sums and the proxy charge therefore prices original-energy moments and physical prefixes on the padded tree. Each sum lies in an interval of length \(O(n)\). After removing \(LAn\) and dividing by \(4L\), the residual has integer range \(O(n^2)\). Indeed the absolute off-diagonal energy is at most \(L(n-2)(n+8)\) and the additional diagonal energy is at most \(8LA\). Known shifts make the individual transitions nonnegative for binomial moment transfer. The bit cost is polynomial in \(n\) and \(\log L\). The same two prefix sums also make the family tractable by **direct original min-plus DP**. The two-half interaction identity and its direct transfer were previously given for a related homogeneous metric. [Gram interface preparation](GRAM_INTERFACE_PREPARATION.md) The example demonstrates preparation on exponentially many tied proxy choices and the failure of retaining only one of them.

## Executable checks

Run `python3 experiments/proxy_metric_spectrum.py`. The executable uses Python's standard library. The native check prices power moments. The affine checks use binomial moments and independent full-spectrum identities. [Portable replay](../code/experiments/proxy_metric_spectrum.py)

* In the dense family at \(n=16,L=2^{92}+1\), each row has fourteen nonzero off-diagonal entries. The \(65{,}536\) proxy minima and their one-heavy neighbors give 1,114,112 padded paths. A magnitude-three digit costs 48 of 62 allowed integer units. From 263 binomial moments, 740 suffix states and 3,800 compatible transitions, the replay recovers 54 original energy levels. The least is \(696L\) with 32 words, versus the canonical \(864L\). All 32 minimizing words pass physical-energy verification and rank/unrank inversion. A separate pass over all unit signs uses the single-coordinate quadratic increment to audit **every** one-heavy energy and the entire distribution.
* A tridiagonal control takes \(n=32,L=2^{80},A=15\) and \(G=L(AI+J+J^{-1})\) on the same odd affine coset. The \(2^{32}\) proxy minimizers extend to 141,733,920,768 padded paths, with one heavy digit charged at 105 out of 126. The 67 binomial moments recover 32 levels using 497 suffix states and 1,208 transitions. Conditional reads verify rank/unrank on all 64 original minima at \(420L\), against the canonical \(540L\). The product of the signed bond signs is \(-1\). Counting the odd number of negative bonds, with weights three on the two bonds incident to a heavy site, verifies the full spectrum independently.
