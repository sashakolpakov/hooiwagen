# Which lower-field ideals can divide a shortest word?

Alexander Kolpakov

Let \(m\ge2\) be a power of two, \(S=\mathbb Z[\zeta_{2m}]\), and \(C\) an integral nonzero \(S\)-ideal. Across *all* dyadic conductors divisible by \(2m\), module ranks and positive invariant metrics, the following finite test decides whether a shortest vector can belong to \(CL\). It takes \(\exp(O(m^4\log(2m)))\) bit operations times a polynomial in the input length. An exact degree-16 example rules out **every prime over 2593** in every larger dyadic degree. Its generator is nevertheless a minimal element in the Arakelov infrastructure sense.

## Exact criterion

Write \(d=m/2\), taking one complex embedding \(\sigma_i\) of \(\mathbb Q S\) from each conjugate pair. The following are equivalent.

1. Some nonzero shortest word \(x\) of some positive invariant module lattice \(L\) at a dyadic degree \(n\) divisible by \(m\) belongs to \(CL\).
2. There are real \(h_i>0\), \(\sum_i h_i=1\), such that
   \[
     \sum_i h_i\bigl(|\sigma_i z|^2-1\bigr)\ge0
          \quad\text{for every }0\ne z\in C^{-1}.                 \tag{1}
   \]
3. For a positive rational invariant metric on \(C^{-1}\), the element \(1\) is a shortest vector.

For the first implication, \(zx\in L\) for every \(z\in C^{-1}\). Diagonalize the scalar action over the complex numbers. Its distinct eigenvalues give orthogonal eigenspaces in a positive invariant metric. The component energies of \(x\) are positive at every conjugate pair because a nonzero field coordinate of \(x\) stays nonzero under each embedding. Sum these energies over extensions of each \(\sigma_i\) and divide by \(q(x)\) to obtain \(h_i\). Thus the cost of \(zx\) is \(q(x)\sum_i h_i|\sigma_i z|^2\). The last implication to assertion 1 uses \(1\in C C^{-1}=S\). The finite test below supplies the rationality for assertion 3. A realization in degree \(m\) also extends to every larger dyadic degree via the orthogonal sum of its power-basis coefficient blocks. Arbitrary fixed larger ring rank is available by taking orthogonal sums and increasing the scale on the extra summands.

In unary rank for \(x\in I\), the tested condition \(x\in CI\) means the extension of \(C\) divides the integral word cofactor \((x)I^{-1}\). Necessary numerical bounds include \(NC\le\gamma_m^{m/2}\), from Hermite's bound applied to \(C^{-1}\) with determinant root \((NC)^{-2/m}\operatorname{GM}(h)\) in the normalized coefficient metric and AM–GM. The elementary cap \(NC\le m^{m/2}\) suffices for complexity below. One can reject larger norms before proceeding. [Earlier small-field cofactor bounds](../../SMALL_FIELD_COFACTOR_CUTS.md)

## Cutting the infinite list to finite size

Let \(M=(2m)^{4d^2}\). For \(d\ge2\), the group of circular units has logarithms spanning the sum-zero hyperplane. A spanning set is given by \((1-\zeta_{2m}^a)/(1-\zeta_{2m})\) for odd \(a\), with roots of unity making no difference to the logs. Each entry of these log vectors has absolute value at most \(\log(2m)\), by the elementary sine bound for the absolute values of \(1-\zeta_{2m}^a\). Choose \(d-1\) independent columns. For a particular \(i\), target logs \(-2-d\log(2m)\) on all coordinates except \(i\), with the exceptional coordinate restoring sum zero. Rounding the coefficients in this column basis to nearest integers changes each entry by at most \(d\log(2m)/2\). Consequently a unit \(u_i\) exists with \(|\sigma_i u_i|\le M\) and \(|\sigma_j u_i|\le1/2\) at every other place. The algorithm needs the bound \(M\), so it does not need to construct this unit or compute a fundamental domain. The circular-unit rank and the use of Pisot units in bounding unary-form reduction domains are classical. [Cramer, Ducas, Peikert and Regev, §2](https://web.eecs.umich.edu/~cpeikert/pubs/logunit.pdf) · [Porter, Bali and Leibak](https://arxiv.org/abs/2302.00505)

As \(u_i\in S\subseteq C^{-1}\), a solution of (1) satisfies
\[
 1\le h_iM^2+(1-h_i)/4,\qquad
 h_i\ge\frac3{4M^2-1}>\frac1{2M^2}.
\]
For \(d=1\) use \(h_1=1\) directly. Impose the weaker rational floor \(h_i\ge b=1/(4M^2)\) and enumerate exactly those \(0\ne z\in C^{-1}\) for which \(\sum_i|\sigma_i z|^2\le4M^2\). Every longer \(z\) satisfies its inequality strictly throughout the floored simplex. To enumerate, use \((NC)C^{-1}\subseteq S\). In the integer power basis of \(S\) the coefficients of \((NC)z\) have absolute value at most \(2M\,NC\), by Parseval. Test membership and the trace cutoff exactly. The resulting integer box has \(\exp(O(m^3\log(2m)))\) points under the norm cap.

Solve the finite system with the equality \(\sum h_i=1\). All its coefficients lie in the same degree-\(d\) real cyclotomic field, with polynomial bit length in \(m\log M+\log NC\). For a simple exact implementation enumerate candidate vertices from independent active constraints and check every inequality using real algebraic comparisons. The bounded simplex ensures a vertex exists whenever the system is feasible. The total cost is at most \(\exp(O(m^4\log(2m)))\operatorname{poly}(\text{input bits})\).

To check rationality, express \(h\) as the embeddings of a variable \(\alpha\in S^+\otimes\mathbb R\), with \(S^+=S\cap\mathbb R\). The normalization and the finite field-trace inequalities have rational coefficients in a rational basis for \(\alpha\). Every feasible point satisfies *all* the original inequalities and hence lies strictly above the imposed floors. The minimal face of the rational trace polyhedron containing that point has rational affine span. Rational points within it approximate the point, preserving the strict floors as well as all the inequalities of that face. This supplies \(\alpha\in\mathbb Q S^+\) with positive conjugates and the required rational metric. Feasibility, including exact ties, therefore proves assertion 3.

This decides the complete universal divisor test at any chosen lower degree. Enumerating all ideals up to the norm cap adds only \(\exp(O(m\log(2m)))\) times polynomial input cost, by enumeration of prime-ideal products. The resulting search is quasipolynomial in the ambient bit length for polylogarithmic \(m\). A passing \(C\) proves existence on *some* module with *some* metric. It does not establish a minimum of the given module in \(CL\), identify primes of large decomposition degree, or complete the remaining ideal. Prior work on perfect unary forms treats the underlying trace-minimum geometry. [Small-field catalogue](../../SMALL_FIELD_COFACTOR_CUTS.md) · [Porter, Ling, Sarti and Leibak](https://doi.org/10.5802/jtnb.1327)

## A prime which passes the numerical Hermite bound

Put \(\theta=\zeta_{32}\) and, in \(S=\mathbb Z[\theta]\), take
\[
 w=-1+\theta^9-\theta^{10}+\theta^{14}-\theta^{15},\qquad
 f=1+\theta^{15},\qquad v=1+\theta^5+\theta^{15}.
\]
Write \(H(a)=a\bar a\). The integer norm of \(w\) is the prime 2593 and \(q_0(w)=5\). The element
\[
 \delta=160H(w)-21\{1+6H(f)+H(v)\}
\]
is totally positive. Indeed, the characteristic polynomial of \(-\delta\) on \(\mathbb Q(\theta)\) is the square of
\[
 X^8+3712X^7+3096360X^6+948174032X^5+128131295596X^4+
 8195551700800X^3+247635200623072X^2+
 3016378192416416X+6327590892643324 .
\]
Its roots are real and all coefficients are positive, so every root is negative. Thus whenever \(x=wt\), \(t\ne0\) in any positive marked module,
\[
 q(x)>\frac{21}{20}\frac{q(t)+6q(ft)+q(vt)}8
       \ \ge\ \frac{21}{20}\mu(L).                                 \tag{2}
\]
This excludes the entire submodule \(wL\) through squared energy \(1.05\mu(L)\). The Galois conjugates obey the same identity with the conjugated comparison words. Since \(2593-1=81\cdot32\), it splits completely in degree 16, and lifting the exponent gives \(\operatorname{ord}_{2^e}(2593)=2^{e-5}\) for \(e\ge5\). Each of the 16 prime ideals remains prime on further dyadic extension. Consequently (2) excludes \(\mathfrak P L\) for every prime \(\mathfrak P\) over 2593 in every such degree, regardless of ring rank. At the birth degree the Barnes–Wall lattice gives \(\gamma_{16}\ge2\sqrt2\), so \(2593<4096\le\gamma_{16}^8\). A single prime over 2593 does not extend from the next smaller field because it already splits completely at birth. [Barnes–Wall lattice parameters](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/BW16.html)

Nevertheless \(w\) is Arakelov minimal in \(S\): there is no nonzero \(y\) for which \(|\sigma y|<|\sigma w|\) at every place. Such a word would have integral coefficient energy at most four. Its signed pattern is either \(2\) on one site or at most four unit coefficients on distinct sites. Rotate to include the positive constant site in the latter case. The exact replay enumerates 4092 patterns and 594 distinct profiles; none of the differences \(H(w)-H(y)\) is totally positive. If \(y\in R_n\) strictly dominated \(w\) at all places in a larger dyadic degree, write \(y\) in relative power-basis blocks over \(S\). Parseval in each fiber makes the sum of the squared absolute values of its blocks strictly smaller than \(|\sigma w|^2\) at every old place. Any nonzero block would contradict the base calculation. Finally, multiplication by a unit preserves Arakelov minimality, and (2) excludes the entire unit orbit for every physical polarization. Schoof already distinguishes Arakelov minima from elements shortest for some polarization, with examples in other fields. This degree-16 example supplies an inert-tower exclusion and a numerical gap on the actual shortest-vector problem. [Schoof, §§7 and 9](https://reneschoof.github.io/14schoof.pdf) · [Exact PARI/GP replay](../../../code/research-audits/dyadic-single-row/check_pareto_prime_2593.gp)
