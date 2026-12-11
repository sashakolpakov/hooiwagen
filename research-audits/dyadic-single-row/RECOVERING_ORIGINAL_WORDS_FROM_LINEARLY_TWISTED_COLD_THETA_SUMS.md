# Recovering original lattice words from linearly twisted theta sums

Let \(G\) be a positive definite integral Gram matrix of ordinary size \(d\). In the coordinates in which it is written, put \(q(x)=x^{\mathsf T}Gx\). Let \(B\ge1\) be an integer squared norm cutoff. A single temperature and a bank of classical linear-phase evaluations suffice to list **all** \(x\in\mathbb Z^d\) with \(q(x)\le B\), including tied shortest words. The algorithm can impose any written system of integer linear equalities and congruences at the same time. The dependence on a congruence modulus or on the coefficient height of an equality is polynomial in its bit length.

Here is one source-derived case. Put \(\tau=8\lceil\log_2(d+1)\rceil\). Test the rational matrix inequalities
\[
       sI\preceq \tau G\preceq(s+2^s/5)I
\]
for integers \(3\le s\le 10\tau\). If a test passes, the whole algorithm, including evaluation, is randomized classical and costs \(\exp(O(B\log(2d)))\operatorname{poly}(\beta,\log(2/\delta))\) for error probability at most \(\delta\). Here \(\beta\) includes the written data. This gives strict quasipolynomial time for \(B=O(\log d)\). A known integral basis change can be used before the test, with the solutions transported back. The proof uses Barvinok's FPRAS at arbitrary linear phases. The earlier positive-temperature coefficient calculation also uses Barvinok's spectral test and pays inverse relative accuracy. The extra information used here is the linear phase in the **coordinates of the word**. [Barvinok, Theorem 3.2 and §2.1](https://www.theoryofcomputing.org/articles/v022a009/v022a009.pdf) · [Earlier coefficient calculation and spectral limitations](../sparse-prime-charts/THETA_DECISION_EVALUATION_AUDIT.md)

## Character averages and original coordinates

Write \(f(t)=\sum_{x\in\mathbb Z^d} e^{-\tau q(x)}e^{2\pi i t\cdot x}\) for \(t\in(\mathbb R/\mathbb Z)^d\). Its absolute value is at most \(f(0)<2\). Indeed for a shell of positive integer grade \(j\) and each \(v\) on it, the polynomial
\[
    \prod_{a=-j}^{j-1}\frac{\langle v,x\rangle_G-a}{j-a}
\]
equals the indicator of \(v\) when restricted to that shell. This uses integrality, Cauchy–Schwarz and the exact equality case. Thus the shell size is at most \(\binom{d+2j}{2j}\le(d+1)^{2j}\), by counting degree-\(2j\) monomials in \(d+1\) symbols with repetitions. The asserted bound follows by summing a geometric series. The shell counting argument is also used in the earlier Gaussian residue reader. [Earlier residue readout](PERIODIC_GAUSSIAN_READOUT_OF_A_SHORTEST_WORD_RESIDUE.md)

Take an integer \(H\) strictly larger than \(\max_i \sqrt{B(G^{-1})_{ii}}\) and a power of two \(m>2H\). Each through-cap word is recovered uniquely from its \(d\) coordinate residues modulo \(m\) by taking centered representatives. The inequalities for \(H\) follow by duality in the original metric and are effective by rational matrix arithmetic. In particular \(\log m\) is polynomial in the input size even where \(H\) is numerically large.

For an equality \(a\cdot x=h\) with integral row \(a\), impose instead a congruence of modulus \(l>|h|+H\|a\|_1\), so equality and congruence coincide on \([-H,H]^d\). Existing congruences keep their given moduli. As each coordinate is constructed, add one low bit at a time, in a fixed order. At a given node all these conditions together are one map \(D:\mathbb Z^d\longrightarrow E\), with desired value \(u\) in the product \(E\) of the written cyclic groups. The coordinate components have moduli dividing \(m\). If \(\chi\) is a uniform character on \(E\), its pullback by \(D\) is an explicitly computable rational phase \(t_\chi\). Orthogonality gives
\[
   {\mathbb E}_{\chi}\,\overline{\chi(u)}f(t_\chi)
             =\sum_{Dx=u}e^{-\tau q(x)}.
\]
The right-hand side is nonnegative, and the absolute value of each exact sample on the left is at most two. Neither injectivity nor surjectivity of \(D\) is required. Real parts suffice. Sample the component characters using modular integer arithmetic in their binary lengths. Exact uniform integer sampling has bounded expected overhead, or can be truncated with a budgeted failure probability.

Set \(a=2^{-2\tau B}\le e^{-\tau B}\). Estimate each mass to additive error \(a/4\), keeping a node if its estimate is at least \(a/2\). An ancestor of a through-cap solution has mass at least \(a\). At the same depth the masses of the nodes are disjoint parts of a total less than two. Each retained node on a successful run has mass at least \(a/4\), so at most \(8/a\) survive. Enforce this node limit at every level to bound the cost on all random tapes. There are \(d\log_2 m\) levels. A leaf is checked by lifting its residues and testing the exact Gram and the original constraints. A heavy aliased leaf outside the cap cannot produce a false output. Zero can be discarded for shortest-vector search. The algorithm also detects an empty cap with the stated bounded error.

For details of the error budget, there are at most \(1+2\lceil8/a\rceil d\log_2m\) node estimates before success or abort. Per node take \(O(a^{-2}\log(2(1+2\lceil8/a\rceil d\log_2m)/\delta))\) independent real-part samples by Hoeffding's inequality, using enough constant slack for additive error \(a/16\) per numerical sample. Divide a separate failure budget among all the evaluations, using median amplification and a union bound, also for adaptively chosen nodes. Character generation and rounding the output phase to the required absolute precision take a polynomial number of bit operations per sample.

## Forming the evaluations and the scope of the cap

For a passing rational matrix test the same exponent matrix \(\tau G\) serves at **every** node. Its spectrum satisfies Barvinok's sufficient condition (2.2), since \(2^s\le e^s\) for positive \(s\). Theorem 3.2 gives the required linear-phase evaluation to relative error \(O(a)\), hence to absolute error \(O(a)\) using \(f(0)<2\). Here \(s=O(\log d)\), the numerical operator norm is polynomial in \(d\), and only the inverse accuracy and the number of samples incur an exponential dependence on \(B\log d\). The phase arguments \(2\pi t_\chi\) may first be reduced modulo \(2\pi\). To price their approximation, \(\tau G\succeq3I\) gives \(\|x\|_2\le\sqrt{\tau j/3}\) on shell \(j\). Summation with the shell majorant gives \(\sum_x\|x\|_2 e^{-\tau q(x)}=O(\sqrt\tau)\). Thus polynomially many bits in \(\log(d/a)\) suffice for the angles and the extra character factors. Rational input entries of \(\tau G\), logarithmic integration confidence, and evaluation of the elementary functions in the FPRAS carry only polynomial bit overhead in this range. [Published theta evaluation theorem](https://www.theoryofcomputing.org/articles/v022a009/)

This also gives a useful comparison rule. If a source supplies another integral form \(0<G_0\preceq G\) passing the same spectral test, use \(G_0\) for the entire listing and verify \(G\) at its leaves. The number of leaves is bounded in terms of the cutoff for \(G_0\). More generally, the character-average proof works with any bounded twisted evaluator for a nonnegative summable weight when there is a priced lower bound on the weight of every target. It has quantitative cost polynomial in the ratio of the total weight bound to that lower bound, and requires a written finite quotient on which the target words can be decoded.

For a calibration take ordinary dimension \(d=2n\), \(k=\lceil\log_2(d+1)\rceil\), and two cyclotomic tracks with
\[
          q(u,v)=(k+1)q_0(u+t v)+k q_0(v),\qquad
          t=\left\lfloor k/(8\sqrt{\lceil\log_2(k+1)\rceil})\right\rfloor .
\]
Its first words have grade \(k\) and form the signed rotations of \((-t,1)\). In the displayed chart the block matrix has determinant \(k(k+1)\), largest eigenvalue at most \((k+1)(t^2+2)\), and smallest eigenvalue at least \(k/(t^2+2)\). For large \(k\), \(s=\lceil 5\log_2 k\rceil+7\) satisfies both tested inequalities at \(\tau=8k\). Thus the spectral calculation admits growing grades and a vanishing smallest eigenvalue in the written chart. This example also has an elementary search by undoing its integral shear.

Finally, on a cubic tensor the ambient form is \(G=I\), so arbitrary written section equations are allowed. In this case direct enumeration of all ambient words at the same cutoff also meets the bound. The cutoff in either argument is the **squared norm in the ambient tensor**. A universal section compilation may multiply the original squared lengths by a factor whose bit length is polynomial even when the resulting ambient cutoff is large. On general integral unimodular inputs with large minimum, even the necessary lower spectral condition for the direct test can fail in every basis at this temperature. The representation and the current search estimates therefore leave the unrestricted bound open. [Universal tensor section and transfer of shortest words](UNIVERSAL_CYCLOTOMIC_CUBE_SECTIONS_AND_THE_COST_OF_SHORTEST_WORD_SEARCH.md) · [Limits of the direct spectral test](../../SIEGEL_SPECTRAL_OBSTRUCTION.md)

## What happens if the tensor scale is canceled in the temperature

There is an explicit sampling calculation for the natural attempt to remove the ambient grade cost. Let \(M=V\cap\mathbb Z^N\) be a primitive cubic section of rational codimension \(c\), and draw \(t\) uniformly on the normal torus \(V^\perp/(V^\perp\cap\mathbb Z^N)\). Put
\[
     K_s(u)=\sum_{j\in\mathbb Z} e^{-s j^2}e^{2\pi iju},\qquad
     Z_s(t)=\prod_{i=1}^N K_s(t_i).
\]
By character orthogonality \(\mathbb E Z_s(t)=\sum_{v\in M}e^{-s\|v\|^2}\ge1\). The individual samples are positive by one-dimensional Poisson summation. If \(c\ge\alpha N\) for fixed \(\alpha>0\), there is \(s_0(\alpha)>0\) such that for **every** \(0<s\le s_0(\alpha)\),
\[
             \Pr\{Z_s(t)>e^{-N}\}\le e^{-c/16}.
\]

Indeed an integer basis of the normal lattice has a nonsingular \(c\)-row coordinate minor. The induced endomorphism of the \(c\)-torus is surjective regardless of the absolute determinant, so these \(c\) coordinates of \(t\bmod1\) are independent uniform circles. Except with probability \(e^{-c/16}\), at least \(c/4\) of them have distance at least \(1/4\) from the nearest integer, by a binomial lower-tail bound. For \(0<s\le1\), Poisson summation gives
\[
 K_s(u)=\sqrt{\pi/s}\sum_{\ell\in\mathbb Z}e^{-\pi^2(\ell-u)^2/s}
       \le 4\sqrt{\pi/s}\,e^{-\pi^2\operatorname{dist}(u,\mathbb Z)^2/s}.
\]
For example, after moving \(u\) to \([0,1/2]\), the squared distance excess over \(u^2\) is at least \(\ell(\ell-1)\) for \(\ell\ge1\) and at least \(\ell^2\) for \(\ell<0\). Consequently the logarithm of the product on the indicated event is at most \(N\log(4\sqrt{\pi/s})-\pi^2c/(64s)\). Choose \(s_0\le1\) so this is at most \(-N\) whenever \(c\ge\alpha N\).

Thus the unweighted empirical mean of \(\exp(o(c))\) uniform normal-torus samples is at most \(e^{-N}\) with probability tending to one as \(c\) grows. The same probability bound by a union estimate works for any portfolio with uniform marginals. The calculation concerns this direct estimator, even with exact sample values.

The concentration conclusion also holds on finite binary grids. Write the normal lattice basis as the columns of \(U\). This lattice is primitive, hence its reduction modulo two has full column rank and some \(c\)-row minor is odd. For \(t=Uh/m+t_0\bmod1\), with \(h\) uniform in \((\mathbb Z/m)^c\), \(m\) a power of two at least two and \(t_0\) fixed, those coordinates are independent shifted uniform grids. Each grid puts at least half its points at distance at least \(1/4\) from the integers. The binomial estimate and pointwise product bound follow as above. At \(t_0=0\) the expectation counts Gaussian mass on \(U^{\mathsf T}x=0\bmod m\), which still contains the origin. Large binary moduli can impose the exact section on a prescribed finite coordinate box.

For a marked example take \(R\to R^2\), \(x\mapsto(x,Dx)\). The image is primitive and its squared metric is exactly \((1+D^2)q_0(x)\). To give an original unit squared norm inverse temperature \(\tau\), take \(s=\tau/(1+D^2)\). Already for \(D=\lceil\log_2(n+1)\rceil\) and \(\tau=8\lceil\log_2(n+1)\rceil\), the bound applies as \(n\) grows, with \(c=n\) and \(N=2n\). The actual normalized theta mass includes at least \(2n e^{-\tau}\) above the known zero term. All shortest graph words in this example are read immediately from the displayed equation. It isolates the failure of *uniform character averaging after rescaling* even on a section with an exact elementary optimizer.
