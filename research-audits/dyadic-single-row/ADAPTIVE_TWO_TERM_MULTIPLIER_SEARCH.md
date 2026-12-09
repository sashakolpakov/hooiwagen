# Two additive terms with adaptive anchors and unrestricted units

Alexander Kolpakov

On a typical dyadic two-track graph, no word through the minimum-search cap has a first arm that is a sum of two unit multiples of cheap anchors. Both anchors may be chosen after inspecting the entire graph. The same conclusion holds for integral multipliers whose principal ideals have bounded product of norms.

## Statement

Let \(n\) tend to infinity through powers of two. Put \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), \(F=K^+\), and \(Q=n^2\). Write \(q_0\) for the sum of squares of the \(n\) power-basis coefficients. Choose \(H\in R/QR\) uniformly above \(1+2\zeta_{2n}\bmod 4R\). Set
\[
 L_H=\{(x,y)\in R^2:y\equiv Hx\bmod QR\},\qquad B=2nQ.
\]
Fix \(C\ge1\) and constants \(\delta,\theta\ge0\) with \(\delta+\theta<1/2\). Consider every first arm of the form
\[
 x=\sum_{i=1}^{j}a_i u_i,\qquad 1\le j\le2,\qquad
 q_0(a_i)\le Cn^{1+\delta},\qquad
 \prod_{i=1}^{j}|N_{K/\mathbb Q}(u_i)|\le n^{\theta n}.             \tag{1}
\]
Here each occupied term has \(a_i,u_i\in R\setminus\{0\}\). An unused term is omitted from the norm product. At \(\theta=0\) the multipliers range over the entire unit group.

**Theorem.** The probability that some nonzero \((x,y)\in L_H\) with \(q_0(x)+q_0(y)\le B\) satisfies (1) is at most
\[
 n^{-(1/2-\delta-\theta)n}\exp\!\big(O_{C,\delta,\theta}(n\log\log(3n))\big). \tag{2}
\]
The event includes every choice of anchors, multipliers and second arm. In particular, an algorithm may use all the digits of \(H\) to choose graph anchors \((a_i,b_i)\), with arbitrary integral output lifts \(b_i\equiv Ha_i\bmod QR\). It may even optimize \(y\) freely after producing \(x\). The estimate allows arbitrary cancellation between the two terms.

Every graph has a nonzero word through \(B\). Its index in \(\mathbb Z^{2n}\) is \(Q^n=n^{2n}\), whereas the box \(\{0,\ldots,n\}^{2n}\) has more points. Two points in the same coset give a nonzero difference of squared norm at most \(2n^3=B\). Thus (2) applies to all shortest words. It uses no assumption about the size of the shortest shell.

## From multiplier ideals to phases

Let \(I_i=(u_i)\), and write \(NI\) for ideal norm. The number of ordered pairs of integral ideals with \(NI_1NI_2\le X=n^{\theta n}\) is at most
\[
 X^s\zeta_K(s)^2\le X^s\zeta(s)^{2n}
 \le n^{\theta n}\exp(O_\theta(n\log\log(3n))),
 \qquad s=1+1/\log n.                                               \tag{3}
\]
The first inequality sums \((X/(NI_1NI_2))^s\). Above each rational prime there are at most \(n\) Euler factors and all residue degrees are at least one, which gives the second inequality. The elementary bound \(\zeta(s)\le1+1/(s-1)\) gives the third. Taking the unused ideal to be \(R\) also bounds the one-term count.

For a fixed principal \(I_i\), the phase \(\lambda_i=u_i/\bar u_i\) has at most \(2n\) possible values. Indeed, two generators differ by a unit \(v\), and \(v/\bar v\) is an algebraic integer of absolute value one at all embeddings. It is a root of unity by Kronecker's theorem. The field has \(2n\) roots of unity. The phase itself has absolute value one at all embeddings, including for nonunit \(u_i\). Its inverse satisfies
\[
                (\lambda_i^{-1})=\bar I_i I_i^{-1},\qquad
                \lambda_i^{-1}\in I_i^{-1}.                        \tag{4}
\]
These are counting bounds over all ideals and all their possible phases. No prime support or generator has to be predicted for the bound to hold.

## Two independent equations

Fix nonzero anchors, their multiplier ideals, and their phases. For two terms, complex conjugation supplies a second equation for the same multipliers:
\[
 \begin{pmatrix}a_1&a_2\\ \bar a_1/\lambda_1&\bar a_2/\lambda_2\end{pmatrix}
 \binom{u_1}{u_2}=\binom{x}{\bar x}.                               \tag{5}
\]
First suppose its determinant \(\Delta\) is nonzero. Equation (4) gives
\[
    \Delta\in I_1^{-1}+I_2^{-1}\subseteq(I_1I_2)^{-1},
    \qquad |N_{K/\mathbb Q}\Delta|\ge (NI_1NI_2)^{-1}.              \tag{6}
\]
For the last inequality, \((\Delta)I_1I_2\) is a nonzero integral ideal. This is the denominator loss incurred by allowing nonunit multipliers.

For every \(\sigma:K\hookrightarrow\mathbb C\), Cauchy–Schwarz gives \(|\sigma(a_i)|\le\sqrt{nq_0(a_i)}\) and \(|\sigma(x)|\le\sqrt{nB}\). Hence all conjugates of \(\Delta\) and of both Cramer numerators are bounded by a fixed power of \(n\), up to a constant depending on \(C,\delta\). Write \(\log^+t=\max(0,\log t)\) and \(\log^-t=\max(0,-\log t)\). Summing over all \(n\) embeddings and using (6) gives
\[
 \sum_\sigma\log^-|\sigma\Delta|
 \le\sum_\sigma\log^+|\sigma\Delta|+\log(NI_1NI_2)=O(n\log n).
\]
Dividing the Cramer numerators by \(\Delta\) now gives \(\sum_\sigma\log^+|\sigma u_i|=O(n\log n)\). Each \(u_i\) is a nonzero algebraic integer, so \(\log|N_{K/\mathbb Q}u_i|\ge0\). Consequently \(\sum_\sigma|\log|\sigma u_i||=O(n\log n)\).

For completeness, this bound gives at most \(\exp(O(n\log\log(3n)))\) generators per ideal. Take one embedding from each conjugate pair, giving \(m=n/2\) log coordinates. For two generators of the same ideal their ratio \(v\) is a unit. If all \(|\log|\sigma v||<(\log2)/2\), every conjugate of the algebraic integer \(v\bar v-1\) has absolute value below one. Its integer norm forces \(v\bar v=1\), so \(v\) is torsion. Distinct log vectors therefore have sup-distance at least \(c=(\log2)/2\). Cubes of side \(c\) centered on these vectors have disjoint interiors and lie in an \(m\)-dimensional \(\ell_1\) ball of radius \(O(n\log n)+mc/2\). Dividing its volume \(2^m r^m/m!\) by \(c^m\) gives \((C'\log(3n))^m\). Each log vector represents at most \(2n\) choices. This argument works on a translate of the unit log lattice without choosing a small generator in advance.

An integer ball of squared radius \(Cn^{1+\delta}\) contains at most \([C_1(1+n^{\delta/2})]^n\) possible anchors, by enlarging it by the disjoint unit cubes around its points. Two anchors therefore contribute at most \(n^{\delta n}\exp(O_C(n))\) choices. Multiply this by (3), the phase counts and the two log-packing bounds. In the nonsingular case every possible capped first arm belongs to a fixed set of size at most
\[
              n^{(\theta+\delta)n}\exp(O(n\log\log(3n))).           \tag{7}
\]
This set depends on the budgets and the field. We formed it before imposing the graph congruence.

## Graph incidence and the singular case

For \(n>2\), \(B<Q^2\), so a nonzero capped graph word has \(x\ne0\) and \(x\notin QR\). Let \(D\) be the greatest power of two dividing all coefficients of \(x\), so \(D\le\sqrt B<Q\) and \(D\) also divides \(y\). For each fixed reduced pair \(x/D,y/D\), the probability of the graph congruence is at most \((8D/Q)^n\). In fact \(x/D\notin2R\) has valuation below \(n\) at \(\pi=1-\zeta_{2n}\). Multiplying the random higher digits by \(x/D\) loses at most \(n\) binary dimensions in addition to the two fixed bits per coefficient. This bound applies for all sufficiently large \(n\). [Native graph valuation estimate](NATIVE_GRAPH_POLYNOMIAL_AVOIDANCE.md#a-dimension-and-degree-estimate)

For fixed \(x\), the number of possible \(y/D\) is at most \([C_2(1+\sqrt Q/D)]^n\), by the integer-ball bound at radius \(\sqrt B/D\). Thus the probability that \(x\) has any capped completion is at most \([8C_2(D/Q+1/\sqrt Q)]^n\le (C_3/\sqrt n)^n\). Applying this to (7) proves (2) for the nonsingular case. [Fixed first-arm incidence](ADELIC_BRACKETS_FOR_SIMULTANEOUS_CONGRUENCES.md#a-native-test-of-predictor-acquisition)

If (5) is singular, its two summands have the same phase \(\omega=(a_1/\bar a_1)\lambda_1=(a_2/\bar a_2)\lambda_2\). Hence \(x=\omega\bar x\). A single summand satisfies the same condition with its own phase. Its solution space is a rational subspace of dimension at most \(m\). Indeed, dividing by any nonzero solution identifies it with \(F\). For each fixed such subspace, choose \(m\) power-basis coefficient positions on which projection is injective, adding positions if needed. The projection preserves integrality and does not increase length. For a given \(D\) there are therefore at most \([C_4(1+\sqrt Q/D)]^{n/2}\) possible reduced first arms in the subspace. Counting the second arms and applying the same pair incidence bound gives
\[
              C_5^n(1+\sqrt Q/D)^{3n/2}(D/Q)^n.                    \tag{8}
\]
When \(D\le\sqrt Q\), (8) is at most \(C_6^n Q^{-n/4}D^{-n/2}\). For larger \(D\le\sqrt B\), it is at most \(C_7^n(n/Q)^{n/2}\). With \(Q=n^2\), summing the \(O(\log n)\) choices of \(D\) costs at most \(n^{-n/2}\exp(O(n))\) per subspace. The number of subspaces is bounded by the previous count of anchors, ideals and phases, without any Cramer or height bound on the individual summands. This proves (2) also in the singular and one-term cases.

## Relation to earlier searches

The earlier two-unit search gives the CM phase identity and logarithmic packing for two transverse anchors. Its failure estimate samples the generating anchors on a fixed unary input. Here the probability is over the graph, and the bound holds simultaneously over **all** anchors in the stated first-arm budget, including singular pairs selected using the full input. Equation (6) and the ideal-pair count extend the estimate to the norm budget in (1). [Two-unit arm search](TWO_UNIT_ARM_SEARCH.md#why-cancellation-has-a-bounded-logarithmic-cost)

At \(\delta=\theta=0\), the bound is \(n^{-n/2+o(n)}\). Even exact optimization over both full unit groups and unrestricted output lifts cannot supply a minimum in this family. A selector using more expensive first-arm anchors, larger multiplier ideals, or unrestricted sums of three or more terms requires a separate analysis. The theorem gives no lower bound for general SVP algorithms on these graphs.
