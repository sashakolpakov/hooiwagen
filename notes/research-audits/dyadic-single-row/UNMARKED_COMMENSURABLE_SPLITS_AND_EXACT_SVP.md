# Exact SVP with no unmarked orthogonal split through a prescribed index

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge2\), \(F=K^+\), and \(R=O_K\). Let \(L=\mathbb Z^{nr}\) have a positive rational Gram \(G\) and integral isometric marking \(J^n=-I\). Fix an integer \(X\ge1\) in binary. Consider **all** full lattices \(S\) in the same rational space satisfying
\[
                 [L:L\cap S]\le X,\qquad [S:L\cap S]\le X .
\]
There is no marking requirement on \(S\).

**Theorem.** For \(r\ge2\) one can change \(G\) deterministically, in polynomial time in the written input and \(\log(2X)\), so that every such \(S\) is ordinarily orthogonally indecomposable. The lattice, mark, degree and rank stay the same. Every new shortest vector is an original shortest vector. Division and rounding down recover the original first value. In rank one the identical conclusion holds when \(X^2<2^{n/2-1}\), in particular for \(X=\exp(O(\log^2 n))\) at sufficiently large \(n\). Above that range there is an exact two-section exception described below. Alternatively a unary source can be padded to rank two for any requested \(X\).

The earlier finite-index orthogonal solver charges every glue class and exploits small components. A previous bound restricts permissible component dimensions and indices when the normalized minimum is high. This result removes every permitted split by an arbitrarily small relative perturbation, even on a source with small normalized minimum. [Finite-index algorithm and normalized-minimum bound](../../COMMENSURABLE_ORTHOGONAL_SVP.md) · [Marked components and full-degree lines](FULL_DEGREE_LINES_THROUGH_CAPPED_WORDS.md)

## Separating all invariant pairings on a finite ball

Clear \(G\)'s denominator at the outset and undo the scale when reporting the value. Take \(B_0\ge1\) at least the largest squared written basis length and set \(B_*=2X^4 B_0\). Compute integral symmetric matrices \(S_j\), \(0\le j<h\), spanning the rational solutions of \(J^{\mathsf T}S J=S\), by rational linear algebra. A basis has polynomial bit height. For \(u,v\in L\) through \(B_*\), the bound \(|u_i|,|v_i|\le\sqrt{B_*(G^{-1})_{ii}}\) gives an integer upper bound \(C\ge1\) on every \(|u^{\mathsf T}S_jv|\), using the matrix-entry absolute sum.

Put \(D=2C+2\) and \(P=\sum_{j<h}D^j S_j\). Successive reductions modulo \(D\) show that \(u^{\mathsf T}P v=0\) on the ball precisely when every \(u^{\mathsf T}S_jv=0\). Take an integer \(a>1+\operatorname{tr}((G^{-1}P)^2)\) and set \(P_+=P+aG\). Since \(G^{-1}P\) is similar to a real symmetric matrix, \(a\) exceeds the absolute values of all its eigenvalues. Thus \(P_+\) is positive definite.

Let \(C_+=\operatorname{tr}(G^{-1}P_+)\). Choose an integer \(N>(1+B_*)\max(1,C_+)\) and output \(G'=NG+P_+\). On the ball, \(|u^{\mathsf T}P_+v|\le B_* C_+<N\). If \(u^{\mathsf T}G'v=0\), integrality first gives \(u^{\mathsf T}Gv=0\), then \(u^{\mathsf T}P v=0\). Thus these two words pair to zero for **every** invariant rational symmetric form. All scalars and matrices have polynomial bit length since \(h\le(nr)(nr+1)/2\).

If the source minimum is \(\mu\) in the cleared integral metric, the perturbation on any original minimizer is at most \(B_0 C_+<N\). Every higher grade costs at least \(N(\mu+1)\). This proves the search assertion and \(\mu=\lfloor\mu'/N\rfloor\). The perturbation can break ties. Increasing \(N\) makes \(P_+/N\) smaller than any prescribed positive rational tolerance relative to \(G\), with polynomial cost in the bit length of the tolerance.

## Pairs orthogonal for every invariant metric

In a rational \(K\)-chart, normalized traces of all Hermitian forms are invariant rational symmetric forms. For nonzero \(u,v\) the vanishing of all such pairings implies
\[
                         v u^\dagger+u v^\dagger=0 .
\]
Indeed the displayed matrix \(A\) is Hermitian. Testing the Hermitian pairing with \(A\) itself gives a positive multiple of the sum over embeddings of its squared Hilbert–Schmidt norm. Equality forces the two rank-one matrices to have the same image, so \(v=t u\) with \(t+\bar t=0\).

Let \(a_1=[L:L\cap S]\), \(b_1=[S:L\cap S]\). In any ordinary orthogonal decomposition of \(S\), write each \(a_1 e_j\) as a sum of its integral component projections \(z\in S\), using the written basis \(e_j\) of \(L\). Then \(b_1z\in L\) and
\[
 q_G(b_1 z)\le b_1^2 q_{G'}(z)/N
       \le a_1^2 b_1^2 q_{G'}(e_j)/N
       \le 2X^4 B_0 .
\]
The scaled projections span the full rational space and those belonging to each component span that component. Take any split into two nonempty parts and fix one nonzero projection from each. The relation just proved puts every projection from either part on the same \(K\)-line by comparing it with the chosen projection in the opposite part. This is impossible if \(r\ge2\).

In rank one, write \(x\) for a nonzero projection from the first part. The second part lies in \(ixF\), since the anti-real elements of \(K\) form \(iF\). Fixing a nonzero projection from that second part puts the first in \(xF\). They span dimension \(n\) and are therefore exactly these two rational sections. A third nonempty component would have to lie in both sections and is impossible.

## The price of the unary exception

Identify the unary module with a fractional ideal \(I\). For the two sections put \(I_0=(I\cap xF)\oplus(I\cap ixF)\). The real-child index formula gives \([I:I_0]\ge2^{n/2-1}\) for all \(x\in K^\times\). Indeed, divide by \(x\) and localize at the unique dyadic place. Write \(v\in\mathbb Z\) for the valuation of \(I/x\) in \(K\). Both section intersections have lower-field exponent \(\lceil v/2\rceil\), since \(K/F\) has ramification degree two there and \(i\) is a unit. Also \([O_K:O_F+iO_F]=2^{n/2-1}\). In the basis \(1,\zeta_{2n}\) over \(O_F\), the second coefficient of \(i\) is \((i-\bar i)/(\zeta_{2n}-\bar\zeta_{2n})\). Its dyadic valuation in \(F\) is \(n/2-1\), and it is a unit at odd places. The local contribution to \([I:I_0]\) is thus \(2^{n/2-1+2\lceil v/2\rceil-v}\). [Real-child index formula, equation (1)](REFLECTION_CHILD_PRICING.md)

If \(S=S_1\perp S_2\) occupies these sections, put \(T=L\cap S\) and \(T_0=(T\cap S_1)\oplus(T\cap S_2)\). The first projection modulo \(T\) injects \(T/T_0\) into \(S/T\), and \(T_0\subseteq I_0\). Hence
\[
           2^{n/2-1}\le[I:I_0]\le[I:T_0]\le a_1 b_1.
\]
This excludes even the exceptional split when \(X^2<2^{n/2-1}\).

The exponent is attained on \(I=R\). Put \(m=n/2\) and take \(x=1\). The group \(W=R/(O_F+iO_F)\) is elementary abelian of order \(2^{m-1}\) since \(2z=(z+\bar z)+i((z-\bar z)/i)\). Its two projections into the sections modulo \(O_F\) and \(iO_F\) are injective. Choose a \(k\)-dimensional subgroup of \(W\) and enlarge each integral section by the preimage of its projected subgroup. Their orthogonal sum \(S\) has indices \(2^{m-1-k}\) and \(2^k\), respectively: its intersection with \(R\) retains the chosen subgroup, and its quotient by \(O_F+iO_F\) has size \(2^{2k}\). These sections are orthogonal for every invariant unary Gram. Thus \(X=2^{\lceil(m-1)/2\rceil}\) suffices on this example for every metric.

Alternatively pad a unary source by one track \(R\) with coefficient metric of weight \(B_0+1\), then transform at rank two for arbitrary \(X\). Every minimizer before transformation has zero extra coordinate. At higher rank no padding is needed. At unrestricted index any positive rational Gram has an ordinary unmarked orthogonal sublattice by rational Gram–Schmidt and denominator clearing. The finite bound supplies the essential quantifier. Exact search on the resulting indecomposable inputs remains open.

For \(n\ge4\) the two perturbations can be composed to obtain *one* input with the unmarked finite-index guarantee as well as the marked arbitrary-index guarantee. Give the first, radix construction a guard of \(4X^4B_0\). Its Gram \(G_1\) satisfies \(N_1G\preceq G_1\preceq2N_1G\). Run the reciprocal-prime construction on \(G_1\), with basis cap \(B_1=\max_i (G_1)_{ii}\le2N_1B_0\). Enlarge its last scalar \(N_2\) so that on \(q_{G_1}\le2X^4B_1\), the absolute bilinear perturbation of any pair is smaller than \(N_2\) times the positive grid of the \(G_1\)-pairings. The same trace bound supplies this choice. A zero final pairing on this ball was already zero for \(G_1\), and the ball lies in \(q_G\le4X^4B_0\). The radix test and unmarked projection argument still apply. Dividing and flooring twice recovers the original value. Splits for a *different nearby metric* can still be useful for computing a shortest vector in the final Gram. [Recognized near-isometric descent](../../NEAR_ISOMETRY_TOWER.md)

## Recovering a nearby split metric from the written Gram

For a positive integral target Gram \(Q\) of bit length \(\beta\), try \(0\le t\le2\beta\). Approximate each entry of \(Q/Q_{11}\) by a closest rational with denominator at most \(2^t\), using continued fractions. Clear the common denominator, divide out common integer content, and test positive definiteness of the resulting integral model \(B\). If a primitive positive integral model has \(b=B_{11}\le2^\beta\) and every entry of \(B/b\) is within \(1/(8b^2)\) of the corresponding entry of \(Q/Q_{11}\), the trial \(t=\lceil\log_2 b\rceil\) recovers exactly \(B\). Any different competing fraction is separated from the planted one by at least \(1/(2b^2)\). Clearing the denominators of all entries costs polynomially many bits. [Earlier denominator-bounded reconstruction for a modular slope](../../DYADIC_GRAPH_RATIONAL_LINE.md)

Compute ordinary decompositions of the candidate models. Accept a decomposition only after verifying integral directness, exact orthogonality and a component dimension limit \(h\). For a single component within the limit solve directly. Otherwise, for each component \(C_i\) compute \(\mu_B(C_i)\) and \(\mu_Q(C_i)\) by exact SVP. Set \(c=\min_i\mu_Q(C_i)\), and let \(s\) be the sum of the two smallest \(B\)-minima, counting two distinct components. Test the rational inequality
\[
                            Q-(c/s)B\succeq0 .
\]
Every word occupying two or more components has \(B\)-energy at least \(s\), hence \(Q\)-energy at least \(c\) when the test passes. One actual component attains \(c\). This yields a certified physical shortest word. The test always passes when \(aB\preceq Q\preceq a' B\) with \(a'/a\le2\), since \(c\le a'\min_i\mu_B(C_i)\) and \(s\ge2\min_i\mu_B(C_i)\). Mixed ties must occupy exactly two components, both at their individual \(B\)-minimum, and lie in the kernel of \(Q-(c/s)B\). Testing those pairs gives every mixed tie. Within a component its \(Q\)-shortest shell supplies the ties at cost \(c\). All shortest words in \(h\) dimensions are among the strict Voronoi-relevant vectors and can be obtained in \(2^{O(h)}\) time.

For \(h=O(\log^2(nr))\) the bounded-error quantum running time, including failed trials, is \((nr)^{O(\log(nr))}\operatorname{poly}(\beta)\). Amplification gives high probability of finding a qualifying recovered model. Every accepted answer follows from the exact component solves and the matrix inequality. The proximity and height conditions suffice for acquisition in the written coordinates. A uniformly suitable model for every input remains open. [Ordinary decomposition](../../INDECOMPOSABLE_REDUCTION.md) · [Exact low-dimensional search](https://eccc.weizmann.ac.il/report/2010/014/)

A frozen rank-two Gaussian check in ordinary dimension four at \(X=2\) exhausted all 241 unmarked comparison lattices and certified each indecomposable by a connected spanning set of irreducible vectors. The independent pairing test covered all 25,644,096 ordered pairs of nonzero words through squared length 32. All 12,304 orthogonal pairs had zero readings in each of the four invariant forms. On this same physical Gram, the \(t=0\) trial recovers \(B=I_4\). The component minimum gives \(c=1{,}077{,}936{,}129\), and \(2Q-cI_4\) is strictly diagonally dominant with least row slack \(1{,}073{,}709{,}057\). Thus the nearby metric certifies the answer from the written Gram even though all 241 comparison lattices are indecomposable. [Frozen check](../../../code/research-audits/dyadic-single-row/unmarked-radix-check/check.py) · [Recorded results](../../../code/research-audits/dyadic-single-row/unmarked-radix-check/result.txt)
