# A geometric threshold for dyadic graph correlations

Alexander Kolpakov

Let \(Q=2^k\), \(\omega=\exp(2\pi i/Q)\), and let \(H\) be a written \(D\times D\) matrix modulo \(Q\). At \(u\in\mu_Q^D\) concatenate the input phases with the monomials \(v_i=\prod_j u_j^{H_{ij}}\). Write \(z=(u,v)\). If \(z_i=\omega^{a_i}\) with centered exponents, the least squared energy above \(z\) is \(q=\sum_i a_i^2\). At the identity the first nonzero lift costs \(Q^2\). The fixed-ring-rank compiler can enlarge \(Q\) after it has bounded the physical first grade. The arguments below apply to every such graph, including \(D=1\). [Graph compiler](../../DYADIC_GRAPH_LIFT.md) · [Phase graph and Butson completion](DYADIC_PHASE_LIFTS_AND_BUTSON_TEMPLATES.md)

## One circle variable

Fix a nonnegative integer cap \(B\) and take \(Q\ge16(B+1)\). Put \(\Delta(t)=2-t-\bar t\). With \(L=\sum_i\Delta(z_i)\) and \(E=Q^2L/(4\pi^2)\), the sine bounds on \(0\le x\le\pi/2\) give

\[
  4q/\pi^2\le E\le q,\qquad q-E\le\pi^2q^2/(3Q^2).
\]

Name the primitive \(2Q\)-th root \(\xi=\exp(\pi i/Q)\). Write \(4B+2=\sum_j b_j^2\) using powers of two for the \(b_j\). Each binary digit contributes one square if its position is even and two equal squares if it is odd. Set \(R_B=\sum_j\Delta(\xi^{b_j})\). Applying the same inequalities with modulus \(2Q\) gives

\[
 B+\tfrac12-\frac{\pi^2(B+1/2)^2}{3Q^2}
 \ \le\ \frac{Q^2R_B}{4\pi^2}\ \le\ B+\tfrac12,
 \qquad 0<R_B<1.
\]

Then the single equation

\[
                        L+\Delta(t)=R_B,\qquad |t|=1
\]

has a solution exactly when \(q\le B\). Indeed \(q\le B\) gives \(L<R_B\), and a circle phase supplies every deficit in \([0,4]\). Conversely \(L\le R_B\) implies \(q\le\pi^2(B+1/2)/4\), so \(q-E\le\pi^6(B+1/2)^2/(48Q^2)<1/8\). Integrality forces \(q\le B\), so a threshold at the true minimum retains every tied first word. To exclude zero, take the union of the \(Dk\) monomial tests \(u_j^{2^v}=-1\) for \(0\le v<k\). At \(B=0\) every branch is empty.

The reference has at most \(2\lceil\log_2(4B+3)\rceil\) terms. Repeated squaring builds its phases from one named primitive constant. All exponents have \(O(k)\) bits, and the graph takes \(O(D^2 k)\) multiplication gates by binary powering. With binary rational weights one can alternatively use a rational threshold within \(1/(4Q^2)\) of \(4\pi^2(B+1/2)/Q^2\). The same bounds preserve both decisions, and \(O(k+\log(B+2))\) bits of elementary arithmetic suffice. The unweighted equation uses one continuous circle variable. Its feasible phase assignment gives a graph word once the dyadic phases are returned by exponent. The remaining minimization over its coupled monomials still includes the original first-minimum search.

## Total positivity and rational trace

For \(Q\ge2\), let \(K^+=\mathbb Q(\omega+\bar\omega)\) and form the algebraic integers

\[
 P(a)=\frac{\Delta(\omega^a)}{\Delta(\omega)}
     =\left|\sum_{j=0}^{|a|-1}\omega^j\right|^2,
 \qquad F=\sum_i P(a_i).
\]

The empty sum is zero. The distinguished embedding simultaneously maximizes every \(P(a)\). To see this, put \(A=|a|\le Q/2\). For \(A=0,1\) the value is constant, covering \(Q=2\) as well. For \(A\ge2\), a conjugate has square root \( |\sin(A\theta)|/\sin\theta\) with \(\theta\in[\pi/Q,\pi/2]\) after reflection. On \(0<\theta<\pi/A\) the ratio decreases because \(x\cot x\) decreases on \(0<x<\pi\). The value at \(\pi/A\) is zero. On the rest of the interval the ratio is at most \(1/\sin(\pi/A)\le A/2\), while its value at \(\pi/Q\) is at least \(2A/\pi>A/2\). This includes \(A=Q/2\).

Under the threshold assumption \(Q\ge16(B+1)\), at the distinguished embedding \(E\le F\le q\) by the sine bound and the triangle inequality for the geometric sum. The preceding error estimate therefore proves that \(q\le B\) exactly when \(U=B+1/2-F\) is totally positive. More explicitly, \(q\le B\) puts every conjugate of \(U\) in \([1/2,B+1/2]\). If the distinguished value were nonnegative for an integer \(q>B\), then \(E\le B+1/2\) would force \(q\le B\).

Consequently the normalized equation \((B+1)\Delta(t)=U\) admits a circle solution through the cap in a quadratic CM extension of \(K^+\). Indeed \(t\) solves \(T^2-(2-U/(B+1))T+1=0\). Its discriminant is strictly negative at every real place, and both roots have modulus one at every place. The equation has a compact description by clearing \(2\Delta(\omega)\). Binary powering evaluates the expression in a circuit of size polynomial in \(D,k\). Given the modular exponents, integer squaring checks the threshold in polynomial bit time. Producing a candidate without those exponents remains a search over the graph.

The **normalized rational trace** of \(P(a)\) is exactly \(|a|\). In the square of the geometric sum, all nonzero exponent differences have absolute value less than \(Q/2\). Each corresponding power has zero trace by summing the odd conjugates, leaving \(|a|\) diagonal terms. Thus the rational trace of \(F\) reads the Lee energy \(\sum_i|a_i|\).

### The traces of the whole tower recover the Euclidean grade exactly

Let \(\lambda_m(a)=\min_{h\in\mathbb Z}|a-mh|\), including \(\lambda_1=0\), and let \(L_m\) be the sum of these lengths over the input and output coordinates of the same point reduced modulo \(m\). Each \(L_m\) for dyadic \(m\ge2\) is the normalized rational trace computed above in its own field using its own primitive root. For \(m=2M\), put \(d=\lambda_m(a)\in[0,M]\). The lower absolute exponent is \(\min(d,M-d)\). In the first half the squared cost stays the same. In the second half \(d^2-(M-d)^2=M(2d-M)\). Thus
\[
     \lambda_{2M}(a)^2-\lambda_M(a)^2
        =M\big(\lambda_{2M}(a)-\lambda_M(a)\big).
\]
Consequently for one common phase assignment throughout the tower,
\[
   q_Q=\sum_{j=1}^{k}2^{j-1}\big(L_{2^j}-L_{2^{j-1}}\big)
       =\frac Q2 L_Q-\sum_{j=1}^{k-1}2^{j-1}L_{2^j}.
\]
This is exact at the given modulus, including endpoint ties. The first sum has nonnegative increments. Its \(k\) traces use powers of the same top point; evaluation on a supplied point uses centered integer arithmetic in polynomial bit time. Independent minimizations of the individual traces still require a proof of compatibility. At the identity the formula returns zero and a separate \(Q^2\)-axis supplies its least nonzero lift.

## What finite torsion slack enforces

Let \(K=\mathbb Q(\xi)\) with \(\xi\) primitive of dyadic order \(N\ge4\). If a finite sum \(S=\sum_j\Delta(t_j)\in K\) of root-of-unity deficits satisfies \(S<1\) at the named embedding, then every \(t_j\in\mu_N\), even if their orders were unrestricted. Average over the automorphisms of a common cyclotomic extension fixing \(K\). A root with dyadic order exceeding \(N\) has zero average, by the automorphism negating its dyadic component and fixing its odd component. Otherwise its dyadic component is fixed and its primitive odd component of order \(m>1\) has average \(\mu(m)/\varphi(m)\), of absolute value at most \(1/2\), by inclusion-exclusion over the reduced residue classes. Every averaged deficit is nonnegative. Any root outside \(\mu_N\) would alone contribute at least one.

Suppose a reference is an unweighted sum of deficits of phases in \(\mu_N\), with total \(R<1\). In an equality

\[
                \sum_i\Delta(z_i)+\sum_j\Delta(t_j)=R
\]

with \(z_i\in\mu_N\) and arbitrary finite-order slack, all phases come from \(\mu_N\). Every nonzero centered magnitude is less than \(N/6\). The elements \(1,\xi^a+\xi^{-a}\) for \(1\le a<N/4\) are rationally independent because the nonconstant elements are \(\xi^a-\xi^{N/2-a}\) with disjoint power-basis supports. Equating coefficients gives **exact equality of the nonzero magnitude histograms** on the two sides. In particular the proposed graph word's histogram must be contained in the reference histogram.

For \(D=1,\ H=1,\ Q=64\) the first grade is \(B=2\), and both first words have \(L=2\Delta(\xi^2)\). The binary decomposition of \(10\) gives \(R_B=2\Delta(\xi^2)+2\Delta(\xi)\). The residual \(2\Delta(\xi)\) is realized by one circle phase. Its histogram requires two occurrences of magnitude one if all slack phases have finite order.

This necessary condition applies at the true first grade. Fix \(B\ge16\), take \(N=2Q\) as above, and vary positive odd \(a\le\sqrt B/3\). The scalar \(H=(a+2)a^{-1}\bmod Q\) is an odd unit. Its index-\(Q\) plane contains the primitive vector \(w=(a,a+2)\), with \(\|w\|^2\le B<Q\). Every independent lattice vector has length at least \(Q/\|w\|>\|w\|\) by the area determinant. For the unary degree-\(n\) scalar graph the same plane occurs in each coefficient position, so every first word is a signed single copy of \(w\), also when \(n=1\). In the \(N\)-phase convention it uses magnitude \(2a\). A reference bank fixed before \(H\) must contain \(\Omega(\sqrt B)\) distinct nonzero magnitudes to accept even one first word for every one of these graphs. This counts explicitly written reference modes. The scalar instances themselves admit planar lattice reduction, and the bound leaves input-dependent references and implicit representations open.
