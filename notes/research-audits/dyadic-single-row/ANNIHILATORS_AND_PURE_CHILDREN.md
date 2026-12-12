# When one orthogonal component contains a shortest word

Alexander Kolpakov

Let \(R=\mathbb Z[\zeta]\), with \(\zeta\) of order \(2n\) and \(n\ge2\) dyadic. Write \(q_0\) for the sum of squared power-basis coefficients. Suppose an integral marked lattice \(P\) spans an orthogonal sum of \(t\) rational marked spaces. Let \(I_j,K_j\) be its projection and intersection in component \(j\). The component metrics are positive and invariant and can differ. The quotient \(C=P/\bigoplus_j K_j\) embeds in \(\bigoplus_j I_j/K_j\). Let \(d\ge2\) be a lower bound on the number of nonzero components of each nonzero quotient element. An integral ideal \(\mathfrak a\ne0\) annihilates \(C\) exactly when \(\mathfrak a I_j\subseteq K_j\) for every \(j\).

Given the component bases, compute projections and intersections by HNF and integer kernels. For each subset of fewer than \(d\) components compare its intersection with \(P\) to the sum of its pure intersections. A quotient element supported there has a representative supported there by subtracting pure words elsewhere. This checks the support bound in \(t^{O(d)}\operatorname{poly}(\beta,n)\) work. Testing a supplied annihilator on the projection generators has polynomial bit cost. If \(C=0\), the cheapest pure child solves the parent directly.

## Powers of the ramified prime

Put \(\pi=1-\zeta\), \(i=\zeta^{n/2}\), and write \(e=kn+s\) with \(0\le s<n\). Set
\[
 m(e)=4^k
 \begin{cases}
 1 & s=0,\\
 2 & 0<s\le n/2,\\
 4 & n/2<s<n .
 \end{cases}
\]
If \(\pi^e C=0\) and \(d\ge m(e)\), taking the cheapest exact solution of the pure children \(K_j\) gives a shortest word of \(P\). Indeed \(2^k,\ 2^k(1-i),\ 2^{k+1}\), respectively, belong to \(\pi^eR\) and multiply every squared energy by \(m(e)\). Some pure word therefore costs at most \(m(e)\min_j\mu(I_j)\), while every word of nonzero label costs at least \(d\min_j\mu(I_j)\). Equality suffices for one shortest word.

In fact \(m(e)=\mu_0(\pi^eR)\). Remove \(2^k\) using \(\pi^nR=2R\). For \(s>0\), coefficient energy is even by reduction modulo \(\pi\). A word of energy two is a signed rotation of \(1\pm\zeta^a\), \(0<a<n\). Its principal ideal is \(\pi^{2^{v_2(a)}}R\), by the norm of \(1-\zeta_{2^j}\) and total ramification. Its valuation is at most \(n/2\). The displayed scalars attain the bounds. For sharpness take \(d\) copies of \(R\) with all residues equal modulo \(\pi^eR\) in the coefficient metric. For \(e>0\), every nonzero label occupies all \(d\) components. The pure minimum is \(m(e)\), while \((1,\ldots,1)\) costs \(d\).

An even/odd coefficient cut uses the child ring and its degree in this calculation. Rotation identifies the two pure children, so a passing cut takes one child SVP. For a failing cut take \(H=1+4X\), \(n\ge4\), and dyadic \(Q>72\). Every shortest word of the scalar graph \(y=Hx\bmod Q\) is a signed rotation of \((1,H)\) and occupies both parities. Through squared cost \(18\), \(\|y-Hx\|\le\sqrt{26\cdot18}<Q\) forces equality over the integers. If \(\|x\|^2\ge2\), the cost is at least \(2(1+3^2)>18\). In the even-lane coordinates \((u,w)\), the projection has \(w-u\in4S\), \(S=\mathbb Z[X^2]\), and the pure part has \(4u\in QS,\ w-u\in QS\). In coordinates \((u,(w-u)/4)\) their quotient is \((S/(Q/4)S)^2\). The earlier conductor fold uses \(1-i\) on a symmetry-certified unary cut. [Conductor fold](../../CONDUCTOR_FOLD.md) · [Dyadic coefficient calculation](../../BINARY_EQUIVARIANT_FRAME_AUDIT.md)

## Arbitrary annihilators

Let \(h\) range over probability vectors on the conjugate pairs of embeddings of \(K=\mathbb Q(\zeta)\). Set
\[
 q_h(a)=\sum_\sigma h_\sigma|\sigma a|^2,\qquad
 D(\mathfrak a)=\sup_h\ \inf_{0\ne a\in\mathfrak a}q_h(a).
\]
For any nonzero projected word \(w\), the relative cost \(q(aw)/q(w)\) is \(q_h(a)\) with \(h\) its normalized embedding energies. These weights are strictly positive, so the infimum is attained. Thus \(D(\mathfrak a)\le d\) suffices for the pure-child rule. Conversely, if \(D(\mathfrak a)>d\), choose weights with infimum strictly above \(d\). Mix in a sufficiently small uniform part to retain the gap and make all weights positive. The equal-residue construction in \(d\) copies with metric \(q_h\) has a diagonal word costing \(d\), and every pure word costs more. Rational invariant Grams are dense by averaging rational approximants over the mark. Relative Loewner approximation preserves the strict separation, and scaling clears denominators. This characterizes the guarantee from the annihilator and support alone. For any Galois-stable ideal, \(D(\mathfrak a)=\mu_0(\mathfrak a)\). The uniform weights give the lower bound. The Galois conjugates of a coefficient minimizer stay in the ideal and average to that same cost in each embedding.

At the boundary \(\mu_0(\mathfrak a)=d\) there is an exact rational test. Enumerate \(S_d=\{a\in\mathfrak a:q_0(a)=d\}\), let \(M_a\) be negacyclic multiplication by \(a\), and solve
\[
 p_a\ge0,\qquad \sum_{a\in S_d}p_a=1,\qquad
 \sum_{a\in S_d}p_a M_a^\mathsf T M_a=dI_n.
\]
A solution averages to the desired cost for all \(h\). On infeasibility rational separation gives a trace-zero symmetric \(T\) pairing strictly positively with every \(M_a^\mathsf T M_a-dI_n\). Averaging \(T\) over conjugation by the signed shift retains all these pairings. For \(G=I_n+\varepsilon T\) with small rational \(\varepsilon>0\), each listed word costs more than \(d\), since \(q_G(a)=\operatorname{tr}(G M_a^\mathsf T M_a)/n\). Choose \(G\succ[d/(d+1)]I_n\) to exclude every higher integer grade. Each axis still costs one. This yields the countermetric for the repetition example. Enumeration, ideal membership and the rational LP take \(n^{O(d)}\operatorname{poly}(\beta)\) work. If \(\mu_0>d\), the coefficient metric already certifies failure.

This decides the universal test completely at \(d=2,3\) for arbitrary binary ideal data. An energy-one word makes the ideal the whole ring. An energy-two word implies \(1-i\in\mathfrak a\) by the binomial ideal calculation, giving a universal factor two. Enumeration and the boundary LP decide all remaining cases at these two values of \(d\). In particular \(1-i\in\mathfrak a\) is necessary and sufficient for the guarantee on all orthogonal two-component instances annihilated by \(\mathfrak a\).

For larger \(d\) there is a test with a quantified margin. Given rational \(0<\delta<d\), it always certifies the pure reduction when \(D(\mathfrak a)\le d-\delta\). For each \(h\), mix in uniform weights with proportion \(\eta=\delta/(2d)\). A minimizer for the mixed weights has \(q_0(a)\le d/\eta\) and \(q_h(a)\le(d-\delta)/(1-\eta)\le d-\delta/2\). Enumerate all nonzero ideal words through coefficient grade \(\lceil2d^2/\delta\rceil\) by signed coordinate sums. Finite minimax gives a distribution on this list with average squared value at most \(d-\delta/2\) in every embedding. Enclose each squared embedding value in a rational interval of width \(\delta/16\), then solve a rational LP with its upper endpoints and threshold \(d-\delta/4\). The cyclotomic evaluations use polynomial bit precision in the list data and \(\operatorname{bits}(\delta)\). Every passing distribution certifies the exact reduction. A decline leaves the margin region unresolved. The work is \(n^{O(1+d^2/\delta)}\operatorname{poly}(\beta,\operatorname{bits}(\delta))\). These tests price the decision to use a pure child. A recursion still has to solve the children and handle cuts where the minimum uses multiple components.

## A three-component test that depends on the metric

Take \(f=1+X-X^2\). In degree four \(f\bar f=3\), so the principal ideal \((f)\) gives a pure-child guarantee at support three. In degree eight the same coefficient pattern has \(\mu_0((f))=3\) but fails the universal test. Indeed \(R/(f)=\mathbb F_7[z]/(z^2-z-1)\), since modulo \(f\) one has \(X^8+1=7(3X+2)\) and \(3X+2\) has field norm one. In the basis \(1,z\) the powers \(z^0,\ldots,z^7\) have coordinate pairs
\[
 (1,0),(0,1),(1,1),(1,2),(2,3),(3,5),(5,1),(1,6).
\]
The ideal has index 49 and contains no unit or coefficient binomial, by the binomial ideal calculation. Rotate and sign each word of coefficient grade three to start with constant coefficient one. In \(1+s z^j+t z^k=0\) the pairs above give exactly \((j,k,s,t)=(1,2,+,-),(1,7,-,-),(6,7,+,+)\). They are all signed rotations of \(f\).

For \(J\) the signed shift, give each of three components Gram \(G=I-(J^2+J^{-2})/16\). The listed words all cost \(3+1/8\), the axes cost one, and a word at coefficient grade at least four costs at least \(4(1-2/16)>3\). Thus in the equal-residue lattice the diagonal axes beat every pure word. This example checks the boundary LP's strict-separation branch on a non-dyadic annihilator.

## An explicit tower on graph inputs

There is a case where the child remains a systematic graph and can be passed directly to the next level. Let \(n\ge4\), \(Y=X^2\), \(S=\mathbb Z[Y]\), and \(\gamma=1-i\) with \(i=X^{n/2}\in S\). Take a Gaussian modulus \(M\in\mathbb Z[i]\) divisible by \(\gamma\), initially \(M=2^k\). Write the multiplier matrix \(H=H_0(Y)+XH_1(Y)\). If
\[
 H_1=(M/\gamma)V\bmod M,\qquad V\in\mathrm{GL}_r(S/\gamma S),
\]
then the parent squared minimum equals **twice** that of the rank-\(2r\) systematic graph with multiplier \(H_0\) and modulus \(M/\gamma\) over \(S\). A child word \((a,b)\) lifts to the purely even word \((\gamma a,\gamma b)\).

Indeed in the even projection every pair \((u,w)\) has \(w-H_0u\in YH_1 S^r+MS^r\). The pure part is defined by \(H_1u=0\bmod M\) and \(w=H_0u\bmod M\). Multiplying the projection by \(\gamma\) satisfies both conditions. The odd projection and pure part are its rotated copies. The two-component theorem therefore retains a pure winner. In the pure part, invertibility of \(V\bmod\gamma\) forces \(u\in\gamma S^r\) and then \(w\in\gamma S^r\). Dividing both by \(\gamma\) gives precisely the displayed child with its energy divided by two. If \(H_1=0\bmod M\) the two lanes already split and one just keeps \(H_0,M\) with energy factor one.

The divisibility and invertibility tests are exact lattice computations. Dividing a Gaussian modulus by \(\gamma\) consumes one power of \(\gamma\), even when its bit length is large. On a chain of passing tests one follows a single child for at most \(\log_2 n-1\) levels and solves the remaining Gaussian graph in ordinary dimension \(4r\). This costs polynomial bit time at fixed rank. One can generate such inputs from the bottom by choosing any allowed invertible \(V\) separately at each step, including polynomials with many coefficients. For general \(H\), the prescribed first test or a later one can fail.

At \(Q=64\), independent coefficient enumeration gives squared minima \(20,40\) for the degree-four and degree-eight multipliers with coefficient lists \((3,32,0,32)\) and \((3,0,0,32,0,0,32,32)\) respectively. Their first shells have 8 and 16 vectors. These come from base multiplier 3 and choosing \(V=1+Y+\cdots+Y^{m-2}\) at each step of child degree \(m\). To reproduce the enumeration, subtract 3 from the constant term to form \(c=H-3\). Both \(c\) and \(Q\) have all coefficients divisible by 32. Through the proposed cap \(B\), the integer word \(y-3x\) has length at most \(\sqrt{10B}<32\), so it vanishes. Enumerate \(\sum x_j^2\le B/10\) and retain the nonzero \(x\) with \(cx=0\bmod64\).

The alignment of the coefficient tracks can also be searched. For a scalar-stable sublattice on \(t\) coefficient tracks, allow a separate cyclic offset on each track before each even/odd cut. Retaining one side gives a sublattice on \(t\) tracks of half the degree with the restricted coefficient metric. The sibling is isometric by the current scalar shift. Along a path to the Gaussian field the retained indices on track \(j\) occupy nested single residue classes modulo \(2,4,\ldots,n/2\). Thus the final residues encode the entire path. A common rotation normalizes the first residue to zero. Enumerate at most \((n/2)^{t-1}\) choices and test by HNF at every cut whether \((1-i)\) times each projection lies in its pure component. At the last step solve the ordinary \(2t\)-dimensional pure lattice and lift by inclusion. All intersections may be computed directly in the original coordinate basis, so the bit lengths stay polynomial in the written data. This prices discovery of any such passing path at fixed \(t\), even if an intermediate child has lost systematic graph form. It finds one winner. In the \(H=1+4X\) example the two adjacent occupied coefficients on the output track defeat every first-cut offset, so searching these alignments leaves uncovered inputs.
