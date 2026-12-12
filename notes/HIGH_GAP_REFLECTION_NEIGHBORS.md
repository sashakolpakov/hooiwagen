# Short vectors in commensurable neighbors of a hidden quaternary graph

Let \(n\ge8\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), \(\pi=1-\zeta_{2n}\). In the hidden coefficient chart of a Type II graph put
\[
 L=\tfrac12\{(u,v)\in R^2:v=fu\bmod4R\},\qquad F=2R^2,\qquad
 \rho=\min_{x\in L\setminus F}\|x\|.
\]
The coefficient norm is Euclidean and \(q(x)=\|x\|^2\). The parent \(L\) is unimodular. For any full commensurable \(R\)-lattice \(M\) in the same rational space and metric write
\[
 V=[L:L\cap M],\qquad W=[M:L\cap M].
\]
When discussing algorithms we have both embeddings in a common written rational space, a Gram matrix and the scalar action. The chart, \(F\), and the slope are hidden.

**Shell theorem.** Fix \(E\ge1\). If \(s=\log_2 W\) satisfies
\[
              s<\frac{n}{16E},\qquad E(s+1)<\rho^2,                 \tag{1}
\]
then
\[
         \{y\in M:q(y)\le E\}=\{y\in M\cap F:q(y)\le E\}.
\]
This inclusion into the parent frame holds for arbitrary fractional neighbors, with no integrality assumption on \(M\). The same statement on \(M^\#\) uses \(\log_2 V\), since \(L^\#=L\) and \(M^\#\cap L=(M+L)^\#\). When every class in \((M+L)/L\) is killed by \(\pi^a\) for a known \(a<n\), one may instead use
\[
            Ea<n,\qquad E\max_{0\le t\le a}2^{\operatorname{popcount}(t)}<\rho^2.       \tag{2}
\]

**Proof.** For \(y\in M\) of squared length at most \(E\), its denominator relative to \(L\) is the integral ideal \(I_y=\{b\in R:by\in L\}\). Its norm is the order of the additive group \((Ry+L)/L\), a subgroup of \((M+L)/L\) of order at most \(W\). For a rational coefficient tuple \(z\), the dyadic denominator theorem gives
\[
         q(z)\log_2 [R:\{b:bz\in R^2\}]\ge n/4
\]
whenever this index is between 2 and \(2^n\). Since \(2L\subseteq R^2\), the coefficient denominator of \(2y\) has norm at most \(W\). Under (1), \(q(2y)\log_2 W\le4Es<n/4\), forcing \(2y\in R^2\). Now \(4y\in F\), so \(4R\subseteq I_y\). Unique ramification gives \(I_y=\pi^tR\) with \(t\le s\). Under (2) the given annihilator already implies \(I_y=\pi^tR\) with \(t\le a\). [Sharp coefficient denominator theorem](SHARP_DENOMINATOR_ENERGY_GAP.md)

For \(0\le t<n\) and its binary support \(S\), choose independent signs in
\[
                b=\prod_{j\in S}(1\pm\zeta_{2n}^{2^j}).
\]
Each choice generates exactly \(\pi^tR\). Indeed \(1-\zeta^{2^j}\) has only dyadic support and norm \(2^{2^j}\), by taking its norm from the smaller dyadic cyclotomic field. The plus factor is a conjugate in that smaller field. The parallelogram identity and invariance under each scalar rotation give
\[
             \mathbb E\,q(by)=2^{|S|}q(y)\le(t+1)q(y).
\]
The last bound follows because \(t\ge 2^{|S|}-1\). Choose a sign pattern attaining at most the mean. Then \(by\in L\) and \(q(by)<\rho^2\), so \(by\in F\). The coefficient denominator of \(y/2\) has norm at most \(2^t\), because \(b(y/2)\) is integral and \(b\) generates \(\pi^tR\). In (1) or (2), \(t<n\) and \(q(y/2)t\le Et/4<n/4\). Applying the same denominator theorem gives \(y/2\in R^2\), as claimed. The proof selects a sign pattern only to bound the shell; its computation plays no part in the algorithm.

## Cost of introducing an ordinary reflection

If \(M\) contains a nonzero vector of squared length at most two, (1) gives
\[
                \log_2 W\ \ge\ \min\{n/32,\,\rho^2/2-1\}.          \tag{3}
\]
Indeed the minimum positive squared length in \(F\) is four. For an ordinary primitive reflector \(x\in M\), its coroot \(x^\vee=2x/q(x)\) lies in \(M^\#\), since the coefficient of \(x\) in every reflection correction must be integral. At least one of \(x,x^\vee\) has squared length at most two. Therefore (3) holds with \(\log_2\max(V,W)\) on the left for a reflector of **any** length. For a chain of scalar-stable neighbors the directed endpoint indices are at most the products of the directed step indices. For example, adjoining each successive lattice to the sum of all preceding lattices multiplies its index over the original lattice by at most the forward step index. Apply the same observation to the reverse chain. Thus the sum of the logarithmic costs must reach (3) in at least one direction.

For binary residue distance \(d\), the graph gap gives \(\rho^2\ge d/4\). More than \(99.98\%\) of the uniform Type II slopes in the stated ensemble have \(d> n/64\), giving \(\log_2\max(V,W)\ge n/512-1\) for every such reflector acquisition. With \(d>n/\log_2 n\) the same reasoning yields a bound of order \(n/\log n\) with probability tending to one. The earlier one-sided obstruction needs only rootless unimodularity. A different, low-gap graph has a spanning root system in a neighbor of index two on each side. Here the off-frame gap controls arbitrary two-sided changes of the physical lattice. These estimates apply to the neighbor approach. They give no complexity lower bound for shortest-vector search itself. [Gap distribution and approximation reduction](HIDDEN_FRAME_ONE_CALL.md) · [One-sided and prescribed-line bounds](REFLECTION_NEIGHBOR_INDEX.md) · [Index-two example](TWO_SIDED_REFLECTION_NEIGHBOR.md) · [Quaternion-invariant binary neighbors](TYPICAL_QUATERNARY_INTERTWINERS.md#quaternion-invariant-binary-neighbors)

## Transfer of shortest-vector search in both directions

Choose \(k\le n\) with \(2^k>V\) and set \(E=4k\). In the hidden frame take the first \(k\) translates of one axis. Their \(2^k\) subset sums have a collision modulo \(M\cap L\). Its difference is a nonzero member of \(F\cap M\) of squared length at most \(4k\). More generally fixed-weight sums give \(E=8j\) whenever \(\binom{n}{j}>V\). Use the smaller applicable cap. The choice \(k=1+\lfloor\log_2 V\rfloor\) suffices when \(V<2^n\).

Under (1) for this \(E\), any one shortest vector of \(M\) lies in \(F\subseteq L\) and has length strictly below \(\rho\). From this word, the pairing-kernel algorithm recovers the parent frame and its entire shortest shell in expected quantum \(n^{O(\log n)}\operatorname{poly}(\beta)\) time. It takes the word directly in the parent basis and uses the supplied scalar action. Conversely, a single parent minimizer recovers the same frame when \(\rho>2\). In the recovered axes enumerate \(2z\) with \(z\in\mathbb Z^{2n}\) and \(\|z\|^2\le E/4\); there are at most \((4n+1)^{\lfloor E/4\rfloor}\) since \(\|z\|_1\le\|z\|^2\). Test membership in the written \(M\). This returns the entire ball in \(M\) through the cap, including its minimum and all ties in its own basis. The filtered ball in \(M\) may be a proper subset of the ball in \(F\). The same two reductions apply to \(M^\#\) with \(V,W\) exchanged. Either single witness gives the parent shell and both neighbor shells when both sets of inequalities hold. [One-word frame recovery](HIDDEN_FRAME_ONE_CALL.md)

In particular, if \(\rho^2\ge c n\) for fixed \(c>0\) and \(\log V,\log W\) are polylogarithmic in \(n\), all the inequalities hold for sufficiently large \(n\). The reductions have quasipolynomial bit complexity, with polynomial dependence on the sizes of the written embeddings and forms. When both logarithms are \(O(\log^2 n)\), one may take \(j=O(\log n)\) using \(\binom nj\ge(n/j)^j\), giving the stricter bound \(n^{O(\log n)}\operatorname{poly}(\beta)\). This equivalence still requires a search algorithm for one of the lattices. The known parent value four alone does not supply its witness.

## A quaternion maximal order retains the whole minimum shell

Write \(K_0=K^+\). From the marked graph obtain a conjugation-semilinear isometry \(Q\) with \(Q^2=-1\) by the fixed-rank isometry-listing theorem and exact verification. The map \((x,y)\mapsto(\bar y,-\bar x)\) in the hidden chart shows that the list has such an element. It suffices to find one. Let \(B=K+Kj\) over \(K_0\), with \(j^2=-1\) and \(jz=\bar z j\). Let \(j\) act by \(Q\). For any nonzero written \(u\in L\), the map \(b\mapsto bu\) identifies \(B\) with \(L_\mathbb Q\): \(B\) is definite at each real place, hence a division algebra, and the two spaces have dimension four over \(K_0\). For the marked Hermitian pairing \(H\) giving the physical coefficient metric, \(H(u,Qu)=0\) by antiunitarity and \(Q^2=-1\). Thus
\[
                 H(bu,bu)=H(u,u)\operatorname{nrd}(b).
\]

Put \(\tau=2-\zeta-\bar\zeta\). The order \(\mathcal O_0=R+Rj\) stabilizes \(L\). The explicit maximal order \(\mathcal O=R+R(1+j)/\tau\) satisfies \(\tau\mathcal O\subseteq\mathcal O_0\). This is the quaternion order computation for the field pair \(K/K_0\): the old reduced discriminant is \((\zeta-\bar\zeta)^2O_{K_0}=\tau^2O_{K_0}\), and the basis change reduces it to the unit ideal. The algebra splits at every finite place. All operations are rational matrix and ideal arithmetic after acquiring \(Q\). [Order, integrality and discriminant calculation](QUATERNION_IDEAL_DESCENT.md#an-explicit-maximal-order) · [Semilinear isometry theorem](research_sources/formal-math/lattices/PaperDefs/P01/PartFive.lean)

For \(M=\mathcal O L\), one has \(L\subseteq M\subseteq\tau^{-1}L\), hence \(W\le16\) and \(\pi^2(M+L)\subseteq L\), since \(\tau R=\pi^2R\). The index bound uses \(N_{K_0/\mathbb Q}(\tau)=2\) and rank four over \(K_0\). For \(n>8\) and \(\rho^2>8\), (2) with \(a=2,E=4\) shows that the entire nonzero ball in \(M\) through squared length four is exactly the \(4n\) hidden signed axes. In the computed fractional left ideal \(\{b:bu\in M\}\), these axes are precisely the solutions of the **known field equation** \(\operatorname{nrd}(b)=4/H(u,u)\). Indeed an axis has constant Hermitian value four, and the field equation implies physical squared length four by the normalized trace. Thus a single exact prescribed-norm search on this particular maximal-order ideal suffices.

The existing norm-one searches apply once a suitable one-sided subideal has been specified. Exhausting all subideals of the corresponding norm ideal is already exponential here. To see the dyadic exponent, let \(\mathfrak d\) be the fractional \(O_{K_0}\)-ideal generated by \(H(y,y)\) for \(y\in M\). Its dyadic valuation is at most one. In the native graph basis \((1,f)/2,(0,2)\) the cross pairing is \(f\) or \(\bar f\), a local unit. Polarizing after scalar multiplication shows that \(\mathfrak d\) contains the local trace ideal of \(R\), which contains \(\zeta+\bar\zeta\) of \(K_0\)-valuation one. A candidate principal left subideal of physical Hermitian value four therefore has relative norm-ideal exponent at least \(n-1\) at the dyadic prime, since \(v_{K_0}(4)=n\). In the local split matrix order, the row-lattice count at exponent \(a\) and residue size two is \(1+2+\cdots+2^a\). This prices exhaustive subideal enumeration; the equation itself has only \(4n\) solutions under the gap. [Prescribed norm on a specified one-sided ideal and local counts](QUATERNION_IDEAL_DESCENT.md#prescribed-norm-on-a-specified-one-sided-ideal)
## Finite checks

The replay checks all 81, 243 and 729 choices of exponent and signs in degrees 16, 32 and 64, respectively. It verifies each reduction's exact \(\pi\)-valuation and checks the mean-square identity on an integer test vector. It independently rebuilds the degree-64 binary distance certificate, which exhausts 260,882,340 supports and establishes distance 20. At this degree every neighbor with \(W\le2\) lies in \((1-X)^{-1}L\). If it contained a nonzero \(y\) of squared length at most two, at least one of \((1\pm X)y\) would be a signed axis of squared length four, since both lie in \(L\) and their mean squared length is at most four. Across both tracks the 512 preimages of the signed axes under the two factors all have squared length 64. Thus no such neighbor has a vector through squared length two. Duality excludes any reflective vector when both indices are at most two. [Exact checks](../code/experiments/high_gap_reflection_neighbors.py) · [Binary distance certificate](../code/experiments/hidden_frame_distance.cpp)
