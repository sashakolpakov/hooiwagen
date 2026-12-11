# Retaining first words by completing projected sublattices

Let \(Y\) be a lattice of rank \(N\) with a positive rational metric. Supply a binary tree whose leaves are a rational orthogonal decomposition of its rational space. Let \(X\subseteq Y\) be a written sublattice of any rank. There is a canonical intermediate lattice \(X_*\) that realizes simultaneously the smallest possible number of shared residue classes at **each** tree cut among all intermediate lattices containing \(X\). Its rank on each leaf is the rank of the projected \(X\) there. It can contain original shortest words absent from \(X\).

All lattices and cut indices in this construction are computed in polynomial written bit time by rational projection and integer normal forms. On the resulting tree one can find a least nonzero word in \(X_*\), at cost
\[
                2^{O(b)}(N W)^{O(1)}\operatorname{poly}(\beta),
\]
where \(b\) is the maximum **projected leaf rank of \(X\)**, \(W\) the maximum **actual restricted cut index** defined below, and \(\beta\) includes the original bases, metric and tree. The returned word belongs to \(Y\) and its cost is at most \(\mu(X)\) for \(X\ne0\). It is an exact shortest word of \(Y\) if the intermediate lattice contains one. A second, largest completion with the same cut sizes and leaf spans gives a weaker coverage condition. These are computations on measured input sublattices. The determinant routing estimate instead gives a guaranteed ambient word from the intrinsic normalized determinant of any chosen \(X\). [Orthogonal cut determinants](DETERMINANT_BOUNDS_FOR_ORTHOGONAL_TRELLISES_AND_PACKET_NEIGHBORS.md) · [Ordinary tree optimization and presentation](PHYSICAL_GLUE_TREE_COST.md)

## Minimal and maximal completions

For a subtree with leaf space \(U\), regard its vectors as vectors in the ambient space by zero extension. Set
\[
 Y_U=Y\cap U,\qquad P_U=\operatorname{pr}_U X,\qquad
 Z_U=P_U\cap Y_U,\qquad H_U=P_U/Z_U .
\]
The last group identifies with the image of \(X\) in the ambient cut group \(\operatorname{pr}_U Y/Y_U\). All these quotients are finite because \(U\) and the metric are rational. Include leaves as subtrees. At the root \(Z_U=X\) and the quotient is trivial. Define
\[
                  X_*=X+\sum_U Z_U .
\]
Then \(X\subseteq X_*\subseteq Y\). On a leaf \(i\), \(\operatorname{pr}_iX_*=P_i\): each contributing ancestor generator is a projection of an element of \(X\). Moreover \(Z_i\) has finite index in \(P_i\), so \(X_*\) is full on the orthogonal sum of the rational leaf spans of the \(P_i\).

Fix a subtree \(U\) and set \((X_*)_U=X_*\cap U\). If \(T\) is disjoint from \(U\), the \(U\)-projection of \(Z_T\) is zero. For \(T\subseteq U\) this projection already lies in \((X_*)_U\), and for \(T\supset U\) it belongs to \(P_U\). Therefore
\[
  \operatorname{pr}_U X_*=P_U+(X_*)_U,\quad
  P_U\cap(X_*)_U=Z_U,\quad
  \operatorname{pr}_U X_* /(X_*)_U\simeq H_U.                 \tag{1}
\]
The middle equality uses both inclusions \(Z_U\subseteq(X_*)_U\subseteq Y_U\). Everything holds on the reduced leaf spans, even when \(X\) originally lay diagonally across several leaves.

For any intermediate \(\Lambda\), the natural map from \(\operatorname{pr}_U\Lambda/\Lambda_U\) into the ambient cut group has image containing \(H_U\). Thus \(|H_U|\) is a lower bound for its order. If equality holds then the map is injective. Applying injectivity to the projections of \(X\) shows \(Z_U\subseteq\Lambda_U\). This proves that \(X_*\) is the smallest intermediate attaining all of (1).

There is also a largest such intermediate with the minimum possible rational leaf spans \(V_i=\operatorname{span}_{\mathbb Q}P_i\). Let \(X^*\) consist of all \(y\in Y\) with \(\operatorname{pr}_i y\in V_i\) for each leaf and with \(\operatorname{pr}_Uy\bmod Y_U\in H_U\) for each subtree. These are rational subspace and additive subgroup tests, computed without enumerating any quotient. They hold on \(X_*\). If \(y\in X^*\) has zero ambient state on \(U\), then \(\operatorname{pr}_Uy\in Y_U\). This projection also lies in \(X^*\): on a descendant its state is unchanged, on a disjoint node it vanishes, and on every ancestor its state is zero because the projection is already a pure ambient word. Its leaf directions are still allowed. Subtraction gives the other side as well. Thus the actual cut group of \(X^*\) injects into \(H_U\), and contains the image of \(X\), so again equals \(H_U\). Any intermediate with these cut sizes and leaf spans satisfies the defining conditions for \(X^*\).

Consequently this largest completion retains any original first whose individual directions and cut states pass those tests, with no requirement that the first belong to \(X\). For a specified \(a\in Y\), one likewise has \(a+X\subseteq a+X_*\subseteq a+X^*\subseteq Y\). The last affine set permits directions and states of \(y-a\) from the same measured groups. Computing its nonzero optimum retains an original first whenever any such word belongs to it.

## Optimization and all ties

Take \(\Lambda=X_*\) or \(X^*\), \(W=\max_U |H_U|\). At a leaf, each state is one affine coset of \(\Lambda_i\) in \(\operatorname{pr}_i\Lambda\). Solve one exact CVP per state, including the projected shift \(a\) in its target. The component of \(a\) perpendicular to the allowed leaf span adds a constant to the local squared cost. On a homogeneous zero state also price a nonzero word by SVP if needed. To exclude a global zero, test \(-a\in\Lambda\); when this holds use the homogeneous presentation and a nonzero flag. Otherwise zero is already impossible.

At each internal node test the triple of the two child states and the parent state against the joint image of \(\Lambda\) by integer normal forms. A realizable triple permits arbitrary compatible child fillings with the fixed states. Each child may replace the corresponding part of one joint lift by its own optimum, since the difference lies in its pure lattice. Minimizing sums of costs and storing witnesses gives exact dynamic programming with \(O(NW^3)\) transition trials and \(O(NW)\) leaf entries. All projected generators come from the original \(X,Y\) and written rational subspaces. Sums, joint subgroup conditions and intersections can be assembled as single polynomial-size integer systems. This avoids dependence of the original-bit exponent on the depth of the tree. A rank-zero direction is an isolated point and is checked directly.

For all ties or a constant-factor cap, suppose \(\Lambda\ne0\) and compute \(\mu_\Lambda\) by the same homogeneous algorithm. The near-minimum tree list on \(a+\Lambda\) through \(C\mu_\Lambda\) costs
\[
          2^{O_C(b+\log(2N)+\log(2W))}\operatorname{poly}(\beta)
\]
for fixed \(C\). The earlier checkpoint argument applies with the shift added to the local costs: two fillings with the same boundary states differ by a word of \(\Lambda\) on that region, and disjoint leaf costs add in the original orthogonal metric. A light piece of energy at most \(\mu_\Lambda/8\) has a unique affordable filling for its boundary states. Heavy leaves use exact CVP in the residue classes of a constant multiple of their pure lattices. A tree partition into \(O_C(1)\) connected regions suffices. This lists every original first in the affine completion if one is attained there, since then \(\mu(Y)\le\mu_\Lambda\). To obtain the entire original shell, every original first must be covered by the processed completions, or the complement must be excluded. With a surrogate metric satisfying \(a_0q_{\rm phys}\le q\le A_0q_{\rm phys}\), the fixed cap multiplier \(C=A_0/a_0\) suffices for every physical first lying in the completion, by comparison with any nonzero vector of \(\Lambda\). Reprice all emitted nonzero words in the original metric. [Near-minimum checkpoint and tree proof](DYADIC_TOWER_COARSE_TRELLIS_LIST.md) · [Repricing a short list in the original metric](FINITE_INDEX_NEIGHBORS_IN_THE_TIGHT_READING_IMAGE.md)

## An input-derived active lattice with no first of its own at the ambient minimum

Let \(n\ge4\) be dyadic, \(R=\mathbb Z[J]=\mathbb Z[X]/(X^n+1)\), and \(D_n\subset R\) the words of even coefficient sum. In coefficient norm \(q_0\) put
\[
        Y=D_n\oplus(3-J)R,\qquad q(u,v)=q_0(u)+3q_0(v).
\]
Each leaf is the pair of coordinates at the same position on the two tracks. Any binary tree on these \(n\) leaves is permitted. The second quotient \(R/(3-J)R\simeq\mathbb Z/(3^n+1)\) sends \(J\) to the unit 3. Thus on every nonempty proper set of sites and on its complement the coefficient symbols generate the entire second syndrome. The first track separately has its parity check. Every proper ambient cut consequently has \(2(3^n+1)\) states.

The pure lattice of any leaf has orthogonal axes with steps 2 on the first track and \(3^n+1\) on the second. Exact SVP in that two-dimensional section finds \(\pm2e\) on its first coordinate. Divide by two in the rational space, construct \(w=(3+J)e\), test \(w\in Y\), and take \(X=Rw\). These operations use the original marked lattice and the supplied leaf decomposition, including after an isometric change of basis. The intrinsic lattice is \((3+J)R\) on the first track. Its leaf projection is \(\mathbb Z e_i\), while its pure axis step is \(3^n+1\), since evaluation at \(-3\) identifies the cyclic quotient. Its own leaf cut thus also has \(3^n+1\) states. All nonzero elements have squared cost at least four, by \(\|(3+J)u\|\ge2\|u\|\).

In the new completion the leaf contributions include \(2R\) on the first track. Modulo two, the image of \(3+J\) is the ideal \((1+J)\), precisely the parity-zero words. Hence \(X+2R=D_n\), and \(X_*=X^*=D_n\oplus0\). All restricted cut groups have at most two elements and all active leaf ranks are one. The resulting first grade is two, with all \(2n(n-1)\) signed two-site words. Coverage of the original shell is certified directly in the input metric: project the image at each leaf perpendicular to its recovered active line. The remaining rank-one lattice has minimum three, so every word outside the active span costs at least three. The equality \(X_*=Y\cap\operatorname{span}_{\mathbb Q}X\) is also a direct HNF check. In particular the successful completion returns physical mixed-site firsts even though its input \(X\) contains none.
