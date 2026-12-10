# Normalized minimum, block rank and residue counts in orthogonal lattice trees

Let \(Y\) have ordinary rank \(N\), squared minimum \(\mu\) and \(g=\operatorname{covol}(Y)^{2/N}\) in a positive definite metric. Give a rooted binary tree whose leaves are a rational orthogonal direct sum of the ambient space, each of dimension at most \(b\). At an edge, let \(V\) be the subspace of leaves below it. Use the actual number of residue classes shared across that cut,
\[
 W_V=[Y:(Y\cap V)+(Y\cap V^\perp)],\qquad W=\max(1,\max_V W_V).
\]
Then with \(t=\max(1,\lceil2\log W\rceil)\),
\[
                   \frac{\mu}{g}\le e(b+3t).
\]
The logarithm is natural. The tree and metric can depend on the entire input. The proof also produces a nonzero word satisfying this upper bound by solving SVP on subspaces of dimension at most \(b+3t\). The result applies to exact, unrestricted edge groups. A procedure that finds a jointly affordable residue without computing its entire edge group has a different cost.

## Cutting the tree and taking determinants

If \(N<t\), Minkowski's cube bound gives \(\mu/g\le N\) and one SVP call in dimension \(N<t\) suffices. Otherwise process the tree bottom-up. Pass an unfinished component of weight less than \(t\) to the parent. The weight is the total leaf dimension. As soon as it reaches \(t\), cut it off. At a leaf it weighs at most \(b\), and at an interior node it weighs less than \(2t\), since there are at most two unfinished children. Merge a final unfinished root component with an adjacent completed one, allowing weight zero at the root. The resulting \(s\) connected components have dimensions \(d_a\) in \([t,b+3t]\) and are separated by \(s-1\) edges. The leaf spaces belonging to component \(a\) span a subspace \(V_a\); write \(Y_a=Y\cap V_a\).

For each cut edge restrict \(Y\) to the kernel of its cut quotient. On the intersection of these kernels, projection onto every cut subtree belongs to \(Y\). A component projection is its top subtree projection minus the projections onto the cut subtrees immediately below it. The top projection is the identity at the root. Hence the common kernel is exactly \(\bigoplus_aY_a\). In particular its index in \(Y\) is at most the product of the \(s-1\) cut indices. Orthogonality gives
\[
 \prod_a\operatorname{covol}(Y_a)\ \le\ \operatorname{covol}(Y) W^{s-1}.
\]
For each \(a\), the minimum of \(Y_a\) is at most \(d_a\operatorname{covol}(Y_a)^{2/d_a}\) by Minkowski in orthonormal cube coordinates. The least of these bounds is at most their geometric mean with weights \(d_a/N\), hence
\[
 \min_a\mu(Y_a)\le g\left(\prod_a d_a^{d_a/N}\right)W^{2(s-1)/N}
       \le e(b+3t)g,
\]
since \(s\le N/t\). Each nonzero section word is a word of \(Y\). Rational subspace intersection and HNF acquire the section bases; use the actual rational metric for local SVP. A reduced binary tree has at most \(2N-1\) nodes. Thus the constructive bound costs \(2^{O(b+t)}\operatorname{poly}(\text{written input bits})\), including the section calls. When \(W=1\), the direct argument at the leaves gives the sharper \(\mu/g\le b\).

## A dense sublattice of any rank

Let \(0\ne X\subseteq Y\) have rank \(m\), and use its covolume in its own span. There is an acquired nonzero word of \(Y\) with squared length at most
\[
                 W^{2/t}\max(b,2t)\operatorname{covol}(X)^{2/m}.
\]
This includes sublattices of infinite index. In particular one can strengthen the bound in the first section to \(e\max(b,2t)g\). It also survives adding very long axes to the ambient lattice if \(X\) remains dense in its original span.

Start with \(X_1=X\). At rank at least \(t\), take a minimal subtree \(U_j\) whose orthogonal projection of \(X_j\) has rank at least \(t\). The two children have smaller projected ranks, so the projection has rank \(\ell_j\le\max(b,2t)\). A leaf can contribute at most \(b\). If the remaining rank is less than \(t\), take the entire root. Set
\[
    P_j=\operatorname{pr}_{U_j}X_j,\quad T_j=P_j\cap (Y\cap U_j),
    \quad c_j=[P_j:T_j],\quad X_{j+1}=X_j\cap U_j^\perp .
\]
The cut quotient is canonically \((\operatorname{pr}_{U_j}Y)/(Y\cap U_j)\), so \(c_j\le W_{U_j}\), with \(c_j=1\) at the root. All lattices are computed by rational linear algebra and integer normal forms. At each stage \(X_j\) is the intersection of the original \(X\) with the orthogonal complements of the previously chosen subtrees. Using those original equations keeps intermediate bit lengths polynomial.

The orthogonal projection onto \(U_j\) maps the orthogonal complement of \(\operatorname{span}X_{j+1}\) inside \(\operatorname{span}X_j\) injectively to \(\operatorname{span}P_j\) with operator norm at most one. The kernel lattice is primitive, so completing a basis and comparing volumes yields
\[
       \operatorname{covol}(X_j)\ge\operatorname{covol}(X_{j+1})
                                               \operatorname{covol}(P_j).
\]
Use covolume one at rank zero. The sum of the \(\ell_j\) is \(m\). Multiplication and Minkowski on the \(T_j\) give the measured bound
\[
  \min_j\mu(T_j) \le
  \operatorname{covol}(X)^{2/m}
       \prod_j\ell_j^{\ell_j/m}\prod_j c_j^{2/m}.
\]
There are at most \(\lfloor m/t\rfloor\) steps with \(c_j>1\). This proves the assertion. Exact local SVP in the \(T_j\) produces the witness in \(2^{O(b+t)}\operatorname{poly}(\text{written input bits})\). It belongs to \(Y\); its projection origin need not lift at that same length to \(X\). For any chosen cutoff \(t\), even when some ambient edge groups are enormous, the measured inequality uses only the displayed \(c_j\), which HNF evaluates without enumerating their classes. The earlier embedded projection lemma supplies the single-cut rank argument. [Embedded source and affordable projections](PHYSICAL_GLUE_TREE_COST.md#redundant-coordinates-and-an-embedded-source)

## Commensurable changes of lattice

Suppose \(E\) splits into orthogonal blocks of maximum dimension \(b\), and \(C=Y\cap E\) has indices \(I_Y=[Y:C]\) and \(I_E=[E:C]\). For a cut between whole blocks write \(E=E_1\perp E_2\) and \(C_i=C\cap E_i\). For \(c=c_1+c_2\in C\) with \(c_i\in E_i\), the map \(c\mapsto c_1\bmod C\) into \(E/C\) has kernel \(C_1+C_2\). Thus \([C:C_1+C_2]\le I_E\). The pure sections of \(Y\) contain \(C_i\), so every such cut has \(W_V\le I_YI_E\). Apply the tree theorem to any binary grouping of the blocks.

Under a linear identification with another physical norm satisfying \(a q_{\rm phys}\le q_Y\le A q_{\rm phys}\), comparison of minima and Gram determinants gives
\[
 \frac{\mu_{\rm phys}}{g_{\rm phys}}\le (A/a)\frac{\mu_Y}{g_Y}.
\]
Consequently bounded distortion, quasipolynomial numerical indices and \(b=O(\log^2 N)\) imply physical normalized minimum \(O(\log^2 N)\). This applies equally to a metric or frame chosen using the unknown minimum itself. In particular the small-block test in the tight reading image cannot pass on the known linear-normalized-minimum ideal families for large conductors. [Neighbor acquisition and exact original-shell recovery](FINITE_INDEX_NEIGHBORS_IN_THE_TIGHT_READING_IMAGE.md) · [Existence of the ideal families](../../IDEAL_CLASS_MINIMUM.md)

## States attained by complete near-minimum words

Fix \(\alpha\ge1\). Let \(W_\alpha\) be the largest number of distinct states at any one edge attained by **complete words** of \(Y\) with squared length at most \(\alpha\mu\), including zero. There is an absolute implied constant such that
\[
  \#\{y\in Y:\|y\|^2\le\alpha\mu\}
       \ \le\ (2N W_\alpha)^{O(\alpha)}2^{O(\alpha b)}.
\]
This is a cardinality consequence of the earlier cap-safe tree encoding. To see why actual simultaneous affordability suffices, separate leaves of cost at least \(\mu/32\) and record their incident edge states. There are at most \(32\alpha\) such leaves. Partition the remainder into light connected pieces by cutting bottom-up when accumulated cost reaches \(\mu/32\). A piece cut this way contains less than \(3\mu/32\); retain also any final lighter remainder. The tree has bounded degree, so the number of pieces and named boundaries is \(O(\alpha)\), including pieces next to heavy leaves. For a fixed set of boundary edges, record only the states of the single word being encoded, each from a set of size at most \(W_\alpha\).

Two fillings of a light piece with the same boundary states differ by a word of \(Y\) when extended by zero; its projection is the difference of the corresponding integral subtree projections. Its norm is at most twice the common allowed radius, hence its squared norm is less than \(\mu\). The filling is unique. For a heavy leaf the fixed residue gives a coset of the pure leaf lattice, with spacing at least \(\sqrt\mu\). Also record the integer \(d_i=\lceil\|y_i\|^2/\mu\rceil\). The sum of the \(d_i\) is \(O(\alpha)\), so specifying these integers takes at most \(2^{O(\alpha)}\) choices for a given set of heavy leaves. A volume packing bound gives at most \((1+2\sqrt{d_i})^b\) leaf fillings. Their product is \(2^{O(b\sum_i d_i)}\). Guessing the edges costs \(N^{O(\alpha)}\). This proof does not require an algorithm to find the sets of attained states. [Cap-safe tree encoding](DYADIC_TOWER_COARSE_TRELLIS_LIST.md)

For example, if \(\mu/g\ge cN\) for a constant \(c>0\), choose a fixed \(\alpha\ge4/c\). An \(N\)-cube inside the radius-\(\sqrt{\alpha\mu}/2\) ball has volume at least \(2^N\operatorname{covol}(Y)\). Averaging its translates modulo \(Y\) and subtracting one point yields at least \(2^N\) **original words** through \(\alpha\mu\). For \(b=o(N)\), some edge therefore has \(\exp(\Omega_c(N))\) distinct states of complete words through that cap. If the metric is integral unimodular, there are at most \(1+\lfloor\alpha N\rfloor\) attained integral grades up to the cap. At that same edge one single grade realizes exponentially many different states. This gives neither their first occupied grade nor a lower bound on the cost of choosing just one of them.

## One-sided affordable states

There is also a cap-specific consequence of the earlier two-packing bound for projections. Suppose \(Y\) is integral unimodular in the given metric. At a rank-\(h\) rational cut let \(A=Y\cap V\), so \(\operatorname{pr}_VY=A^\#\). This follows from primitivity of \(A\): every integer functional on \(A\) extends to \(Y\), and self-duality represents it by a word of \(Y\). Distinct projected vectors in the ball of radius \(\sqrt\mu/3\) have distinct classes modulo \(A\), since a nonzero difference in \(A\) has length at least \(\sqrt\mu\).

Some translate of the radius-\(\sqrt\mu/6\) ball contains at least \(\operatorname{vol}(B_{\sqrt\mu/6})\operatorname{covol}(A)\) points of \(A^\#\), by averaging. Subtract one of its points to move all their differences into the centered radius-\(\sqrt\mu/3\) ball. Also \(\operatorname{covol}(A)\ge\operatorname{vol}(B_{\sqrt\mu/2})\) by lattice packing. The unit \(h\)-ball contains a cube of side \(2/\sqrt h\). Hence there are at least \((\mu/(3h))^h\) distinct states with squared cost at most \(\mu/9\) on this side.

If \(b\le\mu/24\), every binary tree above has a subtree of dimension \(h\in[\mu/24,\mu/12]\). Descend from the root to a minimal node with dimension at least \(\mu/24\); each child there has smaller dimension or the node is itself a leaf of dimension \(\mu/24\). The root has dimension \(N\ge\mu\), so the chosen subtree defines a proper cut. At least \(4^h\) classes have such cheap representatives on its side. Matched completion through the original cap still depends on the other side. This is a direct specialization of the earlier general partial-energy estimate at \(E=\mu/9\). [Affordable states in every rational orthogonal frame](PHYSICAL_GLUE_TREE_COST.md#affordable-states-in-every-rational-orthogonal-frame) · [Two sphere packings for attained residue classes](NATIVE_GRAPH_HALF_PROJECTIONS.md)

Classical coding-gain bounds already connect dense lattice packings to the cost of conventional trellises. The earlier near-minimum listing proof gives an obstruction from the size of a cap. The determinant estimate above applies to an arbitrary rational orthogonal tree, also with a specified embedded sublattice, and supplies a word by optimizing only the computed low-rank sections. [Blake and Tarokh, trellis complexity of the densest lattice packings](https://doi.org/10.1137/S0895480195283348) · [Near-minimum paths and their tree version](DYADIC_TOWER_COARSE_TRELLIS_LIST.md)
