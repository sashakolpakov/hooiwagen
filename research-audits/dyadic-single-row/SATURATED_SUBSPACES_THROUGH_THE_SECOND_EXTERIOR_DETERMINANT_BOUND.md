# Saturated subspaces through a fixed multiple of their exterior determinant bound

Let \(P\) be a marked lattice of fixed native rank \(r\) over \(R=\mathbb Z[\zeta_{2n}]\), with its rational positive invariant metric. Put \(K=\mathbb Q(\zeta_{2n})\) and write \(s_1\le\cdots\le s_r\) for its squared canonical slopes, repeated by native rank. Let \(S_k=\prod_{i=1}^k s_i\). For each fixed \(1\le k<r\) and fixed rational \(C>0\), one can list all \(k\)-dimensional \(K\)-subspaces \(W\) satisfying
\[
       g(P\cap W)^k\ \le\ C S_k\sqrt{s_{k+1}/s_k},
       \qquad g(M)=\operatorname{covol}(M)^{2/\operatorname{rank}_{\mathbb Z}M}.
\]
The algorithm returns a saturated basis for each original intersection and includes equality. Its bounded-error quantum cost is \(2^{O_{r,C}(\log^2(2n))}\operatorname{poly}(\beta)\), with \(\beta\) the written length. The same algorithm permits the potentially larger measured right side \(C b_2(\bigwedge^k_R P)\), where \(b_2(M)=\sqrt{s_1(M)s_2(M)}\). Each statement uses its own exact final cutoff. The search concerns determinant heights; solving shortest-word problems in the returned subspaces requires their physical metrics and its own price.

## Lines and the second point of the determinant polygon

First, at any fixed native rank \(r'\ge2\), all saturated field lines in \(M\) through height \(H\le C b_2(M)\) can be listed in the stated time. In rank at least two every saturated source subspace \(V\) has \(g(M\cap V)\ge b_2(M)\). This is the determinant-polygon inequality, by intersecting the filtration and projecting into its semistable quotients. Use the projective recursion of the complete affine-ball theorem. Its tensor determinant estimate and its congruence-prefix rank drop protect *all* saturated lines through \(H\) and use \(H\le C g(M\cap V)\) at each nonunary source. At rank one directly return its span, after its original determinant and geometric tests; no computation of a shortest representative is needed. At dimension-zero geometric terminals retain the specified rational field lines. At bounded degrees where the numerical automorphism labels collide, use the projective residue isolation of the earlier second-slope theorem, at depth \(1+\lceil n\log_2(\max(1,C))\rceil\). Its rank-two determinant test applies even at an arbitrarily large ratio \(H/s_1(M)\). Alternatively at a fixed bounded degree the case \(s_2(M)>H\) has at most one line (the rank-one first term, when passing), and the remaining case \(s_2(M)\le H\le C b_2(M)\) implies \(H\le C^2s_1(M)\). Every eligible line then has a representative through squared grade \(nH\) by Minkowski and can be acquired from the bounded-dimensional word list. [Complete fixed-rank projective recursion](COMPLETE_AFFINE_BALLS_IN_EVERY_FIXED_CYCLOTOMIC_MODULE_RANK.md) · [Earlier second-polygon comparison and projective residue fallback](PROJECTIVE_LINES_NEAR_THE_SECOND_SLOPE.md)

## The integral Plücker reading

Compute \(M=\bigwedge_R^kP\) inside \(\bigwedge_K^k KP\) and equip it with its native exterior Hermitian metric at each embedding, using normalized trace for the rational Gram. Exterior products of a written ordinary basis and their \(R\)-span give the lattice by ordinary integer normal forms. All these operations have polynomial bit cost at fixed rank and \(k\), including for a projective module with no global free basis. For every \(W\) as above,
\[
 M\cap\bigwedge_K^k W=\bigwedge_R^k(P\cap W),\qquad
 g\!\left(M\cap\bigwedge_K^k W\right)=g(P\cap W)^k .
\]
The lattice identity follows after localization at each finite prime: a saturated submodule over a discrete valuation ring is a direct summand. For the metric identity take the determinant of the Hermitian Gram of a local field basis at each embedding, together with the norm of its determinant ideal. Their product in the induced line metric equals the squared determinant scale of the original \(kn\)-dimensional lattice raised to \(k\); the normalized trace coefficient lattice of \(R\) has covolume one. 

List lines in \(M\) and take a nonzero generator \(v\) of each **field** line. Compute \(W=\{x\in KP:x\wedge v=0\}\) by exact linear algebra. Retain it only when \(\dim_K W=k\) and \(\bigwedge_K^k W=Kv\), then saturate in the original \(P\), check the exact bound, and remove duplicates. No decomposability hypothesis is imposed on other lines in \(M\).

## An exterior lower bound from the original filtration

Write \(P_j/P_{j-1}=L_j\) for the canonical blocks of ranks \(r_j\) and squared slopes \(t_j\). The filtration of \(\bigwedge^kP\) induced by that flag has successive pieces
\[
 G_{\mathbf a}=\bigotimes_j\bigwedge^{a_j} L_j,\qquad
       0\le a_j\le r_j,\quad\sum a_j=k .
\]
Choose any ordering extending the flag order on wedge monomials (a linear extension of componentwise comparison of their sorted block indices). This defines a filtration independently of splitting: changing a lift of a graded vector adds only earlier block terms. Local direct summands give precisely these integral graded lattices. Orthogonally splitting the flag at each archimedean place gives precisely their exterior and tensor quotient metrics.

Every nonzero sublattice of \(G_{\mathbf a}\) has squared determinant scale at least \(c_r w_{\mathbf a}\), where \(w_{\mathbf a}=\prod t_j^{a_j}\) and \(c_r>0\) is an effective fixed constant. Indeed the \(a\)-fold antisymmetrizer embeds the integral exterior lattice into the tensor power with squared norms multiplied by \(a!\). Iterating the two-factor tensor slope inequality used in the bracket theorem, a squared first slope loses at most a factor equal to the smaller factor rank at each product. Applying this to \(\bigotimes_j L_j^{\otimes a_j}\), then dividing by \(\prod_j a_j!\), gives for instance \(c_r=(r^r r!)^{-1}\). The ordinary least canonical term of a marked module is marked, so the native lower bound applies to the least slope. [Bost–Chen tensor slope inequality, Theorem A](https://webusers.imj-prg.fr/~huayi.chen/Recherche/bost_chen.pdf#page=17)

Repeat each \(w_{\mathbf a}\) according to \(\prod_j\binom{r_j}{a_j}\). For any native saturated subspace of \(M\), intersect the wedge filtration and project into the successive pieces. Multiplication of covolumes bounds the product of its squared scales from below by the product of the corresponding number of smallest repeated \(c_r w_{\mathbf a}\). Apply this at the vertices of the actual canonical polygon of \(M\). Between vertices, this polygon is linear and lies above the convex polygon of the sorted lower weights. The first two weights are \(S_k\) and \(S_k s_{k+1}/s_k\), including multiplicity if \(s_k=s_{k+1}\). It follows that
\[
 b_2(M)\ \ge\ c_r S_k\sqrt{s_{k+1}/s_k}.
\]
Run the measured projective list with fixed constant \(C/c_r\), then filter against the stated original cutoff by powers of rational Gram determinants. A rational outer search bound within factor two costs only a fixed enlargement. This establishes the asserted original-subspace list. For \(k=1\) the measured bound is exactly the original second-polygon height.
