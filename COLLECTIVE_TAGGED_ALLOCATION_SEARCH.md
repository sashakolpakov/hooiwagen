# A joint source before a parent word has been chosen

Let \(L,R\) be finite sets of physical child records with normalized input laws \(\mu,\nu\). Let \(E\subseteq L\times R\) be the pairs that recombine to a nonzero native word on the requested grade. It can contain allocations of many different parent words. Its membership is checked on every proposed answer. The following three tests use different information about the same relation.

## A tag with a priced donor fiber

The left tag is \(c=\lambda(u)\). On a right record \(v\), an input procedure draws a report \(c\) according to \(\pi_v\). Let \(\Gamma\) be any nonnegative array supported on triples with \((u,v)\in E,\ c=\lambda(u)\), with
\[
 \Gamma_U\le\mu,\qquad \Gamma_{V,C}(v,c)\le\nu(v)\pi_v(c).
\]
Write \(\beta=\sum\Gamma\). For example, an untagged subcoupling \(\Gamma_0\) supported on \(E\), with marginals dominated by \(\mu,\nu\), gives one of these arrays by multiplying each entry by \(\pi_v(\lambda(u))\). The retained mass is its average reporting accuracy times \(\sum\Gamma_0\). The algorithm does not need to know either array.

Put \(a_u=\sqrt{\mu(u)}\), \(A_c=\sum_{\lambda(u)=c}a_u\) and \(C=\sum_c A_c^2\). Draw \(v,c\) from \(\nu(v)\pi_v(c)\). Within its tag draw \(u\) with probability \(a_u/A_c\), returning failure for an empty tag. The probability of an accepted pair is at least
\[
                        \frac{\beta^2}{C}.                          \tag{1}
\]
Indeed, on the support of \(\Gamma\) the proposal \(q(u,v,c)>0\), and
\[
  \sum\frac{\Gamma(u,v,c)^2}{q(u,v,c)}
    \le\sum\Gamma(u,v,c)\frac{A_c}{a_u}
    \le\sum_c A_c\sum_{\lambda(u)=c}a_u=C .
\]
Cauchy–Schwarz gives (1). The bound applies simultaneously to all such arrays, including those whose mass on every one parent is negligible.

The price \(C\) is the equal-tag two-copy sum of \(a_ua_{u'}\). Equivalently it is the \(\mu(C=c)\)-weighted mean of \(\exp(H_{1/2}(\mu[\cdot\mid c]))\), where \(H_{1/2}(P)=2\log\sum_x\sqrt{P(x)}\). In particular a bound \(K\) on the number of physical donors per inhabitable tag gives \(C\le K\). For a fixed tag partition this sampling rule minimizes the particular Cauchy–Schwarz upper price: using within-tag positive weights \(w_u\) gives \(\sum_c(\sum_{u\in c} w_u)(\sum_{u\in c}a_u^2/w_u)\ge C\). A specified tag must have a priced conditional source. A direct two-copy computation of \(C\) additionally requires a priced equal-tag contraction, or one may use a proved upper bound. With ambiguous construction histories, the square roots refer to the physical probabilities after summing multiplicities. A promise of a polynomial history transfer alone does not compute those square roots.

If disjoint tags are replaced by candidate windows \(W_c\), take \(A_c=\sum_{u\in W_c}a_u\) and require \(u\in W_c\) on the hidden array. The same proof gives denominator \(\sum_u a_u\max_{c:u\in W_c}A_c\le\sum_c A_c^2\), interpreting an empty maximum as zero.

## Conditional correlation instead of conditional inventory

One can also use the ordinary conditional donor law \(\mu(\cdot\mid c)\). Write \(\gamma=\Gamma/\beta\), \(D_L=D(\gamma_U\Vert\mu)\), \(D_R=D(\gamma_{V,C}\Vert\nu\pi)\). The ordinary proposal \(q_0\), with empty tags sent to failure, obeys the exact identity
\[
 D(\gamma\Vert q_0)=D_R+D_L-D(\gamma_C\Vert\mu_C)
                          +I_\gamma(U;V\mid C).
\]
This is the relative entropy chain rule, using \(C=\lambda(U)\). Since \(\gamma\) is supported on accepted triples, \( -\log q_0(E)\le D(\gamma\Vert q_0)\). Under the marginal domination above both marginal divergences are at most \(\log(1/\beta)\). Hence
\[
                  q_0(E)\ge\beta^2\exp[-I_\gamma(U;V\mid C)].       \tag{2}
\]
A matrix rank suffices. In a positive tag slice write \(P_{uv}=\gamma(u,v\mid c)\), \(s_u=\sum_vP_{uv},\ t_v=\sum_uP_{uv}\), and \(T_{uv}=P_{uv}/\sqrt{s_u t_v}\) on its positive marginals. For unit test vectors, the probability form of Cauchy–Schwarz gives \(\|T\|_{\mathrm{op}}\le1\). Jensen's inequality then gives
\[
    I_\gamma(U;V\mid c)
     \le \log\sum_{uv}\frac{P_{uv}^2}{s_u t_v}
     =\log\|T\|_F^2\le\log\operatorname{rank}P .
\]
Thus the denominator in (2) can be replaced by the conditional weighted geometric mean of the slice ranks. With no tag at all an ordinary rank-\(r\) collective coupling of mass \(\beta\) gives success at least \(\beta^2/r\) under independent sampling. This rank is that of the probability matrix. A permutation matching on a one-dimensional set can have arbitrarily high matrix rank. Conversely (2) can dominate (1) when both sides have large inventories that are weakly correlated conditional on the tag.

For the actual prime join, write \(S=h^\mathsf T Au\bmod p=-h^\mathsf T Dv\bmod p\) on the hidden coupling. This shared label is a deterministic function of either side. Consequently
\[
         I_\gamma(U;V\mid C)=H_\gamma(S\mid C)
                              +I_\gamma(U;V\mid S,C).
\]
The identity distinguishes the uncertainty in the common residue from the extra correlation imposed by the energy and allocation. In any given tag, its probability matrix is block diagonal by the touched residues, hence its rank is at least their number. A partition with substantial residual syndrome entropy cannot be certified by small conditional information alone. If native equality is the only remaining check on a disjoint-support product domain with fixed child grades adding to the requested grade, one may independently distribute the two records within each shared residue, making the last mutual-information term zero.

## A tensor Gram for original membership and nonlocal energy

Consider integral physical assembly \(x=Au+Dv\in\mathbb Z^n\), with input matrices, coefficient norm \(q(x)=\|x\|_2^2\) and original condition \(h^\mathsf T x=0\bmod p\). Use the centered integer row \(h\). On the grade \(1\le e\le B\) one has \(\|x\|_1\le e\) by integrality. Thus every native word on this grade obeys \(h^\mathsf T x=jp\) for some \(|j|\le B\). Use the integral nonnegative defect
\[
 P(t)=\prod_{|j|\le B}(t-jp),\qquad
 g(u,v)=P(h^\mathsf T(Au+Dv))^2+
                              (q(Au+Dv)-e)^2 .                      \tag{3}
\]
It is zero exactly on this grade's native pairs and at least one on every other pair. The range of the raw score of a foreign trial need not be enumerated. Additional admissibility beyond the two child domains is charged separately.

There are \(O(B+n^2)\) products \(L_i(u)R_i(v)\) in an exact signed separated expansion of (3). In \(P(s+t)^2\) collect by the \(O(B)\) possible powers of \(s\). In the energy defect the unsquared expression has at most \(n+2\) summands: the two own costs, absorbing the constant \(e\) into one of them, and the \(n\) products \(2(Au)_i(Dv)_i\). Squaring gives the bound, even for dense \(A,D\). Raw coefficients have polynomial bit length in \(B,\log p\). This bound uses a fixed exact grade. Charging each positive grade up to \(B\) gives a cap test when the positive or empty certificate for each required grade is available.

Choose written finite feature vectors \(\phi(u),\psi(v)\) and positive pricing weights \(w_L,w_R\). Set \(z=\phi\otimes\psi\), and
\[
       G_j=\sum_{uv} w_L(u)w_R(v)\, j(u,v)\,zz^\mathsf T
                   \qquad (j=1,g).
\]
Each separated term costs one pair of independent marked child Grams via their Kronecker product. For a graded additive child DAG, raw-score powers through degree \(O(B)\) transfer by binomial translation. Own quadratic grades, the physical linear marks in (3) and their degree-two products must also be priced. For dense linear assembly with additive records, an own cost and its square expand into polynomially many coordinate monomials of degrees at most four. Feature-mark products must be available with the same physical prefix restrictions and exact bit costs as the child dictionaries.

A positive direction of \(G_1-G_g\) yields a genuine pair deterministically. Take a rational positive direction for rational data. Its value is the sum over pairs of \(w_Lw_R(1-g)(c^\mathsf Tz)^2\). Descend a left physical prefix and then a right prefix, choosing at each partition a child of positive total. At a leaf positivity forces \(g=0\). Any nonzero function in the tensor span supported entirely on genuine pairs guarantees a positive direction, regardless of its mass under the product proposal and regardless of how many different parents share its support. This includes any hidden collective amplitude with such a representation. Leakage is allowed whenever its \(g\)-weighted squared norm is strictly smaller than its total squared norm. The kernel and the inertia can be checked on the written moments. Searching all coefficient matrices of a specified small rank is unnecessary; the linear tensor span already contains them. Failure of the test means the signed quadratic form is nonpositive on the written span.

If only the donor feature space can be priced, fix a sampled right record \(v\). Use the same one-sided Grams of \(1\) and \(g(\cdot,v)\), or sample a donor by global leverage. For the latter let \(G=\sum_u w_L(u)\phi(u)\phi(u)^\mathsf T\), \(d=\operatorname{rank}G>0\), and draw \(u\) with probability \(w_L(u)\phi(u)^\mathsf T G^+\phi(u)/d\). For every \(v\) the good probability is at least \(1/d\) times the best good squared-mass fraction in the written span, since the trace of the whitened good Gram is at least its largest eigenvalue. In particular, if on a set of right probability \(\beta'\) the donor span contains some nonzero function supported on the compatible left records, the independent leverage sampler succeeds with probability at least \(\beta'/d\); the right-conditioned signed descent succeeds with probability at least \(\beta'\). The certifying function can differ for each \(v\), and its direction need never be guessed.

These estimates leave a specific coverage issue. They give affordable initial sources when an input-priced partition has small \(C\) and retains enough valid coupling, when the ordinary conditional correlation of such a coupling is small, or when the original equation has a positive direction in a priced feature space. Existence of an affordable split on a minimum does not bound any one of these quantities. The fixed-parent affine-cloud readout gives a different guarantee when dependent physical records lie in a low-dimensional flat. [Random child tags](RANDOM_SIDE_TOWER_TENSORS.md)
