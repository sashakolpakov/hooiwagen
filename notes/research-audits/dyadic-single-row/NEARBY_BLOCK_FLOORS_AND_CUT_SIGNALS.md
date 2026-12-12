# Independent block minima and exact cut signals on a nearby metric

Alexander Kolpakov

Let \(L\) have dimension \(n\) and rational physical Gram \(G\). Write \(\mu=\lambda_1(L)^2\), \(\mu^\#=\lambda_1(L^\#)^2\) and \(g(T)=\operatorname{covol}(T)^{2/u}\) for a lattice of dimension \(u>0\). The Hermite constant satisfies \(\gamma_u\le u\). There are canonical marked unary inputs with \(L=L^\#\) and \(\mu=\mu^\#\ge c n\) for an absolute \(c>0\). The following estimates allow the comparison Gram and the coordinate basis to depend on the entire input. [Canonical examples](../../IDEAL_CLASS_MINIMUM.md)

## Independent component floors on a commensurable product

Normalize the comparison Gram \(B\preceq G\), allowing the best scalar in this Loewner comparison. Suppose \(S\) splits \(B\)-orthogonally into ordinary components \(S_i\) of dimensions \(d_i\le m\). Set \(a=[L:L\cap S]\), \(b=[S:L\cap S]\). Earlier work bounds the distortion needed to obtain small components at small two-sided index via primal prefix determinants. Here the quantity being tested is the sum of independent component minima on a support omitted from exact search. [Earlier distortion bound](../../COMMENSURABLE_ORTHOGONAL_SVP.md)

For a union of components \(S_U\), of dimension \(u\), its integral-valued covectors extend by zero on complementary blocks into the algebraic dual \(S^\vee\), with the correct dual metric \(B^{-1}\). Since \([S^\vee:S^\vee\cap L^\vee]=[L+S:S]=a\), the pure dual \(S_U^\vee\cap L^\vee\) has index at most \(a\) in \(S_U^\vee\). Its nonzero vectors have squared \(B^{-1}\)-length at least \(\mu^\#\) because \(B^{-1}\succeq G^{-1}\). Thus
\[
                \mu^\# g_B(S_U)\le\gamma_u a^{2/u}.                 \tag{1}
\]
For \(a=1\), the independent minima \(b_i=\mu_B(S_i)\) therefore satisfy
\[
       \sum_i b_i\le(\mu^\#)^{-1}\sum_i\gamma_{d_i}^2\le nm/\mu^\# .
\]
For \(L=S\) this is also a special case of the earlier trace bound on low-rank linear-image minima sharing a positive semidefinite budget. [Trace bound](DETERMINISTIC_HALF_FIELD_FACTORS_AUDIT.md) · [Affine guard extension](AFFINE_GUARD_FLOORS.md)

For general \(a\) put \(t=\max(1,m,\lceil2\log a\rceil)\), with natural logarithm. There is a union \(U\) of dimension greater than \(n-t\) with
\[
                 \sum_{i\in U} b_i\le e n(t+m)/\mu^\#.               \tag{2}
\]
Call a block large when \(g_B(S_i)>e(t+m)/\mu^\#\). If the large blocks had total dimension at least \(t\), greedily take a subunion with \(t\le u<t+m\). Its determinant scale is the dimension-weighted geometric mean of the blocks' scales, contradicting (1) since \(a^{2/u}\le e\). Take \(U\) to be all other blocks. On these \(b_i\le\gamma_{d_i}e(t+m)/\mu^\#\), giving (2). Only the source-side index \(a\) enters this inequality.

If \(\mu\mu^\#>e n(t+m)\), the additive floor for this support is strictly below the true minimum. The zero comparison coset permits this support: any sum of a nonzero word from each selected block, multiplied by \(b\), belongs to \(L\cap S\) and has that support. This gives no upper bound on its actual physical optimum. With polylogarithmic \(m,\log a\) on the high-minimum examples, \(U\) has dimension \(n-\operatorname{polylog}(n)\). A rule solving selected supports and certifying every omitted support solely by sums of the independent B-minima cannot discard \(U\) by that sum. A joint congruence, a different optimization on \(U\), or a separate physical certificate may settle it. This makes no claim that an arbitrary algorithm must visit an entire support. [Positive nearby-Gram certificate](UNMARKED_COMMENSURABLE_SPLITS_AND_EXACT_SVP.md)

## Exact signals from integer prefixes with a real completion

In any integral basis, write the Gram at a cut of \(d\) coordinates as
\[
             G=\begin{pmatrix}A&C\\ C^{\mathsf T}&D\end{pmatrix},
             \qquad H=A-CD^{-1}C^{\mathsf T}.
\]
For an integer prefix \(u\), \(u^{\mathsf T}Hu\) is the minimum squared cost over real suffixes. The exact cut signal \(C^{\mathsf T}u\) gives its interaction with every suffix \(v\) via \(2v^{\mathsf T}C^{\mathsf T}u\).

**Injection.** All prefixes \(u^{\mathsf T}Hu\le\mu/9\) give different signals. If two gave the same signal, \((u-u',0)\) would be an actual lattice word of squared cost \((u-u')^{\mathsf T}H(u-u')\le4\mu/9\). In fact each such prefix uniquely minimizes \(w^{\mathsf T}Aw\) among all integer prefixes on its signal: the subtracted Schur correction is constant there, so any equally cheap or cheaper prefix would lie in the same small ball.

The prefix lattice \((\mathbb Z^d,H)\) has dual embedded in \(L^\#\): extend the coordinate covectors by zero, using that \(H^{-1}\) is the corresponding principal block of \(G^{-1}\). Its primal covolume is at most \((\gamma_d/\mu^\#)^{d/2}\). Average the lattice point count over translates of a ball of radius \(\sqrt\mu/6\), then subtract one point from every point of a translate attaining at least the average. This produces distinct centered integer prefixes of \(H\)-norm at most \(\sqrt\mu/3\). By the inscribed cube in the unit ball, the number of distinct cut signals they realize is at least
\[
      \frac{\operatorname{vol}(B_d(\sqrt\mu/6))}
           {(\gamma_d/\mu^\#)^{d/2}}
             \ \ge\ \left(\frac{\sqrt{\mu\mu^\#}}{3d}\right)^d .     \tag{3}
\]
The volume bound for projected **prefixes** is prior. Injectivity gives the bound after grouping by the exact cut signal and keeping only a cheapest representative. [Earlier projected-prefix estimate](ORBIT_PRUNED_PREFIX_COST.md#actual-projected-prefix-count-under-a-real-ball-covering)

For high-minimum selfdual inputs set \(d_0=\lfloor\sqrt{\mu\mu^\#}/16\rfloor\). On any binary coordinate tree whose leaves have size at most \(d_0\), a minimal node of size at least \(d_0\) has size \(d_0\le d\le2d_0\). The count in (3) is exponential in \(n\) there. All of the counted prefixes are realized on their own integer coordinates. Their restrictions to previous nodes also have real completions through the same small cap, by using the other prefix coordinates and the real suffix. They too are unique cheapest partial representatives of their signals. Thus tests using only these Schur caps and deduplication by exact signal, with or without a nonzero flag, keep the counted states. There are actual canonical high-minimum selfdual presentations with \(\operatorname{rank}(G-I)\le2\), so every coordinate cut of these examples has rational cross rank at most two. [Constructive low-rank Gram charts](CANONICAL_UNITARY_LOW_RANK_GRAM.md)

This counts the states of a dynamic program that explicitly materializes signals of integer prefixes passing a real-completion bound. A test using integral suffix feasibility, a stronger physical constraint, or an implicit joint optimization over signals requires a different analysis.

## Coordinate widths, separators and obtuse bases with pinned coordinates

Fix any integral basis of the lattice, put \(Z=G^{-1}\), and take a squared cap \(B\ge\mu\). The numerical width parameter is the largest coordinate radius of the real ellipsoid, rounded down,
\[
 P=\max_i\lfloor\sqrt{B Z_{ii}}\rfloor,\qquad M=(P+1)^2/B.
\]
Thus \(Z_{ii}<M\). Here \(\det G\) is the **squared** covolume. Write \(w\) for the treewidth of the graph on the basis coordinates with edge \(ij\) when \(i\ne j\) and \(G_{ij}\ne0\).

If removing a set \(S\) of \(a\) coordinates leaves components of nonzero sizes \(d_j\le s\), Jacobi's complementary-minor identity and Hadamard's inequality give
\[
 M^a\det G\ \ge\ \det G\,\det Z_{SS}
 =\det G_{S^cS^c}
 \ \ge\ \prod_j(\mu/\gamma_{d_j})^{d_j}
 \ \ge\ (\mu/s)^{n-a}.                                      \tag{4}
\]
Each component spans an actual sublattice whose minimum is at least \(\mu\). Empty determinants and products are one. In particular (4) also handles disconnected graphs and empty separators.

Now suppose \(\det G=1\), \(\mu\ge\alpha n\) for fixed \(0<\alpha\le1\), and \(n\) is sufficiently large. A graph of treewidth \(w\) has a separator of at most \(w+1\) vertices halving its largest component. Indeed, assign each graph vertex to a bag containing it and use a weighted centroid of a tree decomposition. Reapply the separator on components larger than \(s=\lfloor\alpha n/2\rfloor\). At any depth there are at most \(n/(s+1)\) such components and \(O_\alpha(1)\) depths. The resulting \(a\le C_\alpha(w+1)\) in (4) satisfies \(M^a\ge2^{n-a}\). Since \(B\ge1\) and \(P\ge1\) (a nonzero word is affordable), it follows that
\[
                    (w+1)\log(P+1)\ \ge\ c_\alpha n.          \tag{5}
\]
Thus every chart of polynomial numerical width has treewidth \(\Omega_\alpha(n/\log n)\). This bound concerns zeros in the Gram and requires no sign condition.

**Obtuse after pinning.** Assume in addition that \(G\) has integral entries. Let \(E\) consist of \(k<n\) coordinates. Suppose sign changes make the off-diagonals of \(H=G_{E^cE^c}\) nonpositive. They preserve coordinate radii and all principal determinants. For **every** simple path on a set \(T\subseteq E^c\) of \(\ell\ge1\) vertices in the graph of \(H\), one has the finite inequality
\[
                  M^{k+1}\ \ge\ (\mu^\#/\gamma_{k+\ell})^{k+\ell}.  \tag{6}
\]
To see this, let \(A=((H^{-1})_{TT})^{-1}\), the Schur complement eliminating the other vertices in \(H\). Principal submatrices of a positive definite matrix with nonpositive off-diagonals have entrywise nonnegative inverse, as follows by scaling and expanding \((tI-H')^j/t^{j+1}\) in a Neumann series with \(t\ge\lambda_{\max}(H')\). Hence \(A_{ij}\le H_{ij}\le-1\) on the path edges. For the endpoints \(i,j\), the cofactor expansion of \(\det(A)(A^{-1})_{ij}\) is a sum over simple paths from \(i\) to \(j\). Each path contributes the product of its edge weights \(-A_{uv}\) times the principal determinant on its complement. This follows by fixing the path in a cofactor permutation and summing the remaining permutations. All terms are nonnegative. The specified path visits every vertex of \(T\) and contributes at least one. For \(\ell=1\) the cofactor equals one as well. Therefore
\[
 \det((H^{-1})_{TT})\le (H^{-1})_{ij}
 \le \sqrt{(H^{-1})_{ii}(H^{-1})_{jj}}<M .
\]
The last bound uses \(H^{-1}=Z_{E^cE^c}-Z_{E^cE}Z_{EE}^{-1}Z_{EE^c}\). This same formula yields
\[
 \det((H^{-1})_{TT})=
 \frac{\det Z_{E\cup T,E\cup T}}{\det Z_{EE}}
 \ge \frac{(\mu^\#/\gamma_{k+\ell})^{k+\ell}}{M^k},
\]
because the integral coordinate covectors in \(E\cup T\) span a sublattice of the physical dual. This proves (6), including \(E=\varnothing\).

For an integral unimodular lattice the physical dual equals the lattice, so \(\mu^\#=\mu\). Let \(w'\) be the treewidth after deleting \(E\). Adding \(E\) to every bag gives \(k+w'+1\ge w+1\). A depth-first-search forest gives a tree decomposition by root-to-node ancestor paths, since every graph edge joins comparable vertices. Hence the remaining graph has a simple path of at least \(w'+1\) vertices. Set \(y=\log(P+1)\). For \(k\le\alpha n/8\) and sufficiently large \(n\), take a subpath with
\[
 t=k+\ell=\min\{k+w'+1,\lfloor\alpha n/4\rfloor\}.
\]
By (5), \(t\ge c'_{\alpha} n/y\) with a suitably small positive constant. The function \(t\log(\alpha n/t)\) is increasing up to \(\alpha n/4\). Applying (6) and \(\gamma_t\le t\) gives
\[
 2(k+1)y\ \ge\ t\log(\alpha n/t)
 \ \ge\ c''_\alpha\, n\log(2+y)/y .
\]
First this gives \(y\gg_\alpha\sqrt{n/(k+1)}\); substitution into the logarithm gives
\[
 \log(P+1)\ \gg_\alpha\
 \sqrt{\frac{n}{k+1}\log\!\left(2+\frac{n}{k+1}\right)}.        \tag{7}
\]
In particular, even at the true minimum, polylogarithmically many pinned coordinates and quasipolynomial numerical radii cannot occur together in any sign-switchable remaining chart on these inputs.

The marked unary examples satisfy the integrality assumption with no rescaling. On \(I=J/\bar J\) the pairing \(\operatorname{Tr}(x\bar y)/n\) is the constant coefficient of \(x\bar y\in R\), and its dual ideal is \(\bar I^{-1}=I\). The cited class count gives \(\mu\ge\alpha n\) for an absolute \(\alpha>0\) in arbitrarily large dyadic degrees. Equation (7) concerns explicit coordinate ranges for a cut after pinning. Every ordinary lattice has an obtuse basis. An algorithm compressing its large coordinate ranges, or using another kind of discrete minimization, requires a separate cost analysis. [High-minimum classes](../../IDEAL_CLASS_MINIMUM.md) · [Gupta, Kumar and Raddum, *Obtuse Lattice Bases*, §3](https://arxiv.org/abs/2009.00384)
