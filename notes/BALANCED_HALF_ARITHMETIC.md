# Arithmetic of balanced half fibers and affine conductor charts

Let \(K=\mathbb Q(X)\), \(X^n=-1\), \(n\) dyadic, with ordinary squared coefficient length \(q(x)=\|x\|_2^2\). At a prime \(p\) split by \(X\mapsto\omega\), write \(\pi(x)=x(\omega)\bmod p\) and \(P=\ker\pi\). Let \(\mu\) be the first nonzero squared minimum in \(P\) and put \(h=\lceil\mu/2\rceil\). A balanced pair consists of distinct \(u,v\) through \(h\) with \(\pi(u)=\pi(v)\). One whose difference is at energy \(\mu\) gives a shortest word. Every shortest word has many such splits. Their residue can be unnamed when the two halves range in written affine conductor charts. [Balanced split count](BALANCED_SPLIT_SHELL_COUNT.md)

## Arithmetic restricts dependence inside a half fiber

Fix a nonzero residue \(b\) and take any set \(Y\) of half words with \(\pi(y)=b\). Distinct \(u,v\in Y\) satisfy \(q(u-v)\ge\mu\), whence \(2\langle u,v\rangle\le 2h-\mu\le1\) and integrality gives \(\langle u,v\rangle\le0\). All its vectors are nonzero. In the graph on \(Y\), join pairs with strictly negative dot product. Components have orthogonal spans.

The Gram block of a connected component of \(s\) vectors is either nonsingular or has nullity one and a strictly positive kernel vector. To see this, replace any nonzero real kernel vector \(a\) by its entrywise absolute value. The nonpositive off-diagonal entries give \(q_G(|a|)\le q_G(a)=0\), so \(|a|\) is also in the kernel. A zero coordinate would force zeros at all neighbors by the corresponding Gram equation and then at every vertex by connectivity. Nullity greater than one would permit a nonzero linear combination vanishing in one coordinate and lead to the same contradiction.

In a singular block, choose \(s-1\) independent coordinate rows of the matrix whose columns are the half words. The signed column minors give a nonzero integral kernel vector for the full matrix by rank. Up to overall sign, all coefficients \(c_i\) are positive. Hadamard bounds each magnitude by \(h^{(s-1)/2}\). Reducing the relation at the native prime gives \(p\mid\sum_i c_i\), since the common residue is nonzero. Consequently every singular block obeys
\[
                  p\le\sum_i c_i\le s h^{(s-1)/2}.
\]
The same proof works for a homomorphism into a group if \(p\) is replaced by the additive order of \(b\). In the native case the zero residue through \(h\) consists just of zero, since a nonzero native word has energy at least \(\mu\) and no signed unit is native, so \(h<\mu\).

If \(h=1\), all nonzero fibers are independent because \(s\le n+1<p\). If \(h>1\) and \(p>2n\), each singular block has rank
\[
                  s-1\ \ge\ \frac{2\log(p/(2n))}{\log h}.
\]
Here \(s\le n+1\le2n\) follows from the block rank. Adding the orthogonal ranks gives
\[
           |Y|\le n+\left\lfloor
                     \frac{n\log h}{2\log(p/(2n))}
                   \right\rfloor .
\]
Thus the bound is \(n+O(\log n)\) in the hard native interval at an energy cap polynomial in \(n\). Any subset smaller than the singular-block threshold is independent over \(\mathbb Q\).

## Small conductor rank gives affine independence

Write \(F=\mathbb Q(Z)\), \(Z=X^k\), \([F:\mathbb Q]=m=n/k\), and \(S=\mathbb Z[Z]\). Suppose a nonempty subset of one nonzero half fiber spans \(F\)-rank \(r\). If
\[
                 p>\bigl[(r+1)^2(r!)^2m^{r-1}h^r\bigr]^{m/2},
\]
then this subset contains at most \(m(r-1)+1\) words, in particular at most one per field line.

Choose a basis \(u_1,\ldots,u_r\) from the subset. For every member \(u\) write \(\Delta u=\sum_i\Delta_i u_i\) by Cramer's rule on a nonzero \(r\)-row pivot minor in the \(F\)-coordinates. All determinants are in \(S\). Their coefficient norms are bounded by \(r!m^{(r-1)/2}h^{r/2}\), using convolution for each determinant product and the triangle inequality. Since the syndrome is common and nonzero, \(\Delta-\sum_i\Delta_i\) vanishes at the native prime of \(F\). If this element were nonzero, its norm would be at least \(p\), whereas its coefficient norm and AM–GM across the \(m\) embeddings give the upper bound in the gate. Hence the coefficients \(\Delta_i/\Delta\) sum to one. The \(F\)-linear functional taking each \(u_i\) to one takes every member to one. Its real trace forbids a strictly positive real relation. Thus no component of the obtuse Gram is singular. The equation with value one has real affine dimension \(m(r-1)\) in the \(F\)-span and real linear span of dimension at most \(m(r-1)+1\).

This bounds occupancy of a written chart at a shared residue. Selecting an occupied residue from the bound remains a separate problem.

## Searching two affine half charts jointly

Suppose a written bank contains a pair of affine charts \(a+U,b+V\), with \(a,b\in R=\mathbb Z[X]\) and \(U,V\) \(F\)-linear. Use the saturated \(S\)-modules \(L_U=U\cap R\) and \(L_V=V\cap R\). Write \(D=r_U+r_V+1\), where \(r_U=\dim_F U\) and \(r_V=\dim_F V\). Construct the invariant lattice
\[
        \mathcal M=\{(u+ta,v+tb,t):u\in L_U,\ v\in L_V,\ t\in S,\
                                     \pi(u+ta-v-tb)=0\}.
\]
The metric is the sum of the two physical coefficient metrics and the coefficient metric on \(S\). Multiplication by \(Z\) is an isometry in all three coordinates. Construct the lattice by integer kernel computations. If the residue map on the unrestricted lift is nonzero, the index is exactly \(p\). The unrestricted lattice has ordinary covolume at least one by the integer minors of an embedded basis.

An original pair at the common trial half cap \(h\) has \(t=1\) and squared norm at most \(T=2h+1\). When \(p>T^{mD/2}\), the canonical filtration prefix through normalized determinant \(\sqrt T\) is proper. Its rational span has \(F\)-rank at most \(D-1\) and contains every vector through \(T\). A nonzero projection to the orthogonal quotient would have \(m\) linearly independent scalar rotations there. Hadamard would give normalized determinant at most \(\sqrt T\), contradicting the quotient's slope bound. These are invariant rank-\(D\) filtration calls. [Coordinate-lift use of the same filtration](COORDINATE_PROFILE_LIFT.md)

There is a sharper gate for half caps \(h_U,h_V>0\). Give the left, right and scalar coordinates rational weights \(\alpha,\beta,\gamma>0\). The unrestricted covolume is at least \((\alpha^{r_U}\beta^{r_V}\gamma)^{m/2}\). Indeed the kernel of the scalar projection consists of the two original integral submodules, each with covolume at least one before weighting. On the orthogonal quotient the scalar-coordinate term gives a form at least \(\gamma q_S(t)\) on the image \(S\). These two covolumes multiply. The threshold for the genuine lifts is the squared norm \(\alpha h_U+\beta h_V+\gamma\). For positive ranks take \(\alpha h_U=r_U,\ \beta h_V=r_V,\ \gamma=1\). The sufficient inequality becomes
\[
       p>\left[D^D(h_U/r_U)^{r_U}(h_V/r_V)^{r_V}\right]^{m/2}.
\]
Omit the factor at any zero rank, and take its corresponding metric weight sufficiently small and positive using the strict slack of the inequality. For two rank-one charts at equal half cap \(h\) this is \(p>(27h^2)^{m/2}\).

Pin \(t=1\) in the prefix's span by exact \(F\)-linear algebra. If its scalar projection is zero, there is no such pair. Otherwise the affine section has \(F\)-rank at most \(D-2\). Take the linear span of its physical differences and intersect with the original native lattice. The resulting homogeneous cut has \(F\)-rank at most \(D-1\) and preserves any nonzero covered difference. If the residue map on the unrestricted lift was zero, one can use its full \(t=1\) difference span, of rank at most \(D\). At \(D=1\) the pair is already written and can be tested directly. A nonempty returned cut may also contain a shorter native word from outside the two original affine charts. All actual witnesses are priced in the original metric.

This uses small-rank invariant filtration calls and separate searches in the returned cuts. No shared residue is required, and the written affine charts can be too large for literal enumeration. A uniform source of covering charts remains open.

## Two entropy limits for half charts

In a real affine chart of dimension \(d'\), some \(d'\) physical coordinates determine each point. Hence the half-ball portion has size at most \(z^{-h}\theta(z)^{d'}\), where \(0<z<1\) and \(\theta(z)=\sum_{a\in\mathbb Z}z^{a^2}\). Use \(h\le .033655n+O(1)\) from the uniform cap and \(|\mathcal H|\le2^{(.2460593+o(1))n}\). For \(d'\le.0008n\) and \(z=247/250\), the chart rate is below \(.0038n\) in base-two logarithms. Any quasipolynomial list of such affine charts independent of the input prime and root covers at most \(2^{(.24986+o(1))n}\) native primes even with a free opposite-half solver. The count enumerates all pairs of a half seed in the charts and an arbitrary other half word. A nonzero difference has bounded coefficient energy and can cover only \(O(\log n)\) primes in the hard interval by its norm. Arbitrary prime-specific choices inside the charts are included.

In the other direction, at typical hard primes every shortest word has \(W(f)>2^{.033465n}\) in the notation of the full allocation split count. Its actual first halves number at least \(2^{(.033465-o(1))n}\), since each first half determines the second. A \(d'\le.0119n\) chart with \(z=419/500\) has rate below \(.03329n\). Even a prime- and word-dependent quasipolynomial family of such charts cannot cover the entire first-half cloud for this one word. The latter bound concerns complete split coverage and allows a selector to succeed using only one split. [Allocation and hard-prime bounds](BALANCED_SPLIT_SHELL_COUNT.md#weighting-every-integer-allocation)

## Exact replay

At \(n=8,p=3217,\omega=279\), work over \(F=\mathbb Q(i)\). The trial cap from ordinary native LLL is 11. Use two different Gaussian slots for the two chart directions, and one signed physical unit in each of the other slots for the respective offsets. All 384 ordered charts in this bank are formed from the input dimension. The unweighted determinant gate is \(3217>13^3\), with \(T=13\) and \(D=3\). The finite replay uses exact rank-six bounded enumeration in place of the general filtration and checks the rank of the span of its bounded vectors. It visits 3,072 nodes across the full chart bank. The bounded spans have \(F\)-rank zero or one. Of these charts 64 yield balanced native differences, recovering all 16 independently verified minima at energy 11. The fixture was previously studied and its ordinary LLL cap already attains the minimum.

The weighted test also runs at \(n=8,p=257,\omega=2\). The input LLL cap is five and \(h=3\). Here \(257>27\cdot3^2=243\) but \(257<7^3=343\), so the weighted determinant certificate applies at a prime where the unweighted sufficient gate fails. Use the same Gaussian direction for both halves, one signed physical unit offset in a different lane on either side, and zero offset on the other side. The weighted metric is implemented exactly as \(q(u)+q(v)+3q(t)\) through nine, by repeating the scalar coordinates three times. The 96 unseeded chart pairs use 3,424 exact rank-six search nodes. Of them 32 are occupied and they yield all 16 independently verified minima. Here too the input LLL cap already attains the minimum.

The same replay audits all 6,865 half words and their negative-dot Gram components. The largest actual fiber contains five points and there are no singular components. A separate quotient of order three exhibits a singular component. Interval arithmetic certifies the entropy constants. [Exact replay](../code/experiments/projected_balanced_half_pairs.py)
