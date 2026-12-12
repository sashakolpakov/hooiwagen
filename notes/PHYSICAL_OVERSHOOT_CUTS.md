# Transporting one named fiber across a region of half-words

Let \(L\subseteq\mathbb Z^n\) be the kernel of an additive syndrome \(\sigma\), and use the squared coefficient norm \(q\). The balanced two-word search takes \(x,v\) in the same physical coordinate space, both through energy \(h\), and checks \(\sigma(x)=\sigma(v)\). Their nonzero difference is native. One exact fiber list at an anchor settles a neighborhood of possible first words. An unsuccessful sampled decode at the ordinary cap can yield a verified word or a certified cut through one stronger query.

## One exact overshoot list

Fix an integral anchor \(u\), and let \(T\) be a nonnegative integer. Set
\[
 E=h+T+2\lfloor\sqrt{hT}\rfloor.
\]
Obtain the complete list \(Y=\{y:q(y)\le E,\ \sigma(y)=\sigma(u)\}\). For any affordable pair \(x,v\) with \(q(x-u)\le T\) and equal syndromes, put \(d=x-u\). Then
\[
 y=v-d\in Y,\qquad x-v=u-y.
\]
Indeed \(\sigma(v-d)=\sigma(x)-\sigma(x-u)=\sigma(u)\). Cauchy–Schwarz and integrality of \(\langle v,d\rangle\) give \(q(v-d)\le E\). Conversely, for each \(y\in Y\) the word \(f=u-y\) is native. It is realized by a pair in the covered region precisely when there exists \(x\) with
\[
 q(x)\le h,\qquad q(x-u)\le T,\qquad q(x-f)\le h.
\]

The proof also holds with separate left and right caps after using the right cap in the definition of \(E\). Restrictions on either word can be imposed on the transported candidates. If \(Y\subseteq\{u\}\), the region contains no first word with a distinct affordable partner. If the list is nontrivial, each nonzero candidate \(u-y\) is already a verified native word. At a first-shell test with \(h=\lceil\mu(L)/2\rceil\), a minimum realized by any balanced pair in the region occurs among these candidates.

On a digit graph, the three displays of energy can be counted simultaneously by additive squared-distance accumulators with numerical ranges \(h,T,h\). This prices whether a listed difference is realized, its multiplicity, and conditional digit counts. One added distance accumulator counts the size of a rejected region in the unjoined half domain. Several regions can overlap, so a union needs duplicate handling or a jointly priced guard. An ordinary unsuccessful sample or a timeout provides no certificate of a complete overshoot list.

## A bound on the size of the overshoot list

Suppose \(\mu(L)\ge c n\) for a fixed \(c>0\), \(h=\lceil\mu(L)/2\rceil\), and \(T=\operatorname{polylog}n\). The overshoot list has quasipolynomial cardinality. Distinct words in it have native difference of squared length at least \(\mu(L)\). At most one has squared length strictly below \(\mu(L)/4\), since two such words would have a shorter difference. Normalize the others to unit vectors. Their off-diagonal inner products are at most
\[
 s=\frac{4(E-\mu(L)/2)}{\mu(L)}
 =O_c\!\left(\sqrt{(T+1)/n}+(T+1)/n\right).
\]

For \(M\) normalized vectors and an integer \(k\ge1\), the sum of the \((2k-1)\)-st powers of all inner products is nonnegative, as the squared norm of a tensor sum. It bounds the sum of the \((2k-1)\)-st powers of absolute negative inner products by \(M+M^2s^{2k-1}\). Consequently the Gram matrix of the \(k\)-th tensor powers has squared Frobenius norm at most \(2M+2M^2s^{2k-1}\), trace \(M\), and rank at most \(D_k=\binom{n+k-1}{k}\). The trace inequality yields \(M\le4D_k\) whenever \(2D_ks^{2k-1}\le1/2\).

Put \(\eta=\max(s,n^{-1/2})\) and take \(k=\lceil8\mathrm e n\eta^2+2\log_2(2n)\rceil\). For large \(n\), \(k=o(n)\) and \(D_k\eta^{2k}\le4^{-k}\) by the binomial bound. This verifies the inequality and gives \(4D_k+1=\exp(O_c((T+\log n)\log n))\). The cost of obtaining an exact list and reaching a useful anchor remain separate. [Quantitative bucket estimate](NATIVE_SYNDROME_SPECTRAL_CUT.md#a-quantitative-margin-for-the-bucket-bound)

The squared-radius-\(T\) neighborhood of one anchor contains at most \((2n+1)^{T+1}\) integer words by encoding each displacement by signed units, using \(\|d\|_1\le q(d)\). Quasipolynomially many such neighborhoods of polylogarithmic radius cover at most quasipolynomially many physical words. A prior physical chart can be smaller than the full half-ball. [One-sided rarity on the full half-ball](DILUTE_ONE_SIDED_NATIVE.md)

## Linear cuts from a certified singleton

Suppose \(u\) is the unique word at its key through cap \(E\ge q(u)\). Every nonzero \(f\in L\) through a trial energy \(b\) then satisfies
\[
 |\langle u,f\rangle|\le
 \left\lfloor\frac{b+q(u)-E-1}{2}\right\rfloor,
\]
because \(u+f,u-f\) are distinct words at the anchor key and have integral energy at least \(E+1\). On a native cyclotomic lattice the strip can be rotated by every signed monomial. If its upper bound is zero and \(u\ne0\), a native word in the trial ball would be orthogonal to every rotation of \(u\). These rotations span the full rational space because nonzero \(u\) is invertible in the cyclotomic field. The trial ball is then empty of nonzero words. A negative upper bound gives emptiness immediately. With a positive bound the intersection of the strips is a certified necessary condition.

More generally take singleton anchors \(u_j\) at caps \(E_j\ge q(u_j)\). If \(x=\sum_j\lambda_j u_j\) for \(\lambda_j\ge0\), \(\sum_j\lambda_j=1\), then every nonzero \(f\in L\) has
\[
 q(x+f)-q(x)\ge\sum_j\lambda_j(E_j-q(u_j)+1).
\]
This is the weighted sum of the anchor inequalities, since the energy increase under a fixed difference is affine in the center. A margin greater than \(h-q(x)\) excludes \(x\) as an affordable left word with a distinct right partner through \(h\). Finding such weights for a specified \(x\) is a rational linear optimization. The test does not provide a bound on the number of anchors needed for arbitrary physical domains.

## Exact replay

The standard-library replay compares direct half-pair enumeration in squared-radius-one neighborhoods against transport from the enlarged named fiber. At degree eight, \(p=65537,\omega=4\), it verifies minimum \(17\). The anchor \((-2,-1,-2,0,0,0,0,0)\) has no distinct partner through half-cap nine. Its complete fiber through \(16\) contains six words. Their differences give exactly the two native differences realized in the neighborhood, including a minimum. At degree four, \(p=673,\omega=64\), the verified minimum is \(31\). The singleton fiber of \((-1,0,0,0)\) through \(25\) rules out all nine covered left words through half-cap \(16\). The finite enumerations verify the implications. [Replay](../code/experiments/balanced_overshoot_probe.py)

Fixed-pivot orthogonality and convex anchor combinations reduce the cap needed to cover a region. [Orthogonal transport](ORTHOGONAL_OVERSHOOT_ANCHORS.md) · [Convex transport](ORBIT_HULL_ANCHOR_TRANSPORT.md)

Same-key points can shrink the named fiber before enumeration. A known low-rank native sublattice can also exclude whole regions of physical anchors. [Centered fiber pricing](CENTERED_NATIVE_FIBER_PRICING.md) · [Quotient fiber cut](ANCHOR_QUOTIENT_FIBER_CUT.md)
