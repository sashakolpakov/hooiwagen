# Exact rank-one SVP at a fixed determinant ratio

Let \(K=\mathbb Q(\zeta_{2n})\) for dyadic \(n\ge2\). The input is an arbitrary integral positive definite Gram matrix \(G\) of ring rank one and its cyclotomic scalar action. Write \(g=(\det G)^{1/n}\), \(\mu=\min_{x\ne0}x^{\mathsf T}Gx\), and let \(\beta\) denote the input bit length.

**Theorem.** Fix a positive rational \(c<c_0=\sqrt e\,(4/3)^{1/3}3^{-1/24}=1.73345844\ldots\). Given a rational cap \(B\le c g\), a bounded-error quantum algorithm returns every nonzero vector of squared length at most \(B\) in \(n^{O_c(\log n)}\operatorname{poly}(\beta)\) time, including the bit length of \(B\) in \(\beta\). In particular it solves exact SVP and lists all minimizers under the promise \(\mu\le c g\). For this optimization version use \(B=\lfloor(c^n\det G)^{1/n}\rfloor\), computed by integer root comparisons, then retain the least squared length. The theorem includes nonprincipal fractional ideals and arbitrary integral invariant metrics.

A concrete choice is \(c=17/10\). In this case the algorithm uses polynomials of degree \(768\) and a single cubic Frobenius decoding stage for each candidate scalar. All auxiliary ring ranks and decoding parameters are constants independent of \(n\) and of the input height. The quantum subroutines are the published canonical-filtration algorithm and rank-one radius decoder. [Corollary 9.9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L385) · [Theorem B(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414)

## An evaluation lemma for the canonical filtration

In a lattice over a dyadic CM field \(F\), let \(\operatorname{nd}(M)=\operatorname{covol}(M)^{1/\operatorname{rank}_{\mathbb Z}M}\). Use the normalized trace convention under which \(O_F\) has covolume one in its coefficient metric. Suppose \(M\) has fixed ring rank, with a Hermitian metric at its embeddings, and \(E:M\longrightarrow O_F\) is the restriction of an \(F\)-linear functional. Let \(U_\sigma\) bound its operator norm in the local metric. If
\[
              \operatorname{nd}(M)\left(\prod_{\sigma:F\to\mathbb C} U_\sigma\right)^{1/[F:\mathbb Q]}<1 ,
\]
then \(E\) vanishes on the entire first nonzero canonical filtration term \(S\) of \(M\).

Indeed \(S\) is semistable, \(\operatorname{nd}(S)\le\operatorname{nd}(M)\), and \(S\) is \(O_F\)-stable since scalar rotation is an isometry preserving the canonical filtration. If \(E|_S\ne0\), divide \(S\) by its saturated kernel with the orthogonal quotient metric. Every nonzero sublattice of \(S\) has normalized determinant at least \(\operatorname{nd}(S)\). Multiplicativity of covolume thus gives \(\operatorname{nd}(S/\ker E)\le\operatorname{nd}(S)\), including a zero kernel. This quotient has field rank one. At each embedding its map to \(F\) has operator norm at most \(U_\sigma\). Multiplying lengths on these one-dimensional spaces bounds the normalized determinant of its image by the left side of the display. The image is a nonzero integral ideal, whose normalized determinant is at least one. This proves the claim. The same \(S\) works simultaneously for every functional meeting the bound.

## Recovering positive values from a fractional ideal

Let \(H=F^+\) have degree \(d\), let \(\nu\) be any nonzero fractional \(O_H\)-ideal, and put \(\kappa=N_{H/\mathbb Q}(\nu)^{1/d}\). The task is to find every totally positive \(b\in\nu\) of mean trace at most \(B\). If \(B<\kappa\), arithmetic-geometric mean gives an empty list. For \(B/\kappa\le c<c_0\), this list has bounded cardinality depending only on \(c\) and can be found in \((2d)^{O_c(\log(2d))}\operatorname{poly}(\beta)\) time.

For integers \(k\ge1,\ a\ge0\) put \(s=k+a\) and use the polynomial module
\[
               M=\bigoplus_{j=0}^k(\nu O_F)^{-j}T^j .
\]
It evaluates integrally at every \(b\in\nu\). At each embedding use the squared norm \(\sum_{j=0}^k |z_j|^2(j+a)!/j!\) for a polynomial written as \(\sum_j z_j L_j^{(a)}(sT/B)\). Here \(L_j^{(a)}\) is the associated Laguerre polynomial. These rational changes of basis give an exactly computable rational Gram on \(M\) after taking the normalized trace. The leading coefficient of \(L_j^{(a)}(x)\) is \((-1)^j/j!\). Triangular change of basis and the coefficient-ideal norms give
\[
 \operatorname{nd}(M)=\left(\frac{B}{s\kappa}\right)^{k/2}
                 \left(\prod_{j=0}^k j!(j+a)!\right)^{1/(2(k+1))}.
\]

For \(x\ge0\) the needed estimate is
\[
      e^{-x/2}x^{a/2}\sqrt{\frac{j!}{(j+a)!}}\,|L_j^{(a)}(x)|\le1 .
\]
For a direct proof, the monomials \(z^j/\sqrt{j!}\) are orthonormal for the complex Gaussian measure \(e^{-|z|^2}dz/\pi\), with \(dz\) planar area. The map \(f(z)\mapsto e^{-|v|^2/2+\bar v z} f(z-v)\) preserves that norm by translation. Its matrix coefficient between the normalized monomials of degrees \(j\) and \(j+a\) is
\[
       e^{-|v|^2/2}\bar v^{\,a}\sqrt{j!/(j+a)!}\,L_j^{(a)}(|v|^2)
\]
by expanding the exponential and the binomial. Cauchy–Schwarz bounds it by one. The case \(a=0\) is the usual Laguerre inequality. [NIST DLMF, equation 18.14.8](https://dlmf.nist.gov/18.14.E8)

Consequently the evaluation norm at \(b_\sigma=\sigma b>0\) is at most \(\sqrt{k+1}\exp(s b_\sigma/(2B))(s b_\sigma/B)^{-a/2}\). Its geometric mean uses both \(\mathrm{av}(b)\le B\) and \(N(b)^{1/d}\ge\kappa\). The squared left side of the evaluation lemma is bounded by
\[
       (k+1)e^s(c/s)^{k+a}
                  \left(\prod_{j=0}^k j!(j+a)!\right)^{1/(k+1)}.       \tag{1}
\]
When (1) is less than one, take any nonzero polynomial from the computed first term, factor it over \(F\), and test its linear roots for membership in \(H,\nu\), strict total positivity and the mean bound. Every eligible \(b\) is a root. This gives at most \(k\) such scalars. Gram scaling to clear denominators leaves the filtration unchanged. Ideal arithmetic, the exact Gram, polynomial factoring over the given field and the filters have polynomial bit cost for fixed \(k,a\).

To see the range, take \(a=uk\) along multiples of the denominator of a fixed positive rational \(u\). Stirling's formula and a Riemann sum give the limit of the logarithm of (1) divided by \(k\) as
\[
 (1+u)\log\frac{c}{1+u}+
       \int_0^1 \big[t\log t+(t+u)\log(t+u)\big]\,dt
       =(1+u)\log\frac{c}{\sqrt e\,(1+u)^{(1-u)/2}u^{u^2/(2(1+u))}} .
\]
Taking \(u=1/3\) gives \(c_0\). Thus a fixed sufficiently large \(k\) suffices. At \(c=3/2\) one may take \(k=96,a=32\). At \(c=17/10\) one may take \(k=768,a=256\). Both inequalities are verifiable by replacing \(e\) by the rational upper bound \(68/25\) and raising (1) to \(k+1\). This determinant calculation is related to the classical use of trace, discriminant and constant-term bounds for positive algebraic integers. Here the computed filtration supplies a polynomial for the specific fractional ideal. [Schur and Siegel trace bounds](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BEBE7F6E20EE64EA8E30980A4EF72F71/S0004972714000537a.pdf)

## From the scalar to all shortest vectors

The input action identifies the rational space with \(K\) and the integer lattice with a fractional ideal \(I\). The metric has squared length \(\mathrm{av}_{K^+}(\alpha x\bar x)\) for a computable totally positive \(\alpha\). These data follow by rational linear algebra using the powers of the action on any nonzero vector and the trace pairing. The ideal of Hermitian values is \(\nu=\alpha N_{K/K^+}(I)\) by localization, and \(\kappa=(\det G)^{1/n}=g\) by taking covolumes in the coefficient metric. Apply the scalar search to \(\nu\). For each retained \(b\), set \(h=b/\alpha\) and \(X_0=N_{K^+}((b)/\nu)\). Then \(X_0^{2/n}\le B/g\le c\).

At \(c=17/10\) the cubic Frobenius decoder applies with \(\gamma=51/50\), since \(3X_0^{-4/n}\ge3/c^2>51/50\). The single residue it computes determines all possible principal ideals of solutions. Prescribed-generator tests recover all the corresponding words. For the full range \(c<c_0\), the dyadic recursion applies since \(c_0<2\). It also starts from \(I,h\) alone. Filter the returned words in the original metric. This proves the theorem. [Cubic Frobenius reconstruction](FROBENIUS_NORM_COMPLETION.md) · [Dyadic prescribed-norm recursion](DYADIC_NORM_COMPLETION.md)

The threshold is a hypothesis on the original input. Among canonical unimodular rank-one classes, \(g=1\) and almost every class has squared minimum at least \(c_1 n\) for an absolute \(c_1>0\). Those inputs remain outside the theorem. [Metric-uniform class bound](IDEAL_CLASS_MINIMUM.md)

## An exact minimum above a ratio of 1.7

Take \(n=64,\ p=43050881,\ r=3^{(p-1)/128}\bmod p\), and \(P=(p,\zeta_{128}-r)\). Set \(w=(2+\zeta_{128})/3,\ I=wP^{-1},\ \alpha=p/(w\bar w)\). The computed Gram is integral with determinant \(p^{62}\), which also proves that its entries have greatest common divisor one. The exact squared minimum is \(p\), so \(\mu/g=p^{1/32}=1.732056038\ldots\).

For the prescribed value \(h=w\bar w\), the cubic guaranteed radius is below one for every \(\gamma>1\). The dyadic computation checks the residue congruence on all 64 basis elements. Exact centered enumeration finds two possible \(y\)'s. Each gives a half-degree line containing 64 original words, together exactly the 128 signed rotations of \(w\). [Dyadic reconstruction replay](../code/experiments/dyadic_norm_completion.gp)

An independent minimum certificate uses the coefficient isometry \(x\mapsto x/w\) into \(P^{-1}\) with squared metric scaled by \(p\). Modulo \(O_K\), the numerator of a coset representative has the form \(j(1,r^{-1},\ldots,r^{-63})\bmod p\). This follows by reducing \((\zeta_{128}-r)p\,v\) modulo \(p\) for \(v\in P^{-1}\), and the quotient has order \(p\). Signed rotations preserve the energy. The replay visits all 336335 nonzero coset orbits and minimizes the coefficient distance in each by centered residues. The least squared distance outside \(O_K\), before scaling, is \(5192956339225295/1853378354876161>1\). Inside \(O_K\) the unit shell consists of the 128 signed monomials.

The same replay bounds the logarithm of (1) by \(-7.807\) at \(c=3/2,\ k=96\), by \(-5.098\) at \(c=17/10,\ k=768\), and by \(-4.730\) at the degree-64 example's ratio with \(k=24576\). It uses directed rounding for those inequalities and exact integers for the minimum. The finite computations use classical arithmetic. The asymptotic scalar search invokes the published quantum filtration. [Determinant and full-shell certificates](../code/experiments/trace_bound_certificates.py)

Extending \(I,\alpha\) to any larger dyadic cyclotomic field preserves the ratio. If \(n=64t\), the larger ring is the direct sum of \(t\) translates of the degree-64 ring, by \(1,\zeta_{2n},\ldots,\zeta_{2n}^{t-1}\). The summands of the extended ideal are orthogonal for the normalized trace metric by relative trace. Thus both \(\mu\) and \(g\) agree with the degree-64 values, and the extended unit shell gives \(2n\) minimizers.
