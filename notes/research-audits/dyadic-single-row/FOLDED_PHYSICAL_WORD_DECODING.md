# One folded polynomial recovers physical words on a dyadic ideal

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), \(n\ge4\) dyadic, \(\sigma(\zeta)=\zeta^5\), and \(f=n/2=\operatorname{ord}(\sigma)\). Give a fractional ideal \(I\) the energy \(q(x)=\operatorname{av}_\tau \tau(\alpha)|\tau x|^2\), with \(\alpha\in K^+\) totally positive. In normalized coefficient coordinates its squared determinant scale is \(g=(NI)^{2/n}\operatorname{GM}(\alpha)=(\det G)^{1/n}\). Any written unary input gives this chart by rational linear algebra on the rotations of one nonzero vector. Write \(Z(x)=(x,\sigma x,\ldots,\sigma^{b-1}x)\) for \(1\le b\le f\).

**Physical root lemma.** Given a nonzero \(H\in K[T_0,\ldots,T_{b-1}]\) of total degree at most \(k\ge1\) and a rational cap \(B>0\), one can list exactly all \(x\in I\) with \(q(x)\le B\) and \(H(Z(x))=0\). When \(B/g,k\le n^{O(1)}\) and \(b=O(\log n)\), the zero-error expected quantum cost is \(n^{O(\log n)}\operatorname{poly}(\text{written bits})\). One equation suffices even when its complex zero set is a hypersurface. A named saturated field line of a higher-rank input also gives a unary problem. Acquiring that line has a separate cost.

## The auxiliary place and physical completion

Choose a prime \(P\equiv5\bmod 2n\) with \(P>\max(k,9B/g,5)\). Round the threshold up to an integer \(U\) by exact comparisons of \(n\)-th powers. Take the first integer \(a>U\) congruent to 5 modulo \(2n\), and the first power of two \(M>\max(a,2n)\). The class \(a\bmod M\) is primitive and its least positive representative exceeds \(U\). Scan it using primality tests. Linnik's theorem bounds the prime and the search time by a polynomial in the numerical \(n+k+B/g\). In a unary first-minimum search a rational upper rounding of \(ng\) suffices by Minkowski. [Xylouris, *On the least prime in an arithmetic progression*](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/150/1/83078/on-the-least-prime-in-an-arithmetic-progression-and-estimates-for-the-zeros-of-dirichlet-l-functions)

Factor \(X^n+1\bmod P\) and choose either prime \(\mathfrak q\mid P\). Its residue degree is \(f\), and its Frobenius is exactly \(\sigma\). Select \(v\in I\setminus\mathfrak q I\) by testing the written basis. It generates \(I\) locally. In \(H\) substitute \(T_j\leftarrow(\sigma^jv)T_j\). Divide all resulting coefficients by \(P^a\), where \(a\) is their least finite \(\mathfrak q\)-valuation. This prime is unramified, so the reduction \(H_0\) is nonzero. Form the ordinary polynomial over \(\mathbb F_{P^f}\)
\[
                  h(T)=H_0(T,T^P,\ldots,T^{P^{b-1}}).
\]
Distinct monomials have distinct exponents by base-\(P\) expansion since every individual degree is \(<P\). Thus \(h\ne0\) and \(\deg h\le kP^{b-1}<P^f\). A relation \(T_1-T_0^P\) is excluded by the degree choice. Each physical solution gives a root \(t=(x/v)\bmod\mathfrak q\), since \(\sigma\) fixes \(\mathfrak q\) and induces Frobenius on this residue field. Factor \(\gcd(h,T^{P^f}-T)\), computing the second operand modulo \(h\) by powering. This gives the distinct residue roots even when \(h\) is inseparable; a nonzero constant gives none.

Lift each root to \(u\in I\) by the isomorphism \(I/\mathfrak q I\to\mathbb F_{P^f}\), \(x\mapsto x/v\). The unary module \(\mathfrak q I\) has minimum normalized determinant in length units \(\sqrt{Pg}\): its filtration is invariant under the mark, hence has only one term. Apply Theorem B(a) at \(\gamma=3\) to the target \(-u\) in this module. Its guaranteed radius exceeds \(\sqrt B\), and its list has at most one point. Add \(u\) back and test the original equation, ideal and cap. This proves completeness. Finite-field factoring has zero-error expected polynomial cost in its expanded representations; the number of residue trials is at most \(kP^{b-1}\). The auxiliary prime can divide written denominators because both normalizations are local. [Theorem B(a)](../../research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean#L410)

## A sufficient interpolation certificate in the original energy

Take a completely split odd prime \(p\) and distinct sites \(\mathfrak p_i\mid p\). Write \(I_j=\sigma^j I\). Choose local ideal generators to give coordinates on each \(I_j/\mathfrak p_i I_j\). At site \(i\) assign a nonnegative integral multiplicity \(e_i(a)\) to each tuple \(a\in\mathbb F_p^b\), using these coordinates on the same \(Z(x)\). Define \(S(x)=\sum_i e_i(Z(x)\bmod\mathfrak p_i)\). Windows may overlap. A site without constraints has zero multiplicities.

For a multi-index \(\nu\) of weight \(j=|\nu|\le k\), put \(C_\nu=k!/[(k-j)!\prod_a\nu_a!]\), and \(D=\binom{k+b}{b}\). Start with the rank-\(D\) coefficient module
\[
 M_0=\bigoplus_{|\nu|\le k}\left(\prod_{a=0}^{b-1} I_a^{-\nu_a}\right) T^\nu.
\]
At place \(\tau\), equip its \(\nu\)-th coefficient with squared weight \((bB)^j/[C_\nu\prod_a\tau(\sigma^a\alpha)^{\nu_a}]\). This gives a rational Gram by normalized trace. Multinomial expansion gives exact squared evaluation norm at \(Z(x)\)
\[
 \left(1+\frac{1}{bB}\sum_{a=0}^{b-1}\tau(\sigma^a\alpha)
                  |\tau(\sigma^a x)|^2\right)^k.
\]
Its geometric mean over embeddings is at most \(2^k\) for \(q(x)\le B\). The sum of any fixed coordinate exponent over all monomials, including the homogenizing coordinate, is \(kD/(b+1)\). The normalized determinant of \(M_0\), in length units, is therefore
\[
 d_0=\left(\prod_{|\nu|\le k}C_\nu\right)^{-1/(2D)}
                (bB/g)^{bk/[2(b+1)]}.
\]

At each site normalize the polynomial variables by the local ideal generators. Expand at any local integral lift of a tuple \(a\). Require its Taylor coefficient of multi-order \(\lambda\) to lie in \(\mathfrak p_i^{(e_i(a)-|\lambda|)_+}\). These are Hasse coefficients and require no factorial inversion. Taylor expansion proves evaluation valuation at least \(e_i(a)\) on a hit. Compute the resulting finite-index coefficient module \(M\subset M_0\) and ordinary index \(\Delta\) by HNF. A sufficient upper bound is
\[
                \Delta\le p^{\sum_{i,a}\binom{e_i(a)+b}{b+1}}.
\]
Indeed the number of derivatives of multi-order \(t\) is \(\binom{t+b-1}{b-1}\), each imposing at most \(e_i(a)-t\) digits for \(t<e_i(a)\). Correlations between tuples can greatly decrease the actual index.

For integral \(S_0\), test
\[
                   2^{k/2}d_0\,\Delta^{1/(nD)} < p^{S_0/n}.       \tag{1}
\]
An integer power clears all radicals. Under (1), every polynomial in the first term of the canonical filtration of \(M\) vanishes on every word through \(B\) of score at least \(S_0\). Indeed this term is semistable of normalized determinant at most \(d_0\Delta^{1/(nD)}\). If evaluation on it were nonzero, its saturated kernel would give a rank-one quotient of normalized determinant at most that same bound, by semistability and covolume multiplicativity. At each embedding the map on the quotient metric has operator norm at most the evaluation norm on \(M_0\). The geometric mean of those norms is at most \(2^{k/2}\). Yet the image is a nonzero integral ideal contained in \(\prod_i\mathfrak p_i^{e_i(Z(x))}\) and has normalized determinant at least \(p^{S_0/n}\) in the coefficient metric, contradicting (1).

Compute the certified filtration and choose any nonzero polynomial in its first term. The physical root lemma followed by exact score testing recovers the entire specified list. If (1) fails, this sufficient test is inconclusive. The constraints cost polynomial time in their expanded dimensions, multiplicities and coefficient heights. The filtration has zero-error expected cost
\[
     2^{O((D^2\log(2n)+D^4)^2)}\operatorname{poly}(\text{expanded written bits}).
\]
In particular fixed \(k,b\) and polynomial-size tables give strict \(n^{O(\log n)}\) time times a written-bit polynomial when \(B/g\) is polynomial. For growing parameters the displayed rank dependence, table size and \(kP^{b-1}\) root cost must each be included. [Filtration algorithm](../../research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean#L385) · [Rank dependence](../../research_sources/formal-math/lattices/PaperDefs/P01/Notions.lean#L53)

## Pricing the joint projections

For ordinary source coordinates \(w\in\mathbb Z^n\), take integral rows \(A_i\in\mathbb Z^{b\times n}\) reducing to the local symbol map at site \(i\). The residues are independent when the \(b\) component sites are distinct, so the rows have full real rank. Put
\[
 S_i=(A_iG^{-1}A_i^{\mathsf T})^{-1},\qquad
 d_i(a)=\min_{z\in a+p\mathbb Z^b} z^{\mathsf T}S_i z .
\]
This is exact \(b\)-dimensional CVP on each of \(p^b\) tuples. Given nonnegative rational weights with \(\sum_i\lambda_i A_i^{\mathsf T}S_iA_i\preceq G\), the projection inequality gives \(\sum_i\lambda_i d_i(A_iw\bmod p)\le q(w)\). Repeated physical sites require no independence assumption. The matrix inequality is checkable by rational arithmetic. For rational \(c_i,t\) with \(t>0\), set
\[
           e_i(a)=\max\{0,\lceil t(c_i-\lambda_i d_i(a))\rceil\}.
\]
Every word through \(B\) attains score at least \(\lceil t(\sum_i c_i-B)\rceil\). If this score passes (1), the algorithm recovers the entire original ball using input-computed data. A different score can cover just one minimum. The projected costs depend on the actual integral lifts.

A joint condition can have full scalar marginals and small interpolation index. For \(b=2\), suppose the permissible tuples at a site are the union of \(s\le k<p\) parallel lines \(a_2-u a_1=c_h\), with \(u\ne0\) and the \(c_h\) distinct. Both coordinate projections are all of \(\mathbb F_p\). At multiplicity one the restricted tuples impose precisely \(D-\binom{k-s+2}{2}\) independent congruences. In affine coordinates \(X=a_1,Y=a_2-u a_1\), restricting to a line gives an \(X\)-polynomial of degree \(<p\). Vanishing on all \(s\) lines means divisibility by \(\prod_h(Y-c_h)\). The unrestricted two-coordinate table would impose \(D\) congruences. For \(s\ge2\) the affordable tuples already span the entire affine plane. This compares exact local prices. A guarantee that sufficiently strong joint restrictions can be acquired on every unary input remains open.

The reduction at the auxiliary place follows the folded Reed–Solomon Frobenius root step. Here each residue root specifies a physical ideal coset with a proved decoding radius. Cohn–Heninger use number-field ideal divisibility to recover small polynomial roots. The earlier native folded-window test uses a linear annihilator and a Moore-rank cut, and the real-ideal Hermite calculation prices Taylor constraints on a scalar. The present completion applies to one nonlinear equation on the physical Galois tuple. [Guruswami–Rudra](https://arxiv.org/abs/cs/0511072) · [Frobenius specialization, §2.1](https://arxiv.org/pdf/1106.0436#page=5) · [Cohn–Heninger](https://arxiv.org/abs/1008.1284) · [Native folded windows](../../FOLDED_RESIDUE_WINDOWS.md) · [Real-ideal interpolation](LOCAL_HERMITE_CAPACITY_AUDIT.md)
