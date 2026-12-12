# Denominator ideals of affordable Hermitian profiles

Alexander Kolpakov

Let \(n\ge 8\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), \(F=K^+\), and \(\tau(\zeta)=-\zeta\). Write \(E=F^\tau\) and \(m=[E:\mathbb Q]=n/4\). Give the ideal \(I=J/\bar J\) the coefficient squared norm \(q(x)=\operatorname{av}_F(x\bar x)\). Count ordinary ideal classes uniformly in \(\mathcal H=(1-\mathrm{conj})\mathrm{Cl}(K)\).

**Theorem.** Outside an \(e^{-\Omega(n)}\) fraction of \(\mathcal H\), every \(0\ne x\in I\) with \(q(x)\le n\), including every shortest vector, satisfies
\[
 N_K\!\left(\operatorname{den}_F(h/\tau h)R\right)
       \ge n^{n/3}e^{-O(n)},\qquad h=x\bar x .
\]
Here \(\operatorname{den}_F\) denotes the denominator of the reduced fractional principal ideal. For the same classes, every such denominator has a prime divisor above a rational prime \(p>n^{4/3}\) with \(p\equiv\pm1\bmod 2n\).

A sharper count using the covering radius of stable lattices raises the full-field norm bound to \(n^{n/2}e^{-O(n)}\). The proof below gives the elementary bound and the arithmetic of the ratio ideal. [Stable-lattice proof](SHORTEST_PROFILE_TWISTED_BOX_COUNT.md) · [Independent elementary count](PROFILE_RATIO_DENOMINATOR_AUDIT.md)

The existing ratio-to-sum procedure uses a known principal profile ideal to build its ratio ideal. On a general input, if \(h=\alpha x\bar x\) and \(A_x=(x)I^{-1}\), then \((h)R=(\alpha I\bar I)A_x\bar A_x\). The input supplies the first factor. The second factor affects the ratio even when the first is \(R\). Bounds on \(A_x/\tau A_x\) allow cancellation after multiplication by its complex conjugate. Earlier counts of \(h\tau h\) concern the folded product. [Ratio-to-sum procedure](../../RATIO_TO_SUM_FILTER_ACQUISITION.md) · [Word cofactors](../../ASYMMETRIC_COFACTOR_PHASE_COMPLETION.md) · [Folded product](../../FOLDED_MINIMUM_CLASS_BOUND.md)

## How many classes can share a ratio ideal?

Fix the literal ideal \(D=(h/\tau h)\) in \(F\), and write \(D=P/B\) in lowest terms. Then \(P=\tau B\) and \(H=N_FP=N_FB\le n^{2m}\), since \(P\mid(h)\) and \(\operatorname{av}_F h\le n\). We show that at most
\[
                    e^{O(n)}n^{n/8}H^{-1/4}                         \tag{1}
\]
ordinary classes in the ensemble have a word realizing \(D\) through this cap.

Put \(A=(h)\). The ideal \(A/P\) is \(\tau\)-invariant. Its two valuations at split primes agree. At inert primes it descends directly. The unique dyadic prime \(\mathfrak P_2\) has ramification index two over its contraction \(\mathfrak p_2\) in \(E\). Hence there is an integral ideal \(C\) of \(E\) with
\[
 A=P(CO_F)\mathfrak P_2^{e},\qquad
 (u)=N_{F/E}(P)C^2\mathfrak p_2^{e},\qquad
 u=h\tau h,\quad e\in\{0,1\}.
\]
Fix a parity with at least one realization. Take \(t=u_*\) and \(C_*\) from one such realization. Then \((u/t)=(C/C_*)^2\). Since \(E\) has odd class number, \(C/C_*\) is principal. The remaining totally positive unit after dividing \(u/t\) by the square of a generator is a square of a unit in this real dyadic field. Thus \(u=t z^2\) for \(z\in C_*^{-1}\) with \((z)C_*=C\). The reference is needed only for counting. [Odd class number](https://doi.org/10.1017/S0027763000024119) · [Unit signatures, Proposition 6.1](https://link.springer.com/article/10.1007/s13163-026-00582-8)

## Counting the twisted real ideal uniformly in its shape

Embed \(C_*^{-1}\) by the real embeddings of \(E\) and scale coordinate \(\sigma\) by \(\sqrt{\sigma t}\). The resulting lattice \(\Lambda\), in unnormalized Euclidean coordinates, has covolume
\[
 \det\Lambda=\sqrt{|\Delta_E|}\,\frac{\sqrt{N_E t}}{N_E C_*}
            =\sqrt{|\Delta_E|}\sqrt{2^e H},
 \qquad |\Delta_E|=(2m)^m/2 .
\]
For \(v=(\sqrt{\sigma t}\,\sigma z)_\sigma\), write \(L(v)=m^{-1}\sum_\sigma |v_\sigma|\). Each relevant \(v\) satisfies \(L(v)=\operatorname{av}_E\sqrt{h\tau h}\le \operatorname{av}_F h\le n\). The signs in these coordinates come from one field element \(z\).

Put \(a=H^{1/(2m)}\in[1,n]\) and \(T=\sqrt{na}\). If every nonzero \(v\in\Lambda\) has \(L(v)>T\), disjoint \(L\)-balls of radius \(T/2\) centered at points through radius \(n\) give at most \((1+2n/T)^m\le(3\sqrt{n/a})^m\) points.

Otherwise fix \(0\ne y\in\Lambda\) with \(L(y)\le T\). Coordinatewise multiplication makes \(yO_E\) a full-rank sublattice of \(\Lambda\). An integral basis of \(O_E\) is \(1,\xi^j+\xi^{-j}\) for \(1\le j<m\), where \(\xi\) has order \(4m\). Indeed these are monic integral polynomials of consecutive degrees in \(\xi+\xi^{-1}\). Each coordinate of a basis element has absolute value at most two. Sample a point \(v\) of the centered fundamental cell of \(yO_E\) with independent uniform coefficients in \([-1/2,1/2)\). Applying the variance bound in each coordinate and averaging gives
\[
 \mathbb E L(v)\le \sqrt{(4m-3)/12}\,L(y)\le \sqrt m\,T .
\]
At least half of the cell has \(L\)-radius at most \(2\sqrt m\,T\). Within each coset of \(yO_E\) the translates of this part at points through \(n\) are disjoint up to boundary. Summing over cosets cancels the index and gives
\[
 \#\{v\in\Lambda:L(v)\le n\}
 \le \frac{2\,\operatorname{vol}\{L\le n+2\sqrt m T\}}{\det\Lambda}
 \le \left(C_0\,\frac{n/\sqrt m+T}{a}\right)^m
 \le (C_1\sqrt{n/a})^m .
\]
Here the volume at radius \(U\) is \(2^m(mU)^m/m!\) and \(m=n/4\). This proves the count without any procedure for finding the auxiliary vector \(y\).

Together \(u,D\) determine the ideal \(A\) by \(A^2=(u)O_F D\). Its generators can have different profiles. For the canonical metric, \(A_x\bar A_x=AR\), with \(A_x=(x)I^{-1}\) integral and of class \([I]^{-1}\). The integral divisors of \(AR\) therefore cover all possible input classes for this \(A\). Since \(N_K(AR)\le n^n\), each odd prime ideal has norm at least \(2n+1\), and only one prime lies over two, there are \(e^{O(n)}\) such divisors. Accounting for the two parities proves (1), as \((\sqrt{n/a})^m=n^{n/8}H^{-1/4}\). [Class size, canonical minimum cap and divisor count](../../IDEAL_CLASS_MINIMUM.md)

## Summing over denominators

Each \(B\) determines \(D=\tau B/B\). At \(s=1+1/\log n\) one has \(\zeta_F(s)\le e^{O(\log n)}\). Indeed every odd prime-ideal norm power in the logarithmic Euler product is a rational prime power congruent to \(\pm1\bmod 2n\). At most \([F:\mathbb Q]\) terms have any specified odd prime-power value. Bounding their reciprocal-power sum by the sum along both progressions gives \(O(n\,n^{-s}\zeta(s))=O(\log n)\) in the logarithm. The single dyadic factor is bounded. For \(1\le X\le n^{2m}\) it follows that
\[
 \sum_{N_FB\le X}(N_FB)^{-1/4}
 \le X^{s-1/4}\zeta_F(s)\le e^{O(n)}X^{3/4}.
\]
The ensemble has at least \(n^{n/4}e^{-O(n)}\) classes. Dividing the sum of (1) by this size bounds the exceptional fraction by \(e^{O(n)}n^{-n/8}X^{3/4}\). Taking \(X=n^{n/6}e^{-Cn}\) for sufficiently large absolute \(C\) proves the norm claim, since the absolute norm squares upon extension from \(F\) to \(K\). Using (1) directly shows that any input-independent list covering a constant fraction of classes through this cap must contain \(n^{n/8}e^{-O(n)}\) ratio ideals.

For the prime claim, \(P\) and \(\tau P\) are coprime. A nontrivial subgroup of the cyclic 2-group \(\operatorname{Gal}(F/\mathbb Q)\) contains its unique involution \(\tau\). Hence each prime supporting \(P\) has trivial decomposition group and its rational prime satisfies \(p\equiv\pm1\bmod 2n\). The dyadic prime cannot occur. For \(Y\ge2n\), the sum of \(H^{-1/4}\) over denominators supported above \(p\le Y\) is at most
\[
 \prod_{\substack{p\le Y\\p\equiv\pm1\bmod 2n}}
 (1-p^{-1/4})^{-n/2}\le \exp(O(Y^{3/4})) .
\]
The bound sums \((2nk-1)^{-1/4}\) along the progressions and allows arbitrary multiplicities. Setting \(Y=n^{4/3}\) in (1) leaves an exceptional fraction at most \(e^{O(n)}n^{-n/8}\).

The estimate rules out choosing the missing ratio ideal from a small input-independent list or restricting it to small normalized denominator. Large norms still have short binary descriptions. An algorithm using the full marked Gram matrix to select a large denominator for the particular input could evade both counts. The cost of making that selection and then reconstructing a shortest vector remains open. [Reconstruction costs with a supplied guide](PROFILE_GUIDE_ACQUISITION_AUDIT.md)

## Exact arithmetic check in degree eight

Write \(s=\zeta_{16}+\zeta_{16}^{-1}\), \(a=s^2-2=\sqrt2\), \(h=|2+\zeta_{16}|^2=5+2s\). Its mean is five. The reduced denominator in \(F\) has norm \(257\), giving norm \(66049\) in \(K\). Multiplication of \(h\) by \((1+s)^2\) changes the ratio element while preserving its ideal. Multiplication by nine changes the profile ideal while preserving the ratio ideal. Multiplication by \(2+s\) switches the dyadic parity and multiplies the folded profile by \(2-a\), of norm two in \(E\). An exact PARI/GP check verifies all these identities and recovers \((h)^2\) from its folded norm and ratio ideal. [Replay](../../../code/research-audits/dyadic-single-row/check_profile_ratio_ideals.gp)

## A completely split prime of odd valuation

For an integral ideal \(P\) of \(F\), write \(P=S T^2\) with \(S\) squarefree. Thus \(S\) retains just the primes occurring to odd valuation. For the reduced numerator \(P\) above, put \(H_0=N_FS\).

**Theorem.** There are absolute constants \(c,C>0\) such that, outside an \(e^{-\Omega(n)}\) fraction of the canonical classes, every nonzero word through squared energy \(n\) satisfies
\[
       H_0\ge n^{n/4}e^{-Cn}.
\]
In addition, some rational prime \(p>c n^2\) with \(p\equiv1\bmod 2n\) lies under a prime in \(S\). The same statements hold for the squarefree odd-valuation part of the reduced denominator, which is \(\tau S\). Its extension to \(K\) has absolute norm \(H_0^2\ge n^{n/2}e^{-O(n)}\).

**Removing all even exponents.** As shown above, every rational prime supporting \(P\) is \(1\) or \(-1\bmod 2n\) and splits completely in \(F\). In the latter case it has relative residue degree two in \(K/F\). The unique prime upstairs over the chosen site of \(F\) is fixed by complex conjugation. Its valuation in \((h)R=A_x\bar A_x\) is even. The same is true for \((\tau h)\), so the corresponding positive difference in \(P\) is even. Therefore every prime in \(S\) lies above a rational prime splitting completely in \(K\). No bounds on exponents or on the sizes of primes in \(T\) are required.

Keep only \(S\) and the dyadic parity \(e\). With \(u=h\tau h\) the ideal equations now take the form
\[
  (h)=S T^2(CO_F)\mathfrak P_2^e,\qquad
  (u)=N_{F/E}(S)(C')^2\mathfrak p_2^e,\qquad
  C'=C\,N_{F/E}(T).
\]
Fix one actual realization \(t=u_*\) with \(C'_*\). The same odd-class-number and unit-signature argument gives \(u=t z^2\), \((z)C'_* = C'\). The twisted real ideal is now \(\sqrt{t}\,(C'_*)^{-1}\) in embedding coordinates. Its normalized geometric scale is \(A=(2^e H_0)^{1/(2m)}\), and the mean absolute coordinate is at most \(n\). The count for twisted real ideals applies uniformly over all ideal shapes and positive diagonal twists. [Covering proof, equation (2)](SHORTEST_PROFILE_TWISTED_BOX_COUNT.md) It bounds the number of candidates by \([C_1(1+n/(\sqrt m\,A))]^m\), hence by
\[
        e^{O(n)}\big(1+n^{m/2}H_0^{-1/2}\big),\qquad m=n/4. \tag{2}
\]

For each \(u,S,e\), the ideal \(C'\) is uniquely determined and \(N_E C'\le n^m\). At an odd prime \(\mathfrak q\) of \(E\) of exponent \(j\) in \(C'\), the exponent in \(C\) and the exponents in \(T\) above it satisfy
\[
 v_{\mathfrak q}(C)+
 \sum_{\mathfrak Q\mid\mathfrak q} f(\mathfrak Q/\mathfrak q)\,
              v_{\mathfrak Q}(T)=j .
\]
There are at most two primes in the sum, and so at most \(\binom{j+2}{2}\le3^j\) assignments: choose the exponents in \(T\), then the exponent in \(C\) is fixed. At the dyadic prime \(T\) is trivial. Every odd prime in \(E=\mathbb Q(\zeta_{4m})^+\) has norm at least \(4m-1\), so the sum of the odd exponents is \(O(n)\). Thus only \(e^{O(n)}\) ideals \((h)\) are possible after \(u,S,e\) are fixed. Each covers at most \(e^{O(n)}\) classes by the divisor argument above. Consequently (2), with an absolute change to its \(O(n)\), bounds **all classes for a fixed \(S\)**, even though \(T\) and \(C\) could vary with the class and word.

The same bound applies if only \(N_{F/E}(S)\) is fixed. Each of its sites is split in \(F/E\), and \(S,\tau S\) are coprime. Thus each site occurs once in the relative norm and permits at most two orientations in \(S\). The norm cap \(H_0\le n^{2m}\) bounds the number of such sites by \(O(n)\).

**Norm and rational prime size.** Summing (2) over \(H_0\le X\le n^{2m}\) using \(\zeta_F(1+1/\log n)\) as above gives at most \(e^{O(n)}(X+n^{m/2}\sqrt X)\) classes. Take \(X=n^m e^{-Cn}\) with sufficiently large \(C\) and compare with \(|\mathcal H|\ge n^m e^{-O(n)}\).

To bound the classes having a word for which all rational primes in \(S\) are at most \(Y\), define
\[
 Z_Y(s)=\prod_{\substack{p\le Y\\p\equiv1\bmod 2n}}(1-p^{-s})^{-2m}.
\]
This upper-bounds the weighted sum over the possible \(S\) by allowing arbitrary multiplicities and all sites above each \(p\). Uniformly for \(2/5\le s\le1/2\) and \(Y\ge2n\),
\[
 \log Z_Y(s)\le C_2 n\sum_{1\le j\le Y/(2n)}(2nj+1)^{-s}
           \le C_3 Y^{1-s}.
\]
For \(Y=c n^2\), the inverse-square-root term in (2) therefore contributes at most \(n^{m/2}e^{O(n)}\). For the constant term, take \(s=1/2-K/\log n\) with a fixed positive \(K\), and use \(H_0\le n^{2m}\). The number of possible \(S\) is at most
\[
 (n^{2m})^s Z_Y(s)
 \le n^m\exp\!\left(-2Km+C_3\sqrt c\, e^{2K}n\right)
 \quad(0<c<1)
\]
for all sufficiently large \(n\). Choose \(K\) sufficiently large to cover the absolute exponential factors in (2) and in the class count, then choose \(c\) sufficiently small. The exceptional proportion is \(e^{-\Omega(n)}\). This argument uses the full arithmetic progression as an upper bound and requires no lower bound for primes in that progression.
