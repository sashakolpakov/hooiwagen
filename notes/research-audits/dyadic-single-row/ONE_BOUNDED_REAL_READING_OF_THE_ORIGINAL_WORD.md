# One bounded real reading of the original word

On every fixed-rank marked cyclotomic lattice one can construct a quotient of two explicit quadratic readings with the following property. It lies in the real interval \([-1,1]\) at every embedding. Given its residue at one place over 5 for a shortest word, one can recover an original shortest word. At logarithmic precision, completion takes bounded-error quantum quasipolynomial time. At a higher precision of polynomial bit length, completion takes deterministic polynomial time, also on false labels. The construction uses the original rational Gram and works on nonfree modules.

The two choices of precision give different readings and different residue labels. The label is additional information in both statements. A quasipolynomial-size list computed from the input suffices when one of its labels is attained at a minimum. The algorithm can inspect every label, retaining only actual source words and comparing their original grades.

## Packing at a prime above 5

Write \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), \(n\ge2\) dyadic and \(D=nr\). Take the least dyadic \(M\ge r\), \(K'=\mathbb Q(\eta)\), \(\eta^M=\zeta_{2n}\), and choose \(i=\eta^{nM/2}\). Put \(\pi=2+i\), \(P=\pi R\), \(P'=\pi O_{K'}\) and let \(\sigma(\eta)=\eta^5\). The order of 5 modulo \(2nM\) is \(nM/2\), including order one for \(2nM=4\). For instance \(v_2(5^{2^j}-1)=j+2\). Thus the two primes over 5 are conjugate, \(P'\) has residue degree \(nM/2\), and it is the unique prime over \(P\), of relative residue degree \(M\). The fixed field of \(\sigma\) in \(K'\) is \(\mathbb Q(i)\).

Construct \(R\)-linear functionals \(u_0,\ldots,u_{r-1}:L\to R\) whose reductions form a basis of the dual at \(P\). Compute the integral intertwiner lattice by integer linear algebra on the mark. Projectivity of \(L\) identifies the reduction of its dual with the full dual over \(R/P\), so a subset of an ordinary integral generating set supplies the basis by Gaussian elimination. The coordinate map \(u\) is an isomorphism locally at \(P\) and injective over \(K\). Set
\[
                         Y(x)=\sum_{j=0}^{r-1}\eta^j u_j(x).
\]
It is globally integral on \(L\) and injective. The powers \(1,\eta,\ldots,\eta^{M-1}\) are an integral \(R\)-basis of \(O_{K'}\), also a residue basis at \(P\). Consequently the induced packing \(L/P^a L\to O_{K'}/P'^a\) is injective for each \(a\). One can invert it on its image or reject by normal forms. The packed \(\sigma\) need not act on \(L\). This use of the extension only requires evaluation of \(Y\) and \(\sigma Y\) in \(K'\). [Original-coordinate packing and short readings](../../PRIMITIVE_PAIRED_FRAMES.md)

Take \(a\ge1\) and \(\lambda=\bar\pi^a\). For \(x\ne0\) write \(Y=Y(x)\) and define
\[
 F_a(x)=
 \frac{\lambda\,\sigma Y\,\bar Y+
             \bar\lambda\,\overline{\sigma Y}\,Y}
      {Y\bar Y+5^a(\sigma Y)\overline{\sigma Y}}.
 \tag{1}
\]
Its denominator is positive at every embedding. With \(z=\lambda\sigma Y/Y\), formula (1) is \((z+\bar z)/(1+z\bar z)\). This proves the archimedean bound. In fact \(\operatorname{GM}|z|=5^{a/2}\), so geometric-mean superadditivity on positive vectors gives
\[
               \operatorname{GM}|F_a(x)|\le
                         \frac{2\cdot5^{a/2}}{1+5^a}.
\]
The automorphism fixes \(P'\) and \(\bar P'\). The quotient \(\sigma Y/Y\) is a unit at both, even when \(Y\) has nonzero valuation there. Thus \(z\) is a unit at \(P'\), while \(\bar z\in P'^a O_{K',P'}\). In particular
\[
                         F_a(x)\equiv
                   \lambda\,\frac{\sigma Y(x)}{Y(x)}\pmod{P'^a}.
 \tag{2}
\]
This is a residue of the quotient in the local ring. Dividing the reductions of the two quadratics before cancelling their common valuation can fail. Equation (1) is invariant under scaling \(x\) by any nonzero Gaussian rational.

## Logarithmic precision and all words at the original cap

Let \(s\) be the first squared normalized determinant of the source and \(B=Ds\), so \(\mu(L)\le B\). Take the least \(a\) with \(5^a>8D\). For a label \(b\) form \(d=b/\lambda\bmod P'^a\). Compute the kernel of \(\sigma v=dv\) in the additive quotient \(O_{K'}/P'^a\). A unit solution exists exactly when some generator of this kernel survives modulo \(P'\). The unit solutions, if any, are one translate of \((\mathbb Z/5^a)^\times\). Indeed their quotients are fixed units. An element fixed by \(\sigma\) reduces to \(\mathbb F_5\). Subtract an integer lifting that residue, divide by 5, and induct at the next lower precision. This proves that the entire fixed ring is \(\mathbb Z/5^a\), with its stated embedded copy. These computations use the actual linear automorphism modulo \(P'^a\).

There are at most \(4\cdot5^{a-1}=O(D)\) unit residues to unpack. Decode each resulting affine class of \(P^a L\) through grade \(B\). Multiplication by \(\pi^a\) scales the physical squared metric by \(5^a\), since \(i\) is an orthogonal complex structure. The first squared determinant of the difference lattice is \(5^a s>8B\). Each class has at most one answer at this cap by the triangle inequality and is within the range of fixed-rank arbitrary-target decoding. Filter by the actual source, grade and label. Every minimum is primitive at \(P\), since division by \(\pi\) of a divisible source word yields a shorter nonzero source word. [Marked arbitrary-target decoder and scales](HN_DECODING_INDEX.md)

The same list yields every matching word through \(B\). Divide a \(P\)-imprimitive word by its maximal power of \(\pi\) in \(L\). Its grade decreases and (1) is unchanged. From each primitive output generate its powers of \(\pi\) up to the cap. The exponent is at most \(\log_5 D\), since every nonzero word has squared length at least \(s\). All failed cases together cost bounded-error expected \(2^{O_r(\log^2(2n))}\operatorname{poly}(\beta)\) per list of at most \(2^{O_r(\log^2(2n))}\) labels of polynomial or quasipolynomial written size, charging the list input as well. Amplify over the entire list.

## Higher precision and classical recovery from one label

Here one may start with any positive written cap \(B\). For minimum search take the cheapest original basis vector as the incumbent. From the columns of \(Y\), compute a rational \(C\) with \(\operatorname{house}(Y(x))\le C\sqrt{q(x)}\) on the real source. For example bound each column's house by the sum of its absolute power-basis coefficients and use \(\|x\|_2^2\le\operatorname{Tr}(G^{-1})q(x)\) on original coordinates. Round the resulting upper bound outwards. Choose \(a\) with
\[
                         5^{a/2}>2^{D+1}BC^2 .
 \tag{3}
\]
The least positive such \(a\) has magnitude polynomial in the written input, including the cap. All arithmetic at this precision has polynomial bit cost. The label in this section is the one for **this** \(F_a\).

Given \(b\), intersect the congruence \(\sigma Y(x)-dY(x)\in P'^a\) with \(L\) by HNF, using an integral lift of \(d=b/\lambda\bmod P'^a\). Run ordinary \(3/4\)-LLL on this lattice in the original metric. Keep the prefix through the last squared Gram–Schmidt length at most \(B\). If no such index exists, the ball contains only zero. Otherwise every capped lattice point lies in the prefix and every prefix basis vector has grade at most \(2^D B\), by size reduction and the consecutive Gram–Schmidt inequality.

For two prefix vectors \(u,v\), the integral element
\[
                      Y(u)\sigma Y(v)-Y(v)\sigma Y(u)
\]
belongs to \(P'^a\). Its house is at most \(2^{D+1}BC^2\). A nonzero element of \(P'^a\) has house at least \(5^{a/2}\) by its absolute norm. Therefore all these determinants vanish. Ratios of nonzero packed prefix vectors lie in \(\operatorname{Fix}(\sigma)=\mathbb Q(i)\). Injectivity of \(Y\) bounds the ordinary rank of the prefix by two. All its nonzero vectors have the same exact reading (1). Minimize on its actual integral span, discard zero, and check the cap and supplied label on the answer. This finds the least matching grade through \(B\) and all its ties, or certifies absence. In particular points that satisfy the linear congruence only because of their valuation cannot give a false positive. This is the original-lattice last-prefix argument applied to the packed reading. [Projective residue descent](../../PROJECTIVE_RESIDUE_DESCENT.md)

## Reconstruction from a real interval at one embedding

An interval of polynomial **bit precision** at one named real embedding can also specify the reading of a capped word. Let \(N=nM,\ f=N/2\), and take \(Q\) to be an integer upper bound for \(\max(1,((1+5^a)C^2 B)^N)\). The absolute norm \(d\) of the denominator in (1) is a positive integer at most \(Q\), so \(dF_a(x)\) is integral. Its coefficients in the real basis \(b_1=1,\ b_{j+1}=\eta^j+\eta^{-j}\) for \(1\le j<f\) have absolute value at most \(d\). They are power-basis Fourier coefficients of an element with house at most \(d\). All the \(b_j\) have house at most two.

For explicit precision, write \(h=f+1\), choose an integer \(U\ge 2^{h} 5hQ\) of that bit order, and take a dyadic integer \(S>(8hUQ)^{f+1}\) with polynomial bit length. Suppose \(\widehat F\) differs from the chosen real embedding of the true reading by at most \(1/S\). Form the \(h\) integer rows \((e_j,\mathrm{round}(S b_j))\) and \((e_h,-\mathrm{round}(S\widehat F))\), using the chosen embedding in the first \(f\) rows. Approximations within one of their intended scaled values suffice. The genuine coefficient relation has row length at most \(5hQ\). The first LLL vector therefore has length at most \(U\). Write its coefficients as \((k_1,\ldots,k_f,q)\). At the chosen embedding the discrepancy \(v=\sum k_j b_j-qF_a(x)\) has magnitude at most \(4hU/S\). If it were nonzero, \(dv\) would be an algebraic integer all of whose other real embeddings have absolute value at most \(2hUQ\). Its norm gives \(|v|\ge Q^{-1}(2hUQ)^{-(f-1)}\), contradicting the choice of \(S\). Hence \(q\ne0\) by independence of the basis, and \(\sum k_j b_j/q\) gives the exact field reading.

At the precision (3), the remaining original-word search is classical polynomial time. An incorrect interval can be checked by comparing the exact reading of a recovered word with the proposed interval. The polynomial here counts bits of a supplied interval. It supplies no procedure for estimating such a narrow interval from samples.

## What label acquisition must distinguish

On primitive classes in \(L/P^a L\), two words have the same label exactly when their residues differ by a scalar in \((\mathbb Z/5^a)^\times\). This follows from (2), the fixed-ring computation and the injectivity of packing on the source quotient. Every residue class lifts to an actual integral word. The exact number of labels on the primitive, unrestricted source is consequently
\[
    \frac{(5^{D/2}-1)\,5^{(a-1)D/2}}{4\cdot5^{a-1}}.
\]
Already at \(a=1\) this count grows exponentially. It holds alongside the archimedean bounds on (1). In the unary canonical source, even fixing a nonzero local norm modulo \(P^a\) leaves every primitive first-place unit available. For each choice of first-place unit choose the second, conjugated unit so that their product is the prescribed value, then apply CRT.

For uniform sampling on the *attained primitive labels themselves*, the probability of a minimum label is at most the reciprocal of the displayed count times \(2(2^D-1)\). Indeed two different shortest words in the same class modulo \(2L\) must be opposite, by taking their integral half-sum and half-difference. Thus even this pruned uniform distribution has probability \(O(5^a)(2/5^{a/2})^D\). Enumerating a separately acquired quasipolynomial list known to contain a minimum has the time bound above without any sampling assumption.

There is also an exponential count on one **original, capped, exact grade**. Take \(L=R\) with the coefficient metric, \(Y(x)=x\), and words with \(n/2\) power-basis coefficients equal to one and the others zero. Their squared grade is \(n/2\le Ds=n\). At \(P\), each pair of coefficients in positions \(j,j+n/2\) reduces to \(c_j-2c_{j+n/2}\) in the basis \(1,\zeta,\ldots,\zeta^{n/2-1}\). The four binary pairs give four distinct residues modulo 5. Thus these words give distinct nonzero residues at \(P\). For every \(a\ge1\) at most four have any one label, since label equality still requires a common scalar modulo 5. At least \(\binom{n}{n/2}/4\) different labels occur on this grade. The first grade of this example is one.

Bounded real embeddings do not imply small arithmetic denominators here. For every nonzero word, (2) makes \(F_a\ne0\). Its integral denominator ideal in \(O_{K'}\) has norm at least \(\big((1+5^a)/(2\cdot5^{a/2})\big)^{nM}\), since the numerator ideal has norm at least one and the geometric-mean bound controls the absolute field norm.

The first count includes all primitive residues. The binary example concerns one grade above the minimum. A proof of the general time bound would follow from an input algorithm which, at either stated precision and cost, returns a list containing the label of one minimum. The count gives no bound on the time required by an algorithm that uses the original physical cap to select its labels.

## Exact rank-two check

In \(K=\mathbb Q(\zeta_8)\) give \(R^2\) the squared form \(q_0(x_1-(1+\zeta_8)x_2)+q_0(x_2)/2\), where \(q_0\) is the sum of squared coefficients. Its minimum is \(1/2\). Pack \(Y=x_1+\zeta_{16}x_2\), take \(a=16,\ B=3\), and use \(C=12\) in (3). Indeed \(\|x_1\|\le(1+2\sqrt2)\sqrt q,\ \|x_2\|\le\sqrt{2q}\) and the house of \(Y\) is bounded by \(\sqrt8\) times its coefficient norm. The check constructs the congruence lattice, reduces the exact Gram and enumerates its prefix. For the true label of \((1+\zeta_8,1)\) it finds four shortest words of grade \(1/2\). Perturbing \(d\) by \(5^{15}\) retains four imprimitive prefix minima of grade \(5/2\), all rejected by the final label test. The zero label gives an empty prefix. [Reproducible PARI/GP check](../../../code/research-audits/dyadic-single-row/check_bounded_real_reading.gp)
