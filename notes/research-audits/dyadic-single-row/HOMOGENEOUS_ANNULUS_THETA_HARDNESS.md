# One homogeneous scalar graph with a hard annulus and a known first shell

Let \(R=\mathbb Z[X]/(X^n+1)\) for dyadic \(n\), and give \(R^2\) its ordinary squared coefficient norm. Write
\[
 \Lambda_H(Q)=\{(x,y)\in R^2:y\equiv Hx\bmod QR\},\qquad
 \Theta_H(z)=\sum_{v\in\Lambda_H(Q)}z^{\|v\|^2}.
\]

**Theorem.** Deciding whether \(\Lambda_H(Q)\) has an occupied squared grade in a supplied integer interval \([B_1,B_2]\) is NP-complete, even when \(H\equiv1\bmod2R\), \(Q\) is a power of two, \(Q,B_2=n^{O(1)}\), and the construction supplies the entire first shell. The reduction is deterministic and unconditional. One evaluation of \(\Theta_H(1/2)\) at specified additive precision \(2^{-P}\), with \(P=n^{O(1)}\), suffices to decide an NP-complete problem on the same graphs. A quasipolynomial evaluator at this precision would place NP in quasipolynomial time in the corresponding computational model.

Liu, Feng and Pan embed principal-ideal CVP in the last successive minimum of a free dyadic rank-two lattice, following the ordinary-lattice construction of Blömer and Seifert. Here a reciprocal principal generator gives a constant field determinant, and a gap between integral and half-integral energies permits a single annulus and a single positive theta evaluation on the compiled scalar graph. Previous workspace results treat a specified parity, and first-minimum hardness under a prime-supply hypothesis. [Liu–Feng–Pan, §5](https://arxiv.org/html/2608.23828v2#S5) · [Blömer–Seifert](https://doi.org/10.1145/301250.301441) · [Saturated-span lifting and comparisons](../lee-local-density/SATURATED_SPAN_AFFINE_LIFT.md) · [Specified parity](BULK_CARRY_PRICING.md) · [Conditional minimum hardness](SCALAR_GRAPH_HARDNESS.md)

## Source energies and the reciprocal tag

Use Independent Set on an induced triangular-grid graph. Its grid representation has polynomial size. Choose \(L,n=L^2\) and the site set \(S\) as in the cited trinomial CVP reduction; write \(s=\mathbf1_S\), \(g=32+X+X^L\), and let \(G\) be its multiplication matrix. Write \(k\) for the required size, with \(0\le k\le|S|\). The singular values of \(G\) lie in \([30,34]\) and its columns have squared norm \(1026\). Solve \(2G^{\mathsf T}T=1027s\), then round every coefficient of \(T\) to the nearest multiple of \(1/(4096\cdot34n^2)\), obtaining \(T'\). Consequently
\[
 \|T'\|_\infty\le18,\qquad 2G^{\mathsf T}T'=1027s+d,\qquad
 \|d\|_\infty\le1/(4096n^2).
\]
These rational operations have polynomial bit cost. [Bringmann, Cabello and Emmerich, Lemma 3.1](https://doi.org/10.4230/LIPIcs.SoCG.2017.22) · [Trinomial CVP proof](../../manuscript/src/dyadic-decoding/three-shifts.tex)

On YES take an independent subset \(U\subseteq S\) of size exactly \(k\); its cost is \(\|G\mathbf1_U-T'\|^2=\|T'\|^2-k-\langle d,\mathbf1_U\rangle\). On NO every \(x\in R\) has cost at least \(\|T'\|^2-k+7/8\). Indeed a closest \(x\) is the indicator of an independent subset by the coordinate and edge-deletion tests in the cited proof. On indicators the rounding error is below \(1/8\). Our finer rounding preserves both tests. For EVERY \(x\) with \(\|Gx-T'\|^2\le\|T'\|^2+3\), the least singular value gives \(\|x\|_1\le\sqrt n(\sqrt{324n+3}+18\sqrt n)/30\le2n\). Expanding the square and using the integrality of \(\|Gx\|^2-1027\langle s,x\rangle\) shows that all these costs satisfy
\[
 \operatorname{dist}(\|Gx-T'\|^2-\|T'\|^2,\mathbb Z)
      \le|\langle d,x\rangle|\le1/(2048n). \tag{1}
\]

Put \(u=\|g^{-1}\|^2\in[1/34^2,1/30^2]\), \(N=2^{20}(n+1)^2\), and \(C=N+1/2-k\). Choose a positive dyadic rational \(\ell\) with
\[
 |u\ell^4-(N+1/2-\|T'\|^2)|\le1/128 .
\]
Rational bisection with exact fourth-power comparisons uses \(O(\log n)\) steps: the target is positive, an initial upper bound is \(O(\sqrt n)\), and the derivative there is \(O(n^{3/2})\). The inverse \(g^{-1}\) and \(u\) have polynomial bit size by rational linear algebra. Put \(K=\ell^2,\ E=K^2u\), and set
\[
 A=\begin{pmatrix}g&-T'\\0&K/g\end{pmatrix},\qquad
 F(x,y)=\|gx-T'y\|^2+\|Ky/g\|^2.
\]
Its field determinant is the positive rational \(K\). At \(y=0\) the energies are integers. At a signed monomial \(y\), simultaneous rotation gives exactly the set \(E+\|Gx-T'\|^2\). Every other nonzero tag has \(\|y\|^2\ge2\), whence \(F\ge2K^2/34^2\ge1800E/1156>N+2\). A monomial tag with \(F\le C+2\) has affine cost at most \(\|T'\|^2+3\), so (1) applies and its energy is within \(1/64\) of a half-integer. On YES there is a word within \(1/64\) of \(C\); on NO all monomial-tag energies are at least \(C+7/8-1/128\).

## One integral graph with a polynomial numerical modulus

The matrix \(A/\ell\) has field determinant one, with factorization
\[
 \operatorname{diag}(g/\ell,\ell/g)\,U(-T'/g),\qquad
 U(z)=\begin{pmatrix}1&z\\0&1\end{pmatrix}.
\]
The diagonal has a constant-length elementary factorization using \(g/\ell,\ell/g\) and units. All factors and inverses have coefficient \(\ell_1\) norms polynomial in \(n\): for example \(\|g^{-1}\|_1\le\sqrt n/30\), \(\|T'\|_1\le18n\), and coefficient \(\ell_1\) is submultiplicative. Their rational coefficients have polynomial bit size. Using \(L(z)=U(z)^{\mathsf T}\), factor \(L(-1)A/\ell\) into alternating elementary shears, beginning with an upper one after padding if needed; write \(h_0=O(1)\) for their number.

Round those shears on a common grid \(2^{-b}\) with odd coefficient sum of each shear numerator, and multiply on the left by \(L(1)\), obtaining \(\widehat A\). Put \(M=2^{bh_0}\widehat A\), \(Q=2^{2bh_0}\) and \(\lambda=Q/K\). The columns of \(M\) generate precisely \(\Lambda_H(Q)\) for an explicitly computed \(H\equiv1\bmod2R\). Indeed modulo two each cleared shear has only its off-diagonal unit, so their alternating product has a unit in the first row. The final \(L(1)\) copies that row onto the second. Lift the pivot inverse modulo \(Q\) and solve for \(H\); the zero determinant modulo \(Q\) gives the same relation on both columns. The column module and the output graph both have ordinary index \(Q^n\). [Rank-two graph rounding and index proof](REDUCTION.md#approximating-a-determinant-one-matrix-by-a-single-dyadic-check)

Choose \(b\) large enough that
\[
 \|(\widehat A-A/\ell)(A/\ell)^{-1}\|_{\rm op}
       \le [10^4(C+2)]^{-1},\qquad
 \lambda\ge10^4(n+1)\log_2(2+\lambda(C+2)).                  \tag{2}
\]
Use the explicit telescoping error bound of the linked proof and the ceiling of the binary logarithm in the second test. Both hold with \(b=O(\log n)\): there are constantly many factors with polynomial norms, hence the telescoping error is \(n^{O(1)}2^{-b}\). Thus \(Q,\lambda C\) are polynomial numerically. On all \(F\le C+2\), the squared grade of \(M(x,y)\), divided by \(\lambda\), differs from \(F\) by less than \(1/128\) by the singular-value estimates in (2). The same global multiplicative bound keeps every higher word above \(C+1\) in these units.

It follows that the integer interval
\[
 [\,\lceil\lambda(C-1/16)\rceil,\ \lfloor\lambda(C+1/16)\rfloor\,]
\]
is occupied precisely on YES instances. On NO instances even the interval \(\lambda[C-3/8,C+3/8]\) is empty: zero-tag grades lie near integers in source units, the two closest at distance \(1/2\) from \(C\), and monomial tags exceed \(C+7/8-2/128\). The decision is in NP by supplying the bounded integral graph word and checking its norm and congruence.

In \(F\) the entire first shell consists of signed rotations of \((1,0)\). Untagged nonmonomials cost at least \(2\cdot30^2\), monomials cost \(1026\), and any nonzero tag costs at least \(K^2/34^2\). The global relative bounds preserve these strict gaps. The rounded matrix is \(R\)-linear, so the signed rotations still tie. The reduction can supply all \(2n\) signed rotations of the first column of \(M\) as the exact shortest shell in the output graph.

## One fixed positive theta value

Let \(A_0=\lfloor\lambda(C-1/4)\rfloor\) and let \(c_j\) count words at grade \(j\). On every output the first possible integer grade above \(A_0\) is at least \(m_-=\lceil\lambda(C-1/16)\rceil\). Indeed any grade in this range at most \(\lambda(C+1)\) lies in source units within \(3/128\) of an integer or a half-integer, by (1), the tag exclusion, and (2). The neighboring centers are \(C-1/2\) and \(C\). On NO the first possible grade above \(A_0\) is at least \(m_+=\lceil\lambda(C+3/8)\rceil\).

For every graph \(c_j\le(2\sqrt j+1)^{2n}\). For integer \(m\ge4n\) this gives
\[
  \sum_{j\ge m}c_j2^{-j}\le4(3\sqrt{m+1})^{2n}2^{-m}.
\]
Indeed \(2\sqrt{m+i}+1\le3\sqrt{m+1}\exp(i/[2(m+1)])\) for \(i\ge0\), giving a geometric series of ratio at most \(e^{1/4}/2\). At \(m=m_\pm\), the base-two logarithm of the prefactor is at most \(\lambda/128\) by (2). Therefore the tail \(\sum_{j>A_0}c_j2^{A_0-j}\) is less than \(1/4\) on every input. All earlier terms are integers, so this tail is exactly \(\operatorname{dist}(2^{A_0}\Theta_H(1/2),\mathbb Z)\). On YES it is at least \(2^{A_0-\lambda(C+1/16)}\); on NO it is at most \(2^{A_0-\lambda(C+3/8)+\lambda/128}\). Compare to \(2^{A_0-\lceil\lambda(C+1/5)\rceil}\). Since distance to the integers is 1-Lipschitz, approximating \(\Theta_H(1/2)\) within \(2^{-P}\), \(P=\lceil\lambda(C+1/4)\rceil+8\), suffices. All shifts and precision bits cost polynomial time in the source size. The value is at most \((\sum_{j\in\mathbb Z}2^{-j^2})^{2n}\), so its integer part also has polynomial bit length. [Earlier interpolation with multiple positive nodes](../sparse-prime-charts/THETA_DECISION_EVALUATION_AUDIT.md)

## The competing homogeneous minimum

Reducing the tag penalty alone cannot make this a first-minimum reduction on arbitrarily large source graphs. The coefficients of \(2G^{\mathsf T}Gx\) are all even; on \(S\), the value of \(2G^{\mathsf T}T'\) is within \(\|d\|_\infty\) of the odd integer \(1027\). Hence for every \(x\in R\),
\[
 \|Gx-T'\|^2\ge |S|(1-\|d\|_\infty)^2/(4\cdot34^2).
\]
This grows with \(|S|\) even if the nonnegative tag penalty is set to zero, whereas the untagged word \((g,0)\) costs \(1026\). Orthogonally projecting away the untagged first lane retains only \(\|Ky/g\|^2\) and deletes the target. The earlier saturated-span analysis gives stronger distance and rigidity bounds when all strict affine comparisons must be preserved. The theorem here concerns an annulus beyond the known first shell and the precision of a specified scalar thermal evaluation. [Stronger reweighting obstruction](../lee-local-density/SATURATED_SPAN_AFFINE_LIFT.md#reweighting-the-known-kernel-and-tag)

## Matching the modulus and the degree

Both hardness conclusions persist if the output degree is required to equal the modulus \(Q\), or more generally \(Q^a\) for any fixed positive integer \(a\). Enlarge the precision in (2) if necessary to have \(Q\ge n\), put \(n'=Q^a\), \(e=n'/n\), and substitute \(X^e\) for \(X\) in the slope. The \(e\) coefficient classes modulo \(e\) give an orthogonal sum of copies of the base graph. The degree and the dense description stay polynomial in the original source size. All the signed rotations in each copy of the supplied first shell remain the full first shell.

In the direct sum of the unrounded source models, through \(C+2\) the total tag coefficient squared norm across copies is at most one since \(2K^2/34^2>N+2\). A zero total tag gives integral energy. A nonzero total tag gives one copy of the unit-tag energy plus nonnegative integers from the other copies, so the same half-integer control holds, the NO lower bound survives and the YES witness extends by zero. The relative bound (2) is unchanged on orthogonal sums, which proves the same annulus reduction. For the fixed theta value use the exact identity \(\Theta_{\rm ext}(1/2)=\Theta_H(1/2)^e\). An approximation to the left-hand side can be clipped to \([1,\infty)\) and rooted by polynomial-bit bisection. On that interval the \(e\)-th root is \(1/e\)-Lipschitz, so an additive error \(2^{-(P+2)}\) and bisection to that precision recover the base value to \(2^{-P}\). This proves the temperature assertion without replacing the dimension in the earlier tail bound. [Direct-sum padding for shortest vectors](SCALAR_GRAPH_HARDNESS.md#matching-the-modulus-to-the-degree)
