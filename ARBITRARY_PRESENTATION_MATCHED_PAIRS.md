# A basis change excluding sparse matched vectors and covectors

Given any positive rational Gram \(G\) of dimension \(D\) and any binary-encoded integer \(M\ge2\), one can deterministically compute \(U\in\mathrm{SL}_D(\mathbb Z)\) in polynomial bit time with the following property. Present the lattice in the new basis, with Gram \(U^TGU\) and marking \(U^{-1}JU\) when a mark is present. Consider **any** compatible systematic graph of modulus \(2\le m\le M\), with positive top and bottom ordinary dimensions \(d_1,d_2\) summing to \(D\). Allow an arbitrary common positive rational squared-metric scale. Then
\[
\begin{aligned}
 |\operatorname{supp}(w)|+
       |\operatorname{supp}(\text{native top coordinates of }w)| &\ge d_1+1,\\
 |\operatorname{supp}(\ell)|+
       |\operatorname{supp}(\text{native bottom evaluations of }\ell)| &\ge d_2+1 .
\end{aligned}
\]
Here \(w\ne0\) is expressed in the new written basis and \(\ell\ne0\) in its dual basis. In a dyadic graph with \(s,t\) tracks of degree \(n\), \(d_1=sn\) and \(d_2=tn\). The inequalities already apply to the indicated part of each native coordinate list. Both bounds are sharp on each compatible chart. Neither the chart, its lift, its scale nor its mark is used to construct \(U\). This gives a boundary for the sparse matched-pair method in an unrestricted basis. It leaves other ways to recover a graph or optimize its metric open. [Two-pass chart recovery](TWO_PASS_MARKED_CHART.md) · [Systematic graph convention](MULTITRACK_SHEAR_GRAPH_SVP.md)

## A unimodular polynomial matrix

Index rows and columns from zero through \(D-1\). Set
\[
 L(x)_{ij}=\begin{cases}\binom ij x^{i-j},&j\le i,\\0,&j>i,\end{cases}
 \qquad T(x)=L(x)L(x)^T.
\]
This symmetric matrix has determinant one. The binomial theorem gives \(L(x)L(y)=L(x+y)\), so that \(T(x)^{-1}=L(-x)^TL(-x)\) is again integral polynomial.

**Lemma.** If \(P\) is a full-row-rank \(a\times D\) rational matrix and \(C\) a full-column-rank \(D\times a\) rational matrix, then both \(\det(P T(x) C)\) and \(\det(P T(x)^{-1} C)\) are nonzero polynomials.

**Proof.** For ordered \(a\)-subsets \(I,J\), write \(s(I)=\sum_{i\in I}i\). By Cauchy–Binet the term belonging to \(K\) in \(\det T(x)_{I,J}\) is zero or homogeneous of degree \(s(I)+s(J)-2s(K)\). The unique highest possible degree is attained at \(K=\{0,\ldots,a-1\}\). Its coefficient is nonzero because
\[
   \det\bigl[\tbinom{i}{j}\bigr]_{i\in I,\,0\le j<a}
    =\frac{\prod_{i<i',\,i,i'\in I}(i'-i)}
           {\prod_{j=0}^{a-1}j!}>0 .
\]
This uses the degrees and leading coefficients of the polynomials \(\binom{x}{j}\). Thus the minor has degree \(s(I)+s(J)-a(a-1)\). Jacobi's complementary-minor identity gives the degree of the corresponding inverse minor as \(D(D-1)-s(I)-s(J)-(D-a)(D-a-1)\), again with nonzero leading coefficient.

Expand \(\det(P T(x) C)\) over pairs \(I,J\) for which \(\det P_{*,I}\ne0\) and \(\det C_{J,*}\ne0\). Among the first sets the largest \(s(I)\) is attained uniquely. Greedily take independent columns from right to left. In each suffix the greedy set contains its rank in \(P\), at least the count in any competing basis; its sorted indices therefore dominate those of the competitor componentwise. A different basis has strictly smaller sum. Apply the same argument to \(C^T\). These independent choices give a unique highest-degree term with nonzero leading coefficient. For \(T^{-1}\) apply the left-to-right greedy rule and minimize both sums. The argument is a two-sided instance of the maximum-weight basis and Cauchy–Binet technique for explicit rank condensers. [Forbes and Guruswami, especially the proof of Proposition 6.2](https://arxiv.org/abs/1411.7455)

**One integer specialization.** Suppose \(P,C\) have integer entries bounded in absolute value by \(H_1,H_2\ge1\). Every entry of \(T(x)\) and \(T(x)^{-1}\) has polynomial coefficient one-norm at most \(D4^D\), by the displayed product formulas. Thus both determinant polynomials have coefficient one-norm at most
\[
  a!(D^3 4^D H_1H_2)^a
       \le (D^4 4^D H_1H_2)^D=:B .
\]
Set \(t=B+2\). For any nonzero integer polynomial of coefficient one-norm at most \(B\), its leading term at \(t\) dominates all lower terms in absolute value, including when its leading coefficient is negative. Hence \(U=T(t)\) and \(U^{-T}=T(t)^{-1}\) preserve the determinants in the lemma simultaneously for **every** pair of matrices of the indicated height and rank. The parameter has \(O(D^2+D\log(DH_1H_2))\) bits. The entries of \(U,U^{-1}\) have polynomial bit size since the corresponding polynomials have degree at most \(2D\); direct binomial evaluation gives both matrices in polynomial time.

## The track maps at every compatible scale

A compatible graph means an integral basis identifying the lattice with the numerator pairs
\[
       (a,Fa+mb),\quad (a,b)\in\mathbb Z^{d_1}\oplus\mathbb Z^{d_2},
       \qquad q(a,b)=\frac{\lambda}{m}\bigl(\|a\|^2+\|Fa+mb\|^2\bigr),
\]
where \(F\) is integral and \(\lambda>0\). A marked graph imposes additional scalar linearity. The ordinary statement allows every such \(F\). Top readings extract \(a\), giving an integral surjection from the original lattice onto \(\mathbb Z^{d_1}\). For the bottom map on the dual, evaluate a covector on the \(d_2\) words \(z_j\) with numerators \((0,me_j)\). Those words occur in an ordinary systematic basis, hence their evaluation map onto \(\mathbb Z^{d_2}\) is also an integral surjection. The same two maps persist when changing the slope lift \(F\mapsto F+mP\) without changing the ordered physical axes.

Let \(g=(\det G)^{1/D}\). The numerator basis has determinant \(m^{d_2}\), so \(g=\lambda m^{(d_2-d_1)/D}\) and \(g/M\le\lambda\le gM\). Every numerator axis \((me_i,0)\) or \((0,me_j)\) is a lattice word of squared length \(\lambda m=g m^{2d_1/D}\le M^2\max_i G_{ii}\). Write \(e_i\) now for a vector of the *original written basis*. Each row entry of the top map has the form \(\langle z,e_i\rangle/\lambda\) for a top axis \(z\), since the metric is the normalized numerator pairing. Consequently its magnitude is at most
\[
            \sqrt{mG_{ii}/\lambda}\le M\sqrt{G_{ii}/g}.
\]
The dual bottom map has entries \(z_i\), original written coordinates of bottom axes. Pairing with the \(i\)-th original dual basis vector bounds them by
\[
            \sqrt{\lambda m(G^{-1})_{ii}}\le M\sqrt{g(G^{-1})_{ii}} .
\]
These entries are integers by the two surjections, also when \(G\) itself is rational. Since \(1/\operatorname{tr}(G^{-1})\le g\le\operatorname{tr}G\), set
\[
          H_1=\left\lceil M\sqrt{\operatorname{tr}G\,
                                 \operatorname{tr}(G^{-1})}\right\rceil,
          \qquad H_2=1 .
\]
It covers every row needed for every compatible graph and scale. One can compute an upper integer bound by rational squared comparisons. Clearing a common denominator of \(G\) first changes neither this expression nor the conclusions. The bit length of \(H_1\) is polynomial in the input length and \(\log M\).

## Support and equality

Denote either original track map by \(P_0\) and its number of rows by \(d\). In the new basis the maps are \(P_0U\) on primal words and \(P_0U^{-T}\) on covectors. Every subset of rows of \(P_0\) is independent. Choose any \(a\le d\) such rows for \(P\), and any \(a\) written coordinate basis columns for \(C\). The lemma and the preceding height bound prove that **every square minor** of the corresponding transformed map is nonzero.

For a nonzero written word of support size \(a\), let \(b\) be the support size of its image. If \(a+b\le d\), at least \(a\) image coordinates vanish. On those rows and the \(a\) written coordinates we have a nonsingular minor annihilating a nonzero vector, a contradiction. This proves both claimed inequalities. Each also attains equality on every compatible chart. Any \(d+1\) written columns of its track map are dependent, and after clearing denominators a nonzero integral dependence gives image zero and written support exactly \(d+1\). Here \(d<D\) since both tracks have positive dimension. More generally, for \(1\le a\le d+1\), prescribe \(a\) written sites and any \(a-1\) image rows on which the result must vanish. The corresponding matrix has a one-dimensional nullspace with all \(a\) coordinates nonzero; any extra vanishing row would contradict an \(a\)-minor when \(a\le d\). This realizes the boundary \(a+b=d+1\) with the indicated supports.

In particular, for positive dyadic track counts there is no nonzero matched primal pair or matched dual pair with both endpoints supported on at most \(\lfloor n/2\rfloor\) sites, in *any* of the compatible native charts through \(M\). Arbitrary nonzero coefficient heights, changes of slope lift, and signed permutations of either endpoint leave this conclusion intact. The lattice, metric, and optimal lengths are preserved by the written basis change. The result concerns an acquisition method that seeks a pair sparse in both coordinate systems.

In a two-pass presentation the weighted forest argument produces a nonzero matched pair supported at each endpoint on \(O(r\log(2D))\) sites. This existence statement allows a different integer multiplier of unbounded height at every shear: a relation still uses \(O(\log(2D))\) middle columns and each contributes at most \(O(r)\) prefix sites on either end. Hence for fixed \(r\) and sufficiently large \(n\) the basis constructed here cannot be within two passes of *any* compatible chart through \(M\), for any choice of integer shear weights. [Weighted two-pass forest argument](WEIGHTED_TWO_PASS_SHEAR_CHARTS.md)

For a finite check take \(D=4,\ G=(37/11)I_4,\ M=10\). For each \(b=1,2,3\) the cube admits a two-track chart with slope \(bI_2\), modulus \(1+b^2\), and scale \(37/11\). In the original coordinates its two track maps are \([I_2,-bI_2]\) and \([bI_2,I_2]\). The formula gives \(H_1=40\) and an 86-bit \(t\). Exact integer arithmetic verified all 84 minors of orders one and two across the six transformed maps. The first three columns of each map give a kernel word supported on exactly those three columns, attaining the claimed boundary in both directions.
