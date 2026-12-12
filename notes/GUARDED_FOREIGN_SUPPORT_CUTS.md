# Cut a failed signed chart to its penalized foreign span

Use an actual paid rounded chart, normalized integer discrepancy \(\delta\), and a fitted physical vector \(v\). On a genuine path \(\delta=0\), and \(v=f\), or \(v=(f,1)\) for the affine version. Let
\[
 C=\sum_x (1-\delta_x^2)v_xv_x^{\mathsf T},\qquad
 F=\sum_x\delta_x^2(\delta_x^2-1)v_xv_x^{\mathsf T},\qquad
 V=\sum_xv_xv_x^{\mathsf T}.
\]
These are measured by the fixed fitted dictionary. The sums are over actual path records in this chart. Multiplying the signed guard by \(1/e\), as in the signed-prefix source, makes no difference to the support argument. The matrix \(F\) uses two more raw score orders than \(C\), with the same physical order. The chart can also use any positive written path weights that agree across these sums.

If \(C\) has a positive direction, ordinary signed descent returns a genuine word. If \(C\preceq0\), then every genuine fitted vector lies in the rational range of \(F\). Indeed \(F\succeq0\), and its nonzero summands are precisely the fitted outer products at \(|\delta|\ge2\). A real vector \(a\in\ker F\) annihilates each such fitted vector. The paths \(\delta=\pm1\) contribute zero to \(C\). Therefore
\[
                     a^{\mathsf T}Ca
                       =\sum_{\delta_x=0}(a^{\mathsf T}v_x)^2\ge0 .
\]
Since \(C\preceq0\), each term is zero. The support comparison is exact over the rationals. Whenever \(\operatorname{rank}F<\operatorname{rank}V\), every genuine word enters a strict supported slice, without pricing a full spectral response or first identifying one genuine word.

For the affine version, the support contains \((f,1)\). Intersect \(\operatorname{ran}F\) with its last coordinate equal to one. If this is nonempty, its dimension is \(\operatorname{rank}F-1\). Thus the rank comparison reduces the dimension relative to the actual affine hull as well. Linear equations are valid on all genuine chart records, not only on a guessed minimum.

## Saturate and price the actual lattice

Clear denominators of the columns of \(F\). Row HNF with its unimodular left transformation \(U\) changes this rational span to the first \(\operatorname{rank}F\) coordinate axes. The corresponding rows of \(U^{-{\mathsf T}}\) are therefore a saturated integral basis after transforming back. Apply the original native congruence to those basis rows. One nonzero residue pivot suffices to impose the resulting index-\(p\) kernel. For the affine version use residue zero on the last coordinate, then HNF the column of last coordinates in the saturated native basis. If its gcd is different from one, the affine slice is empty. Otherwise the first transformed basis row has last coordinate one, and all others have last coordinate zero. This gives an exact translate and an integral direction basis.

The original coefficient metric on a written affine slice is a rational positive quadratic form in its lattice coordinates. Complete the square and use exact CVP or fixed-dimensional ball enumeration; then check the original chart and prime at all retained leaves. To enumerate *an original first grade* in a slice of dimension \(r\), an LLL basis of the direction lattice gives a direct bit-independent node bound \(2^{O(r^2)}\). Its first basis vector has length at least the true minimum \(\sqrt e\), and the size-reduced Lovász inequalities lower-bound every later Gram–Schmidt length by \(2^{-O(r)}\sqrt e\). Each exact one-axis interval then contains at most \(2^{O(r)}\) integers, independently of the affine center. This argument assumes a valid lower bound \(e\) on the original minimum, for example established by excluding the preceding grades. The finite replay below charges its actual enumeration nodes. A general cap above the first grade may contain many extra outputs.

For global orbit coverage, an input can omit unpriced cuts when the sum of their actual rational physical supports lies in a proper subspace. The signed shifts of any nonzero native \(f\) span \(K=\mathbb Q[X]/(X^n+1)\), so some orientation of that orbit lies in a retained chart. A common nonzero certified missing row for all omitted charts is a special case. The claim requires that the tested chart system covers every signed orientation at the original grade.

## Relation to a failed full-depth response

Put \(E=-C\succeq0\). Since each true vector lies in \(\operatorname{ran}F\) on failure, all signed leaf matrices \(C_x\) lie there, including the native leaves. If \(u\in\ker E\) has \(u^{\mathsf T}Fu>0\), some negative leaf along \(u\) is nonzero while its total signed mass is exactly zero. A nonzero weighted tag or a full-depth response in that direction then supplies a positive physical prefix by the earlier exact-null descent. In the other case \(\ker E\subseteq\ker F\), all native vectors annihilate \(\ker E\). Thus a singular root provides a target or a strict kernel cut under these priced alternatives.

If \(E\) is positive definite on \(\operatorname{ran}F\), one additional fourth moment certifies a nonpositive full-depth response at some explicit regularization. Compute \(D=\sum_x C_x^2\) and choose
\[
                       \varepsilon
                    =\operatorname{tr}(E^\dagger D)>0 .
\]
The trace can be computed without a pseudoinverse: extract any coordinate pivot isomorphism on the common support and use the trace of the compressed inverse times the compressed \(D\). Since \(D\preceq\varepsilon E\),
\[
       \sum_x C_x(E+\varepsilon I)^{-1}C_x
               \preceq D/\varepsilon\preceq E .
\]
This is a literal nonpositive full-depth response and the strict kernel cut is still valid. Increasing the regularization may make numerical thin-row tests weaker. The kernel cut itself uses neither the fourth moment nor this increase.

For any failed full-depth response, keep the proved angular ellipsoid \(x^{\mathsf T}H^{-1}x\le e\), with \(H=E+\varepsilon I\) in the convention where the signed leaf divides by \(e\). Several such bounds can be combined by convexly averaging their inverse metrics after pullback by known rotations on the same physical chart. If the chart labels of different rotations are unknown, charge the finite shared-label tuples. Maximizing the log determinant of a convex combination of the inverse metrics is a convex optimization, with any feasible rational combination usable as a certificate.

## Lower-field cuts from the remaining ellipsoid

In a known affine lattice \(x_0+M\), complete the exact square of the ellipsoid. In its rational direction space \(U\) write the resulting cap as
\[
             (x-c)^{\mathsf T}H_U^{-1}(x-c)\le R^2 .
\]
If \(M\) is stable under \(T=J^r\), put \(d=n/r\) and \(F_0=\mathbb Q(X^r)\). For any actual Euclidean dual row \(a\in M^*\), its shifts \(a_j=T^j a\), \(0\le j<d\), yield integral readings \(\langle a_j,x-x_0\rangle\). The difference from the known affine center satisfies the exact interval bound
\[
    \bigl|\langle a_j,x-c\rangle\bigr|^2
                           \le R^2 a_j^{\mathsf T}H_Ua_j .
\]
Thus a quasipolynomial product of the actual integer interval lengths suffices to list every reading vector. A convenient weaker sufficient test is
\[
      4R^2d\,a^{\mathsf T}\overline H_Ua\le k,\qquad
      \overline H_U=\frac1d\sum_{j<d} (T^j)^{\mathsf T}H_UT^j,
\]
with \(k\) polylogarithmic. Each deviation from the nearest integer to the center costs squared error at least \(1/4\), so try only the \(k\) exceptional positions and their written values. The kernel of the \(d\) readings is a proper \(F_0\)-linear space: the shifted rows span one lower-field line. For every proposed reading vector impose the exact affine lattice by HNF. The result is a strict lower-field rank cut on each nonempty slice. One may choose the row from a short measured dual basis. A fixed-rank module SIVP bound \(\Phi\) supplies such a tested row whenever \(4R^2d\Phi^2\operatorname{nd}_{\min}(M^*,\overline H_U)^2\le k\). No such inequality is assumed uniformly.

There is also a direct projected lattice test without a sparse-reading guarantee. For any written nonzero \(a\), let \(A\) be the \(d\)-row shifted reading matrix. It intertwines \(T\) with the lower negacyclic shift, so the exact HNF image \(\Lambda=AM\) is a rank-one lower-field lattice. The projected ellipsoid has covariance \(\Sigma=AH_UA^{\mathsf T}\) and center \(Ac\), by exact quadratic minimization in each fibre. If \(\overline\Sigma\) is its lower rotation average, the invariant metric \(G=\overline\Sigma^{-1}/d\) is a valid minorant of \(\Sigma^{-1}\). Its normalized determinant is
\[
             \operatorname{nd}(\Lambda,G)
                       =(\operatorname{covol}\Lambda\,\sqrt{\det G})^{1/d}.
\]
If \(3R<\operatorname{nd}(\Lambda,G)\), the rank-one BDD backend prices the unique or empty projected affine reading. Pull back its value by HNF. This can exploit a large actual HNF index even when many individual row values are possible, and the BDD call has rank one over the lower field regardless of the original ambient rank. When \(\Sigma\) is invariant, take \(G=\Sigma^{-1}\). A fixed list radius below \(\operatorname{nd}/\gamma\), \(\gamma>1\), similarly lists all attained candidates within that radius. These conditions are exact and conditional on the written shape and row.

Alternatively \(G_U=\overline H_U^{-1}/d\) is an invariant primal minorant of \(H_U^{-1}\). If the last canonical-filtration quotient under \(G_U\) has normalized determinant greater than \(3R\), BDD names its unique affine image or certifies empty. The pullback has smaller lower-field rank. By primal-dual reciprocity a sufficient check is \(dR^2\operatorname{nd}_{\min}(M^*,\overline H_U)^2<1/9\). In particular this uses the actual canonical slope instead of losing the \(\Phi^2\) factor of the short-row acquisition. Use the complete original ellipsoid again on the reduced slice. This application assumes an affordable fixed-rank canonical-filtration computation.

When exact integral annihilator rows have already been measured, keep their rational span \(W\). Its largest lower-field part is \(\bigcap_{j<d}T^jW\), found by linear algebra without any ellipsoid averaging. Any nonzero vector here gives a complete shifted row kernel. If only a small number of shifts are missing, a support search over those positions can keep their residual readings instead of discarding the known rows.

## Exact populated control

[Standalone replay](../code/experiments/guarded_foreign_support_cut.py) uses \(n=8,p=353,\omega=36,e=6\) and declared overflow cap 45. The fixture was located after exploratory independent audits of small primes. In the actual replay the signed and guarded Grams are computed before any native word is supplied. It scans 97 candidate charts, excludes 58 by raw range, and finds 30 failed signed Grams. Ten have strict measured support loss. The two populated charts, with \((\text{terminal},\text{bridge},\text{target})=((6,1),(3,1),0)\) and \(((6,15),(3,15),353)\), have rank \(5\to4\). Exact HNF slices in the original lattice recover respectively \(f=(1,0,0,1,-1,1,-1,-1)\) and \(-f\). The final independent shell audit verifies all 16 minima and each measured chart's entire native contribution.

The homogeneous replay pays 469 marked arc updates and 26 original lattice enumeration nodes across the ten strict cuts. The affine replay with \((f,1)\) obtains the same two words for 469 marked arc updates and only eight physical nodes, since each populated rank-four support slices to a three-dimensional affine direction. Both check exact normalized discrepancy and original prime for the recovered words. The depth response with the earlier small regularization is positive on the two populated charts. The support inference is a different path using fewer moments, and the optional regularized control certifies a nonpositive response without changing the strict kernel cut.

The optional \(\texttt{--regularized}\) run pays one fourth-moment support comparison rather than trying \(\varepsilon\) on a numerical mesh. On both populated charts it certifies nonpositive full-depth response for \(\varepsilon\ge243.786986881\) in the unnormalized signed convention. The strict kernel remains rank four and the same native words are recovered. This run pays 2,517 marked arc updates across all tested charts and certifies the regularized bound on six charts. It tests a populated nonpositive response with an input-computed regularizer, while making no claim that its numerically enlarged ellipsoid has a short nonzero dual row beyond the exact kernel.
