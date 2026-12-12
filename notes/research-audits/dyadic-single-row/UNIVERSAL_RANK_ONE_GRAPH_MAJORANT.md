# A rank-one graph majorant through any prescribed lattice word

Alexander Kolpakov

Given a rational positive definite Gram matrix \(G\) in an ordinary basis of a lattice \(L\) of dimension \(D\), and a primitive \(a\in L\), deterministic polynomial bit time constructs an integral basis of the **same lattice** whose negative sum completes it to an obtuse superbase for a rational form
\[
                         Q=G+v v^{\mathsf T},\qquad v^{\mathsf T}a=0 .
\]
Here \(v\) is a rational covector in the original coordinates. The correction has rank one for \(D\ge2\). Thus \(Q(a)=G(a)\), and the entire rational hyperplane \(\ker v^{\mathsf T}\) retains its original bilinear form. The construction also applies to the ordinary basis of a nonfree marked module. The original marking can still be used to verify source words. The new metric can be asymmetric under that marking.

## Preparing the incumbent

Write \(A=G[a]\). For \(D\ge3\) first construct a basis
\[
                  a,\ b,\ c_1,\ldots,c_m,\qquad m=D-2,
                  \qquad \langle a,b\rangle_G=-h,\quad
                  0\le h\le A,\quad \langle a,c_i\rangle_G=0 .
\]
Extend \(a\) to a unimodular basis. After clearing the Gram denominator for gcd operations, reduce the row of pairings of \(a\) with the complementary columns to \((g,0,\ldots,0)\). Add \(a\) to the second complementary column. Reducing the resulting pair of readings \((g,A)\) by a unimodular two-column operation and choosing a sign gives the displayed row, with \(h=\gcd(g,A)\) in the cleared scale. Restore the original scale for all subsequent calculations. This includes \(g=0\). Gcd and Hermite or Smith operations with transformations have polynomial binary cost. [Incumbent basis construction](../../MIDPOINT_FACET_SEARCH.md#constructing-a-chart-through-an-incumbent)

## A unimodular change on the complement

Use \((c_1,\ldots,c_m,b)\) as the ordered complementary basis, with Gram block \(G_1\) and leading \(m\)-by-\(m\) block \(G_0\). The rational matrix
\[
                     K=(m+2)I_m-\mathbf 1\mathbf 1^{\mathsf T}
\]
has row sums two, off-diagonal entries \(-1\), and smallest eigenvalue two. If \(G_0=L_0 L_0^{\mathsf T}\) and \(K=L_K L_K^{\mathsf T}\) are lower Cholesky factorizations, put \(C=L_K L_0^{-1}\). Then \(C G_0 C^{\mathsf T}=K\).

Construct an integer \(m\)-by-\((m+1)\) row matrix \(Z\). Approximate the entries on and below the diagonal of \(TC\) by integers with error at most one. Set the first superdiagonal to one and all further entries to zero, including in the additional column. In particular \(Z_{m,m+1}=1\). The last \(m\) columns form a lower unitriangular matrix. Consequently \(Z_1,\ldots,Z_m,c_1\) form a basis of the complementary lattice, with \(Z_i\) now denoting the lattice word specified by row \(i\). Only \(Z_m\) contains \(b\), with coefficient one.

Here is an explicit binary size budget. Take
\[
 \begin{split}
 U&=\left\lceil\max(1,(m+1)\max_{ij}|(G_1)_{ij}|)\right\rceil,\qquad
 \ell=\det(G_0)/U^{m-1},\\
 V&=\left\lceil (m+2)(1+1/\ell)\right\rceil,\qquad
 T=\left\lceil64D^3(1+U)(1+V)(1+h)\right\rceil .
 \end{split}
\]
Then \(\|G_1\|_{\mathrm{op}}\le U\), \(\lambda_{\min}(G_0)\ge\ell\), and \(\|C\|_{\mathrm{op}}\le V\). The error \(Z-T[C,0]\) has operator norm at most \(2D\) by its Frobenius norm. Thus
\[
       \|ZG_1Z^{\mathsf T}-T^2K\|_{\mathrm{op}}
       \le 4DTUV+4D^2U \le T^2/(4D).
\]
Every off-diagonal entry of \(ZG_1 Z^{\mathsf T}\) is at most \(-2\), and each row sum exceeds \(h+3\). The first assertion is empty when \(m=1\).

All scales have polynomial bit length by the determinant formula and rational linear algebra. One can compute \(C\) to entrywise error \(1/(4T)\) using rational unit-lower-triangular \(LDL^{\mathsf T}\) factorizations. Between the two rational triangular factors one needs only the square roots of the ratios of the corresponding positive pivots. Rational bisection to an extra precision bounded by the sums of absolute coefficients in the triangular factors gives the stated absolute error in polynomial bit time. Rounding \(T\) times this approximation to a nearest integer gives the required error. This argument uses no assumption on the numerical condition number.

## The single correction

In the basis \((a,Z_1,\ldots,Z_m,c_1)\), write \(d_i=\langle Z_i,c_1\rangle_G\). Specify the covector there by
\[
 v_a=0,\qquad
 v_{\mathrm{last}}=\left\lceil 4D(1+\max_i |1+d_i|)\right\rceil,\qquad
 v_i=\frac{-1-d_i}{v_{\mathrm{last}}}\quad(1\le i\le m).
\]
The new pairing of every \(Z_i\) with \(c_1\) equals \(-1\). Each entry of the \(Z\)-block changes by at most \(1/(16D^2)\). Its off-diagonal entries remain negative, and the preceding row-sum bound absorbs all these changes, the \(-1\) endpoint pairing, and the one possible \(-h\) pairing with \(a\). The \(a\)-row has off-diagonals zero except for \(-h\) at \(Z_m\), and its row sum is \(A-h\ge0\). The last row sums to \(G[c_1]+v_{\mathrm{last}}^2-m>0\). All off-diagonals are nonpositive. Adjoining minus the sum of this integral basis gives an obtuse superbase because its pairing with a basis word is minus that row sum. The congruence, domination, rank and equality at \(a\) can all be checked by rational arithmetic. Transporting the covector to the original coordinates uses the inverse of a polynomial-bit unimodular matrix.

In dimension two choose a complementary basis word \(b\), add an integer multiple of \(a\), and choose its sign so that \(-A/2\le d=\langle a,b\rangle_G\le0\). Use the covector \((0,\lceil1+|d|\rceil)\) in this basis. The two row sums are nonnegative, giving the assertion. In dimension one the original form already has the superbase \((a,-a)\); use the zero correction. Exact contact at a nonzero word in that dimension forces equality of the forms.

## What remains to be selected

Clear denominators and divide the resulting integer row by its coordinate gcd. Write the correction in original coordinates as \(\eta\,\lambda^{\mathsf T}\lambda\) with \(\lambda\) a primitive integral row and \(\eta>0\) rational. If \(f\) is a source minimum and its one scalar reading \(j=\lambda f\) is known, minimize the following objective over **nonzero** lattice words:
\[
          Q[x]-2\eta j\lambda x+\eta j^2
                 =G[x]+\eta(\lambda x-j)^2 .
\]
Every minimizing response has source cost \(\mu(G)\), since \(f\) attains that lower bound. This is graph-metric CVP at the rational center \(Q^{-1}\eta j\lambda^{\mathsf T}\). If zero is an ordinary closest point, a nonzero closest word is found by translated cuts with two opposite pins. With \(A=G[a]\) the whole range \(|j|\le\sqrt{A\lambda G^{-1}\lambda^{\mathsf T}}\) is certified and can be tried directly. The periodized algorithm charges \(O((K(\mu)+1)\operatorname{poly}(S))\) when the correction has rank one, including failed thresholds. Here \(K(\mu)\) is the number of distinct projected price classes through the source cap, as defined in the linked theorem. This construction supplies its metric and superbase on every input. [Metric price classes, equations (6), (10) and (12)](../../METRIC_PRICE_CLASSES.md)

The direction \(\lambda\) has polynomial **bit length**. Its numerical width or its number of active classes can be exponential. For instance the section determinant bound on high-minimum unitary ideals applies to this very kernel, whose metric stayed fixed. The lower bound there forces a large primitive dual length at index one. A general quasipolynomial way to select a winning scalar reading remains open. The projection construction for a diagonal-minus-rank-one target allows an additional dimension; the exact unitary-ideal basis result gives a rank-two difference of the identity with eigenvalues on opposite sides of one. [Section determinant bound](ACQUIRING_ASYMMETRIC_METRIC_DIRECTIONS.md) · [Diagonal-minus-rank-one transfer](DIAGONAL_LOW_RANK_MINIMIZATION.md) · [Canonical unitary Gram chart](CANONICAL_UNITARY_LOW_RANK_GRAM.md)

The rank-one construction and the arbitrary-incumbent refinement were independently checked by Trace.

## What queries at the prices of rotated responses can recover

Fix a rational squared cap \(B\ge A=G[a]\). The construction can enforce the following exact answer at **every** supplied word \(w\in L\) with \(G[w]\le B\). At the price \(t=v^{\mathsf T}w\), the nonzero graph oracle returns precisely the least-\(G\)-energy nonzero members of \(w+\mathbb Za\), allowing all ties. This remains true with a covector whose entries in the constructed basis are all nonnegative.

For \(D\ge3\) increase the previous integer \(T\) to at least \(4D(1+B+A)\). Keep the \(Z_i\) and replace the last basis word by
\[
                      e=c_1-\sum_{i=1}^{m} Z_i-a .
\]
This is unimodular. Its pairing with \(a\) is \(h-A\le0\), so the unchanged \(a\)-row now sums to zero. Put \(d'_i=\langle Z_i,e\rangle_G\). The earlier operator error gives \(\sum_j\langle Z_i,Z_j\rangle_G\ge 7T^2/4\). Also \(|\langle Z_i,c_1\rangle_G|\le U(TV+2D)\). Since \(|\langle Z_i,a\rangle_G|\le h\), the explicit lower bound on \(T\) gives
\[
             d'_i\le U(TV+2D)-7T^2/4+h < -1.
\]
Use \(v_a=0\), \(v_e=P\) and \(v_i=(-1-d'_i)/P>0\). For \(P\ge 4D(1+\max_i|d'_i|)\), the pairing in \(Q\) of \(Z_i\) with \(e\) is again \(-1\), and the changes in the \(Z\)-block are bounded as before. The last row now has the additional pairing \(h-A\); choosing \(P^2>m+A\) makes its sum positive. Thus the same-lattice superbase and the prescribed contact at \(a\) are retained.

Let \(G_*\) be the Gram in this new basis. If \(z=p_a a+\sum_i p_i Z_i+p_e e\) has \(p_e=0\), completing the square in \(p_a\) gives
\[
 G[z]\ \ge\
 p^{\mathsf T}\left(ZG_1Z^{\mathsf T}-(h^2/A)e_m e_m^{\mathsf T}\right)p
 \ \ge\ (T^2-A)\|p\|_2^2,\qquad p=(p_1,\ldots,p_m).
\]
Here \(h^2/A\le A\), and the smallest eigenvalue of \(T^2K\) is \(2T^2\). The choice of \(T\) ensures \(T^2-A>4B\). Thus every \(z\) with \(G[z]\le4B\) and \(p_e=0\) belongs to \(\mathbb Za\).

For a polynomial-bit bound on the other case set
\[
 W=\left\lceil 1+4B\max_j(G_*^{-1})_{jj}\right\rceil,\qquad
 D_0=1+\max_i|d'_i|,\qquad
 P=\left\lceil 8D(1+W)(1+B)(1+D_0)\right\rceil .
\]
These are computed before forming \(Q\). Every word through \(4B\) has all its coefficients bounded by \(W\) by duality. When \(p_e\ne0\), integrality of \(p_e\) gives
\[
                   |v^{\mathsf T}z|
                 \ge P-\frac{m W D_0}{P} >\sqrt B .
\]
Both new scales have polynomial binary length in the original data and \(\log(2+B)\), including the bit length of the rational cap. In dimension two keep the existing reduced complement and use \(v=(0,P)\) with \(P>1+A+B\). In dimension one all words already lie on \(\mathbb Za\).

At \(t=v^{\mathsf T} w\), a nonzero \(w\) provides objective \(G[w]\le B\); at \(w=0\) use \(a\). Every optimizer \(x\ne0\) therefore satisfies \(G[x]\le B\), \(G[x-w]\le4B\), and \(|v^{\mathsf T}(x-w)|\le\sqrt B\). The two cases force \(x-w\in\mathbb Za\). Conversely the price penalty vanishes for every member of this fiber, proving the exact reply, including at zero. A nearest integer in the one-dimensional fiber, with zero explicitly excluded, computes the same answer.

On a marked dyadic input \(R=\mathbb Z[\zeta_{2n}]\) with \(n\ge2\), take \(i=J^{n/2}\). The sublattice \((1+i)L\) contains \(2L\) and has index \(2^{D/2}\) because multiplication by \(1+i\) scales all physical lengths by \(\sqrt2\). Its Smith invariants relative to \(L\) are \(D/2\) ones and \(D/2\) twos. A Smith basis therefore supplies, in deterministic polynomial bit time, a primitive \(a\in(1+i)L\). Use the cap \(B=G[a]\) and the chart above.

Starting with \(a\), any sequence of signed rotations, integral \(R\)-linear combinations, and oracle queries at the prices of its **affordable** words stays in \(Ra\), for every oracle tie choice. Indeed every queried response differs from its center word by an integer multiple of \(a\), and \(Ra\) is closed under the marking. Yet \(Ra\subseteq(1+i)L\), whose first squared minimum equals \(2\mu(L)\). Thus unlimited feedback through these marked prices in this chart can miss every shortest word on every such input. This example concerns the operation at the prices it generates. The written marking even gives the cheaper feasible word \(a/(1+i)\) directly. Trying new scalar prices or using other information in \(G,J\) can leave the indicated submodule.

The scalar graph oracle also supports adaptive interval subdivision and exact local descent. Its continuous price objective can have exponentially many strict nonglobal local minima for every such majorant on a polynomial-bit perturbed family. [Exact scalar search and limits of local selection](ONE_PRICE_GRAPH_CUT_SELECTION.md)
