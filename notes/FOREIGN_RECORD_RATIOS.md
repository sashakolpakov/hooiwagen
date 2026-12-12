# Native ratios of two foreign records

Let \(K=\mathbb Q(X)\) have dyadic degree \(n\), with \(X^n=-1\), and let \(P\) be evaluation zero at a specified \(\omega\) of order \(2n\) modulo the odd prime \(p\). Write \(e(x)=x(\omega)\in\mathbb F_p\). Choose \(d\mid n\), put \(m=n/d,\ Y=X^m,\ F=\mathbb Q(Y)\), and identify an element \(x\) with its \(m\) coefficient lanes \(x_j\in O_F\) in \(x=\sum_{j<m}X^j x_j\). The squared coefficient norm satisfies \(q(x)=\sum_jq(x_j)\).

Suppose \(e(x),e(y)\ne0\), the two records \(x,y\) are independent over \(F\), and their rational \(F\)-span contains an integral \(0\ne f\in P\) through energy \(B\). The records can have unknown identities in an input-generated pool. All ratios they can realize on such a successful pair have a finite menu computable from the energies and \((p,\omega)\).

## The height of a winning ratio

Choose two lanes \(i<j\) with \(\Delta=x_i y_j-x_j y_i\ne0\). Cramer's rule gives
\[
 \Delta f=A x+D y,\qquad A=f_i y_j-f_j y_i,\qquad D=x_i f_j-x_j f_i.
\]
For any fixed coefficient of \(A\), the expression on the right is the dot product of the concatenation of two \(f\)-lanes with signed permutations of two \(y\)-lanes. Its absolute value is at most \(\sqrt{q(f)q(y)}\). The bounds for \(D,\Delta\) are \(\sqrt{q(f)q(x)}\) and \(\sqrt{q(x)q(y)}\). These bounds use the ordinary power-basis coefficient metric.

Take \(C=\max(1,B,q(x),q(y))\), or use written upper bounds for the record energies. A nonzero element of \(O_F\) with coefficients bounded by \(C\) has absolute norm at most \((\sqrt d\,C)^d\), by trace AM–GM. If \(p\) exceeds this bound, \(\Delta(\omega^m)\ne0\); also \(A,D\ne0\), since a vanishing coefficient would force the other to vanish at the native prime by foreignness. Thus
\[
             \frac{e(x)}{e(y)}
                =-\frac{D(\omega^m)}{A(\omega^m)}\pmod p .
\]
Try all two integer vectors of length \(d\) with entries in \([-C,C]\), retaining nonzero numerator and denominator at the input root. This prices a menu of size at most \((2\lfloor C\rfloor+1)^{2d}\), independently of \(p\)'s numerical size. If \(p>(2d^{3/2}C^2)^d\), equal evaluations of two candidate fractions imply equality over \(F\). Indeed the coefficient bound for the cross product is \(2dC^2\), so a nonzero difference has norm below \(p\). The stronger inequality permits merging equal modular ratios; absent that inequality retain their distinct field lifts as well. Both inequalities hold eventually on the large native interval at polynomial energies and polylogarithmic \(d\).

### A smaller menu for many nonzero lane minors

Let \(K_0\) be the number of lane pairs \(i<j\) with \(\Delta_{ij}\ne0\). For each embedding \(\sigma:F\to\mathbb C\), Cauchy–Binet bounds
\[
   \sum_{i<j}|\sigma(A_{ij})|^2
     \le \left(\sum_i|\sigma(f_i)|^2\right)
          \left(\sum_i|\sigma(y_i)|^2\right).
\]
The first factor is at most \(d q(f)\) at every embedding; the mean of the second is \(q(y)\). Average over the embeddings and apply the same argument to \(D\). One usable pair has
\[
                 q(A)+q(D)\le {d B(q(x)+q(y))\over K_0}.
\]
This can be used as a graded menu without knowing \(K_0\) in advance. In particular \(K_0\ge c(n/d)^2\) at linear energies gives total menu energy \(O(d^3/c)\). All integer coefficient vectors of such energy \(T\) in \(2d\) coordinates can also be generated in \((4d+1)^{\lfloor T\rfloor}\) trials using unit steps, since integer \(\ell^1\) length is at most squared length.

There is an exact alternative when there are few nonzero minors. Among the \(u\) nonzero pairs \((x_i,y_i)\), partition by their projective value in \(\mathbb P^1(F)\), with class sizes \(c_j\). Then \(2K_0=u^2-\sum c_j^2\), so at most \(2K_0/u\) occupied lanes lie outside a largest class. On the other lanes every \(F\)-linear combination agrees with a single scalar times \(x\) or \(y\), choosing whichever coordinate is nonzero on that class. This remains true on the common zero lanes. For explicit record pools, enumerate the exceptional positions and correct such a fit without naming the scalar. Guess one additional bounded \(f_i\) at a nonzero reference lane outside the exceptions, which determines the scalar including zero. If the reference vanishes outside the exceptions, the possible word is supported on them. Guess and verify the bounded values there. For a budget of \(t\) exceptions the price per record is \(n^{O(t+1)}(2\lfloor\sqrt B\rfloor+1)^{d(t+1)}\) times polynomial arithmetic. This alternative pays for a small number of exceptions; the displayed inequality by itself need not make that number small.

## Joining the original records

For explicit pools of \(N_x,N_y\) signed-rotation representatives, hash the second pool by \(e(y)^{2n}\). For each lifted ratio \(A/D\) scan the first pool and query the bucket of \(((A/D)(\omega^m)e(x))^{2n}\). For every match recover the unique \(t\bmod 2n\) with
\[
                    \omega^t=-(A/D)(\omega^m)e(x)/e(y).
\]
A table of the \(2n\) root powers gives \(t\) directly. Compute the actual integral \(g=A x+D X^t y\); discard zero. Optimize or enumerate \(F g\cap P\) in its original coefficient metric by HNF and SVP in at most \(d\) integer dimensions. With the true lift from Cramer's rule this line contains the sought \(f\). The search constructs \(O(N_y)\) bucket entries and uses \(O(N_x)\) lookups per slope, plus the actual number of matched record pairs and their line arithmetic. It does not scan \(p\) or expand all rotations of both pools. A quasipolynomial pool and menu make even the worst-case product of their cardinalities affordable. The result does not acquire a winning pair from an unpriced exponential pool or guarantee that supplied record planes contain a minimum.

## Independent native inputs

The [replay](../code/experiments/foreign_record_ratios.py) uses the systematic native integer basis and FLINT LLL with \(\delta=.75\). The input-derived cap is the energy of its cheapest row. Two source arms either include or omit the rows attaining that cap. For rows on at most 14 sites take all proper nonempty subwords on at most five sites, preserving the original coefficients. Discard native subwords and those with nonunit Gaussian content. Assign each distinct record to its first eligible row, its *owner*, and require different owners for the two arms of a pair. These rules include every attempted subword and introduce no minimizing support or ratio. Test the fixed scales \(A/D=1,1+i,2,2+i,1+2i\) with all signed relative rotations. This small, preselected menu illustrates the procedure; it is a subset of the height menu. Here \(F=\mathbb Q(i)\), and dividing \(g\) by the Gaussian gcd of its lanes gives a generator of the saturated integral line. The gcd has norm at most \(q(g)<p\) when \(g\ne0\) on these inputs, hence the primitive generator still belongs to \(P\).

* At \(n=64,p=67073,\omega=1266\), the all-row arm has 5,933 primitive foreign records. Scale one gives 158 pairs returning a minimum across 112 ordered owner pairs in 184,368 comparisons. Scale \(1+i\) gives 14 across 14 ordered owner pairs in 61,264 comparisons. **Every one of those 14 owner pairs fails at scale one even after exchanging the two owners.** For owners 11 and 18 the two records have energies two and four, with raw ratio \(48316\) outside \(\langle\omega\rangle\). The recovered relative exponent is 108, giving \(-X^{14}-X^{32}-X^{55}+X^{58}\) of squared norm four.
* At \(n=16,p=99713,\omega=43978\), the arm omitting cheapest rows has 4,272 records. Unit scale produces a minimum on 268 pairs across 32 ordered owner pairs in 15,686 comparisons. Scale \(1+i\) produces a minimum on 158 pairs across 36 ordered owner pairs in 4,115 comparisons. Thirteen of those pairs fail at unit scale in either order. Owners 2 and 6 have ratio \(57440\) outside the root group and relative exponent 12. Their reconstructed word has eight unit coefficients and energy eight. The cheapest underlying LLL row already has energy eight; it is excluded from this source arm.
* At \(n=128,p=6394600193,\omega=2277866849\), the arm omitting cheapest rows has 150,899 primitive foreign records. The unit scale gives 4,890 hits at the true grade five. Scale \(1+i\) has 806 compatible pairs and none gives a minimum. Keeping nonprimitive records would have given an apparent nonunit hit on this input through a common Gaussian factor.
* At \(n=128,p=5233184513,\omega=3567123032\), the all-row arm gives 185,412 primitive foreign records. Scale one recovers a minimum on 124 of 334,170 comparisons, across 112 ordered owner pairs. Scale \(1+i\) makes 1,694 comparisons with no first-shell hit. All four tested nonunit scales miss the global minimum on both reported degree-128 arms. The previously known grade seven is used only in the final coverage audit. [Independent native certificate and word](TOWER_PANEL_TRANSFER.md)

The distinction in the first two cases concerns which **individual owner pairs** can supply a minimum. Their complete pools already succeed at unit scale. The control runs test the limits of extending that pairwise gain to a claim on all inputs. Neither a source arm nor a price call uses the historical minimum. At the end an independent signed-subset join excludes all grades below the four reported minima. Through energy seven, either a word is ternary or has a single double digit. Rotate and sign a positive unit or the double to the first site, split the remaining signed sites into two groups, and check disjointness at every matching residue. The audit costs \(n^{O(B)}\) at these four fixed grades and is charged separately. [Earlier native degree-64 input](CROSS_PAIR_RECOVERY.md) · [Earlier degree-16 input](REAL_SLOPE_FILTRATION.md)

Across both source arms and all five scales, the number of physical comparisons was 853,060 at degree 64, 90,822 at degree 16, 555,732 at the first degree-128 input, and 679,702 at the second. The independent lower-shell joins made respectively 253, 8,662, 32,514 and 2,732,026 signed remainder probes, in addition to building their half tables.

A quadratic rotation of one native anchor supplies a line over the extension. A minor bound simultaneously excludes every perturbed plane in an input-certified neighborhood when that line loses to the incumbent. [Single-anchor cut and distinct-plane counts](TRANSVERSE_NATIVE_PLANE_CUTS.md)
