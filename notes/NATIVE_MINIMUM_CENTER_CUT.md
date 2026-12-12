# A minimum-sensitive cut from an overbudget native center

At degree 64, four overbudget centers can be acquired by joining two lists of phase equations with the original prime condition. One gives a cut through a point on the correct raw hyperplane inside the ambient integral shell hull. That point passes every scalar ideal-norm center cut on the same affine fiber, including integer rounding of the dot product.

## The inequality on the minimum shell

Write a native word as \(a+Xb\) with \(a,b\in O_F=\mathbb Z[Y]\), \(Y=X^2\), \(Y^m=-1\). Let \(q\) be the sum of squared coefficients, so the total energy is \(q(a)+q(b)\). At a split prime \(p\) with root \(\omega\) the native condition is \(a(\omega^2)+\omega b(\omega^2)=0\bmod p\). Write \(I=\ker(\mathrm{ev}_{\omega^2}:O_F\to\mathbb F_p)\).

Suppose \(a+Xb\) is a global minimum and \(y\) belongs to the same affine right fiber as \(b\), with \(q(y)\) above the current right cap. Then \(b-y\in I\setminus\{0\}\), and \(X(b-y)\) is a nonzero original word. Minimum optimality gives
\[
 q(b-y)\ge q(a)+q(b),\qquad
 \langle b,y\rangle\le\left\lfloor\frac{q(y)-q(a)}{2}\right\rfloor .
\]
The same comparison applies to any nonzero \(dL_h(b-c)\) when \(b,c\) are in the same fiber, \(L_h(z)=z-h\bar z\) and \(dL_h(I)\subset I\). The center inequality only uses a single difference in \(I\). Its validity for a global minimum requires no previously computed minimum value. It is a necessary condition on a minimizing word, so using it on an arbitrary higher shell would require a separate justification.

## Two lists constructed from the prime and the chosen left arm

Use \((n,p,\omega)=(64,67073,1266)\), \(m=32\), \(a=1\), right cap three and target \(r=-\omega^{-1}\bmod p=29510\). Let \(H\) be the length-32 row of centered residues of \(\omega^{2j}\). Both arms start with all \(\binom{15}{4}2^4=21840\) signed four-site words on indices 1 through 15. For raw words \(u,v\), form the respective affine anchors
\[
 c=u+[r-u(\omega^2)]_p,\qquad
 d=v+Y^{16}[(r-v(\omega^2))/\omega^{32}]_p ,
\]
where brackets denote the centered representative. Both satisfy the original right congruence. All anchors in this replay have energy at least five. The two phases \(+1,-1\) give the unique real-subfield affine-line intersection
\[
 y=(c-\bar c+d+\bar d)/2=(u-\bar u+v+\bar v)/2 .
\]
On a site \(j\) and its reflected site \(32-j\) the intersection has coordinates \((u_j+v_j)/2\) and \((u_j-v_j)/2\). Thus it is integral precisely when the supports agree. All \(476985600\) conceptual pairs are accounted for. Support equality leaves \(349440\) pairs. Hashing the first arm by support and \((u-\bar u)(\omega^2)\bmod p\), then looking up the complement to \(2r\) for each second arm, tests the native condition in 21840 lookups. There are exactly four matches, each of energy four. This enumeration covers the written pair of seed lists. The unpaired coordinates 0 and 16 are used only for the anchor corrections.

One intersection is \(y=-Y^5+Y^9+Y^{11}-Y^{20}\), on the raw row \(H\cdot y=r\). Its two anchors use support \((5,9,11,12)\), signs \((-,+,+,-)\) and \((-,+,+,+)\), and corrections 6661 and 17526. The joining procedure never receives \(y\) or a minimizing word. Each returned intersection exceeds the right cap. The minimum-sensitive center inequality gives \(\langle b,y\rangle\le1\).

## Comparison with every unweighted integral-center row

For any overbudget integral \(c\) on the affine fiber, the absolute field norm of \(b-c\) is a nonzero multiple of \(p\). Normalized trace AM–GM gives \(q(b-c)\ge p^{2/32}\). This rounds up to three since \(2^{16}<p<3^{16}\). Applying \(q(b)\le3\) and rounding the integral dot product gives the comparison row
\[
 \langle b,c\rangle\le\lfloor q(c)/2\rfloor .
\]
In particular this row for \(y\) has right-hand side two.

The test point is the convex combination of the ambient integral grade-three endpoints \(-1-Y-Y^5\) and \(-1+Y^9+Y^{11}\), with first weight \(1686/26171\). It satisfies \(H\cdot x=r\) and \(\langle x,y\rangle=50656/26171>1\). To reproduce the selection, the script scans the acquired centers in coefficient order on this raw row and retains up to 100 grade-three endpoints from each side of the row with center reading one or two. It intersects endpoint chords with the row and takes the first that violates the new row while passing the comparison rows for the acquired centers. These endpoints describe the ambient hull. They do not serve as affine witnesses. The four intersections were computed before this scan.

The check against every other integral center is finite. If \(x\) violates a comparison row for \(c\), then
\[
 2\langle c,x\rangle>2\lfloor q(c)/2\rfloor\ge q(c)-1,
 \qquad q(c-x)<q(x)+1 .
\]
The script searches the **closed** shifted ball of squared radius \(q(x)+1\), covering both parities and all ties. It clears the denominator of \(x\) and prunes only when the sum of the exact nearest-integer squared costs on the remaining coordinates exceeds the residual radius. The search visits 389648 internal prefixes and 51034 integer points. Exactly one of these points is an overbudget center satisfying the congruence, and its comparison row holds. All overbudget integral centers in the original fiber therefore pass the unweighted test at \(x\), including centers on other raw lifts of the congruence.

An independent audit at the end checks all 341504 original nonzero words of energy below four. Each has one to three signed unit coefficients and none satisfies the original prime. The grade-three right shell with \(a=1\) has just one native completion, \(b=-Y-Y^{11}-Y^{20}\), which attains total energy four and passes the new cut. This small first shell already has an inexpensive exhaustive search. The replay, developed on a known degree-64 fixture, establishes strict separation for the stated comparison family. It supplies neither a runtime improvement for that shell nor a bound on how often a center of this kind exists at growing minimum energy. Embedding-weighted comparisons are outside the exhaustive control. [Standalone Python replay](../code/experiments/native_minimum_center_cut.py)
