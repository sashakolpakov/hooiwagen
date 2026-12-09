# Two shortest scalar orbits in a fixed-modulus dyadic graph

Alexander Kolpakov

For every dyadic \(n\ge64\), let \(R=\mathbb Z[X]/(X^n+1)\), with its power basis orthonormal, and write \(\bar X=X^{-1}\). There is a single scalar equation modulo **1024** whose solution lattice \(L\subset R^2\) has squared minimum **246** and next squared length **260**. Its \(4n\) shortest vectors form two signed rotation orbits. The full ordinary isometry group of \(L\) is dihedral of order \(4n\), and \(L\) is ordinarily indecomposable.

## The equation and its short words

Let \(B=\sum_{j=-5}^{5}b_jX^j\) have coefficients, in increasing order,

    4, 4, 4, −2, −4, −9, −4, −2, 4, 4, 4.

Take \(H=439B\bmod 1024\) and \(L=\{(x,y):y\equiv Hx\bmod 1024R\}\). Here \(7\cdot439\equiv1\bmod 1024\), \(B=\bar B\), and \(H\equiv1\bmod 2R\). Define \(E(x,y)=7y-Bx\). Its image on \(R^2\) is \(R\). Indeed, every root of \(X^n+1\) over \(\mathbb F_7\) has order \(2n\), and its minimal polynomial has degree at least \(\operatorname{ord}_{128}(7)=16\). Thus \(X^5B\), of degree ten, is coprime to \(X^n+1\) modulo 7. In particular, \((7,B)=R\), \(L=E^{-1}(1024R)\), and the integral kernel of \(E\) is \(P=(7,B)R\).

Multiplication by \(B\) has operator norm at most \(\sum |b_j|=45\). Through squared grade 266 every word of \(L\) satisfies \(\|E(x,y)\|\le52\sqrt{266}<1024\), so belongs to \(P\). The Gram on its parameter \(z\) is \(D=49I+B^2=4G-2I\), where \(4G=51I+B^2\) is the certified seed Gram. The seed has minimum 63, achieved only on the two signed rotation orbits of \(f=1-X+X^3\) and \(\bar f\), and its only orbit of grade 66 is represented by \(1-X\). [Seed shell and gap certificate](../../FULL_DEGREE_PHASE_PAIR.md)

The two first orbits have \(D\)-grade \(4\cdot63-2\cdot3=246\). For every other nonzero word, \(D\succeq(196/51)G\) gives integer grade at least 254. To obtain the exact next grade, note that \(D[z]<260\) implies \(\|z\|^2\le5\) and \(G[z]\le67\). Grade 66 for \(G\) gives \(D\)-grade 260. At \(G\)-grade 67, the coefficient norm squared is odd, since the seed diagonal is 67. If \(\|z\|^2=5\), the seed's gap argument gives \(4G[z]\ge5\cdot51+16=271\): rotate past a gap longer than ten so the first nonzero coefficient of \(X^5Bz\) has absolute value at least four. Thus at grade 67 one has \(\|z\|^2\le3\) and \(D[z]\ge262\). The two squared lengths asserted above follow.

## The ordinary isometry group

The first shell spans \(P_\mathbb R\) because the shifts of \(f\ne0\) span the field. For the antipodal lines in this shell, pairings within one scalar orbit are coefficients of \(Df\bar f\). Off its constant term their absolute values are at most 42. Cross-orbit pairings are coefficients of \(Df^2\), up to sign and shift. The only coefficients of absolute value at least 100 occur at exponents \(1,3,4\) and equal \(-100,116,-112\). These are exact Laurent products; their supports do not collide modulo \(X^n+1\). For independent verification the complete coefficients of \(Df^2\) at exponents \(-10,\ldots,16\) are

    16, 0, 0, −16, 16, −8, 28, −24, −16, −48, 54, −100, 98, 116,
    −112, −24, 62, 40, 44, 24, −36, −56, −48, −16, 16, 32, 16.

The two largest absolute pairings give two perfect matchings between the orbits, with offsets differing by one. Together they form an alternating cycle on all \(2n\) lines. Any isometry preserves its edge colors, so the image of one vertex determines the action on lines. If all lines are fixed, their nonzero pairings along the cycle force a common sign. Thus the action on the first-shell span has order at most \(4n\). [Alternating-cycle argument for the seed](../original-target-2026-12-05/continuation/FULL_PHASE_MARKING_OBSTRUCTION.md)

Restriction to this span is faithful on the entire graph lattice. Its real orthogonal complement is spanned by \(C=(-B,7)R\), which is saturated in \(R^2\) since \((7,B)=R\). On a vector \((-Bz,7z)\), the map \(E\) equals \(Dz\). As \(B\equiv1\bmod 2R\), we have \(D=2u\) with \(u\equiv1\bmod 2R\). It follows that \(u\) is invertible modulo 512 and \(L\cap P_\mathbb R^\perp=512C\). Every nonzero word there has norm at least \(7\cdot512\).

For each ordinary unit coordinate \(e_i\in R\), choose \(l_i\in L\) with \(E(l_i)=1024e_i\), using surjectivity. Its orthogonal projection to \(P_\mathbb R^\perp\) has squared norm \(1024^2\langle e_i,D^{-1}e_i\rangle\le(1024/7)^2\), because \(EE^*=D\succeq49I\). An isometry fixing \(P_\mathbb R\) pointwise therefore moves \(l_i\) by at most \(2\cdot1024/7\). The difference belongs to \(512C\), forcing it to vanish. These projections span the complement, so the isometry fixes the ambient space.

Simultaneous rotation and conjugation preserve the graph and attain the bound of \(4n\). Consequently every compatible full-conductor marking is an odd power of the original shift, and every semilinear isometry induces the identity or conjugation on the scalar field. The two scalar orbits give even parity under every such marking. Conjugation exchanges them. Their root-adjusted phase ratios have degree \(n\) by the seed certificate. In any ordinary orthogonal decomposition each shortest vector lies in one summand, and the connected cycle forces the whole shell into that summand. Sign reversal on a second summand would fix the shell pointwise, which faithfulness excludes.

This family has the explicit shortest vector \((7f,Bf)\). Its parity and marking conclusions concern first-shell readout; the family itself is easy to solve.
