# One exact Euclidean minimum recovers the hidden assignment

Use the free rank-two modules \(L_a\) and notation of the [fixed-prime membership construction](MEMBERSHIP_VERSUS_MARKED_GRAM.md). A single exact value with polynomially many written bits can replace the \(f+1\) values in a unique-witness trial. The earlier construction keeps the numerical minimum polynomial.

Set \(B=M^2+f,\ c=\sum_{j<f}2^jX^j,\ D=64(B+1)2^f\). Use the canonical coefficient metric and the linear map
\[
             T(x,Mz)=(Dx+cz,\ DMz).
\]
It commutes with the scalar mark. Membership in \(TL_a\) is a polynomial-size circuit: recover \(z\) from the second entry, test divisibility of the first minus \(cz\) by \(D\), and apply the existing predicate. A common ambient period is \(D^2M3^k\) by the inverse-coordinate formulas. The ambient index \(D^{2N}M^N3^{kf}\) is known independently of \(a\).

Dividing the new squared metric by \(D^2\) alters every old energy by a relative amount at most \(\delta=\eta+\eta^2\), with \(\eta=\|c\|_1/(DM)<1/[64(B+1)]\). This follows from the coefficient convolution inequality and \(2M\|x\|\|z\|\le q_0(x)+M^2q_0(z)\). At an old minimum \(\mu\le B\), \((1-\delta)(\mu+1)>(1+\delta)\mu\) excludes every higher integral grade. The old minima form a single signed-rotation orbit and remain tied. The new minimum is exactly
\[
 \nu=D^2\big(M^2+\operatorname{wt}(a)\big)
        +2D\sum_{j<f}2^j a_j+q_0(c).
\]
Reducing \((\nu-q_0(c))/(2D)\) modulo \(D/2\) recovers the assignment since \(D/2>2^f\). Both the input and exact output have polynomial bit length in \(f\). The numerical scale in the one-call version grows exponentially.

The marked-Gram algorithm survives. Use cap \(\lceil D^2(1+\delta)B\rceil\). The full lattice's squared normalized determinant is \(D^2M3^{k/2}\), which exceeds the cap. The canonical filtration retains a single line containing the whole shortest orbit. Its saturated metric at \(z\) is \(q_0((Da+c)z)+D^2M^2q_0(z)\), so its squared normalized determinant is at least \(D^2M^2\). The cap divided by this lower bound is less than \(3/2\) for \(f\ge2\). The unary closed-ball algorithm therefore returns the complete minimum in quantum quasipolynomial bit time. In the native embedded basis the slope is readable after undoing the public map. This strengthens the value query in the membership-circuit reduction; it supplies no SAT-to-marked-Gram map.
