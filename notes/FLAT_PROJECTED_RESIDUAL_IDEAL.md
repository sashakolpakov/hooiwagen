# An almost coefficient metric on all feasible residuals

The exact two-track construction can make the projected metric on the ideal of all graph residuals arbitrarily close to a scalar coefficient norm, while preserving an arbitrary input metric in their integral lifts. This addresses a different search from listing the entire row image. The competitors below belong to the ideal containing the winning residuals, and can be primitive in that ideal.

Before clearing the row denominator, the graph residual ideal is \(FI\). Identify \(Fx\) with \(x\in I\). At a complex embedding the minimum over the real fiber at residual \(u\) is \((w+\|a\|^{-2})|u|^2\) by orthogonal projection. The weight on \(I\) is therefore
\[
 \beta_\sigma=\Delta_\sigma+
     \frac{1}{U_\sigma^2+(1+U_\sigma)^2/|\sigma F|^2}.
\]
The integral graph lift has weight \(A^2\sigma\alpha\). [Exact transfer and graph separation](EXACT_TWO_TRACK_METRIC.md)

Fix \(0<\eta=2^{-j}\le1/4\) and a cold-place bound \(2^{-k}\). Take a power of two \(l\), \(A=l^4\), \(M=l^3\), and \(\epsilon=\min(\eta,2^{-k})/128\). Enlarge \(l\) until at every embedding
\[
 A\sqrt{\sigma\alpha}\ge 32M/\eta,\quad
 2nA\sqrt{\sigma\alpha}+n^2\le\epsilon M^2/4,\quad
 M\ge4,\quad \epsilon M^2\ge2 .
\]
Doubling \(l\) reaches these inequalities with polynomial logarithmic size, using coefficient bounds on \(\alpha,\alpha^{-1}\). Prescribe \(D_\sigma=M^2\) at the chosen pair and \(D_\sigma=\epsilon M^2\) elsewhere. Choose \(F\in e+R\) within embedding error \(n\) of \(\sqrt{A^2\sigma\alpha-1-D_\sigma}\) by Fourier coefficient rounding as in the transfer proof. Then \(|\Delta_\sigma-D_\sigma|\le\epsilon M^2/4\) and \(|\sigma F|\ge16M/\eta\). All deficits are positive.

Use \(U=t^{n^2s}+1/M\) with the earlier filter. At cold places require \(t^{n^2s}\le\eta/(32M)\). Enlarge \(s\) for the off-graph determinant separation and \(1/U_{\rm hot}^2\le\eta M^2/8\). For \(n=2\) use a large positive integer at the sole place. All choices have polynomial bit length. At a cold place, for \(b=U^2+(1+U)^2/|\sigma F|^2\), we have \(1\le M^2b\le(1+\eta/32)^2+\eta^2/64\le1+\eta/8\). The eigenvalue increment is \(\Delta_\sigma b<2^{-k}\). At the hot place the reciprocal term in \(\beta_\sigma\) is at most \(1/U_{\rm hot}^2\). Consequently at every place,
\[
                (1-\eta)M^2\le\beta_\sigma\le(1+\eta)M^2 .
\]
Row denominator clearing preserves this assertion with the corresponding identification of the rescaled ideal.

## Exponentially many cheaper classes even after minimizing over all units

Here is a family in growing dyadic degree \(n\ge128\). It has an explicit shortest word. Its purpose is to distinguish the cost of a residual class from the cost of lifting it. Put \(\pi=1-\zeta\), \(a=n/8-1\), and take the free source \(I=R\) with \(q(x)=q_0(x/\pi^a)\). The source has polynomial written bit length. An integer common rescaling gives an integral invariant Gram if desired.

For an integral word \(z\) of exact \(\pi\)-valuation \(b<n\), the Hamming weight of its coefficient reduction modulo two is at least \(2^{\operatorname{popcount}(b)}\). Indeed \((2)=(\pi)^n\) and the reduction is in \(\mathbb F_2[X]/((1+X)^n)\), of exact \((1+X)\)-valuation \(b\). Write its polynomial as \(f_0+X^{n/2}f_1\). If \(b<n/2\), \(f_0+f_1\) has valuation \(b\) and weight at most the original weight. Otherwise \(f_0=f_1\), the weight doubles, and \(f_1\) has exact valuation \(b-n/2\). Induction proves the bound. This is the classical binary weight-retaining inequality. [Massey, Costello and Justesen, Theorem 1.1](https://backend.orbit.dtu.dk/ws/files/4637283/J%C3%B8rn.pdf#page=3)

If \(x/\pi^a\) is not integral, \(2x/\pi^a\) is integral with exact valuation in \([n-a,n-1]\). Such a valuation has its first three binary digits one and at least one more one. Hence \(q_0(2x/\pi^a)\ge16\). It follows that the source minimum is one and its entire shell consists of \(\pi^a\) times the \(2n\) roots of unity. Every unit associate of a winning \(x\) has exact valuation \(a\) and coefficient squared norm at least \(2^{\operatorname{popcount}(a)}=n/8\).

Put \(s=n/32\). Each subset \(S\subseteq\{1,\ldots,s\}\) gives a primitive word
\[
            y_S=1+\sum_{j\in S}(\zeta^j-\zeta^{-j}),\qquad
            q_0(y_S)=1+2|S|\le1+n/16 .
\]
Its constant coefficient is one. These words give at least \(2^s/(2n)\) distinct principal ideals. In fact \(y_S+\bar y_S=2\), so the map \(y\mapsto y/\bar y\) is injective on this slice: solve \(y=2t/(1+t)\) for \(t=y/\bar y\). If two words differ by a unit \(u\), their ratios differ by \(u/\bar u\), a root of unity by Kronecker's theorem. There are just \(2n\) such roots.

For \(\eta\le1/4\), the projected squared cost of \(Fy_S\) is at most \((1+\eta)M^2(1+n/16)<(1-\eta)M^2 n/8\), strictly below **every** unit associate of **every** winning residual. Minimizing each competing class's cost over its units preserves this strict ordering. Each competitor already has an integral graph lift, and none of its associates can have a shortest physical lift. Thus a search through the residual ideal \(FR\) in increasing unit-minimized projected cost encounters at least \(2^{n/32}/(2n)\) losing classes before any winner. At degree 4096 the analytic lower bound is \(2^{115}\). The general exact-row-image construction can also arrange \(aR^2=FR\) while retaining the flat metric. [Exact row image](EXACT_RESIDUAL_IMAGE.md)

This counts actual residuals in the entire image of the feasible graph. The ideal generated just by the shortest residuals in this example is the smaller ideal \(F\pi^a R\). A solver able to identify that valuation from the input can exploit it. The result is a bound on the specified cost-ordered enumeration, not on exact SVP. The comparison in this section is a proof for all the stated degrees, not a run of a degree-4096 target solver.

## The shortest words can generate the entire nonprincipal image

There is also an explicit family where the ideal generated by the unknown shortest residuals already equals the entire row image. Let \(n=64e\ge256\) be dyadic and \(\xi=\zeta^e\). In \(\mathbb Z[\xi]\) take \(P_0=(257,\xi-9)\), and set \(P=P_0R\). In coefficient coordinates the extension is an orthogonal sum of \(e\) copies of \(P_0\). At the base, \(9\) has order 128 modulo 257, excluding coefficient energy one or two, while \(y_0=1-\xi-\xi^8\) has energy three. Thus every shortest word in the extension is a signed ternary. The existing denominator argument proves \(P\) nonprincipal in every extension. [Base prime and proof of nonprincipality](DUAL_ORBIT_TRACE_SVP.md)

The shortest words generate \(P\). Indeed \(y_1=1-\xi^4+\xi^{29}\) also vanishes at 9. Their absolute field norms at degree 64 are 1,707,203,969 and 962,076,673, whose gcd is 257. The ideal \((y_0,y_1)\) lies in \(P_0\) and its norm divides both integers, hence equals 257. Extension gives the assertion. In particular, no one shortest word generates this ideal. [Exact resultant and parity check](../code/experiments/flat_residual_unit_classes.py)

Let \(g=2/(1-\zeta)=1+\cdots+\zeta^{n-1}\). Present the source as \(I=gP\), with \(q(x)=q_0(x/g)\). It has minimum three. Since every ternary shortest word \(y\in P\) is nonzero modulo \(\pi\), each winning word \(gy\), and every unit associate, has exact \(\pi\)-valuation \(n-1\). Modulo two its coefficients are all odd. Its coefficient energy is at least \(n\).

For \(s=n/256\) and the same trace-two polynomials \(y_S\) above, use \(x_S=2y_0y_S\in 2P\subset I\). The three monomials of \(y_0\) lie at different multiples of \(e\), and the signed exponents of \(y_S\) lie between \(-s\) and \(s\) with \(2s<e\). No products collide modulo \(n\). Therefore \(q_0(x_S)=12(1+2|S|)\). Some coefficient has absolute value two, excluding divisibility in \(I\) by any odd rational prime. Also \(x_S/2=y_0y_S\) is nonzero modulo \(\pi\), whereas \(I\subseteq(\pi)\). Thus \(x_S\) is primitive in \(I\). Multiplication by the fixed \(2y_0\) preserves distinction of unit classes. For \(n\ge256\) and \(\eta\le1/4\), the upper price \((1+\eta)M^2\,12(1+2s)\) is strictly below \((1-\eta)M^2n\).

Use the [exact image construction](EXACT_RESIDUAL_IMAGE.md). The shortest physical words now generate the full nonprincipal row ideal \(FI\), before common denominator clearing, because they generate \(I\) in graph coordinates. Nevertheless there are at least \(2^{n/256}/(2n)\) distinct primitive unit classes preceding the winning classes under the unit-minimized projected cost. The competitors lie in \(\pi I\) in graph coordinates, while the winners lie outside it. A valuation test can distinguish them in this family. Individually supplied labels can also be priced through the cutoff by the explicit graph inverse: before clearing, a graph residual \(u\) lifts to \((u/F,u)\), and every off-graph lift exceeds the cutoff. The cost of selecting labels, even when each affordable lift can be priced exactly, is the issue addressed by the count.
