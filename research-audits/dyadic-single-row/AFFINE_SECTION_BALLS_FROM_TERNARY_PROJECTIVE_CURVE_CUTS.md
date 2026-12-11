# Complete affine section balls from ternary projective curve cuts

Let \(K=\mathbb Q(\zeta_{2n})\) with \(n\) dyadic, \(R=O_K\), and \(L\) a marked, possibly nonfree, \(R\)-lattice of fixed native rank \(r\) with rational positive invariant Gram. Write \(q\) for its squared metric and \(s=s_1(L)\) for its least squared canonical slope. Given any rational target \(z\in KL\), the entire closed ball \(\{x\in L:q(x-z)\le B\}\), including every tie, can be listed at each of the following fixed bounds:
\[
\begin{array}{c|c}
r & B\le c s\text{ for any fixed rational }c\text{ in the range}\\ \hline
2 & 0<c<2\exp(5/4)/(3\sqrt3)\\
r\ge3 & 0<c<3\mathrm e/4^{4/3}.
\end{array}
\]
In particular \(c=1.34\) and \(c=1.28\) work, respectively. The cost is bounded-error quantum \(2^{O_{c,r}(\log^2(2n))}\operatorname{poly}(\beta)\), where \(\beta\) includes the original target, lattice, Gram and cap. No incumbent, affine order, unary flag or projective curve is supplied. A saturated native section uses its own Gram and slope; for a rational target outside its span, orthogonal projection and subtraction of the perpendicular squared cost recover exactly this formulation. Negative remaining cap is empty and a zero cap is a membership test.

## Keeping the tag fixed through every component

Use the [affine tag construction and ordinary bracket cuts](PROJECTIVE_BRACKETS_ON_EVERY_COMPONENT.md#an-affine-ball-with-no-supplied-flag). At \(B>0\) form \(V=L\oplus R\) in the metric
\[
             \widetilde q(x,f)=q(x-fz)+\lambda\operatorname{av}_K(f\bar f).
\]
Every feasible \(x\) gives the projective point \([x:1]\); its saturated line has squared determinant scale at most \(B+\lambda\) by the geometric–arithmetic mean. For any reached \(K\)-linear span of native rank \(t\) take its saturated lattice \(P\) in \(V\). Discard spans with zero tag map. Its pure-tag kernel \(P_0\) has rank \(t-1\) in \(L\) and squared scale at least \(s\) when nonzero. The actual tag image is an integral ideal in \(R\); its quotient metric dominates \(\lambda q_0\) because the other term in \(\widetilde q\) is nonnegative. Covolume multiplicativity gives \(g(P)^t\ge s^{t-1}\lambda\). In particular every relevant span satisfies
\[
                  \frac{B+\lambda}{g(P)}
                  \le\frac{B+\lambda}{s^{1-1/t}\lambda^{1/t}} .             \tag{1}
\]
The metric, original tag-one condition and total cap remain fixed throughout.

At native span rank \(t\ge4\), use an ordinary determinant-product cut on each positive-dimensional component spanning that space whenever (1) is strictly below \(\exp(1-1/t)\). This produces an equation nonzero on that component and vanishing on all its protected points. Decompose, recompute actual spans, and recurse as in the cited algorithm. At rank three use the [ternary Gram equation and mixed-bracket curve solver](MIXED_BRACKET_READINGS_ON_PROJECTIVE_CURVES_AND_THE_UNSEEDED_TERNARY_BALL.md#supplying-the-starting-curve-from-a-rank-three-gram). When (1) is strictly below \(\exp(5/6)\), the symmetric-power first term cuts the full projective plane to a curve. This may be done afresh in the whole reached ternary span and its results filtered on the original component. Every geometric integral nonlinear component spans the plane; its short projective points are listed at any fixed ratio to \(g(P)\) by the mixed-bracket theorem. Over a geometrically reducible irreducible plane component all rational points lie in its finite singular locus. Zero-dimensional sets are also read by elimination and number-field factorization. For each resulting projective point, a nonzero tag fixes exactly one rational representative of tag one. Test original membership and cost.

On a projective line component, or in any rank-two span, impose tag one by integer normal form before doing the metric search. If attained this gives an affine unary lattice with difference lattice \(P_0\) in the original metric, \(g(P_0)\ge s\). Choose one integral lift, project the remaining target onto the pure-kernel span and subtract its perpendicular squared cost. The [arbitrary-center unary list](QUASIPOLYNOMIAL_AFFINE_IDEAL_BALLS_AT_EVERY_FIXED_DETERMINANT_MULTIPLE.md) at the remaining cap \(\le B\le c g(P_0)\) returns every physical word on that affine fiber. There is no need to enumerate small projective points with unrelated tags on this line. A rank-one span is a single projective point. Test the original affine conditions and any retained component equations, and deduplicate across branches.

## The two constants

For original rank two take \(\lambda=B/2\). Only rank three needs a projective cut. Its right side in (1) is
\[
                 \tfrac32 2^{1/3}(B/s)^{2/3}<\exp(5/6)
\]
in the stated range. In particular this uses the starting ternary equation at the **ambient** determinant of \(V\), not a lower bound on the second slope of the tagged module. The unary tag-one readout handles every line component, even a component of low determinant relative to \(B+\lambda\).

For all higher source ranks take \(\lambda=B/3\). For \(t\ge4\) the right side is \(\tfrac43 3^{1/t}(B/s)^{1-1/t}\). At \(B/s\le c<3\mathrm e/4^{4/3}<3\) it is largest at \(t=4\), where it is strictly less than \(\exp(3/4)\le\exp(1-1/t)\). At \(t=3\), even the limiting value \(B/s=3\mathrm e/4^{4/3}\) gives only \(4^{1/9}\exp(2/3)<\exp(5/6)\), since \(\log4<3/2\). These strict margins allow all search degrees and rational comparison constants to depend only on \(r,c\). The choice \(\lambda=B/(t-1)\) minimizes the right side of (1) at a given \(t\), explaining the values chosen for the two bounding ranks. This optimization is for (1).

The number of component stages and their degrees depend only on \(r,c\). Saturation, projections, tag-one tests and all residual targets have polynomial original bit lengths in this bounded-depth recursion. Apply the stated clocks of the component eliminations, complete dyadic residue searches and filtration calls, including empty components and false residue leaves, and of each complete unary list even if it contributes no output. Amplification over the charged total and exact final filtering give the claimed bounded error and the complete closed list. In the bounded-degree exceptions one can list directly in bounded ordinary dimension: \(\mu(L)\ge s\) bounds the output size by packing even for an affine center, and exact integer feasibility with box subdivision costs polynomially many bit operations at fixed dimension. The previous uniform affine threshold was \(2\mathrm e/(3\sqrt3)\); a larger measured projective ratio in a particular input still requires its own cut certificate.
