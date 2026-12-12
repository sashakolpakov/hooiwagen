# Exact logarithmic cycle prices for a rational multiplier

Alexander Kolpakov

Let \(m>1\) be odd, \(\xi\) a unit with \(\xi^n=-1\bmod m\), and \([s]_m\) the centered integer representative. On nonzero centered scalar states the edge \(v\to u=[\xi v]_m\) costs \(v^2\). Given positive units \(a,b\) with \(a\xi=\pm b\bmod m\) and \(b>a\), the following algorithm computes the full range of a logarithmic price, including all constraints from edges with \(a|u|>b|v|\). If its sharp lower bound equals the actual minimum mean, the algorithm certifies equality and returns an attaining orbit without a supplied root. Otherwise it certifies the failure of this price family. The running time is polynomial in \(n\) and the binary input length, including unsuccessful tests. [Integer multiplier and wrap bounds](LOGARITHMIC_WRAP_CYCLE_PRICES.md) · [Free-period reduction](MONIC_FREE_PERIOD_MINIMUM.md)

## The two exact extrema

Put \(\rho=b/a\). Use the potential
\[
 F_\eta(v)=\eta\frac{\ln|v|}{\ln\rho}-\frac{a^2v^2}{b^2-a^2}.
\]
Summing its differences around any cycle preserves the mean. At \(x=b|v|,\ y=a|u|\) the desired inequality \(v^2+F_\eta(u)-F_\eta(v)\ge\eta\) becomes
\[
       x^2-y^2\ \ge\ \tau\ln(x/y),\qquad
       \tau=(b^2-a^2)\eta/\ln\rho .
\]
Thus the full feasible interval for \(\tau\) is
\[
        \max_{x<y} R(x,y)\ \le\tau\le\ \min_{x>y}R(x,y),
        \qquad R(x,y)=\frac{x^2-y^2}{\ln(x/y)}.
\]
An empty backward side imposes no constraint. Edges with \(x=y\) always have equality. Every orbit uses a strictly forward edge since the product of \(x/y\) around a cycle of length \(l\) is \(\rho^l>1\).

The function \(H(x,y)=\sqrt{R(x,y)}\) on positive coordinates is homogeneous and concave, strictly so between nonproportional points. To verify this, write \(H=yg(x/y)\) where \(g(t)=\sqrt{(t^2-1)/\ln t}\) and \(g(1)=\sqrt2\). For \(z=\ln t\ne0\), differentiation gives \(g''(t)<0\) precisely when
\[
        2z^2+2z\sinh(2z)-3(\cosh(2z)-1)>0 .
\]
The constant and quadratic terms vanish. The coefficient of \(z^{2j}\) for \(j\ge2\) is \(2^{2j}(2j-3)/(2j)!>0\). Continuity at one and the perspective formula give the asserted concavity.

For each congruence sign take the full-rank planar lattice of integer pairs \((V,U)\) satisfying \(aU=\pm bV\bmod m\). Intersect it with \(1\le V,U\le(m-1)/2\) and either \(bV-aU\ge1\) or \(aU-bV\ge1\). These are exactly the two possible signs of the physical edge's absolute coordinates. Changing to an HNF basis gives ordinary rational polygons of polynomial binary size.

* In a forward polygon enumerate the vertices of its integer hull. They include **every** minimizer of \(H(bV,aU)\). A nonvertex attaining the minimum would be a convex combination of minimizing vertices, and strict concavity forces them onto one positive ray. Homogeneity then prevents distinct points of equal value on that ray. The vertex count and enumeration time in fixed dimension are polynomial in the input bits. [Cook, Hartmann, Kannan and McDiarmid](https://www.math.uwaterloo.ca/~bico/papers/ippoints.pdf) · [Fixed-dimensional hull enumeration](https://optimization-online.org/wp-content/uploads/2009/06/2329.pdf)
* In a backward polygon minimize the convex function \(-H(bV,aU)\) on its integer points. A comparison-only discrete convex minimization algorithm suffices. In HNF coordinates take an origin-centered integer-radius ball containing the polygon. Extend the ordering to the ball by using the positive maximum linear inequality violation at exterior points and \(-H<0\) inside. This order is discrete convic in the sense of the cited theorem: for an exterior reference point, all lower points have no larger convex violation, so the cone pointing away from them retains at least the reference violation. For an interior reference point all lower points are inside, where the same cone property follows from convexity; an exterior result already has larger value. Theorem 1 in dimension two uses \(O(\log R_0)\) integer comparison calls and \(\operatorname{poly}(\log R_0)\) bit operations for a search ball of radius \(R_0\). If its returned point is exterior the polygon has no integer point. [Veselov, Gribanov, Zolotykh and Chirkov, Theorem 1](https://arxiv.org/pdf/2011.00598#page=13)

Each comparison of two interior values reduces to comparing products of a fixed number of positive integer bases raised to binary integer powers, after clearing the two logarithmic denominators. Use positive logarithms by interchanging \(x,y\) in the ratio when necessary. Equality and strict order both have deterministic polynomial bit cost in this fixed-base-count regime. The result can be stored exactly as the attaining integer pair and its logarithmic expression. [Etessami, Stewart and Yannakakis](https://arxiv.org/abs/1304.5429)

## Returning a physical minimizer

If the lower endpoint exceeds the upper endpoint, the canonical family supplies no feasible price. Otherwise let \(R_*\) be the attained upper endpoint. Its certified mean is \(\eta_*=R_*\ln(b/a)/(b^2-a^2)\). A cycle at equality uses only tight edges and at least one strictly forward edge. Its starting absolute value on that edge therefore belongs to the polynomial vertex list above. For each forward vertex attaining \(R_*\), replay the actual multiplier \(\xi\) from the positive representative \(v=V\); its negative gives the sign mate. The signed input closes after \(n\) steps, and the ordinary orbit after at most \(2n\). Compute its exact rational mean and compare with \(\eta_*\) by the same power-product comparison. A match attains the global minimum, and exhausting the list without a match proves that this valid lower bound is strict. The signed coefficient word follows by taking \(n\) consecutive centered residues. Composite moduli and nonunit starting states are included. On the unary guarded compiler with \(\mu<L\), the signed grade is \(\alpha n\) times the winning mean.

The tap is a supplied rational representation of the multiplier. The integer tap and its inverse come from the input directly; an ordinary Gauss-reduced basis of \(b-\xi a=0\bmod m\) gives additional candidates in polynomial bit time, each checked for the unit condition. These deterministic choices do not optimize over all rational representations. If \(|a|>|b|\), reverse the cycle and exchange numerator and denominator; the sum of the site costs is unchanged. Signs disappear in the absolute readings and the physical replay restores them. Equal absolute unit coefficients give multiplier \(\pm1\), whose scalar minimum is one.

## A strict gap even with two free coefficients

At \(m=17,n=8,a=2,b=3,\xi=10\), the multiplier has order 16 and all nonzero states form a single orbit. Suppose the potential \(F(v)=\kappa\ln|v|+\theta v^2\) certifies the true mean \(\eta\). Every edge must have equality. The two edges \(2\to3\) and \(4\to6\) force \(\theta=-4/5\) and \(\eta=\kappa\ln(3/2)\). But \(1\to-7\) requires \(\kappa\ge (187/5)/\ln(14/3)\), whereas \(5\to-1\) requires \(\kappa\le(221/5)/\ln(15/2)\). These bounds conflict, as \((15/2)^{187}>(14/3)^{221}\). The polynomial pricing result concerns the displayed canonical relation between \(\eta\) and the logarithmic coefficient. It does not solve unrestricted separation for all possible unary cycle inputs.
