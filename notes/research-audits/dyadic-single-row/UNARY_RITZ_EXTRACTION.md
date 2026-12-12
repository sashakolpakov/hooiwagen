# Conditional extraction on a unary marked cube

Alexander Kolpakov

The [full-Gram variational search](PHYSICAL_POLYNOMIAL_RITZ_SEARCH.md) can miss every short primitive word even on a single free ring generator. Use its **exact least degree-one amplitude and conditional ratio minimization**. For every dyadic degree \(n\ge2\) we give input presentations indexed by an integer \(a\ge2\). For every fixed cap \(K\), the presentations returning squared energy at most \(K\) have natural density zero in \(a\). The true minimum is one. The conclusion covers every coordinate order, retaining the incumbent, dividing by the ordinary gcd and optimizing over integral ring multiples of the resulting word. Cube recognition or ordinary planar reduction solves this control. Exact optimization on its saturated field line would also solve it, since the saturated line is the entire unary lattice.

Start with the canonical coefficient cube \(R_n\). Pair sites \(j,j+n/2\), which physically form \(X^j\mathbb Z[i]\). On the first pair use the written basis with columns
\[
 B_a=\begin{pmatrix}a&2a+1\\1&2\end{pmatrix}.
\]
On each remaining pair use \(B_{\lfloor a/2\rfloor}\). These changes have determinant minus one and transport the original mark by integral conjugation. Write \(A=a^2+1,\ B=(2a+1)^2+4,\ C=a(2a+1)+2\) for the two diagonal and the off-diagonal entries of the first Gram block. Since \(AB=C^2+1\), the box radius from the cheapest written column in degree two is \(R=C=2a^2+a+2\). At higher degree the incumbent is \(\lfloor a/2\rfloor^2+1\), and the largest inverse diagonal is \(B\). Thus \(R=a^2+c_0a+O(1)\) with \(c_0\) constant on each parity progression. Put \(s=R(R+1)/3,\ t=s(3R^2+3R-1)/5,\ L=(t/s-s)/s=(4-1/s)/5\).

After removal of the common scalar shift the pencil on the first pair is \(s\left(\begin{smallmatrix}LA&2C\\2C&LB\end{smallmatrix}\right)\). Dividing by \(sa^2\), its limit has diagonal entries \(4/5,16/5\), off-diagonal 4, and a simple negative least eigenvalue. The other pairs give one fourth of that limiting matrix. For all sufficiently large \(a\) the unique least amplitude up to scalar is \(x-dy\) on the first pair alone, where \(d>0,\ d^2+L(B-A)d/(2C)-1=0\). Variables from the other pairs pin to zero in any order: inductively their previously fixed coordinates are zero and the unfixed neighbors have mean zero, independently of the amplitude. Put \(d_0=(\sqrt{109}-3)/10\); then \(d\to d_0\).

Suppose \(x\) is fixed first in the active pair. Its conditional objective as a function of \(z=x^2\), up to a constant, is
\[
 Az+\frac{d^2[B(t-s^2)+4dCs^2]}{z+d^2s}.
\]
The minimum over nonnegative real \(x\) occurs at \(x_*^2=s[d\sqrt{(B/A)L+4d(C/A)}-d^2]\). Its limiting ratio to \(R^2\) is \([d_0\sqrt{16/5+8d_0}-d_0^2]/3\), strictly between zero and one. Monotonicity on both sides puts every minimizing integer magnitude within one of \(x_*\). In degree two it therefore has expansion \(ca^2+c_1a+O(1)\), where
\[
 c^2=(4/3)[d_0\sqrt{16/5+8d_0}-d_0^2].
\]
Indeed \(x_*/a^2\) is analytic in \(1/a\) near zero, by the positive simple roots in its expression. At higher degree insert the expansion of \(R\) above in \(s,L\); this halves the leading constant and changes the linear term by a constant on each parity progression. The leading constant is irrational. If \(u=3c^2/4\) in the displayed formula were rational, then \((u+d_0^2)^2=d_0^2(16/5+8d_0)\) under both real embeddings. At the other conjugate of \(d_0\) its right side is negative.

The second pin is a nearest integer to \(-Cx/B\), inside the box and at positive amplitude for large \(a\). After an overall sign take \(x>0\). If the primitive physical output is \((P,Q)\), inversion gives
\[
 x=g[(2a+1)Q-2P],\qquad y=g(P-aQ),\qquad g=\gcd(x,y)>0.
\]
For \(Q=0\) this forces \(y=-x/2\), whose discrepancy from the conditional optimum is \(x(2a+1)/(2B)>1/2\) eventually. For each fixed \(P,Q\) with \(Q\ne0\), integrality requires \(g=(c/(2Q))a+c_{P,Q}+O(1/a)\) on each parity progression, using the leading constant appropriate to the degree. The slope is irrational. Such integrality can hold only on a density-zero set: for each fixed block length \(b\), the first \(b\) multiples of the irrational step have positive minimum circle separation. Once the error is smaller than half that separation, at most one index in each block is possible. Let \(b\) grow. There are only finitely many \(P,Q\) of bounded squared norm.

For the reverse order swap \(A,B\), using \(r=1/d\) and \(r_0=(\sqrt{109}+3)/10\). The squared leading constant in degree two becomes \((4/3)[r_0\sqrt{1/5+2r_0}-r_0^2]\), positive and below one (use \(1.34<r_0<1.35\)). The conjugate makes \(1/5+2r_0\) negative, giving irrationality as above. The nearest second coordinate to \(-Cy/A\) is inside the box since \(|y|/R\) tends to a number below \(1/2\). For \(Q=0\), \(x=-2y\) differs from the optimum by \(a|y|/A\to\infty\); otherwise use \(g=y/(P-aQ)\). This gives density zero for success in either order. The incumbent grows quadratically in \(a\), and multiplication by the normalized physical word \(P+iQ\) scales every squared coefficient length by \(P^2+Q^2\). Neither postprocessing repairs the bound.

The parameter measures written presentation complexity; these inputs belong to one isometry class at each degree. The result concerns exact linear amplitudes with the stated greedy pins. The four-track result in the main note separately treats every rational witness at an integral threshold, including binary splitting.

**A quantitative loss.** For every fixed \(\varepsilon>0\) the retained squared energy exceeds \(a^{1/7-\varepsilon}\) on a set of natural density one. For an \(x\)-first pin write \(y=-Cx/B+e\), \(|e|\le1/2\). Before gcd division the physical coordinates are \(-2x/B+(2a+1)e\) and \((2a+1)x/B+2e\). The first is \(O(a)\) and the absolute second is \(\gg a\). For a \(y\)-first pin \(x=-Cy/A+e\), the coordinates are \(y/A+ae\) and \(-ay/A+e\), with the same bounds. In particular \(|P/Q|\) is uniformly bounded. This makes the remainder in the expansion
\[
 2Qg=x/[a+1/2-P/Q]=ca+\beta_{P,Q}+O(1/a)
\]
uniform in the possible primitive outputs on a fixed parity progression. For the reverse order use \(-Qg=y/[a-P/Q]\) after making the first pin positive. Each leading constant \(c\) has algebraic degree at most eight by its explicit nested radicals. The elementary irrationality bound for an algebraic number gives \(\|cj\|_{\mathbb R/\mathbb Z}\gg |j|^{-7}\) for nonzero integral \(j\): evaluate its fixed minimal polynomial at the nearest rational of denominator \(|j|\), clear denominators, and use the mean value theorem on a compact interval around \(c\).

If two parameters in \([Z,2Z]\) on the same progression give the same physical pair, subtraction gives \(\|c(a-a')\|\ll 1/Z\). Their separation is therefore \(\gg Z^{1/7}\). There are \(O(1+E)\) integral physical pairs of energy at most \(E\), so the fraction of such parameters is \(O((1+E)Z^{-1/7})\). The union over both orders and both parities changes only the constant. Take \(E=(2Z)^{1/7-\varepsilon}\) for \(0<\varepsilon<1/7\) and sum dyadic intervals. The larger-\(\varepsilon\) cases follow from this bound as well.

In degree two this conclusion also holds for any linear amplitude of Rayleigh quotient at most \(\lceil\lambda_1\rceil\), provided the coordinates are chosen by conditional ratio minimization. The eigengap of the two-by-two pencil is \(s\sqrt{L^2(B-A)^2+16C^2}=\Theta(a^6)\). A unit trial vector within one of the least quotient has angle \(O(a^{-3})\) to the least eigenspace. Thus it has amplitude ratio \(d+O(a^{-3})\), up to scalar. The first-pin formula has derivative \(O(a^2)\) in \(d\) in a fixed neighborhood of the positive limit; the reverse-order formula has the same property in \(1/d\). The real optimum changes by \(O(a^{-1})\), preserving the uniform \(O(1)\) remainder, all divisibility estimates and the density bound. The quotient once a first coordinate is fixed and the partner is the last variable equals its actual energy at positive amplitude. This argument does not treat interval bisection in place of conditional ratio minimization.

The [exact finite check](../../../code/research-audits/dyadic-single-row/check_physical_ritz_search.py) compares the quadratic-algebraic conditional ratios without evaluating square roots in floating point. At \(a=4\) the reverse order repairs the forward miss. At \(a=16,32,64\) both orders miss, including gcd and incumbent comparison. For \(a=64\) their retained energies are 4097 and 2626, with actual minimum one.

## The implemented binary splitting rule

The planar sign estimates below also yield a basis construction for every marked input. [Proof for arbitrary inputs](ALL_CLASS_RITZ_PRESENTATIONS.md)

In degree two the lower-half-preferring binary rule in the [implementation](../../../code/research-audits/dyadic-single-row/polynomial_ritz_word.py) has retained energy at least \((a-8)^2\) for **every sufficiently large** \(a\), in either coordinate order. This applies to every rational threshold witness computed as in the main note.

Use normalized coordinates \(X=x/R,\ Y=y/R\). After positive rescaling, the signed conditional loss converges uniformly in these coordinates to
\[
 ((X+2Y)^2-\Lambda)(X-d_0Y)^2,\qquad
 \Lambda=(29/5-4d_0)/3 .
\]
Indeed the normalized Gram converges to \((X+2Y)^2\). Dividing the linear Ritz value by \(a^2R^2\), the trace shift tends to \(5/3\) and the smallest block eigenvalue term tends to \((4/5-4d_0)/3\). Ceiling changes this limit by zero. Every threshold witness has the same limiting amplitude up to a scalar, by the eigengap argument above.

Either half can be retained at the first split. The following table gives subsequent strict lower-half sign decisions. The second path holds uniformly at every individual first-coordinate pin in the retained first interval. The last column is the upper bound from the resulting real rectangle.

| First axis | Initial half | Next four splits | Second-axis splits | \(X+2Y\) at most |
|---|---|---|---|---:|
| \(x\) | left | LLLL | RLL | \(-7/16\) |
| \(x\) | right | RLLL | LRLL | \(-3/16\) |
| \(y\) | left | RLLL | RL | \(-3/8\) |
| \(y\) | right | LLLL | LL | \(-3/8\) |

The [rational sign verification](../../../code/research-audits/dyadic-single-row/check_unary_ritz_bisection.py) uses \(d=74403/100000\), whose error is less than \(10^{-5}\) by the quadratic defining \(d_0\). It integrates the displayed quartic by monomial power sums. For a variable pin in the first interval it encloses the conditional polynomial by its five Bernstein coefficients after affine rescaling to \([0,1]\). All tested conditional means or enclosures have distance greater than \(1/25\) from zero. The derivative of the displayed density in \(d\), including its effect on \(\Lambda\), has magnitude below 40 on the square for \(d\) between the two values. Thus the signs also hold at \(d_0\). All finitely many normalized discrete interval averages converge to these integrals uniformly over first pins, with endpoints tending to the listed dyadic endpoints; this follows termwise for the quartic. A strictly negative half has positive mass, and a positive half is rejected by the implementation. This proves \(|x+2y|>R/8\) for all sufficiently large \(a\).

The raw physical coordinates are \((a(x+2y)+y,x+2y)\). Their ratio has absolute value at least \(a-8\), unchanged by gcd division, and the normalized second coordinate is a nonzero integer. The incumbent has energy \(a^2+1\). This proves the lower bound, also after optimization over nonzero integral ring multiples in the Gaussian lattice. At \(a=64\) the general implementation retains energy 4097 in both orders. At \(a=2^{50}\) it makes 206 binary splits in each order and retains \(a^2+1\). Ordinary planar reduction gives energy one.
