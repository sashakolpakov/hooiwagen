# Logarithmic energy under a reciprocal Laurent filter

Write $\mathcal E(X)=\mathbb E\log|X-Y|$ for independent copies $X,Y$ of a positive random variable, assuming finite absolute logarithmic moments in the calculations below. Normalize $\mathbb E\log X=0$. For every $s>0$,
$$
 \mathcal E(X/s+s/X)-\mathcal E(X)
 =D(s):=\mathbb E\log|XY-s^2|-\log s
 \ \ge\ \mathcal E(X).
$$
In particular, this filter cannot turn a normalized law of nonnegative energy into a law of negative energy. For $X=e^\gamma U$, with $U$ exponential of mean one, $\mathcal E(X)=0$ and the extra energy is strictly positive uniformly in $s$. Here $\gamma$ denotes Euler's constant.

## Comparison for every scale

Put $T=(\log X+\log Y)/2$, $S=(\log X-\log Y)/2$, $t=\log s$, and $g(z)=\log(2|\sinh z|)$. Then $D(s)=\mathbb E g(T-t)$ and $\mathcal E(X)=\mathbb E g(S)$. The characteristic functions satisfy $\phi_S(v)=|\phi_T(v)|$ because they are respectively $|\phi_{\log X}(v/2)|^2$ and $\phi_{\log X}(v/2)^2$. In particular their difference
$$
 d_t(v)=\phi_S(v)-\operatorname{Re}\big(e^{-itv}\phi_T(v)\big)
$$
is nonnegative. The expansions of $|z|$ and $e^{-a|z|}$ in cosines give
$$
 \mathbb E|T-t|-\mathbb E|S|
     =\frac{2}{\pi}\int_0^\infty \frac{d_t(v)}{v^2}\,dv,\qquad
 \mathbb E e^{-a|S|}-\mathbb E e^{-a|T-t|}
     =\frac{2a}{\pi}\int_0^\infty\frac{d_t(v)}{a^2+v^2}\,dv .
$$
In $g(z)=|z|-\sum_{j\ge1} e^{-2j|z|}/j$ all these differences enter with positive signs. The expectations of the partial sums converge to the stated finite energies by monotone convergence on the nonnegative series. Summing under the integral, or using the partial fractions for $\coth$, gives
$$
 D(s)-\mathcal E(X)=\int_0^\infty\frac{\coth(\pi v/2)}{v}\,d_t(v)\,dv\ \ge 0 .
$$
The algebraic factorization of the difference of $X/s+s/X$ at two inputs gives the energy identity in the statement. Without the normalization, $\mathbb E g(S)=\mathcal E(X)-\mathbb E\log X$ while $\mathbb E\log|XY-s^2|-\log s=\mathbb E\log X+\mathbb E g(T-t)$.

## A strict margin for the exponential model

Since $|U-V|$ is again exponential of mean one, the normalized $\mathcal E(X)$ vanishes. The logarithm of an exponential variable has finite first absolute moment and bounded density; its sum and difference have bounded densities too. These facts ensure all previous expectations at each fixed $t$ are finite. Using $\mathbb E U^{iz}=\Gamma(1+iz)$, the reflection formula and the Weierstrass product, the last integral becomes
$$
 D(s)=\int_0^\infty w(v)\,[1-\cos(A(v)-tv)]\,dv,\qquad
 w(v)=\frac{\pi}{2}\coth(\pi v/2)\operatorname{csch}(\pi v/2),
$$
where $A(v)=2\sum_{m\ge1}[v/(2m)-\arctan(v/(2m))]$ is the continuous phase at zero. For $1\le v\le9/8$, writing $x=v/(2m)$ gives
$$
 A(2v)-2A(v)=2\sum_{m\ge1}\big(2\arctan x-\arctan(2x)\big).
$$
The summand in parentheses equals $\arctan(2x^3/(1+3x^2))$. The $m=1$ term gives a lower bound $2\arctan(1/7)>1/4$ on the sum with its prefactor. Its upper bound is $4\sum_m (v/(2m))^3<2$ since $\sum_m m^{-3}\le3/2$. The distance of this phase increment to $2\pi\mathbb Z$ is therefore greater than $1/4$. At least one of $A(v)-tv$, $A(2v)-2tv$ has distance at least $1/12$ to $2\pi\mathbb Z$, by the triangle inequality. On the two disjoint bands $[1,9/8]$ and $[2,9/4]$ the weight satisfies $w(v)\ge \pi e^{-\pi v/2}>1/32$. Integrating over both bands, with the change of variable $v\mapsto2v$ on the second, gives
$$
 \inf_{s>0}D(s)\ \ge\ (1/8)(1/32)(1-\cos(1/12))\ \ge\ 1/(8\cdot32\cdot432)>1/120000 .
$$

For orientation, set $a=s^2 e^{-2\gamma}$. Conditioning on $U$ and integrating the second exponential variable gives the numerical expression
$$
  2\gamma+\tfrac12\log a-\int_0^\infty e^{-u-a/u}\operatorname{Ei}(a/u)\,du .
$$
Numerical minimization gives $D\approx0.608109100649$ at $s\approx1.206234648$. The uniform analytical bound supplies the strict sign independently of this numerical estimate. Both calculations concern the independent continuum law. Applying them to a given sequence of conjugate values additionally requires control of logarithmic singularities.

## The determinant test for arbitrary monomial metrics

Let $W=e^\gamma U$ as above and $e(w)=(w^{u},\ldots,w^{u+d-1})$ with $u$ an integer. A positive definite coefficient metric $H$ has determinant root $\operatorname{nd}(H)=(\det H)^{1/(2d)}$ and evaluation norm $U_H(w)=\|e(w)H^{-1/2}\|_2$. On $d$ independent copies $W_i$, put the $e(W_i)$ into the rows of $V$. Hadamard applied to $VH^{-1/2}$ gives
$$
 \log\operatorname{nd}(H)+\mathbb E\log U_H(W)
 \ \ge\ d^{-1}\mathbb E\log|\det V|
 \ =\ u\,\mathbb E\log W+\tfrac{d-1}{2}\mathbb E\log|W-W'|=0.
$$
For $d\ge2$ the first inequality is strict. Given the first nonzero evaluation row, its inner product with the independent second row after this fixed metric change is a nonzero Laurent polynomial that is positive when both rows coincide. The second row therefore has probability zero of being orthogonal to the first. The strict statement is pointwise in the fixed metric and the fixed dimension; no positive margin uniform in dimension follows.

In fact allow any $d$ distinct integer exponents. After factoring the smallest power from each row, the generalized Vandermonde determinant equals the ordinary Vandermonde times a Schur polynomial. This polynomial in positive $W_i$ has nonnegative integer coefficients and contains a monomial with positive coefficient. Keeping that monomial shows that the expected log of its value is nonnegative. Thus the same obstruction holds for sparse Laurent dictionaries. [Bialternant and tableau formulas](https://www.symmetricfunctions.com/schur.htm)

**Filter and conjugate jointly.** Let $z=\sqrt W e^{i\theta}$ with independent uniform phase. Every finite dictionary of distinct monomials $z^{a_j}\bar z^{b_j}$, with arbitrary integer exponents, obeys the same nonnegative determinant test for every fixed positive Hermitian metric. In the evaluation determinant, condition on the independent radii $W_i$. Its phase monomials are Laurent monomials in the independent $e^{i\theta_i}$. Iterating the one-variable Jensen formula bounds the phase-average of the log absolute determinant below by the log absolute coefficient of the lexicographically largest phase monomial. Sort the column charges $a_j-b_j$ in descending order. The largest monomial assigns these ordered charges to the successive rows; permutations within each equal-charge block give its coefficient, up to a fixed overall sign. That coefficient factors into one radial determinant per block. Within a charge $c$, the row powers of $W_i$ are $c/2+b_j$ for distinct integers $b_j$. Removing the minimum power and applying the Schur-polynomial bound in each block proves the result. The coefficients are nonzero almost surely, since the radii are distinct almost surely. The positive part of the log absolute determinant is integrable by the permutation expansion and the finite absolute log moment. The conditional lower bound then also proves integrability of its negative part. For $d\ge2$ strictness follows from the nonzero real analytic inner product in the second row, as in the univariate test.

**Several independent conjugate values.** For a monomial $\prod_j W_j^{a_j}$ in independent normalized exponential variables, with at least one nonzero integer exponent, its scalar energy is nonnegative. In the comparison for $g(S)$, the symmetric log characteristic function is $\prod_j\{\pi |a_j|v/[2\sinh(\pi |a_j|v/2)]\}$. Each factor is at most one, and at least one is at most the single-exponential characteristic function since $|a_j|\ge1$. The cosine expansion above gives the result. A multivariate dictionary whose exponent set is a finite downset of nonnegative integer vectors also satisfies the determinant test. In each coordinate independently draw a sequence of normalized exponential nodes. Evaluate at the Cartesian grid restricted to the same downset, where row $\alpha$ uses the $\alpha_j$th node in coordinate $j$. Independence between different rows is unnecessary for Hadamard, and every row has the desired product marginal. Replacing monomial $x^\alpha$ by its monic multivariate Newton polynomial $\prod_j\prod_{b<\alpha_j}(x_j-Z_{jb})$ gives a unit triangular column change and a triangular evaluation matrix in any linear extension of the coordinate order. All diagonal factors are node differences with expected log absolute value zero. Common exponent translations preserve this argument.

These determinant bounds concern an embedding-independent metric and normalization using the separate powers of the known principal ideals. They leave room for instance-dependent congruences, filtered submodules or correlations between embeddings. The circular model of $(z,\bar z)$ uses the exact dependence of a value on its conjugate and an independent uniform phase. A general Laurent polynomial expression with separately known arithmetic divisibility can change the determinant normalization.

## Additive perturbations and the scale of a projected ideal

For $Y=U+tV$, $0<t<1$, with independent mean-one exponentials, the density on $y>0$ is $(e^{-y}-e^{-y/t})/(1-t)$. The characteristic function of $Y-Y'$ is $1/((1+v^2)(1+t^2v^2))$. Partial fractions give the density of its absolute value as the signed mixture of two exponential densities of scales $1,t$, with coefficients $1/(1-t^2),-t^2/(1-t^2)$. Integration yields
$$
 \mathcal E(Y)-\mathbb E\log Y=\frac{t\log t}{1-t^2}<0,\qquad
 (\mathbb E Y)(\mathbb E Y^{-1})=\frac{(1+t)\log(1/t)}{1-t}.
$$
The first expression tends to $-1/2$ for equal independent filters, and to zero for a pure single filter. A deterministic ridge $Y=U+\rho$ with $\rho>0$ also gives strictly negative normalized energy, since its raw energy stays at $-\gamma$ while its expected logarithm strictly increases. Here $\mathbb E\log Y=\log\rho+e^\rho E_1(\rho)$ and $\mathbb E Y^{-1}=e^\rho E_1(\rho)$. A fixed ridge in physical units whose ratio to the filter scale tends to zero lacks a fixed margin. The integral $E_1(x)=\int_x^\infty e^{-v}\,dv/v$ uses $x>0$.

There is a separate arithmetic restriction on *creating* an additive perturbation when the only known principal ideal is $(h)$. Let $K=E(\zeta)$ be the standard dyadic quadratic step, $\sigma(\zeta)=-\zeta$, $\xi=\zeta^2$, and $R=\mathcal O_E\oplus\zeta\mathcal O_E$. For $h=a+\zeta b$ let $A=(a,b)\subset E$. This fractional ideal is computable without $h$ by projecting an ordinary basis of $(h)$ to either coefficient lane. Indeed the lanes of $h(x+\zeta y)$ are $ax+\xi by$ and $bx+ay$, and $\xi$ is a unit. Consequently $(h)\subset AR$ and both $h_\pm=(h\pm\sigma h)/2$ lie in $AR$. This formula also applies at the ramified prime, without taking a half-integral trace ideal. If $(h)$ is extended from the lower field, then $AR=(h)$.

Assume $h$ is real positive and compare this projection with the independent model in which the pair $(h,\sigma h)$ has the law of two independent exponentials each scaled to have geometric mean $g=|N_{K/\mathbb Q}h|^{1/[K:\mathbb Q]}$. The law of $(h+\sigma h)/(2g)$ has raw energy $1/2-\log 2$. The negative projection $(h-\sigma h)/(2g)$ has the same raw energy since the two-sample difference of the signed sum is distributed as the difference of the unsigned sum. Their common overideal $AR$ has root norm $g_A=(NA)^{1/[E:\mathbb Q]}$. In units of $g_A$ either raw energy becomes $1/2-\log 2+\log(g/g_A)$. A small computable projection defect $\log(g/g_A)<\log 2-1/2$ therefore preserves the negative sign in this model. The full joint ideal $I=(h)$ can have much larger norm than this overideal, and the two-lane density calculation alone supplies no general small-defect guarantee. Applying a finite nodal evaluation test to $h_-$ must permit a real generator of either sign at each embedding. The element lies in the indicated known overideal irrespective of principality of $A$; the calculation does not assert $h_\pm R=AR$.

## Knowing the doubled phase

In a supplied coefficient ideal $fR$, a semilinear conjugation can give $f/\bar f$ up to torsion. Even granting its exact value at every embedding, the circular Gaussian model has one unresolved sign. Conditional on a doubled phase, $f$ is a fixed unit complex scalar times $T=\varepsilon\sqrt W$ with an independent uniform sign. For an independent copy,
$$
 \mathbb E_{\varepsilon,\varepsilon'}\log|\varepsilon\sqrt W-\varepsilon'\sqrt{W'}|
       =\tfrac12\log|W-W'|.
$$
Consequently $\mathcal E(T)=\mathbb E\log|T|=0$. For consecutive Laurent powers the determinant test still applies to a metric chosen as any measurable function of the known doubled phase, with finite log moments. Sample all Vandermonde rows at the same doubled phase using conditionally independent radii and signs, apply Hadamard, and average over the common phase. This says what the phase alone can certify in this model.

If the signs could be oriented with a bias $b=\mathbb E\varepsilon$ independent of the radii, the signed square-root law would instead have energy $-b^2\mathbb E\log(\sqrt W+\sqrt{W'})\le-b^2\log 2$. Indeed the probabilities of agreeing and opposite signs are $(1+b^2)/2$ and $(1-b^2)/2$; the two logarithms sum to $\log|W-W'|$. Pointwise arithmetic–geometric mean gives the last inequality after averaging. In particular a directed phase and a phase known only modulo $\pi$ have different interpolation bounds. Generating such an orientation from general ideal data is open here.
