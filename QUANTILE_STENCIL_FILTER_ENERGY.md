# Deterministic quantile nodes for a negative logarithmic energy

Let $\nu$ be a probability law on $[0,\infty)$ with density at most $C\ge1$ and $\Pr(Z>u)\le C_0e^{-c_0u}$. Suppose its logarithmic energy is $\mathcal E=\mathbb E\log|Z-Z'|=-\epsilon<0$ for independent copies. In the normalized application the geometric mean of $Z$ is one. Constants below depend only on $C,C_0,c_0$. There is a deterministic choice of $d=O(\epsilon^{-1}\log(2/\epsilon))$ nodes for $0<\epsilon\le1$ with a strictly negative evaluation bound. These nodes depend only on the prescribed law.

Take the midpoint quantiles $z_i=F^{-1}((i-1/2)/d)$ and let $\nu_d=d^{-1}\sum_i\delta_{z_i}$. Let $C_d$ have as its rows the coefficient vectors, in degrees $0,\ldots,d-1$, of $P_i(x)=\prod_{j\ne i}(x-z_j)$. Write $U_d(x)=(\sum_iP_i(x)^2)^{1/2}$. Then
$$
 \int\log U_d\,d\nu-\frac1d\log|\det C_d|
 \ \le\ \frac d2\,\mathcal E+O(\log(2d)).
$$
The right side is at most $-1$ with the stated choice of $d$ and a sufficiently large constant. Evaluating the polynomials at the nodes gives a diagonal matrix and $|\det C_d|=\prod_{i<j}|z_i-z_j|$. For the column evaluation vector $(1,x,\ldots,x^{d-1})^\mathsf T$, the coefficient metric $(C_d^\mathsf T C_d)^{-1}$ has this dual evaluation norm and log determinant root $-d^{-1}\log|\det C_d|$.

## Uniform quadrature across the logarithmic singularity

The quantiles have minimum separation at least $1/(Cd)$, maximum $O(\log(2d))$, and $\sup_x|F_d(x)-F(x)|\le1/(2d)$. Put $\tau=1/(4Cd)$ and $L_\tau(x,z)=\log\max(\tau,|x-z|)$. Choose $R=C_1\log(2d)$ containing all nodes with $\mathbb E(Z-R)_+\le d^{-3}/(4C)$. Uniformly in $x\in\mathbb R$,
$$
 \left|\int L_\tau(x,z)\,d(\nu_d-\nu)(z)\right|\le O(\log(2d)/d).
$$
Clipping $Z$ at $R$ changes this expectation by at most $\tau^{-1}\mathbb E(Z-R)_+$ by Lipschitz continuity. On $[0,R]$ the total variation in $z$ is at most $2\log(1+R/\tau)$. Indeed the function decreases and then increases, and the largest unlogged value is at most $1+R/\tau$ times the smallest. Integration by parts against the CDF difference of the clipped laws proves the claim. Symmetry gives the analogous error in the other variable. The bias satisfies
$$
 0\le\iint L_\tau\,d\nu^2-\mathcal E
   \le 2C\int_0^\tau\log(\tau/u)\,du=2C\tau .
$$
For all $x$ we have $\log U_d(x)\le\tfrac12\log d+\sum_j L_\tau(x,z_j)-\log\tau$. Each $P_i$ omits one factor whose clipped logarithm is at least $\log\tau$. The quadrature and bias bounds give an integral of at most $d\mathcal E+O(\log(2d))$. Distinct node distances exceed $\tau$, so the diagonal contribution is explicit:
$$
 \frac1d\log|\det C_d|=\frac d2\iint L_\tau\,d\nu_d^2-\tfrac12\log\tau
       \ge\frac d2\mathcal E-O(\log(2d)).
$$
Subtracting proves the claim. No logarithmic potential at an unknown conjugate is used in constructing the nodes.

## Rational nodes and evaluation stability

Suppose the minimum node separation is $\delta$ throughout a perturbation. Given $x$, take a nearest node $z_r$. For $j\ne r$, differentiating the products gives $|\partial_{z_j}\log U_d|\le2/\delta$. For $j=r$ and $i\ne r$, $\partial_{z_r}P_i=-P_r/(x-z_i)$ with $|x-z_i|\ge\delta/2$. Since $U_d\ge |P_r|$, the resulting derivative bound is $2\sqrt d/\delta$. No evaluation point is a common zero of the $P_i$. Hence $\sum_j|\partial_{z_j}\log U_d|\le4d/\delta$, uniformly in $x$. Also $d^{-1}\log|\det C_d|$ has sum of absolute node derivatives at most $d/\delta$. Rounding the nodes within $\eta\le1/(4Cd)$ changes the evaluation bound by $O(Cd^2\eta)$. A dyadic mesh $O_C(d^{-4})$ suffices, with $O_C(\log(2d))$ bits per node.

Translation invariance gives $|\partial_x\log U_d|\le4d/\delta$. Replacing $\nu$ by an empirical law at Wasserstein distance $W_1$ changes the evaluation term by at most $O_C(d^2W_1)$. Only the nonsingular observable $\log U_d$ has to be transferred. A convergence rate for the empirical measures of the actual conjugate values is a separate requirement.

## Explicit quantiles for two filters

Take $Y=A+tB$ for independent mean-one exponentials and $0<t<1$. Normalize $Z=Y/g$ with $\log g=-\gamma-t\log t/(1-t)$, so $g\in[e^{-\gamma},e^{1-\gamma}]$. The raw density is $(e^{-y}-e^{-y/t})/(1-t)$; convolution with the bounded density of $A$ gives an upper bound one. The tail is at most $\Pr(A+B>y)=(1+y)e^{-y}$. Thus the normalized law satisfies the density and tail bounds with absolute constants. Its normalized energy equals $t\log t/(1-t^2)$, with limit $-1/2$ at $t=1$. For $t\ge1/\log^A n$ at fixed $A>0$, the required number of nodes is $O_A((\log n)^A)$: the deficit is comparable to $t\log(1/t)$ at small $t$ and bounded below away from $t=0$. [Density computation and pure-filter limit](LAURENT_FILTER_LOG_ENERGY.md)

For a numerical uniform choice take $C=2$, the tail $2e^{-u/4}$, $\tau=1/(8d)$, and $R=32\log(2d)$. The tail bound follows from $g\ge1/2$ and $(1+v)e^{-v}\le2e^{-v/2}$. The one-variable quadrature error is at most $\log(1+R/\tau)/d+d^{-2}$, and the clipping bias at most $1/(2d)$. Keeping these errors in the two determinant estimates bounds the gate by
$$
 -d\epsilon/2+2\log(1+R/\tau)+2/d+1/2+\log d+\tfrac12\log 8
 \ \le\ -d\epsilon/2+16\log(2d)\quad(d\ge2).
$$
Here $1+256d\log(2d)\le(2d)^6$. Taking the first dyadic $d\ge2$ with $d\epsilon\ge40\log(2d)+4$ leaves a margin greater than two before rounding. A node approximation within $d^{-4}/100$ keeps the separation at least $1/(4d)$ and changes the gate by at most $20d^2(d^{-4}/100)<1$.

Compute the midpoint quantiles using
$$
 F_Z(z)=1-\frac{e^{-gz}-t e^{-gz/t}}{1-t}.
$$
They lie in $[c/d,C_1\log(2d)]$ for absolute constants. The inequality $1-e^{-u}\ge u/(1+u)$ gives $f_Y(y)\ge e^{-y}\min(y,1)$ by taking $u=y(1-t)/t$. On the interval $[c/(2d),2C_1\log(2d)]$ the normalized density is consequently at least $(2d)^{-O(1)}$. Bisection with $(2d)^{-O(1)}$ absolute CDF accuracy finds each node within $O(d^{-4})$. When an interval evaluation nearly hits the desired CDF, the lower density bound controls position error. Compute the elementary functions by rational intervals, using $O(\log(1/(1-t)))$ extra precision bits for subtraction when $t$ is close to one, a polynomial cost in the input bit length of rational $t$. At $t=1$ use the gamma CDF directly. For a tiny term $e^{-gz/t}$, its required absolute tolerance suffices once the exponent exceeds the logarithmic accuracy budget. Standard rational enclosures of Euler's constant suffice at this precision. After rounding, polynomial products and determinant bounds give bit sizes polynomial in $d$ and the node precision for the coefficient matrix, determinant and inverse metric.
