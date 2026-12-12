# A dyadic congruence and a rank-18 stencil for a hidden positive generator

Let $K=\mathbb Q(\zeta)$, with $\zeta$ of order $2n$ and $n\ge4$ dyadic, and $R=\mathbb Z[\zeta]$. Write $\tau(\zeta)=-\zeta$. Suppose the available fractional ideal is $V=hR$ for the unknown totally positive $h\in K^+$. A supplied real value ideal may first be extended to $R$. Set $A=V/(\tau V)$ and $y=h/(\tau h)$. Although $N(A)=1$, the principal generators $y$ in this construction satisfy a further computable additive condition
$$
                           y\in r+2A .
$$

## The residue is intrinsic to the ideal

There is one prime above 2, with residual degree one. Choose a basis element $b\in V$ of smallest valuation there. This achieves the local ideal valuation because integral linear combinations cannot lower the minimum basis valuation. One can compare the ordinary 2-adic valuations of the exact rational field norms of the basis elements. Locally $h/b$ is a unit. The automorphism $\tau$ induces the identity on $R/(2)$ and on the reduction of its 2-adic localization, by the power basis and $\tau(\zeta)=-\zeta$. Thus $y/(b/\tau b)\equiv1\bmod 2$ locally. The ideal $A$ localizes to the full ring at 2. Its elements, and the element $b/\tau b$, have power coefficients with odd denominators. Reduction of an ordinary basis of $A$ gives an isomorphism $A/2A\longrightarrow R/2R$, by equality after tensoring with $\mathbb Z_2$. Solve this binary linear system to lift the residue of $b/\tau b$ to $r\in A$. Since $y\in A$, this proves the global additive congruence. In particular, a global generator of $V$ was unnecessary for computing $r$.

For $Z=y/2$, evaluate the polynomials in the lattice
$$
 M=\bigoplus_{j=0}^k A^{-j}(T-r/2)^j .
$$
Evaluation at $Z$ has image $R$, by the displayed congruence and the constant coefficient summand. The shifted basis change is triangular with diagonal one over $K$; in ordinary coefficient coordinates its determinant is one. The ideals $A^{-j}$ also have norm one. Thus the scalar determinant root of $M$ in a fixed positive coefficient metric $H$ on the $d=k+1$ polynomial tracks is $(\det H)^{1/(2d)}$. With an invertible real rational matrix $C$ of polynomial coefficient rows take $H=(C^\mathsf TC)^{-1}$, so the dual evaluation norm is $\|C(1,Z,\ldots,Z^k)^\mathsf T\|_2$ per embedding. The strict filtration criterion compares its mean log over embeddings to $\log|\det C|/d$. A first canonical-filtration component strictly cheaper than the evaluation image lies in its kernel, supplying a nonzero field polynomial vanishing at $Z$; the coefficient tracks have the cyclotomic action throughout.

## An exact certificate with 18 tracks

For independent mean-one exponentials $H_1,H_2$ set $y=H_1/H_2$, $u=y/(1+y)$, $Z=y/2$. Here $u$ is uniform on $[0,1]$, $\mathbb E\log(1+y)=1$, and the raw pair energy of $Z$ is $1/2-\log 2$. Indeed $\mathbb E\log|u-u'|=-3/2$, and $y-y'=(u-u')/((1-u)(1-u'))$. Use $d=18,k=17$, the rational nodes $q_i=(i-1/2)/d$ for $1\le i\le d$, and coefficient rows
$$
 P_i(Z)=\prod_{j\ne i}\big(2(1-q_j)Z-q_j\big)
       =(1+y)^k\prod_{j\ne i}(u-q_j).
$$
The coefficient change for homogenized substitution $u=2Z/(1+2Z)$ has determinant $2^{dk/2}$: in the monomial basis its columns are $(2Z)^j(1+2Z)^{k-j}$, triangular with diagonal entries $2^j$. The remaining nodal coefficient determinant is $V_q=\prod_{i<j}(q_j-q_i)$, by evaluation at the nodes. Therefore the gate equals
$$
 k-\tfrac k2\log 2-\tfrac1d\log V_q+
 \int_0^1\log\left(\sum_i\prod_{j\ne i}|u-q_j|^2\right)^{1/2}\,du .
$$
The integrand is continuous and bounded on the closed interval, since the products have no common zero.

For a finite upper bound divide $[0,1]$ into $N=2304$ equal cells. All $h_i=Nq_i$ are integral. In cell $s=0,\ldots,N-1$, put $b_{sj}=\max(|s-h_j|,|s+1-h_j|)$ and $B_s=\sum_i(\prod_{j\ne i}b_{sj})^2$. With $D=\prod_{i<j}(h_j-h_i)$ the gate is at most
$$
 J=k-\tfrac{k}{2}\log(2N)-\tfrac1d\log D
                  +\frac1{2N}\sum_s\log B_s .
$$
The inequality $J<-\log(101/100)$ follows from the exact integer comparison
$$
 68^{2Nk}\,101^{2N}\prod_s B_s
 \ <\ 25^{2Nk}(2N)^{Nk}D^{2N/d}\,100^{2N}.
$$
Here $e<68/25$ follows from the exponential series through $1/5!$ with remaining tail bounded by $7/(6\cdot6!)$. The left and right integers have respectively 1,234,377 and 1,234,391 bits. The displayed cell bound using $\log e=1$ is approximately $-0.022861473$. The numerical display is independent of the integer certificate. [Exact standard-Python replay](../code/experiments/reciprocal_ratio_stencil.py)

## A second certificate depending on one scalar observable

Take $k=128,d=129$ and use $P_j(Z)=(1+2Z)^k T_j((2Z-1)/(2Z+1))$ for $0\le j\le k$, with the usual Chebyshev polynomials. Pointwise for positive $y=2Z$ the evaluation norm is at most $\sqrt d(1+y)^k$. The determinant is $4^{dk/2}2^{k(k-1)/2}$: the homogeneous linear substitution has determinant four and its degree-$k$ symmetric power has determinant $4^{dk/2}$; the Chebyshev leading coefficients contribute the remaining factor. Thus a sufficient condition on any empirical spectrum is
$$
 k\,\operatorname{av}\log(1+y)+\tfrac12\log d
       -\left(k+\frac{k(k-1)}{2(k+1)}\right)\log 2<0.
$$
The left side is less than $-1.9$ at $\operatorname{av}\log(1+y)=1$. More generally, any fixed slack in $\mathrm{GM}(1+y)<\sqrt8$ suffices at a sufficiently large fixed $k$. The identity $\mathrm{GM}(1+y)=\mathrm{GM}(h+\tau h)/\mathrm{GM}(h)$ uses $\mathrm{GM}(\tau h)=\mathrm{GM}(h)$.

## Transfer to bounded centered integer filters and generator completion

For one filter $f$ with independent bounded identically distributed centered integer coefficients of nonzero variance, take $h=f\bar f$ in the hidden free chart. Normalize its values by $n\operatorname{Var}(f_0)$; write these values $H_a$ at primitive frequencies $a$. The pair $(H_a,H_{\tau a})$ converges to independent mean-one exponentials. The real and imaginary components of the two normalized Fourier sums have joint covariance $I_4/2$ exactly: the two frequencies are distinct up to conjugation, by dyadic order at least eight, and geometric summation gives zero cross-covariances. Bounded independent summands give the fixed-dimensional triangular-array central limit theorem. Likewise two nonoverlapping pairs have independent Gaussian limits. Only $O(n)$ ordered pairs of paired frequencies overlap up to conjugation. Testing a fixed bounded continuous function and applying the second-moment method gives convergence in probability of its empirical average. This also applies to the bounded continuous function of $u=H_a/(H_a+H_{\tau a})$ in the rank-18 stencil, since its possible discontinuity at the origin has limiting probability zero.

The only unbounded expectation in either stencil is $\operatorname{av}\log(1+y)=\operatorname{av}\log(H+\tau H)-\operatorname{av}\log H$. For the upper tails, the first moment of $H+\tau H$ is bounded. For lower tails use the single-frequency small-ball estimate $\Pr(H\le x)\le Cx$ down to scale $x\asymp n^{-2}$. With probability $1-O(1/n)$ every $H$ exceeds that scale after adjusting the fixed constant. Clip at this scale, integrate the lower tail, and use Markov's inequality to remove the clipping with error tending to zero in probability. Since $H+\tau H\ge H$, the same control applies to the sum. Thus $\operatorname{av}\log H\to-\gamma$ and $\operatorname{av}\log(H+\tau H)\to1-\gamma$ in probability. On this high-probability event $h\ne0$ and both gates hold. The mean of the raw ratio itself need not exist. [Dyadic small-ball proof](RANDOM_INTEGER_FILTER_SVP.md)

For the true listed ratio, $(1+1/y)V=(h+\tau h)R$ exactly. The average-to-geometric-mean ratio of the totally positive generator $h+\tau h$ tends to $2e^{\gamma-1}<1.32$. The existing positive-generator trace test therefore applies with fixed slack. Dividing that generator by $1+1/y$ recovers $h$, and candidate marked charts and their shortest words can be checked in the input lattice. The interpolation stage requires only the values of $V$ and $r$ and polynomial factorization following the canonical filtration. The stochastic hypothesis is used to show that a true branch passes; the arithmetic identities and the two stencil inequalities at measured spectra hold deterministically. [Trace acquisition and exact basis pricing](SCALAR_GRAPH_CODE_SVP.md)
