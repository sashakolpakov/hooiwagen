# Exact dyadic precision of opposite profile sites at every window size

Use $K=\mathbb Q(\zeta_{2n})$, $n\ge8$ dyadic, $m=n/2$, $\pi=1-\zeta$ and $\theta_i=\sigma^i(\zeta+\zeta^{-1})$ for $\sigma(\zeta)=\zeta^5$. The supplied initial $k$ profile readings fix the moments $\sum_i\theta_i^j Z_i$ for $0\le j<k$. Assume an integral anchor $z^0_i=\sigma^i(x\bar x)$ exists for a protected nonzero original word in a canonical unitary ideal. The local depth is the largest $e$ at which a primitive polynomial in the specified pair variables occurs modulo $\pi^e$ as an entire supported row of a formal moment consequence. The preceding proof gives the distance formula, the all-prime obstruction below half a window, and the local disk and multiplicity criteria used here. [Formal character equations from initial profile moments](FORMAL_CHARACTER_EQUATIONS_FROM_INITIAL_PROFILE_MOMENTS.md)

The dyadic depth can also be computed for windows larger than half. Keep the pair $0,m/2$ and let $s=m-k\ge2$. Define
\[
 b=\begin{cases}
        0,&s>m/2,\\
        n-4\cdot 2^{\lfloor\log_2(s-1)\rfloor},&2\le s\le m/2 .
    \end{cases}
\]
The integral local affine pair projection is exactly $u+v\in\pi^bR_\pi$. For a primitive homogeneous pair equation of degree $d$, the exact achievable formal depth is $db$, allowing the full degree-$d$ closure. No depth exceeding zero occurs at an odd place for $k\le m-2$. In particular the case $k=m-2$ gives only $d(n-4)$ at the dyadic place.

Here are details of the integral calculation. Let $D(T)=\prod_{i<m}(T-\theta_i)$, an even polynomial. The tangent kernel has vectors $(P(\theta_i)/D'(\theta_i))_i$ for all polynomials of degree $<s$. Lagrange interpolation gives $\sum_i Q(\theta_i)/D'(\theta_i)=0$ for every $Q$ of degree below $m-1$ by comparing the coefficients of $T^{m-1}$. This proves the kernel description by taking $Q=T^jP$ and comparing dimensions. All derivative values have equal dyadic valuation by transitivity. After a common scaling, an integral tangent vector is therefore given by any polynomial of degree $<s$ integral on all the nodes, weighted at node $i$ by the unit $D'(\theta_0)/D'(\theta_i)$. These weights are $1,-1$ on the chosen pair.

A basis of the node-integral polynomials of degree $<s$ over the dyadic DVR is given by $N_0=1$ and
\[
                 N_t(T)=\prod_{j<t}(T-\theta_j)/(\theta_t-\theta_j),
                 \qquad 1\le t<s .
\]
To check integrality, for every $a\ge1$ the first $t$ site indices meet each residue class modulo $2^a$ at least $\lfloor t/2^a\rfloor$ times, and the class of $t$ exactly that many times. The function $2^{v_2(i-j)}$ is a positive constant plus a nonnegative linear combination of these nested congruence indicators. The distance formula consequently makes the denominator's valuation minimal at node $t$, among the nodes outside the previous roots. Successive evaluation at the first $s$ nodes, with diagonal ones, proves the basis assertion.

For $1\le t\le m/2$, $N_t(\theta_0)=0$ and
\[
                   v_\pi N_t(\theta_{m/2})=n-4\cdot2^{v_2(t)} .
\]
In the numerator valuation sum the $j=0$ term is $n+2$, and all the other distances equal the distances from index zero to $j$. The denominator uses distances for differences $1,\ldots,t$. Their difference is as displayed. Thus the opposite-coordinate corrections from the nonconstant basis polynomials generate exactly $(\pi^b)$, including the unit from $t=m/2$ when it is present. The constant polynomial sets the first coordinate arbitrarily while contributing its negative at the opposite site. The affine anchor's opposite-site sum is divisible by $2R$, giving the asserted full disk. A linear moment consequence equal to $u+v$ modulo $\pi^b$ exists by the saturated-kernel functional extension used above. The same disk argument and difference of powers as in the half-window case give the exact degree-$d$ result.

At the boundary $k=m-1$ the tangent has just the constant-polynomial parameter. At every place the pair projection is the full line $u+v=c$, with $c=z^0_0+z^0_{m/2}$. At two the derivative weights above are units, and at all odd places separability gives the same fact. The exact moment labels determine $c$ by linear algebra and $c\ne0$ for a nonzero physical word by total positivity. The sharp local depth for a primitive homogeneous degree-$d$ pair polynomial is now $d\,v_{\mathfrak p}(c)$. To see the upper bound write it in the integral basis $(U+V)^j V^{d-j}$ and specialize to $u+v=c$. At least one coefficient was a unit, and over a large residue extension the lowest-valuation terms do not cancel identically in the remaining variable. The matching consequence $(u+v)^d-c^d$ yields the lower bound. Thus the full ideal of exceptional precision on this support is exactly $(c)^d$. Acquiring those $m-1$ exact readings on a minimum has its own cost.
