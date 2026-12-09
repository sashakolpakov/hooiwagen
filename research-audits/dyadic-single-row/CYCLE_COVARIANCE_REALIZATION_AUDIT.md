# Which covariances come from a signed cycle?

Alexander Kolpakov

Let \(X\) be the signed cyclic shift on \(\mathbb R^n\), with \(Xe_j=e_{j+1}\) for \(j<n-1\) and \(Xe_{n-1}=-e_0\). Throughout \(n\ge2\) is dyadic. Arrange \(D\)-component site vectors \(w_j\) as the columns of \(W\). For integral rows \(a,b\), impose \((aW)^{\mathsf T}=X(bW)^{\mathsf T}\). Thus \(a w_j=b w_{j-1}\) for \(j>0\), with a minus sign at the seam. The zeroth covariance is \(S=WW^{\mathsf T}\), and the physical squared grade is \(\operatorname{tr}S\). [Unit-lag integer kernel](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md) · [Balanced cycle solver](BALANCED_UNIT_LAG_CYCLES.md)

## An exact test over the reals

A real symmetric \(S\) is realized by a real cycle exactly when, for \(t=bSb^{\mathsf T}\),
\[
 S\succeq0,\qquad \operatorname{rank} S\le n,\qquad
 aSa^{\mathsf T}=t,\qquad
 |aSb^{\mathsf T}|\le t\cos(\pi/n).
\]
Indeed \(v=(bW)^{\mathsf T}\) and \(Xv\) have squared norm \(t\), with inner product \(aSb^{\mathsf T}\). The symmetric part \((X+X^{\mathsf T})/2\) has extreme eigenvalues \(\pm\cos(\pi/n)\), obtained from the roots of \(X^n+1\). This gives the inequality, including its equality cases.

Conversely, if \(t>0\), choose \(v\) of squared norm \(t\) with the specified inner product against \(Xv\). A linear combination of unit eigenvectors at the two extremes realizes every intervening Rayleigh quotient. At \(n=2\) that quotient is always zero. Factor \(S=LL^{\mathsf T}\) with \(L\) having \(\operatorname{rank}S\) columns. The rows \(aL,bL\) have the same two-by-two Gram matrix as \(Xv,v\). The isometry on their span extends to an isometric embedding of the column-coordinate space into \(\mathbb R^n\). Applying it to all rows of \(L\) gives \(W\). For \(t=0\), both rows of the pair vanish and any such embedding suffices. For rational data the decision test takes polynomial bit time in \(n,D\) and the written heights. For example, compare against the largest real root of the Chebyshev polynomial \(T_{n/2}\) by exact real-root isolation. A realization over the reals can have irrational site coordinates.

## Integral rank one and a supplied multiset

For nonzero integral \(S\succeq0\) of rank one, write \(S=k h h^{\mathsf T}\) with \(h\) a primitive integral generator of its rational line. The scalar \(k\) is a positive integer, as a Bézout row taking \(h\) to one reads \(k\) from \(S\). All integral sites in a realization must be \(m_j h\) with \(m_j\in\mathbb Z\). If exactly one of \(ah,bh\) vanishes, the row equation forces every \(m_j=0\). If both are nonzero, an even power of their ratio would have to equal \(-1\), since \(X^n=-I\). Thus realization is possible exactly when \(ah=bh=0\) and \(k\) is a sum of \(n\) integer squares. For \(n\ge4\) the latter follows from the four-square theorem. The cheapest nonzero rank-one cycle is obtained by placing one shortest nonzero vector of \(\ker_{\mathbb Z}a\cap\ker_{\mathbb Z}b\) on a single site. Zero kernel means the sector is empty. Computing this kernel and solving its ordinary SVP costs polynomial bit time at fixed \(D\), and returns a word.

Suppose instead that an integral decomposition \(S=\sum_{i=1}^{n} v_i v_i^{\mathsf T}\) is supplied, up to the order and independent signs of the \(v_i\). Form a directed multigraph with one edge \(|av_i|\to |bv_i|\) per site. The following conditions are necessary and sufficient to order and sign these sites into a legal cycle.

1. The vertices incident to the edges form one weakly connected component. At every vertex, indegree equals outdegree.
2. Either zero is incident to an edge, or \(\prod_i\operatorname{sgn}((av_i)(bv_i))=-1\).

Absolute endpoint readings along a legal cycle make an Euler tour. If no endpoint is zero, propagating the physical sign along each edge gives the sign product in condition 2 at the seam. Conversely, take an Euler tour. If it visits zero, start there and choose signs successively so that adjacent readings agree, restarting the choice at any zero. The seam then joins two zeros. Otherwise choose the first sign arbitrarily and propagate it; the product condition gives precisely the negative seam. Sorting the integer readings and constructing the tour takes \(O(n\log(2n))\) comparisons after the \(O(nD)\) arithmetic for the readings, and outputs an actual word. The multiset must have exactly \(n\) sites. Zero-vector padding creates loops at zero and therefore requires an incident zero vertex in a nonempty tour of the retained sites. A covariance matrix alone does not specify the decomposition used by this algorithm.

## A gap below the true first grade

Let \(n\ge8\), \(M\ge2\), and use the ordinary coefficient metric with integral row
\[
 (1+X)x+M y+(M^2+1)z=0.
\]
Its squared minimum is \(\mu=M^2+2\), attained by \((M e_0,-e_0-e_1,0)\). To prove the lower bound, if \(z_j\ne0\), then Cauchy–Schwarz in the three coordinates \(x_j,x_{j-1},y_j\) gives total squared grade at least
\[
 1+\frac{(M^2+1)^2}{M^2+2}=M^2+1+\frac1{M^2+2}.
\]
The seam can change one sign and preserves the bound. Integrality of the grade yields the claim. If \(z=0\), then \(x_j\equiv-x_{j-1}\pmod M\) off the seam, and the negative seam gives \(2x_0=0\bmod M\). The only possible nonzero residue class is \(M/2\) for even \(M\), in which case \(\|x\|^2\ge nM^2/4\ge M^2+2\). In the zero class write \(x=Mv,\ y=-(1+X)v\). Unit \(v\) of squared norm one gives the displayed grade; \(\|v\|^2\ge2\) costs at least \(2M^2\).

Here \(a=(-1,-M,-(M^2+1))\), \(b=(1,0,0)\). The grade-one matrix \(S_0=b^{\mathsf T}b\) satisfies equal endpoint energies, but violates the actual-frequency cosine test. For even \(M\) the integer matrix
\[
 S=\begin{pmatrix}M^2/2&-M/2&0\\-M/2&1&0\\0&0&0\end{pmatrix}
\]
passes the entire real realization test. Indeed take \(x=M e_0/\sqrt2,\ y=-(e_0+e_1)/\sqrt2,\ z=0\). Its trace is \(\mu/2\), strictly below the grade of every nonzero integral word. Thus minimizing over integral zeroth covariances allowed by the signed real cycle can underestimate the true minimum even in the polynomially solvable balanced case.

## A complete integral lag sequence without an integral factor

In degree four impose \(w=(x,Xx)\). Prescribe the scalar autocorrelations \(r_j=\langle x,X^j x\rangle\) by \((r_0,r_1,r_2,r_3)=(3,1,0,-1)\), extended by \(r_{j+4}=-r_j\). Their polynomial \(3+X+X^{-1}\) is positive at every root of \(X^4+1\). Choosing the positive square root at each frequency and using conjugate pairs gives a real \(x\) with those autocorrelations. All two-track lag entries are signed shifts of \(r_j\), so all are integers and every frequency matrix has rank one.

An integral \(x\) of squared norm three would have three nonzero coordinates, each of absolute value one. Among four cyclically adjacent pairs exactly two then have both endpoints occupied. The signed-seam correlation \(\langle x,Xx\rangle\) is even, contradicting \(r_1=1\). This false profile has total grade six; the true minimum here is two, attained by a signed unit \(x\). The example separates complete integral lag data from integral factorization above the minimum. The previous example gives the below-minimum gap for the zeroth covariance. [Related full-field integral lifting problem](HERMITIAN_COVARIANCE_AUDIT.md)

## All lags can pass below the first grade of a monic three-track cycle

There is a monic integer cycle with a supplied rational word \(\eta\) whose covariance \(C=\eta\eta^\dagger\) has grade strictly between zero and the true first grade. All lag entries are integers. At every finite rational prime \(C\) factors as the covariance of a word in the local cycle lattice. At every actual negacyclic frequency it is positive semidefinite of rank one. The local-factor construction comes from the earlier scalar-graph obstruction. The transfer below puts it on a single three-track row with one monic delay. [Earlier local-to-global construction](HERMITIAN_COVARIANCE_GAP.md#a-gap-on-the-actual-shortest-line)

**A rational element below the numerator minimum.** Write \(R=\mathbb Z[X]/(X^n+1)\), \(K=\mathbb Q\otimes R\), and \(q_0\) for the squared coefficient norm. Start with a canonical unitary ideal \(U=A/\bar A\) with \(E=\mu(U,q_0)\ge3\). Clear denominators to get \(I=m_0U\subset R\). The same-rank cyclic construction returns an odd \(m>1\), an invertible field scalar \(F\), and a scale \(s>0\), with \(\|F-s\|_{\rm op}\le\rho s\) for \(\rho\le1/100\). Its integral cyclic numerator is \(N=mF^{-1}I=\beta U\), where \(\beta=mm_0/F\) is explicit. The singular-value bounds apply on the whole real coefficient space. In particular,
\[
 q_0(\beta)\le \frac{(mm_0/s)^2}{(1-\rho)^2}
 < \frac{(mm_0/s)^2 E}{(1+\rho)^2}\le \mu(N,q_0).
\]
An explicit source is \(n=32\), \(P=(193,X-94)\), \(U=P/\bar P\), \(m_0=193\). Its squared minimum is three. The cyclic and monic constructions both take deterministic polynomial bit time on their stated inputs; the strict gap here uses the specified source minimum. [Cyclic numerator and distortion bounds](SAME_RANK_CYCLIC_CUBE.md#recovering-the-original-shortest-word) · [Degree-32 minimum certificate](../../WITTPIC_ALLOCATION.md)

**A scaled isometry with exact integral intersection.** Let \(\lambda\) be the native evaluation scalar, so \(N=\{x\in R:(X-\lambda)x\in mR\}\). Use the monic construction's \(t\) with \(1+t^2=km^2\), and define
\[
 \Phi x=\left(x,\ (X+\lambda t^2)x/m,\ t(X-\lambda)x/m\right),\qquad
 \alpha=1+k(1+t^2\lambda^2).
\]
The cross terms cancel in \(\Phi^\dagger\Phi=\alpha\). Every \(\Phi x\) satisfies the packed row over \(K\), and the resulting integral kernel \(\Gamma\) has \(\mu(\Gamma)=\alpha\mu(N,q_0)\) by the packed-ball theorem. On the field line \(K\eta\) with \(\eta=\Phi\beta\), one has the stronger equality \(\Gamma\cap K\eta=\Phi N\) at **all** radii. Indeed the first coordinate requires \(x\in R\); the second is integral exactly when \((X-\lambda)x\in mR\), since \(t^2\equiv-1\bmod m\). That condition also makes the third coordinate integral. The rational vector \(\eta\) therefore supplies a covariance of grade \(\alpha q_0(\beta)<\mu(\Gamma)\). Here the grade of \(C\) is the constant coefficient of its trace. [Monic lift and complete first shell](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md#one-equality-through-the-entire-cap)

**Local factors and full lag data.** For each rational prime \(\ell\), take a generator \(b_\ell\) of \(A\) in the product of local rings over \(\ell\), allowing fractional generators in the product of fields. Then \(u_\ell=b_\ell/\bar b_\ell\) generates \(U\) there and satisfies \(u_\ell\bar u_\ell=1\). Thus \(\eta u_\ell\in\Gamma\otimes\mathbb Z_\ell\) has covariance \(C\). Every entry of \(C\) is integral at all finite places and belongs to \(R\). Its coefficient at \(X^j\) in entry \((i,k)\) is exactly the signed lag \(\langle\eta_i,X^j\eta_k\rangle\). Evaluation at each root of \(X^n+1\) gives the outer product of the corresponding frequency vector with its conjugate transpose.

In fact \(C\) belongs to the **signed integer span** of integral cycle-word covariances. Fix an ordinary integral basis \(g_i\) of \(\Gamma\). Its diagonal tensors \(g_i g_i^\dagger\) and the mixed tensors obtained by subtracting the two diagonal terms from \((g_i+g_j)(g_i+g_j)^\dagger\) generate that span. Expanding each local factor on this basis places \(C\) in the span over every \(\mathbb Z_\ell\). Intersecting these localizations in the rational tensor space gives membership over \(\mathbb Z\). This permits signed combinations; every nonzero sum with nonnegative integer coefficients already has grade at least \(\mu(\Gamma)\).

Finally, any global integral cycle word with covariance \(C\) would have the form \(\eta u\) with \(u\in K\) and \(u\bar u=1\), by the nonzero rank-one outer product. The exact intersection proved above implies \(\beta u\in N=\beta U\), hence \(u\in U\) and \(q_0(u)=1\), contradicting \(E\ge3\). The grade comparison gives a second exclusion. This example concerns the ability of lag and local-factor tests to certify global integral realization. It provides no running-time lower bound for algorithms that use the full input in other ways.
