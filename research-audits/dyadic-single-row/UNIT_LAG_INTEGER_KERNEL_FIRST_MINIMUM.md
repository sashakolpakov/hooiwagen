# An exact integer equation with one monic delayed coefficient

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\), where \(n\ge2\) is a power of two, and let \(q\) be the sum of the squares of the integer coefficients. Exact Euclidean SVP on every fixed-rank marked source in the [coefficient reduction](../../COEFFICIENT_REDUCTION.md) reduces to finding a shortest nonzero solution of
\[
              (X+\gamma)x+c_1z_1+\cdots+c_kz_k=0\quad\text{in }R.
              \tag{1}
\]
The delay coefficient is one, the other coefficients are rational integers, and the constant columns satisfy \(\gcd(c_1,\ldots,c_k)=1\). There are at most \(4r\) tracks in all at source ring rank \(r\). A unary source needs three. The objective is \(q(x)+\sum_i q(z_i)\).

The reduction preserves the complete first shell of its cyclic numerator by a scaled isometry. The earlier map from a marked source requires just one decoded minimizing word and can select among source ties. The construction below is deterministic and polynomial in the written parameters of the [cyclic chart](POLYNOMIAL_BIT_PATH_CHARTS.md#a-single-path-for-the-all-input-reduction).

The earlier [homogeneous integer cycle](../../HOMOGENEOUS_INTEGER_CYCLE.md) already gives a single scalar cycle with fixed-dimensional local prices. Its cycle variable is uncharged and its local row can start with a unit. Here every physical track contributes its full coefficient norm, and the cyclic numerator retains every tie.

## A rotation preserving every numerator grade

Use the [cyclic numerator](ONE_DELAY_DYADIC_FIRST_MINIMUM.md#the-local-equations-for-a-cyclic-numerator) with odd modulus \(m>1\), unit \(\xi\) satisfying \(\xi^n=-1\bmod m\), and \(r\) unit track multipliers. Write \(x=(x_1,\ldots,x_r)\) here for its tracks. Put \(Y_1=Xx_1,\ Y_j=x_j\) for \(j>1\). Take \(\lambda_1=\xi^{-1}\bmod m\) and the other \(\lambda_j\) to be the ratios of the respective multipliers to the first, all centered. Then
\[
                    N=\{x:Y_j=\lambda_jx_1\bmod m\text{ for every }j\}.
\]
The first equality includes the signed seam. An integer axis multiplied by \(m\) supplies the squared cap \(B=m^2\).

Compute an even integer \(t\) with \(t^2=-1\bmod m^2\). Starting with \(a=\xi^{n/2}\bmod m\), solve \(2a u=-(1+a^2)/m\bmod m\) and take the even representative of \(a+mu\bmod m^2\) with \(|t|\le m^2\). The inverse of \(2a\) exists also for composite \(m\). Put \(K=(1+t^2)/m^2\). For \(x\in N\) introduce two tracks per equation,
\[
 v_j=(Y_j+\lambda_jt^2x_1)/m,\qquad
 w_j=t v_j-mKt\lambda_jx_1=t(Y_j-\lambda_jx_1)/m .
\]
Integrality of \(v_j\) is exactly the original congruence. Orthogonality of the columns of the matrix with rows \((1,t),(t,-1)\) gives
\[
               q(v_j)+q(w_j)=K\big(q(Y_j)+t^2\lambda_j^2q(x_1)\big).
               \tag{2}
\]

Keep the original \(x\)-tracks. For \(r=1\) their total energy with \(v_1,w_1\) is \(\alpha q(x_1)\), where \(\alpha=1+K+Kt^2\lambda_1^2\). For \(r>1\) put \(4h=Kt^2\sum_j\lambda_j^2\), an integer multiple of four since \(t\) is even. Append one track per coordinate, with \(e_1=(h-1)x_1\) and \(e_j=(h+1)x_j\) for \(j>1\). The identity \((h+1)^2-(h-1)^2=4h\) makes the total energy
\[
                       \alpha\sum_jq(x_j),\qquad
                       \alpha=1+K+(h+1)^2.                    \tag{3}
\]
Here \(\sum q(Y_j)=\sum q(x_j)\) since the signed shift is isometric. Every added track is unique.

## One equality through the entire cap

Start with \(f_0=Y_1+\lambda_1t^2x_1-m v_1\), the only residual containing \(X\), and \(f_1=w_1-t v_1+mKt\lambda_1x_1\). Append the two corresponding residuals for each \(j>1\), then the equalities defining the \(e_j\) if present. Let \(D\) be the largest sum of absolute monomial coefficients in a row and put \(L=\alpha B\). For example take
\[
                     W=1+4m(D+1)(L+1).
\]
Impose the single equality \(\sum_{i=0}^{s-1} W^i f_i=0\) in \(R\). There are \(s=O(r)\) residuals, so the coefficients have polynomial binary length. Its \(x_1\) column is \(X+\gamma\). The constant \(w_1,v_1\) columns are respectively \(W,-m-Wt\), already coprime.

Through energy \(L\), every coefficient of every residual has magnitude at most \(D\sqrt L<W/2\). Reducing the equality modulo \(W\), dividing by \(W\), and repeating forces all residuals to vanish. Conversely the tracks in (2) and (3) satisfy every residual at every radius. Thus the solutions in the closed ball at \(L\) correspond exactly to numerator words in the closed ball at \(B\), preserving all their grades up to the single multiplier \(\alpha\). Zero maps only to zero. The incumbent ensures that any shortest solution lies in this ball. Project it onto the original tracks and apply the numerator decoder. For a value query alone, divide the kernel minimum by \(\alpha\).

Bézout column operations on the constant columns give a free \(R\)-basis of this kernel with entries of degree at most one. Every prescribed first track admits an integral completion before imposing a radius. If the output must use a dyadic modulus, take any power of two larger than \(\sqrt L\) times the sum of the absolute monomial coefficients of the packed row. Its modular and exact integer kernels have identical closed balls through \(L\). In both presentations the coefficient of the delay is one.

## Pricing a named edge and selecting the complete cycle

For one site let \(g(b)=\min\{\|z\|^2:c\cdot z=b,\ z\in\mathbb Z^k\}\). It is finite for every integer \(b\). An integer kernel basis and fixed-dimensional affine CVP price it in polynomial bit time. The complete word minimizes
\[
               \sum_i x_i^2+g(-\gamma x_i-x_{i-1}),\qquad x_{-1}=-x_{n-1},
               \tag{4}
\]
over nonzero \(x\), with the separate candidate \(x=0\) given by the shortest nonzero vector in the constant-row kernel on one site, if it exists. Each listed site price includes its attaining \(z\).

For unary source rank the two constant columns \(c,d\) are coprime. Write \(N_0=c^2+d^2\), choose \(cu+dv=1\) and let \(\iota=du-cv\). The perpendicular coordinate of a lift of \(b\) runs through \(\iota b+N_0\mathbb Z\), so
\[
               g(b)=\big(b^2+\operatorname{dist}(\iota b,N_0\mathbb Z)^2\big)/N_0.
\]
The identity \(1+\iota^2=N_0(u^2+v^2)\) gives \(\iota^2=-1\bmod N_0\). Independent rounding at each edge prices any proposed integer track; minimizing (4) still couples every pair of neighbors.

There is an input-measurable price for optimizing all sites together. Compute
\[
            H=\min_{p\in\mathbb Z^k,\ d=c\cdot p\ne0}(\|p\|^2+d^2)
\]
and a minimizing \(p\) in polynomial bit time at fixed \(k\). Impose \(d\ge1\) by symmetry and bisect the integer objective using fixed-dimensional convex integer feasibility. A coordinate candidate bounds the search. Write \(u=dz+pXx\). The local lattice and full fine condition become
\[
 \Lambda=\{(a,b)\in\mathbb Z^{1+k}:c\cdot b=-d\gamma a\},\qquad
 (x_i,u_i)\in\Lambda,\quad u_i-px_{i-1}=0\bmod d .
\]
The fine condition recovers the physical \(z_i\) by exact division. Every word of \(d\Lambda^n\) satisfies it. Compute the minimum \(\lambda\) of
\[
             G(a,b)=(1+\|p\|^2/d^2)a^2+\|b\|^2/d^2
\]
on nonzero \(\Lambda\). Placing a shortest local vector times \(d\) on one site gives physical cost \(d^2\lambda\), as the delayed term occupies another site. The physical energy differs from \(\sum_i G(x_i,u_i)\) only in the cross term from \(\|u-pXx\|^2/d^2\). Its magnitude is at most \(\|p\|/\sqrt H\) times that sum. Each site of every winner is therefore in
\[
 \{(a,b)\in\Lambda:G(a,b)\le2H\lambda\},\qquad
 \frac{d^2}{1-\|p\|/\sqrt H}=H+\|p\|\sqrt H\le2H.
\]
Enumerate these records using the cosets modulo \(J\Lambda\), \(J=1+\lfloor 2\sqrt{2H}\rfloor\). Each coset has at most one point in the ball by the triangle inequality, and one affine closest-vector call retrieves it if present. These SVP and CVP calls have dimension at most \(k\); clearing the metric denominator gives the integral Euclidean embedding \((da,pa,b)\). [Exact Euclidean SVP and CVP](https://doi.org/10.1137/100811970)

Join records around the cycle. With previous first entry \(a'\), a record \((a,b)\) is allowed if \(b-pa'=0\bmod d\), and costs \(a^2+\|(b-pa')/d\|^2\). Negate the initial boundary value when closing the cycle, retain a flag for any nonzero physical entry, and recover predecessors. Trying every starting record takes \((1+H)^{O(k)}\operatorname{poly}(n,\beta)\) bit operations including failed edges. A constant column equal to \(1\) or \(-1\) gives \(H\le2\). Coprimality provides an integral lift without this numerical bound. This adapts the [denominator shear](ONE_DELAY_DYADIC_FIRST_MINIMUM.md#acquiring-a-short-fraction-and-solving-its-entire-graph) to the exact kernel and optimizes all signed combinations of constant columns.

In the unary packing \(c=(-m-Wt,W)\), the vector \(p=(1,t)\) gives \(1+t^2+m^2\). Every competitor with \(p_2\ne tp_1\) satisfies \(W\le|d+mp_1|\le\sqrt{1+m^2}\sqrt{\|p\|^2+d^2}\). At the chosen large \(W\) the measured \(H\) is exactly \(1+t^2+m^2\).

## A limitation that persists when the packing weights can change

Suppose a winning first track of (1) has \(x_i=\xi^i a\bmod m\), where \(a\) has additive order \(m'\) modulo \(m\). If \(k<n\), the preceding site bound gives
\[
                           H\ge c_k(m')^{2/(nk)}                 \tag{5}
\]
for a positive constant depending only on \(k\). Use an ordinary LLL basis of the rank-\(k\) lattice \(\Lambda\) in the \(G\) metric. Each Gram–Schmidt length is at least \(2^{-(k-1)/2}\sqrt\lambda\) by the LLL inequalities starting at the first basis vector. Size reduction and backward substitution bound the basis coefficients of every winning site by \(C_k\sqrt H\). Among the first \(k+1\) records take a minimally dependent set of integer coefficient columns. A nonzero vector of signed minors, or the unit vector for a zero column, gives a relation with coefficients at most \(C'_k H^{k/2}\). The same relation holds for the ordinary integer first entries. It gives a nonzero \(P\in\mathbb Z[T]\) of degree at most \(k\) with \(P(\xi)=0\bmod m'\). Its resultant with \(T^n+1\) is nonzero by dyadic irreducibility. The resultant's integer Bézout identity makes it divisible by \(m'\), and the product over the complex roots has magnitude at most \(((k+1)C'_kH^{k/2})^n\). This proves (5) for composite orders as well.

For example take \(s=2^n,\ m=s^n+1\), and \(V=(s-X)^{-1}R\). The numerator \(mV\) is an integral cyclic numerator with \(\xi=s^{-1}\bmod m\). Indeed \(m/(s-X)=\sum_{i=0}^{n-1}s^{n-1-i}X^i\) has a unit coefficient, and multiplication by \(X\) on this generator acts as \(s\bmod mR\). The singular values of \(s-X\) lie between \(s-1\) and \(s+1\), and \(\sqrt2/(s+1)>1/(s-1)\) for \(s\ge6\). Thus for growing dyadic \(n\) the shortest numerator words are exactly the images of signed axes. These images are rotations, have equal norm, and all have \(m'=m\). With polynomial binary input length, every bounded-track realization retaining one of those first tracks has \(H\ge c_k2^{2n/k}\). This excludes a uniform quasipolynomial bound on this transfer parameter. The binomial source itself has the explicit shortest words just exhibited.

## Finite checks

The [integer-kernel replay](../../experiments/unit_lag_integer_kernel.py) constructs a saturated ordinary basis by Bézout elimination, checks the unimodular LLL change, and enumerates the first shell with rational arithmetic. At \(n=2,m=5,r=1\), the source minimum \(5\) became \(84310=16862\cdot5\), with all four ties. At \(n=2,m=17,r=2\), the minimum \(85\) became \(110778987595=1303282207\cdot85\), retaining all eight words in two signed rotation orbits. Every residual vanished on every minimizer. Six other cases in the script test an integer-grade-preserving shear whose scaling may split numerator ties.

Equation (1) isolates the open selection problem even with a free integral domain for the first track, an explicit free kernel basis, and polynomial-time completion at any specified edge. The complete-cycle price is quasipolynomial when \(\log(1+H)=O_r(\log^2 n)\). A separate [equal-endpoint calculation](BALANCED_UNIT_LAG_CYCLES.md) gives polynomial bit time for either unit instantaneous coefficient at arbitrary constant columns. The remaining binary inputs require a different bound or a different operation on the cycle.
