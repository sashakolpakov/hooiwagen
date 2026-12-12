# The number of partial words at the critical width-one band

Let \(n\ge8\) be dyadic, \(J\) the signed cyclic shift, and
\[
 G=AI-B(J+J^{\mathsf T}),\qquad B=2^n,\qquad
 1\le\delta=A-2B\cos(\pi/n)<3,\qquad A<2B .
\]
The smallest odd integer \(A\ge2B\cos(\pi/n)+1\) gives this family whenever \(A<2B\). The full integer ball \(x^{\mathsf T}Gx\le2B\) has at most \(n^{O(\log n)}\) words. Yet for **every** set of \(2\le m<n\) difference coordinates, at least
\[
       \frac{4\pi B}{\delta n^4}\,n^{-(m-2)/2}                       \tag{1}
\]
integer partial words admit a real completion of energy at most \(B(1+m/n)\). Their residuals from a single common first harmonic have squared norm at most \(m/n\) across the entire completed vector. Thus tests based on exact real completion can leave exponentially many partial words even when they couple all observed sites to the same amplitude and phase.

## The full integer ball

Put \(D=I-J\), \(y=Dx\) and \(\lambda_k=2-2\cos(k\pi/n)\) for odd \(k\). Then
\[
 H=D^{-\mathsf T}GD^{-1}
   =B I+(A-2B)D^{-\mathsf T}D^{-1}.
\]
On the real first-harmonic plane \(U\), spanned in coefficient coordinates by \(\cos(j\pi/n)\) and \(\sin(j\pi/n)\), \(H\) has eigenvalue \(\delta/\lambda_1\). On \(U^\perp\) its eigenvalues lie in \([3B/4,B]\), since \(2B-A<B\lambda_1\) and \(\lambda_3\ge4\lambda_1\) by the triple-angle identity. Also \(|\det D|=2\). The squared normalized determinant in the original integer lattice satisfies
\[
   g=(\det G)^{1/n}
     \ge 2^{2/n}(\delta/\lambda_1)^{2/n}(3B/4)^{1-2/n}
     \ge 3B/16 .
\]
The last inequality uses \(\lambda_1\le1\), \(\delta\ge1\) and \(B=2^n\).

After dividing lengths by \(\sqrt g\), this lattice is stable. Indeed the first canonical filtration subspace, the largest subspace attaining the minimum normalized subdeterminant, is unique and invariant under \(J\). The minimal polynomial \(X^n+1\) is irreducible and has degree \(n\), so that subspace is the entire rational space. The reverse Minkowski bound therefore applies. With \(t=10(\log_2 n+2)\) it gives
\[
 \sum_{x\in\mathbb Z^n}\exp(-\pi t^2 x^{\mathsf T}Gx/g)\le3/2 .
\]
Each word in the full ball contributes at least \(\exp(-(32\pi/3)t^2)\). This proves the quasipolynomial count, including zero and every shortest word since \(q(e_i)=A<2B\). It also bounds the number of projections of *integrally completable* words onto every set of sites. [Regev and Stephens-Davidowitz, Theorem 1.2](https://annals.math.princeton.edu/2024/199-1/p01)

## Real completions on an arbitrary set of sites

Fix \(T\subset\{0,\ldots,n-1\}\) with \(|T|=m\ge2\). Let \(A_T:U\to\mathbb R^T\) restrict a sinusoid to these positions. In the orthonormal cosine and sine basis of \(U\), its row at \(j\) is \(\sqrt{2/n}\big(\cos(j\pi/n),\sin(j\pi/n)\big)\). Every two different rows \(i,j\) give a minor of magnitude
\[
     \frac{2}{n}\left|\sin((j-i)\pi/n)\right|
       \ge\frac{2}{n}\sin(\pi/n)\ge\frac4{n^2}.
\]
By Cauchy–Binet the area factor \(\sqrt{\det(A_T^{\mathsf T} A_T)}\) is at least \(4/n^2\). Set \(\rho^2=B\lambda_1/\delta\). The image of the radius-\(\rho\) disk in \(U\) consequently has area at least \(16\pi B/(\delta n^4)\), since \(\lambda_1=4\sin^2(\pi/(2n))\ge4/n^2\).

Take the orthogonal product of this ellipse with the ball of radius \(\sqrt{m/n}\) in \((A_T U)^\perp\subset\mathbb R^T\), calling the product \(K_T\). Every \(c\in K_T\) can be written \(c=A_Ts+z\) with \(s\in U\), \(\|s\|\le\rho\). Extend \(z\) by zero outside \(T\). It is orthogonal to \(U\) in the full space because \(z\perp A_TU\). The single real difference word \(y=s+z\) restricts to \(c\) and satisfies the exact bounds
\[
     \|(I-P_U)y\|^2=\|z\|^2\le m/n,\qquad
     y^{\mathsf T}Hy\le(\delta/\lambda_1)\rho^2+B m/n
                       =B(1+m/n).
\]
As \(D\) is invertible over \(\mathbb R\), \(x=D^{-1}y\) is a real source completion. The mass of the residual outside all observed sites is zero.

The \((m-2)\)-ball in the product contains an orthogonal cube of side \(2/\sqrt n\), using zero-dimensional volume one when \(m=2\). For every centrally symmetric convex body \(K\subset\mathbb R^m\),
\[
          |\mathbb Z^m\cap K|\ \ge\ 2^{-m}\operatorname{vol}(K).
\]
Indeed some translate of \(K/2\) contains at least its volume in integer points, by averaging over a fundamental cube. Subtract one such point from all of them. The differences are distinct and lie in \(K\). Applying this to \(K_T\) proves (1). The native difference lattice \(D\mathbb Z^n\) is the even-coordinate-sum lattice, by its index two and reduction modulo two. Its projection onto every proper \(T\) is all of \(\mathbb Z^T\), so imposing projected integer-lattice membership retains every tuple counted in (1).

For each fixed \(0<\epsilon<2\), whenever \(2\le m\le(2-\epsilon)n/\log_2 n\), the base-two logarithm of (1) is at least \(\epsilon n/2-3\log_2 n+\log_2(4\pi/3)\). This applies to unions of scattered sites and to dyadic blocks. All these tuples satisfy a shared two-parameter sinusoidal constraint and a stronger residual budget than the full cap imposes. Their number measures the cost of **listing** real-completable integer partial words. An algorithm using congruences that couple the unobserved coordinates, an integer completion test or a compressed description can discard or avoid these tuples.

## Integer linear measurements and Taylor differences

Take any rank-\(m\) family of rational linear measurements of \(y\), with row span \(W\). Distinct outputs correspond bijectively to distinct orthogonal projections onto \(W\). Write \(\Lambda_W=\Pi_W D\mathbb Z^n\) for the lattice of native projected labels and \(\tau=\|\Pi_W|_U\|_{\mathrm{op}}\). Then at least
\[
             \tfrac12\,\rho\,\tau\,n^{-(m-1)/2},
             \qquad \rho=\sqrt{B\lambda_1/\delta},                    \tag{2}
\]
native labels admit real completions obeying the same energy and residual budgets. Indeed \((\Pi_W\mathbb Z^n)^*=W\cap\mathbb Z^n\) as lattices in \(W\). The latter has covolume at least one by Cauchy–Binet on an integer basis. Passing to the projection of the index-two difference lattice therefore gives \(\operatorname{covol}\Lambda_W\le2\). Choose a unit \(u\in U\) with \(\|\Pi_Wu\|=\tau>0\). The interval \(au\), \(|a|\le\rho\), projects to a segment of length \(2\rho\tau\). Add a ball of radius \(\sqrt{m/n}\) in \(W\cap(\Pi_W u)^\perp\). Each such residual \(z\) satisfies \(\langle z,u\rangle=0\), so \(H u=(\delta/\lambda_1)u\) and \(H\preceq B I\) give \((au+z)^\mathsf{T}H(au+z)\le B(1+m/n)\). Also \(\|(I-P_U)(au+z)\|^2\le m/n\). The same translated half-body argument with lattice \(\Lambda_W\) proves (2).

A single nonzero integer row \(r\) in the span suffices to bound \(\tau\). In coefficient-polynomial notation, with \(\xi=e^{\pi i/n}\),
\[
                \tau\ge\frac{\|\Pi_Ur\|}{\|r\|}
                     =\sqrt{2/n}\,\frac{|r(\xi)|}{\|r\|}.
\]
For a product of \(k\) nonvanishing signed differences \(r(X)=X^b\prod_{i=1}^k(1\pm X^{a_i})\) reduced modulo \(X^n+1\), each factor has absolute value at least \(2/n\) at \(\xi\), and \(\|r\|\le2^k\). Thus \(\tau\ge\sqrt{2/n}\,n^{-k}\). This includes the Taylor difference \((1-X)^k\) and arbitrary stride products. From (2) its containing measurement family has at least
\[
          2^{\,n/2-(m/2+k)\log_2 n-O(\log n)}
\]
real-completable native labels. In particular for \(m\le(1-\epsilon)n/\log_2 n\) and \(k=o(n/\log n)\) this number is exponential, regardless of the other measurements.

The same exponential conclusion holds if \(W\) contains the signed shift of a nonzero polynomial \(P\) with \(\deg P=w\le(1-\eta)\log_2 n\) and \(\|P\|_1\le n^{\eta/2}\), for any fixed \(0<\eta<1\). Expand \(P(1+z)=\sum_{j\ge k}c_jz^j\), where \(c_k\) is a nonzero integer and \(|c_j|\le2^w\|P\|_1\). After factoring out \(z^k\) at \(z=\xi-1\), the tail has magnitude at most \(2^w\|P\|_1|z|/(1-|z|)<1/2\) for large \(n\), since \(|z|\le\pi/n\). Hence \(|P(\xi)|\ge(2/n)^w/2\) and \(\log_2(1/\tau)=O(\log^2 n)\). This condition allows arbitrary coefficients on the short stencil within the indicated height. Formula (2) records the angle dependence for all other rational row spaces.

The existing exact algorithm chooses a block with dimension of order \(n/\log n\), uses its arithmetic lattice and then verifies integer completions. Its bound is \(2^{O(n/\log n)}\) for this family. Neither the small count of fully extendible words nor the continuous volume argument constructs their quasipolynomial-time list. [Subexponential algorithm and its block-size choice](research-audits/original-target-2026-12-05/continuation/CRITICAL_BAND_SUBEXPONENTIAL_SVP.md) · [Finite exact block recovery](../code/experiments/acoustic_block_recovery.gp)
