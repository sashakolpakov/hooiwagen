# Common integral shells through many local first-grade endpoints

Let \(L\) be a unary lattice over \(R=\mathbb Z[\zeta_{2n}]\), \(n\ge16\) dyadic. Give it a positive invariant quadratic form \(q\) with integer polynomial coefficients in a basis of \(L\). Write \(\mu\) for its first nonzero grade. Let \(W:L_2=L\otimes\mathbb Z_2\longrightarrow O=\mathbb Z_2[\zeta_{2n}]\) be a native isomorphism. At precision \(2^a\) two nonzero local coordinates have the same projective class if their ratio belongs to \(\mathbb Q_2^\times(1+2^aO)\). Equality of classes preserves every iterated conjugate-quotient endpoint.

Fix an actual first \(x\). For each \(w\in L_2\) with \(q(w)=\mu\) and \(v_\pi W(w)=v_\pi W(x)\), there is an actual \(Y\in L\) of the same projective class as \(w\) in this chart, with
\[
             q(Y)=m^2\mu,\qquad m>0\text{ odd},\qquad
             m\le U=4^{a+1}n\mu\,2^{v_2(\mu)} .
\]
Here \(\pi=1-\zeta_{2n}\) and \(v_\pi(2)=n\). The bound is independent of the height of the local chart. It is a numerical polynomial bound when both \(2^a\) and \(\mu\) are polynomial in \(n\).

**A rational point with a controlled denominator.** Put \(P(z)=q(x+z)-q(x)-q(z)\). This integral linear form is twice the inner product with \(x\). Choose \(\epsilon\in\{1,-1\}\) so that \(b=v_2(q(z_0))\le v_2(\mu)+2\), where \(z_0=x+\epsilon w\). Such a finite valuation exists because \(q(x+w)+q(x-w)=4\mu\). Also \(P(z_0)=q(z_0)\). Set \(T=a+b+1\) and lift \(z_0\bmod2^TL_2\) to an arbitrary \(z'\in L\).

The rotations \(x,\zeta x,\ldots,\zeta^{n-1}x\) are linearly independent over \(\mathbb Q\), by the degree of the minimal polynomial of \(\zeta\) on \(Kx\), and all have squared length \(\mu\). Their integer span can have arbitrarily large index in \(L\). Subtract a nearest-plane representative from the lattice with basis \((2^T\zeta^i x)_{i=0}^{n-1}\) from \(z'\), obtaining \(z\in L\) still congruent to \(z_0\). In reverse Gram–Schmidt order round the current coefficient on each orthogonalized basis vector to the nearest integer and subtract that multiple of the corresponding original vector. The final error coefficients on the mutually orthogonal vectors have magnitude at most \(1/2\). Each orthogonalized vector has squared length at most \(2^{2T}\mu\), hence
\[
                            q(z)\le 2^{2T-2}n\mu .
\]
This uses only rational Gram operations. In particular \(m=q(z)/2^b\) is a positive odd integer: \(q(z)\equiv q(z_0)\bmod2^T\), with \(T>b\). Also \(P(z)\equiv q(z)\bmod2^T\). Form the integral word
\[
             Y=\big(P(z)/2^b\big) z-mx .
\]
Expanding \(q((P(z)/q(z))z-x)\) gives exactly \(\mu\), so \(q(Y)=m^2\mu\). The rounding bound gives \(m\le2^{2a+b}n\mu\le U\).

For normalized precision, \(Y/m-\epsilon w\in2^{T-b}L_2=2^{a+1}L_2\), by the two congruences for \(P(z),q(z)\) and \(z-z_0\). The common valuation \(e=v_\pi W(w)=v_\pi W(x)\) satisfies \(e<n/2\): if \(x\) were divisible in \(L_2\) by \(1+i\), the quotient would also lie in \(L\) since \(1+i\) is a unit at every odd place. Multiplication by \(i\) is an orthogonal square root of minus identity, so dividing by \(1+i\) would halve \(q(x)\). Thus after applying \(W\) and dividing by \(W(w)\), the preceding difference still vanishes modulo \(2^aO\). The factors \(m\) and \(\epsilon\) are rational dyadic units. This proves equality of the projective classes, also for nonunit coordinates. Given \(x\) and the necessary finitely many digits of \(w\), all calculations for one \(Y\) use polynomial bit time in those data and \(n,a\).

**Two common shells.** In the [exact local first-grade theorem](EXACT_LOCAL_FIRST_GRADE_ON_MANY_DISTINCT_MULTIPLICATIVE_ENDPOINTS.md), put \(t=v_2(\mu)+3\), take \(\lceil a/2\rceil+1\le d\le a-3\), and set \(\kappa=a-d>t\). At depth \(j=nd/4\) the theorem gives \(H=2^{(\kappa-t)n/2}\) distinct endpoints with local witnesses \(w\) of precisely the grade and valuation used above. Thus some single odd \(m\le U\) gives an integral shell of grade \(m^2\mu\) meeting at least \(H/\lceil U\rceil\) of these endpoints. The choice of this small multiplier is existential. A specified multiplier reaching **all** of them is the product \(m_*\) of all positive odd integers up to \(U\): multiply each \(Y\) by the integer \(m_*/m\), preserving its projective class. The length of the binary representation of \(m_*\) is \(O(U\log(2U))\), and its numerical size can be much greater than \(U\).

For the canonical integral self-dual families, \(\mu\le n\). At \(a=8\lceil\log_2(2n)\rceil\), \(d=a/2+1\), the two numerical bounds \(U\le4^{a+1}n^3\) and \(H=2^{\Omega(n\log n)}\) give a single shell with polynomial numerical multiplier meeting \(2^{\Omega(n\log n)}\) endpoints. One may form the universal odd product using \(4^{a+1}n^3\) alone, independently of \(x\), for the common shell meeting every counted endpoint with polynomial binary multiplier length. The original first shell meets at most \(3^n\) endpoints. The source-word construction uses an actual first to prove occupancy and does not acquire one from the Gram.
