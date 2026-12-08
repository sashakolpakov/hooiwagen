# How much of a shortest vector can lie in one rotation mode?

Alexander Kolpakov

Let \(n\ge2\) be a power of two. An integral lattice \(L\) has a positive metric \(G\) and an isometry \(J\) satisfying \(J^n=-I\). For odd \(k\) with \(1\le k<n\), let \(\Pi_k\) be the \(G\)-orthogonal projection onto the real subspace with conjugate eigenvalues \(e^{\pm ik\pi/n}\). Write \(p_k(w)=G[\Pi_k w]/G[w]\). For **every shortest word** \(w\), at any module rank,
\[
                     p_k(w)\le \tfrac12+O(n^{-2/3}).
                                                               \tag{1}
\]
There are polynomial-bit rational metrics on the free unary ring for which every shortest word has \(p_1(w)\ge\tfrac12+c n^{-2/3}\), with an absolute \(c>0\). Thus the order of the excess above one half is sharp. The bound yields a limit on how small a scalar reading can always be made by rotating a shortest word in a single specified real Fourier mode.

## Shortestness and the Fejér kernel

With \(\mu=G[w]\), set \(c_t=\langle w,J^t w\rangle_G/\mu\). For \(t\not\equiv0,n\bmod 2n\) both \(w+J^tw\) and \(w-J^tw\) are nonzero lattice words. Indeed every eigenvalue of \(J\) has exact order \(2n\). Comparing their energies with \(\mu\) gives \(|c_t|\le1/2\). On each real mode \(J^t\) acts by a rotation with scalar symmetric part \(\cos(kt\pi/n)\), including when that mode has multiplicity greater than one. Consequently
\[
             c_t=\sum_{k\ {\rm odd},\ 1\le k<n}p_k(w)\cos(kt\pi/n),
             \qquad \sum_k p_k(w)=1 .
\]

Fix a target \(k\) and choose \(a\) with \(ak\equiv1\bmod 2n\). For \(1\le m<n\) use the Fejér kernel scaled to take value one at zero,
\[
 K_m(\theta)=\frac1m\sum_{|t|<m}(1-|t|/m)e^{it\theta}
      =\left|\frac1m\sum_{j=0}^{m-1}e^{ij\theta}\right|^2
      =\left(\frac{\sin(m\theta/2)}{m\sin(\theta/2)}\right)^2.
\]
The squared geometric sum proves positivity. The weights on the left sum to one, and the zero lag has weight \(1/m\). The primitive step \(a\) ensures that every other lag used is different from \(0,n\bmod 2n\). Applying these weights to \(c_{at}\) therefore gives at most \(1/2+1/(2m)\), and positivity gives at least \(p_k(w)K_m(\pi/n)\). This proves the finite bound
\[
 p_k(w)\le \frac{m+1}{2m}
                  \left(\frac{m\sin(\pi/(2n))}{\sin(m\pi/(2n))}\right)^2.
                                                               \tag{2}
\]
For \(m=\lfloor n^{2/3}\rfloor\) the sine ratio is \(1+O(m^2/n^2)\), proving (1). [Fejér, *Untersuchungen über Fouriersche Reihen*, 1904](https://geodesic.mathdoc.fr/item/MAN_1904__58_158116/)

## A matching unary first shell

Let \(n\ge64\), \(d=n/2\), \(m=\lfloor n^{2/3}\rfloor\), \(\delta=1/(64m)\), and \(a=1/2+\delta\). In \(R=\mathbb Z[X]/(X^n+1)\) take the signed shift \(Jx=Xx\). At \(\theta_l=(2l+1)\pi/n\), \(0\le l<d\), write \(x_l=x(e^{i\theta_l})\). By Parseval the coefficient energy is \(q_0(x)=d^{-1}\sum_l |x_l|^2\). Define
\[
 b_l=(1-a)-2\delta\sum_{j=1}^{m}\cos(j\theta_l),\qquad
 q(x)=a|x_0|^2+\frac1d\sum_{l=0}^{d-1} b_l|x_l|^2 .
                                                               \tag{3}
\]
Every \(b_l\ge1/2-\delta-1/32\ge29/64\). Each signed monomial has energy one since the average of every displayed nonconstant cosine vanishes. Every word of \(q_0\ge3\) costs at least \(87/64\).

It remains to compare all words with \(q_0=2\). Each is a signed binomial. Write \(c_h=\langle1,X^h\rangle_q\). For \(1\le h<d\), orthogonality of the cosines on the \(d\) positive-angle sites gives
\[
 c_h=a\cos(h\pi/n)-\delta\,{\bf1}_{h\le m},\qquad
 c_d=0,\qquad c_{n-h}=-c_h .
                                                               \tag{4}
\]
When \(h\le m\), \(c_h\ge-\delta\) and \(1/2-c_h=a(1-\cos(h\pi/n))\ge 1/n^2\). When \(m<h<d\), \(c_h\ge0\), and
\[
 \tfrac12-c_h\ \ge\ (m+1)^2/n^2-\delta\ \ge\ 7/(64m)\ \ge\ 1/n^2.
\]
Here \(1-\cos t\ge2t^2/\pi^2\) on \(0\le t\le\pi/2\), and \(m\ge n^{2/3}/2\). The two possible binomial costs are \(2(1\pm c_h)\), so all exceed one by at least \(2/n^2\). Thus the entire first shell consists of the \(2n\) signed monomials. Each has mass \(a+b_0/d\) in the target conjugate pair.

## Exact rational input and scalar readings

Keep \(c_0=1\) and \(c_d=0\). For \(1\le h<d\) take a dyadic rational \(\widetilde c_h\) with error at most \(n^{-5}\) in (4), then impose \(\widetilde c_{-h}=\widetilde c_h\) and \(\widetilde c_{n-h}=-\widetilde c_h\). Set the coefficient Gram entry \(G_{ij}=\widetilde c_{j-i}\) for \(0\le i,j<n\). This gives the exact identity \(J^T GJ=G\), unchanged unit diagonal and a common dyadic denominator of \(O(\log n)\) bits. One deterministic construction computes \(\cos(\pi/n)\) by repeated positive half angles from \(\cos(\pi/2)=0\), computes \(\cos(h\pi/n)\) by the cosine recurrence, and rounds an approximation to the nearest number on a \(2^{-\lceil6\log_2 n\rceil}\) grid. Using \(O(n+\log n)\) internal fractional bits suffices even under an error bound growing by a factor four per recurrence step. Each root approximation uses rational bisection. In particular this produces the specified exact Gram in polynomial bit time.

The operator norm of the coefficient Gram perturbation is at most \(n^{-4}\) by the row-sum bound, so \(G[x]\ge(29/64-n^{-4})q_0(x)\). All words of \(q_0\ge3\) still cost more than one. Each binomial cost changes by at most \(2n^{-5}\) from its own lag in (4). Thus positivity, the unit minimum, and its complete signed orbit hold for the written rational input. Its Fourier planes are unchanged. If \(\lambda_1\) denotes the ordinary Gram eigenvalue at the first conjugate pair, each monomial has target mass \(2\lambda_1/n\), since its coefficient-Euclidean squared projection is \(2/n\) and its physical energy is one. Hence rationalization moves that mass by at most \(2n^{-5}\). It remains greater than \(1/2+1/(128m)\). Clearing the common denominator gives an integral invariant Gram with exactly the same mass fractions and minimizing words.

For a real covector \(\ell\) supported on a single conjugate pair \(k\), the readings \(\ell(J^j w)\) are samples of one sinusoid. Their amplitude is at most \(\|\ell\|_{G^\#}\sqrt{p_k(w)G[w]}\) by orthogonal projection. Since \(k\) is odd, the \(n\) phases are equally spaced modulo \(\pi\). It follows that
\[
    \min_{0\le j<n}\frac{|\ell(J^j w)|}{\|\ell\|_{G^\#}\sqrt{G[w]}}
         \le \sin(\pi/(2n))\sqrt{\tfrac12+O(n^{-2/3})}.                \tag{5}
\]
On the rational unary metric just constructed choose \(\ell(x)=\Re(e^{i\pi/(2n)}x_0)\). Its amplitude on each signed monomial attains the projection bound, and its zeros fall halfway between adjacent phases. For every shortest word the left side of (5) is therefore exactly \(\sin(\pi/(2n))\sqrt{p_1(w)}\). Arbitrarily close rational covectors give the same asymptotic lower bound by continuity of the finitely many readings and their dual norm. This establishes the sharp leading factor \(1/\sqrt2\) for one prescribed mode. Equation (5) controls a relative price range. Searching the corresponding integer prices also depends on their absolute scale and spacing.
