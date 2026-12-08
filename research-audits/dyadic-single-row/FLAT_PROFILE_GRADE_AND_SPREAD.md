# The physical cost of a flat Hermitian profile

Alexander Kolpakov

For almost every canonical unitary ideal class, the first word whose \(n\) signed-shift iterates form an orthogonal frame has squared length at least \(2^{(\log_2 n)^2/2-O(\log n)}\). The ordinary squared minimum of the same lattice is at most \(n\). A single inequality gives the corresponding lower bound on the spectral spread of every word below this scale.

Let \(K=\mathbb Q(\zeta_{2n})\) for dyadic \(n\ge4\), \(F=K^+\), \(R=\mathcal O_K\), \(d=n/2\). Count ordinary ideal classes uniformly in \(\mathcal H=(1-\mathrm{conj})\mathrm{Cl}(K)\). Take a unitary representative \(I\bar I=R\) in each class, with the **actual coefficient metric** \(q(x)=\operatorname{Tr}_{K/\mathbb Q}(x\bar x)/n\) and the marking \(Jx=\zeta_{2n}x\). These lattices are integral and unimodular. Two unitary representatives of the same class differ by a scalar of relative norm one, since every totally positive real unit is a square. The order of the ensemble is \(H=h(K)/h(F)=n^{n/4}(2\pi)^{-n/2}e^{o(n)}\). Oddness of the class groups identifies the image of \(1-\mathrm{conj}\) with the kernel of the class norm. [Class identification](DETERMINISTIC_HALF_FIELD_FACTORS.md#an-explicit-exponent) · [Class-number estimate and polynomial-size representatives](../../IDEAL_CLASS_MINIMUM.md#relative-class-number-to-exponential-precision)

For \(0\ne x\in I\), put \(h=x\bar x\), \(t=q(x)\), and
\[
     s(h)^2=\frac1d\sum_{\sigma:F\hookrightarrow\mathbb R}
                                      \big(\sigma(h)-t\big)^2 .
\]
The Gram of \(x,Jx,\ldots,J^{n-1}x\) is the matrix of multiplication by \(h\) in the orthonormal power basis of \(R\). Its eigenvalues are the values \(\sigma(h)\), each twice. Thus \(t\) and \(s(h)\) are the mean and standard deviation of physical Gram eigenvalues. In particular \(s(h)=0\) exactly when \(h=t\in\mathbb Z_{>0}\) and the rotation Gram equals \(t\,\mathrm{Id}\). All words and conditions below retain their meaning under an integral basis change. Every fractional ideal contains a nonzero rational integer, so a flat word always exists.

### Exact finite average and count

Fix a totally positive \(h\in\mathcal O_F\). Write \(a(h)\) for the number of integral ideals \(A\) with \(A\bar A=hR\). If a conjugation-fixed prime of \(K\) occurs in \(hR\) to odd exponent, \(a(h)=0\). Otherwise
\[
                a(h)=\prod_{\{P,\bar P\},\,P\ne\bar P}
                                    (1+v_P(hR)).
\]
The average over \(\mathcal H\) of the number of signed-rotation orbits with profile \(h\) is **exactly \(a(h)/H\)**. In fact a word gives \(A=(x)I^{-1}\). Conversely, every allocation \(A\) has trivial class norm to \(F\), so it specifies the single class \([I]=[A]^{-1}\) in this ensemble. There \(IA\) is principal and \((IA)\overline{IA}=hR\). The positive-unit-square theorem gives a generator \(x\) with \(x\bar x=h\), and \(A\subset R\) gives \(x\in I\). Any two such generators differ by a norm-one unit, hence by a root of unity. This proves the identity even when several allocations give the same class. [Weber's signature theorem, Proposition 3](https://msp.org/pjm/2019/298-2/pjm-v298-n2-p03-p.pdf#page=9) · [Constructing the word given an allocation](NAMED_PROFILE_FIELD_REALIZATION.md)

Write \(\ell=\log_2(2n+1)\), \(b=d/\ell\), \(D=d-1\). Every odd prime ideal of \(K\) has norm at least \(2n+1\), since its residue field contains a primitive \(2n\)-th root. The dyadic prime is fixed, so contributes no choice. Each conjugate pair of exponent \(e\) contributes \((NP)^e\) to \(N_F(h)\). Since \(e+1\le2^e\) and \(N_F(h)\le t^d\), we obtain \(a(h)\le t^b\). For a flat integer \(t\) this product can be read directly from its rational prime factors. If \(p^e\Vert t\) and the places above odd \(p\) split in \(K/F\), their combined factor is \((1+e)^{n/(2f_p)}\), where \(f_p=\operatorname{ord}_{2n}(p)\). At odd \(p\equiv-1\bmod 2n\) it is zero for odd \(e\), one otherwise.

In the real integral basis, \(h=t+\sum_{j=1}^{d-1}v_j(\zeta^j+\zeta^{-j})\), with \(t,v_j\in\mathbb Z\). Orthogonality gives \(s(h)^2=2\sum_jv_j^2\). Let \(L_D(S)=\#\{v\in\mathbb Z^D:2\sum v_j^2\le S^2\}\). By the exact average, for every \(T\ge1,S\ge0\) the proportion of classes having even one such word with \(t\le T\) and \(s(h)\le S\) is at most
\[
         \min\!\left(1,\frac{L_D(S)}{H}
                           \sum_{t=1}^{\lfloor T\rfloor}t^b\right).       \tag{1}
\]
For an exactly flat word \(L_D(0)=1\), and \(a(t)\) itself can replace \(t^b\). The arithmetic mean in the identity above counts distinct orbits with multiplicity across classes. Formula (1) uses this mean as an upper bound on existence.

### One inequality at every physical energy

There is an absolute \(c>0\), for example \(c=1/100\), such that outside a proportion \(\exp(-\Omega(n))\), every nonzero word satisfies
\[
            \boxed{\displaystyle
               \left(1+\frac{s(x\bar x)}{\sqrt n}\right)
                  q(x)^{1/\ell} > c\sqrt n .}                          \tag{2}
\]
To verify this simultaneously, place disjoint unit cubes around the integer vectors counted in \(L_D(S)\). Their union lies in a Euclidean ball of radius \(S/\sqrt2+\sqrt D/2\). The unit-ball volume is at most \((2\pi e/D)^{D/2}\), and \(D\ge n/4\), so \(L_D(S)\le[6(1+S/\sqrt n)]^D\).

At a given integer grade \(t\), failure of (2) forces \(t^{1/\ell}\le c\sqrt n\). Multiplied by the allocation budget \(t^{d/\ell}\), the number of admissible profiles at this grade accounts for at most
\[
          (6c\sqrt n)^{d-1}t^{1/\ell}\le(6c\sqrt n)^d
\]
classes. There are at most \((c\sqrt n)^\ell=e^{O((\log n)^2)}\) possible grades where failure could occur. After division by \(H\), the exceptional fraction is at most \((12\pi c)^d e^{o(n)}\), proving (2).

In particular the least flat grade exceeds \((c\sqrt n)^\ell\). More generally if \(0\le\tau<1/2\) and \(q(x)\le2^{\tau(\log_2 n)^2}\), then \(s(x\bar x)> c n^{1-\tau}-\sqrt n\). All these thresholds hold on the same classes. Minkowski's bound gives \(\mu(I)\le n\), and prior counting gives \(\mu(I)\ge c' n\) outside an exponentially small fraction. That earlier argument already shows linear distance from every proper CM subfield through grade \(n\); (2) follows the scalar comparison as the allowed physical energy grows. The result concerns a flat or nearly flat profile. Selecting a nonconstant profile from the full Gram remains an option. [Baseline minimum and distance through grade \(n\)](../../IDEAL_CLASS_MINIMUM.md#distance-from-every-proper-cm-subfield)

### Smallest reflection domain versus a shortest-bearing fixed space

A separate example holds both the ideal \(R\) and its marking fixed. For \(n\ge64\), a certified banded invariant Gram has squared minimum 63. Its complete shell consists of the rotations of \(f=1-\zeta+\zeta^3\) and \(\bar f\). For a scalar \(u\bar u=1\) write \(S_u(x)=u\bar x\). If a shortest word \(w\) belongs to a fixed or negated real eigenspace of \(S_u\), including a scalar rotation of that eigenspace, then \(u\) is a root of unity times \(f/\bar f\) or its inverse. [Metric and complete-shell certificate](../../FULL_DEGREE_PHASE_PAIR.md#certifying-the-first-two-shells)

The polynomials \(f(X)=X^3-X+1\) and \(X^3 f(1/X)=X^3-X^2+1\) differ by \(X(X-1)\), and \(f(0)=f(1)=1\). Their resultant therefore has absolute value one. Thus \((f)\) and \((\bar f)\) are coprime in \(R\). For \(u\) as above, integrality of \(S_u x\) amounts to \(\bar f\mid\bar x\) in the first case, or \(f\mid\bar x\) in the second. Consequently the full-rank domain \(R\cap S_u^{-1}R\) has index exactly \(\lvert N_K(f)\rvert\). If \(-\rho\) is the real root of \(X^3-X+1\) and \(\gamma,\bar\gamma\) are the other roots, then \(\rho=1.324717957\ldots\), \(|\gamma|=\rho^{-1/2}\), and
\[
     \lvert N_K(f)\rvert=(1+\rho^n)|1+\gamma^n|^2
                        =(1+o(1))\rho^n .
\]
Ordinary conjugation preserves all of \(R\), so the smallest domain index is 1. It interchanges the two shortest orbits. Its entire domain contains the shell, and none of its rotated real eigenspaces meets that shell. With the coefficient cube Gram on the same ideal, index one also suffices for a shortest-bearing eigenspace. Minimizing the domain index alone cannot distinguish these two physical outcomes.

### Primitive Hermitian profiles on the first shell

For \(h\in\mathcal O_F\setminus\{0\}\), let \(c(h)\) be the largest positive integer \(c\) with \(h\in c\mathcal O_F\). It is the gcd of the integral coefficients of \(h\) in the real basis above. For a physical word \(x\), these coefficients are \(q(x)\) and its inner products with \(J^j x\), \(1\le j<d\). Put \(T=2\lfloor n/24\rfloor+2\). Every lattice in the ensemble has a nonzero word through this grade by the unimodular minimum bound. Its one exceptional dimension, 23, does not occur in the dyadic tower. [Rains and Sloane, Theorem 1](https://arxiv.org/abs/math/0207294)

Outside a fraction at most \((4\pi e/36)^d e^{o(n)}=\exp(-\Omega(n))\) of the classes, **every nonzero word \(x\) of squared length at most \(T\) has \(c(x\bar x)\le2\)**. In these classes every shortest word has primitive Hermitian profile.

Here is a finite bound that keeps the constant in the exponent. Let \(P(U)\) count totally positive \(a\in\mathcal O_F\) with \(\operatorname{Tr}_{F/\mathbb Q}(a)/d\le U\). In the embedding \(a\mapsto(\sigma(a)/\sqrt d)_\sigma\), the real integral basis is orthogonal with lengths \(1,\sqrt2,\ldots,\sqrt2\). Its centered fundamental cell has covolume \(2^{(d-1)/2}\) and every error in it has \(\ell_1\) norm at most \(M=\sqrt{d(2d-1)}/2\). Set \(L=\sqrt d\,U\). A translate of this cell by an eligible \(a\) lies in the region where the sum of the positive coordinates is at most \(L+M\) and the sum of the absolute values of the negative coordinates is at most \(M\). The volume of each orthant is a product of two simplex volumes. Summing gives
\[
 P(U)\le
 \frac{(L+M)^d}{2^{(d-1)/2}\,d!}
 \sum_{j=0}^{d}\binom dj^2\left(\frac{M}{L+M}\right)^j
 \le \frac{(L+M)^d}{2^{(d-1)/2}\,d!}
 \left(1+\sqrt{\frac{M}{L+M}}\right)^{2d}.
\]
At \(U=T/3\sim n/36\), \(M/L=O(n^{-1/2})\). Stirling's formula now gives \(P(T/3)\le(eT/(3\sqrt n))^d e^{o(n)}\). Positivity matters in this estimate because a full signed \(\ell_1\) ball has \(2^d\) orthants of equal volume.

If \(h=c a\) with \(q(x)\le T\) and \(c\ge3\), then \(a\) is totally positive with positive integral mean at most \(T/3\), and \(3\le c\le T\). By the exact allocation count above, any given \(h\) occurs in at most \(T^{d/\ell}\) classes. A conjugate pair of exponent \(j\) uses \((NP)^j\) in \(N_F(h)\), or \((NP)^{2j}\) in \(N_K(h)\). Every fixed prime, including the dyadic prime, permits at most one allocation. Thus the finite exceptional fraction is at most \(\max(0,T-2)P(T/3)T^{d/\ell}/H\). Using \(T^{d/\ell}\le2^{d+o(n)}\) and \(H=n^{d/2}(2\pi)^{-d}e^{o(n)}\) gives the stated bound, since \(4\pi e/36<1\).

Finally suppose \(2\mid c(x\bar x)\), and let \(\pi=1-\zeta_{2n}\) and \(i=\zeta_{2n}^{n/2}\). From \(I\bar I=R\) we have \(v_\pi(I)=0\), and \(2v_\pi(x)=v_\pi(x\bar x)\ge n\). The only prime of \(1+i\) is \(\pi\), with valuation \(n/2\). Therefore \(x/(1+i)\in I\) and has exactly half the original energy. More generally, an affordable positive rational multiple \(\rho h\) of the profile can occur in \(I\) only when \(\rho c(h)\) is a positive integer. Thus for every word through \(T\) on the stated classes the best energy on its own profile ray is its current energy if \(c(h)=1\), and half its energy if \(c(h)=2\). This prices the change of scale once a word through \(T\) has been acquired. The existence bound on \(T\) supplies no such word as input.
