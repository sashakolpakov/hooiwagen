# A single two-track unit endpoint encodes principal-ideal CVP

Alexander Kolpakov

Let \(n\ge2\) be dyadic. For an odd binary modulus \(Q\) and units \(c_1,c_2,\xi\bmod Q\), put
\[
 E(t)=\sum_{i=1}^2\sum_{j=0}^{n-1}\operatorname{dist}(tc_i\xi^j/Q,\mathbb Z)^2.
\]
Deciding whether some \(t\in(\mathbb Z/Q)^\times\) meets a rational upper bound is NP-complete by a deterministic polynomial-time **many-one** reduction. Here \(n\) is in unary or the two tracks are listed, and \(\xi\) has order \(2n\) modulo every prime dividing \(Q\). Membership in NP follows by checking the label. The constructed instance also has a supplied, easily computed unrestricted first shell. [Cyclic cube convention](SAME_RANK_CYCLIC_CUBE.md) · [Deterministic family of protected pencils](TWO_TRACK_UNIT_ENDPOINT_HARDNESS.md)

Use \(R=\mathbb Z[\zeta_{2n}]\), the ordinary coefficient norm \(\|\cdot\|\), and \(q_0=\|\cdot\|^2\). Liu, Feng and Pan supply deterministic X3C instances \(g,T\in R\) of coefficient-space CVP whose squared minimum \(d^2=\min_x\|gx-T\|^2\) equals \(\Delta\) on YES and is at least \(\Delta+4\) on NO. Their generator is \(g=2P\zeta+2h(\zeta^2)=2P\zeta(1+f)\). They choose \(P>\lceil\sqrt{v+4}\rceil^2\|h\|_1\) for \(v\ge1\) Boolean coordinates, giving \(\|f\|_{\rm op}\le1/9\). Multiplication operator norm is the maximum embedding magnitude. [Liu–Feng–Pan, §3, Theorems 3.5–3.6](https://arxiv.org/html/2608.23828v2#S3)

## An integral denominator with cyclic quotient

Set \(H=q_0(T)\), \(\eta=1/[2^{14}(H+1)]\), \(\theta=T/g\). Choose \(j\in\{0,1\}\) with \(e=j-1/2-\theta\ne0\), and a positive integer \(D\) clearing the coefficients of \(\theta\). The binomial series for \(u_*=(1+f)^{-1/2}\) fixes a compatible branch at every embedding. Truncate through \(l\) with \((1/9)^{l+1}/(1-1/9)\le\eta\). All binomial coefficients have absolute value at most one, so the truncation \(u/C\) differs from \(u_*\) by at most \(\eta\) in operator norm. Take \(C=4^lP^l\) so \(u\in R\). Also \(\sqrt{9/10}\le|\sigma u_*|\le\sqrt{9/8}\).

Write \(m_0=(2n)!\,2D\,|N(2De)N(u)|\). Choose \(0\le j_0\le\binom n2\) so that \(u^{-1}+j_0m_0\zeta\) has distinct conjugates: each embedding pair forbids at most one choice. Test by the characteristic discriminant of the integral \(\kappa=N(u)(u^{-1}+j_0m_0\zeta)\). Put \(\gamma=1+j_0m_0u\zeta\), \(V=t u+\gamma\), \(t=m_0 z\). Arrange \(\gcd(N(V),\operatorname{disc}(\operatorname{char}\kappa))=1\). At primes dividing \(m_0\) the norm is already one modulo the prime. At any other discriminant prime \(p\), \(N(m_0 z u+\gamma)\) has degree \(n<p\) with nonzero leading term. Assign each prime power of the discriminant a successful trial \(z\in\{0,\ldots,n\}\) without factoring: for current positive modulus \(c\) and trial value \(v_0\), \(\gcd(c,v_0^{\lceil\log_2(2c)\rceil})\) retains precisely the full prime powers where the trial fails. Assign the trial modulo the complementary factor and continue on the retained one. Modular powering and CRT give one residue for \(z\); add any positive multiple of the period. [Earlier cyclic pencil and gcd partition](ADDITIVELY_CYCLIC_ROUGH_PENCIL.md)

For every \(p\mid N(V)\), \(N(u)\) is a unit and multiplication by \(\kappa\) has simple characteristic roots mod \(p\). Since \(V=u(t+\kappa/N(u))\), multiplication by \(V\) has mod-\(p\) corank one. Thus \(R/VR\) is additively cyclic. There is only one prime ideal over each such \(p\) in \((V)\), of residue degree one. Since \(p\) is odd and unramified, that completion is \(\mathbb Q_p\); \(R/V^3R\) is likewise additively cyclic, of order \(Q=|N(V)|^3\). No prime search or factoring is required.

Write \(S=tC\), \(A=2P S^2\), and choose \(S\) at least each of
\[
 16(H+1),\qquad (1+\|\gamma\|_1)/\eta,\qquad 4P(1+\|e\|_1)/\eta.
\]
Then \(\|V/S-u_*\|_{\rm op}\le2\eta\). In particular
\[
 0.94 S<|\sigma V|<1.07S,\qquad
 \left\|(A/V^2)(g/\zeta)^{-1}-1\right\|_{\rm op}<6\eta,\qquad
 \|Ae/V^3\|\le\eta .                                                   \tag{1}
\]
The middle multiplier before subtracting one is \((S u_*/V)^2\). The last bound follows from \(2P\|e\|/(0.94^3 S)\). The truncation has degree \(O(1+\log(H+1))\); rational arithmetic, all coefficient heights, the discriminant, CRT period and \(\log t\) have polynomial bit cost.

## The two unit steps

Take
\[
 B=(V^2-1)/2+(V-1)\theta+j,\qquad B/V-V/2=\theta+e/V .
\]
The element \(B\) is integral because \(V\equiv1\pmod{2DR}\). At each prime of \((V)\), \(B\equiv e\) and both \(2D\) and \(2De\) are units, since \(V\equiv1\pmod{m_0 R}\). Hence \((B,V)=R\).

Use the ordinary cube coordinates on the lattice
\[
 \mathcal L=P_0 S_0^{-1}R^2,\qquad
 P_0=\begin{pmatrix}1&0\\1&1\end{pmatrix},\qquad
 S_0=\begin{pmatrix}V^2&B\\0&V\end{pmatrix}.
\]
It contains \(R^2\) since \(P_0\) is unimodular. Its quotient by \(R^2\) has order \(Q\) and additive generator \(P_0 S_0^{-1}(0,1)=(-B/V^3,-B/V^3+1/V)\). Each track of this element has ordinary integer denominator \(Q\): at the unique prime in \((V)\) above each \(p\mid Q\), both entries have pole order \(3v_{\mathfrak p}(V)\) and the local degree is one. Equivalently the quotient map from source coordinates is \((x,y)\mapsto By-Vx\bmod V^3R\): it kills both columns of \(S_0\) and maps \(e_2\) to the unit \(B\). At that prime the reduction of \(S_0\) has image the first coordinate line. Consequently the point from \((x,y)\in R^2\) has unit label exactly when \(y\) is a unit mod \(VR\).

Write the two tracks of the generator as vectors \(a_i/Q\). Multiplication by \(\zeta\) on the cyclic quotient acts by a single scalar \(\xi\bmod Q\) satisfying \(\xi^n=-1\). The signed-shift recurrence gives \(a_{i,j}=a_{i,0}\xi^{-j}\pmod Q\). Since each track has full ordinary denominator, every entry is a unit. Compute \(\xi\) by the ratio of the first to the second entry and output \(c_i=a_{i,0}\bmod Q\). The powers \(\xi^{-j}\) and \(\xi^j\) have identical signed distances up to permutation. At each \(p\mid Q\) the order is \(2n\) because \(p\) is odd and \(n\) is dyadic. Thus \(E(t)\) is exactly the least coefficient cost among the genuine lattice lifts of label \(t\).

## Decoding the optimum and its unrestricted competitor

The exact squared length of the lift given by \((x,y)\) is
\[
 2\left\|(x-(\theta+e/V)y)/V^2\right\|^2
                  +\tfrac12\|y/V\|^2 .                                \tag{2}
\]
Indeed its two coordinates are \(X,X+Y\) with \(X=x/V^2-By/V^3\), \(Y=y/V\), and completing the square gives (2).

Put \(C_{\rm tag}=q_0(1/V)/2\), an exact rational. For every signed root \(y\) the optimum agrees with the case \(y=1\) by rotation. Its least scaled payload length \(d'=\min_x\|A(x-\theta-e/V)/V^2\|\) satisfies
\[
 (1-6\eta)d-\eta\le d'\le(1+6\eta)d+\eta .
\]
This follows by (1), since \((g/\zeta)(x-\theta)=(gx-T)/\zeta\). We have \(d\le\sqrt H\) and \(|(d')^2-d^2|<1/8\). Every minimizing preimage solves the original CVP: any strictly larger integral source squared grade is at least \(d^2+1\), and \((1-6\eta)\sqrt{d^2+1}-\eta>(1+6\eta)d+\eta\) by the chosen precision.

A primitive label requires \(y\ne0\). If \(y\) is not a signed root then \(q_0(y)\ge2\); its second term alone exceeds \(C_{\rm tag}+0.30/S^2\), since \(1/1.07^2-1/(2\cdot0.94^2)>0.30\). This excess is larger than \(2(H+1)/A^2\), the upper bound for the winning root-tagged payload. Therefore
\[
 \left|\tfrac{A^2}{2}\big(\min_{(t,Q)=1}E(t)-C_{\rm tag}\big)-d^2\right|<1/8 .
\]
The threshold \(C_{\rm tag}+2(\Delta+1)/A^2\) gives the claimed many-one reduction. From any winning unit label, center its coordinates in the original generator order (undo the signed reversal if the displayed positive powers were used), invert \(P_0S_0^{-1}\), and divide the recovered first coordinate by its root tag to obtain a closest preimage.

Every nonzero tag costs at least \(1/(2\cdot1.07^2 S^2)\), above the tag-zero signed axes of cost \(2q_0(1/V^2)\le 2/(0.94S)^4\). In the tag-zero plane a nonaxis costs at least \(4/(1.07S)^4\), strictly more because \((1.07/0.94)^4<2\). All unrestricted shortest vectors are therefore the signed rotations of \(P_0 S_0^{-1}(1,0)\), with imprimitive labels.

### Exact small-instance check

For a finite check of the two-track address, take Gaussian \(V=7+6i,\ g=3,\ T=1+i,\ j=0\). The formula gives \(B=6+46i,\ Q=85^3=614125\). The integer numerators of the two Gaussian generator components, reduced modulo \(Q\), are \((585967,22994)\) and \((22417,593769)\). The second coordinate in both pairs is \(165057\) times the first modulo \(Q\), and \(165057^2=-1\bmod Q\).

An exact sweep of all 614124 nonzero labels gave unrestricted minimum \(2/7225\) and unit minimum \(729/122825\), each with four ties. The sweep accumulated the four residues modulo \(Q\), summed their squared centered residues, and tracked integer minima before and after the gcd test. This checks the address and the energy separation at one small scale. The general reduction uses the analytic scale and precision bounds above.

## Recovering a ratio after an arbitrary modular restriction

Let \(K=\mathbb Q(\zeta_{2n})\), let \(M\subset R^2\) be any written full-index \(R\)-submodule in the source coordinates of (2), and denote that squared length by \(q\). Suppose a metric \(q'\) satisfies \(\ell q\le q'\le u q\) on \(M\), with \(0<\ell\le u\) and \(\kappa=u/\ell\). Fix any public center \(c\in K\), rational \(X>0\), and approximation factor \(\rho\ge1\). One ordinary LLL call recovers the ratio \(z=x/y\) of every word \((x,y)\in M\), \(y\ne0\), satisfying
\[
 q'(x,y)\le \rho\min_{0\ne v\in M}q'(v),\qquad
 \|z-c\|\le X,\qquad S>12\rho\kappa n\,2^{(2n-1)/2}X.                 \tag{3}
\]
Here \(\|z-c\|\) is the coefficient norm, equivalently the root-mean-square over the embeddings. All qualifying words have the same ratio, including ties. The bound is independent of both the index of \(M\) and the size of its tag \(y\).

Write \(F=[R^2:M]^{1/n}\). The physical lattice \(P_0S_0^{-1}M\) has covolume \(F^n/|N(V)|^3\). Minkowski's bound in dimension \(2n\), followed by the tag term in (2), gives
\[
 q(x,y)\le \rho\kappa\,\frac{2nF}{(0.94S)^3},\qquad
 \|y\|^2\le 2(1.07S)^2q(x,y)<\frac{6\rho\kappa nF}{S}.             \tag{4}
\]
If \((a,b)\in M\) is independent of \((x,y)\) over \(K\), the two words generate a submodule of \(M\) of ordinary index \(|N(ay-bx)|\) in \(R^2\). Thus \(|N(ay-bx)|^{1/n}\ge F\). With \(\operatorname{GM}|v|=|N(v)|^{1/n}\le\|v\|\), this forces
\[
 \operatorname{GM}|a-zb|\ \ge\ F/\|y\|\ >\sqrt{SF/(6\rho\kappa n)}. \tag{5}
\]

Run \(3/4\)-LLL on \(M\) for the auxiliary squared norm \(D(a,b)=\|a-cb\|^2+X^2\|b\|^2\). Its covolume is \(X^nF^n\), so the first output word satisfies \(\sqrt{D(a,b)}\le 2^{(2n-1)/4}\sqrt{XF}\). At each embedding apply Cauchy–Schwarz to \(a-zb=(a-cb)-(z-c)b\). Taking geometric means and then arithmetic means gives
\[
 \operatorname{GM}|a-zb|
 \le \left(\operatorname{GM}_{\sigma}
             (1+|\sigma(z-c)|^2/X^2)\right)^{1/2}\sqrt{D(a,b)}
 \le \sqrt{1+\|z-c\|^2/X^2}\,\sqrt{D(a,b)}.
\]
Under (3) this is smaller than (5). Hence \(a=zb\) and the nonzero LLL word has \(b\ne0\). Return \(a/b\) when \(b\ne0\) and an empty list otherwise. A rank-one restriction already specifies its field line. The rational Gram, ordinary LLL and field division have deterministic polynomial bit cost in the written data. Any proposed CVP witness can be checked against its original threshold.

For a closest source preimage \(z\), take \(c=\theta\). Then \(\|z-\theta\|\le\sqrt H/[2P(1-1/9)]\). The construction has \(S\ge(2n)!\) and \(S\ge16(H+1)\). Consequently (3) covers even quasipolynomial numerical \(\rho\kappa\) for all sufficiently large \(n\), using a rational upper bound on the displayed radius. This applies to a restriction chosen after earlier oracle replies as well. If every query in an adaptive sequence has a horizontal minimum or a minimum in (3), intersect the horizontal line and any returned line with \(M\) and compare their minima to give a valid oracle reply. These two problems are unary marked SVP when \(q'\) preserves the marking. Other shortest directions and postprocessing that reads a witness from them remain outside this result.
