# Gaussian mass of the residue classes containing a native minimum

Let \(R=\mathbb Z[X]/(X^n+1)\) for dyadic \(n\), with the Euclidean norm on its power coefficients. Let \(p\equiv1\bmod 2n\) lie in \([2^{n/4},2^{1+n/4})\), and \(P=(p,X-\omega)\) for a primitive \(2n\)-th root modulo \(p\). Write \(\mathcal M(P)\) for its first shell, \(b\) for its squared minimum, and \(M=|\mathcal M(P)|\). Use \(\rho_s(x)=\exp(-\pi\|x\|^2/s^2)\).

## A long sample rarely supplies a shortest word's residue

**Theorem.** Fix any index budget \(I_n=2^{o(n)}\). For all sufficiently large \(n\), except for a fraction at most \(2^{-.005n}\) of the split primes in the interval, the following holds simultaneously for every \(P\mid p\), every full-rank subgroup \(S\subseteq P\) with \([P:S]\le I_n\), and every \(s>0\):
\[
 \Pr_{X\sim D_{S,s}}\bigl[\exists m\in\mathbb Z_{\ge2},\
                      X\in\mathcal M(P)+mP\bigr]\ \le\ 2^{-.005n}.
\]
The integer \(m\) may be chosen after observing the draw. A quasipolynomial sequence of fresh draws with adaptively chosen subgroups and widths still hits the union with probability \(2^{-(.005-o(1))n}\) at most. With an approximate sampler, add its accumulated conditional total variation errors. This covers rational prime powers and composite integers of arbitrary bit length. Earlier bounds for sampling the minimum itself do not count longer representatives. [Earlier centered-shell estimate](NATIVE_GAUSSIAN_COSET_SELECTION.md)

**A single class.** Write \(\theta(t)=\sum_{j\in\mathbb Z}\exp(-\pi j^2/t^2)\). For \(f\in\mathcal M(P)\) and \(w\in f+2P\) other than \(\pm f\), both \((w\pm f)/2\) are nonzero in \(P\). Their squared lengths add to \((\|w\|^2+b)/2\), so \(\|w\|^2\ge3b\). For \(m\ge3\), the reverse triangle inequality gives \(\|f+mz\|\ge(m-1)\|z\|\ge(m-1)\sqrt b\) when \(0\ne z\in P\). Factoring out \(\exp(-\pi b/s^2)\) from the class sum leaves a tail bounded by the mass at width \(s\sqrt{3/2}\), since \(\|w\|^2-b\ge2\|w\|^2/3\) there. A translated Gaussian lattice sum is at most the centered sum by Poisson summation. Enlarging \(P\) to \(\mathbb Z^n\) yields both bounds
\[
 \rho_s(f+mP)\le e^{-\pi b/s^2}\{2+\theta(\sqrt{3/8}\,s)^n\},
 \qquad \rho_s(f+mP)\le\theta(s/2)^n.                         \tag{1}
\]
Set \(g_n=(2^{1+n/4}I_n)^{1/n}=g(1+o(1))\) where \(g=2^{1/4}\). The denominator \(\rho_s(S)\ge\max(1,(s/g_n)^n)\) follows from its zero term and Poisson summation. Put \(u=.067310\). The signed Johnson bound gives \(b\le un\) for all sufficiently large \(n\). Since \(2\pi u<g^2\), the point-mass upper envelope \(e^{-\pi b/s^2}/\max(1,(s/g_n)^n)\) peaks at \(g_n\). For \(s\ge s_0=34/25\), \(\theta(s/2)/s\le\theta(s_0/2)/s_0\), again by Poisson summation. [Uniform minimum bound](SIGNED_JOHNSON_JOIN.md)

**The union over all moduli.** When \(s\le4\), apply (1) to \(2\le m\le n\), paying a factor \(n\). For \(m>n\) remove \(f\), which is already counted. The reverse triangle bound and \(P\subseteq\mathbb Z^n\) give an additional unnormalized mass at most
\[
 \sum_{k\ge n}\{\theta(s/k)^n-1\}\le e^{-\Omega(n^2)}
\]
per \(f\), uniformly for \(s\le4\). In fact \(\theta(t)-1\le C e^{-\pi/t^2}\) for \(t\le1\), \(C=2/(1-e^{-3\pi})\), and \(v^n-1\le n(v-1)v^{n-1}\) for \(v\ge1\).

For \(s\ge4\), retain (1) for \(m=2\) and bound the sum of all contributions for \(m\ge3\), after removing \(f\), by \(\sum_{k\ge2}(\theta(s/k)^n-1)\). For \(2\le k\le s\), \(\theta(s/k)\le(s/k)\theta(1)\). For \(k>s\) the preceding elementary tail bound and \(\sum_{k>s}\exp(-\pi k^2/s^2)\le s\) suffice. Dividing by \((s/g_n)^n\) gives at most
\[
 O(1)(g_n\theta(1)/2)^n+O(n)s(g_n\theta(1)/s)^n .
\]
Both terms have a strictly smaller exponential base than \(g_n\theta(s_0/2)/s_0\). Thus uniformly over all \(S,s\), the target probability is at most a polynomial times
\[
 M\left[e^{-\pi b/g_n^2}\theta(\sqrt{3/8}\,s_0)^n
          +\left(\frac{g_n\theta(s_0/2)}{s_0}\right)^n
          +e^{-\Omega(n^2)}\right].                              \tag{2}
\]

**Prime averaging.** Each nonzero integer word \(f\) of squared length at most \(un\) has \(0<|N(f)|\le(un)^{n/2}\) by Parseval and AM–GM. Each interval prime at which it vanishes divides \(N(f)\), so it accounts for \(O(\log n)\) primes across all roots. For each prime the maximum, over roots, of the weighted shortest-word count in (2) is at most the sum over all words through the cap whose norm is divisible by the prime, with the corresponding word weights. Set \(Z=\sum_{j\in\mathbb Z}26^{-j^2}\). In bounding the weighted count use \(26 e^{-\pi/g_n^2}>1\). The limiting exponents per \(n\) of the two total contributions after summing (2) over the primes are at most
\[
\begin{split}
 \log_2 Z+u(\log_2 26-\pi/(g^2\log 2))+
                       \log_2\theta(\sqrt{3/8}\,s_0)&<.238383,\\
 \log_2 Z+u\log_2 26+\log_2(g\theta(s_0/2)/s_0)&<.232931 .
\end{split}
\]
The unweighted word-count exponent \(\log_2 Z+u\log_2 26<.423308\) also controls the negligible third term. Siegel–Walfisz supplies \(2^{(1/4+o(1))n}\) split primes in the interval since \(2n=O(\log p)\). Dividing and applying Markov's inequality at \(2^{-.005n}\) proves the claim, including its exceptional fraction. [Prime count and norm multiplicity](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum) · [Certified numerical inequalities and finite residue-class check](../code/experiments/native_homothetic_addresses.py)

**Gaussian-integer extension.** The same conclusion holds for the single union over all \(\gamma\in\mathbb Z[i]\) with \(|\gamma|\ge2\), using \(i=X^{n/2}\) and residues modulo \(\gamma P\). In particular it also covers the split Gaussian primes of norm five. The nonunit associates of \(1+i\), of norm two, fall outside this all-width assertion.

Gaussian scalars multiply physical lengths by their complex modulus, so the centered ambient sum is \(\theta(s/|\gamma|)^n\). For \(|\gamma|=2\) the original parity argument applies. For \(|\gamma|\ge\sqrt8\), every \(w=f+\gamma z\), \(0\ne z\in P\), has \(\|w\|^2\ge (\sqrt8-1)^2 b>3b\). The only remaining norm is five. Write its multiplier as a unit times \(2\pm i\) or \(1\pm2i\). Unless \(z\) is a Gaussian-unit multiple of \(f\), all \(f\pm z,f\pm iz\) are nonzero in \(P\). Their minimum constraint gives \(|2\langle f,z\rangle|,|2\langle f,iz\rangle|\le\|z\|^2\). Consequently
\[
 \|f+\gamma z\|^2\ge b+5\|z\|^2-3\|z\|^2\ge3b .
\]
There are at most five exceptional \(z\), including zero, and each resulting word has length at least \(\sqrt b\) because \(|\gamma|>1\) prevents \(f+\gamma z=0\). Thus (1) still holds with \(2\) replaced by \(5\).

For clarity, the unbounded union costs only polynomial factors in the preceding proof. At \(s\le4\), sum (1) over the \(O(n^2)\) Gaussian integers of modulus at most \(n+1\). Beyond that, the annulus \(k+1\le|\gamma|<k+2\) contains \(O(k+1)\) elements and the bound \(\theta(s/k)^n-1\) applies after removing \(f\). At \(s\ge4\), handle the finitely many \(|\gamma|<3\) directly by the second estimate in (1). For the remaining annuli \(k\ge2\), sum \(O(k+1)(\theta(s/k)^n-1)\). Below \(k\le s\) use \(\sum_{k\ge2}(k+1)k^{-n}=O(2^{-n})\); the tail \(k>s\) contributes \(O(n)s^2(g_n\theta(1)/s)^n\) after dividing by the denominator. These are the same two limiting exponents as before.

## The full binary-prime chain at broad widths

Here \(P\) may be any of the input primes, and \(A\subset R\) any integral ideal coprime to \(P\). Every node \((a+A)\cap P\) is a translate of \(PA\) by CRT. Write \(D=pN(A)\), \(t_0=10(\log_2 n+2)D^{1/n}\). For all \(s\ge t_0\), centers \(c\in\mathbb R^n\), and residues \(a\in R/A\),
\[
 \left|\frac{D}{s^n}\rho_s\bigl(((a+A)\cap P)-c\bigr)-1\right|
 \le \tfrac12\exp\!\left[-\pi(s^2-t_0^2)D^{-2/n}\right].        \tag{3}
\]
To prove (3), the normalized lattice \(D^{1/n}(PA)^\#\) is stable. Indeed its signed cyclic shift is irreducible over \(\mathbb Q\), while an unstable unimodular lattice has a nontrivial proper first canonical-filtration subspace preserved by every isometry. Stability implies squared minimum at least one. The reverse Minkowski theorem bounds its nonzero dual-frequency sum at parameter \(10(\log_2 n+2)\) by \(1/2\). The minimum bound gives the extra exponential damping from \(t_0\) to \(s\). Poisson summation then bounds the discrepancy independently of the center and the translate. [Stability under the signed cyclic shift](CRITICAL_BAND_BLOCK_PRICE.md) · [Regev and Stephens-Davidowitz, Theorem 1.2](https://annals.math.princeton.edu/2024/199-1/p01)

In particular let \(A=(1-X)^jR\), \(0\le j\le n\); the last ideal is \(2R\). Then \(D^{1/n}\le2p^{1/n}=O(1)\). At every width \(s\ge c_0\sqrt n\), with fixed \(c_0>0\), (3) gives relative discrepancy \(e^{-\Omega_{c_0}(n)}\) at every node and every center. Both child-to-parent mass ratios are within \(e^{-\Omega_{c_0}(n)}\) of \(1/2\), including at nodes naming a shortest vector. Taking the ratio of (3) and the analogous estimate for \(A\) alone also shows that the relative change from the a priori native density \(1/p\) is exponentially small on every node.

For almost every prime this flat profile coexists with exponentially scarce winning addresses even partway down the chain. The unweighted count above and Markov give \(M\le 2^{.18n}\) simultaneously over roots with exceptional fraction \(2^{-(.00669-o(1))n}\) at most. At any level \(j\ge n/4\), at most \(2^{.18n-j}\le2^{-.07n}\) of the addresses contain a minimum. Thus broad Gaussian relative-mass approximations at inverse-quasipolynomial precision see the same baseline at winning and losing nodes. The estimates leave open algebraic address selection, sufficiently precise mass computation, and cold affine sampling on a class independently known to win.
