# Casoratian determinants and every translated coupled subfield reading

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\), \(R=O_K\), and let \(E=\mathbb Q(\zeta_{2n}^{d})\) be any proper standard CM subfield, \(m=[E:\mathbb Q]\ge2,\ d=n/m\). Give a fractional ideal \(I\) its physical metric \(q_\alpha(x)=\operatorname{Tr}(\alpha x\bar x)/n\) with \(\alpha\in K^+\) totally positive. Write \(g(M)=\operatorname{covol}(M)^{2/\dim_{\mathbb R}M}\), \(\mu\) for squared minimum, and \(s_1\) for least ordinary squared canonical slope. Uniformly in all such \(E\), all \(1\le k<d\), and all \(O_E\)-submodules \(M\subset I\) of native rank \(k\), outside a fraction \(\exp(-\Omega(n))\) of ordinary classes one has
\[
 \left(\frac{g(M)}{g(I)}\right)^k
       \ \ge\ c\,d^{1-k}\sqrt n\,\ell^{-\ell/(2n)},
       \qquad \ell=m\gcd(k,d).                                      \tag{1}
\]
The same exception bound holds for classes drawn in \(\mathcal H_K=(1-\mathrm{conj})\mathrm{Cl}(K)\). The estimate is simultaneous in every representative and positive native metric of a retained class. The case \(k=1\) has the earlier scalar line bound with no loss in \(d\); the additional assertion covers joint images of higher native rank and their first canonical terms. [Separate subfield image minima](SEPARATE_SUBFIELD_IMAGE_MINIMA_ON_CANONICAL_UNITARY_IDEALS.md) · [Uniform scalar-class counting](THE_RADIUS_COST_OF_FORCING_FOURIER_ZERO_WINDOWS_IN_SCALAR_IDEAL_CHARTS.md)

**Nonzero determinant with integral content.** Let \(\tau\) generate the cyclic group of order \(d\) over \(E\). Take an \(E\)-basis \(v_1,\ldots,v_k\) of \(EM\), and write \(A\) for the fractional \(E\)-ideal representing \(\bigwedge^k M\) in that basis. The determinant \(z=\det(\tau^i v_j)_{0\le i<k,1\le j\le k}\) is nonzero. Divide the columns by the first vector in the field before applying the rows, factoring \(\tau^i v_1\) out of row \(i\). Subtract each preceding row from its successor, starting at the last row. The smaller determinant is the same construction on \(\tau(v_j/v_1)-v_j/v_1,\ j>1\). These are \(E\)-independent, because any dependence would put the corresponding combination of the \(v_j/v_1\) in the fixed field \(E\). Induction proves nonvanishing. Since determinants of actual tuples from \(M\) lie in \(J=\prod_{i=0}^{k-1}\tau^i I\), and such wedges generate \(\bigwedge^k M\), the ideal
\[
                            C=(z)A R/J
\]
is integral. The ideal notation here denotes fractional-ideal multiplication and inversion.

At a lower embedding \(\sigma\), the Hermitian Gram of the \(v_j\) is \(1/d\) times the Gram of the \(d\) rows obtained from the upper extensions \(\omega\mid\sigma\), weighted by \(\sqrt{\omega(\alpha)}\). Cauchy–Binet expresses its determinant \(H_\sigma\) as \(d^{-k}\) times the sum of the weighted squares of all row minors. The cyclic interval of \(k\) indices has \(d\) distinct translates for \(k<d\); each gives a nonzero conjugate of \(z\) up to sign. In these translates each upper weight occurs \(k\) times. Taking their arithmetic-to-geometric mean, then the geometric mean over lower embeddings, gives
\[
 \operatorname{GM}_{\sigma} H_\sigma
       \ \ge\ d^{1-k}\operatorname{GM}_K(\alpha)^k |N_K z|^{2/n}.
\]
The normalized coefficient lattice of \(O_E\) has covolume one. Multiplying the last formula by \((N_E A)^{2/m}\) gives a bound for \(g(M)^k\), by the determinant formula also for a nonfree module. As \(N_K J=(N_K I)^k\), this proves \(g(M)^k\ge d^{1-k}g(I)^k (N_K C)^{2/n}\).

**Counting the ideal classes.** In additive notation let \(f=1+\tau+\cdots+\tau^{k-1}\) and \(G=\mathrm{Cl}(K)\) or \(\mathcal H_K\). Then
\[
                     (1-\tau^k)[C]=-(1-\tau^k)f[I].                 \tag{2}
\]
On \(G'=(1-\tau^k)G\), both \(1-\tau^k\) and \(1-\tau\) are automorphisms. Indeed the cyclic norm for \(\langle\tau^k\rangle\) kills \(G'\), and on a \(\tau^k\)-fixed element it is multiplication by \(d/\gcd(k,d)\), invertible in the odd group. A \(\tau\)-fixed element is also \(\tau^k\)-fixed. Now \(f(1-\tau)=1-\tau^k\), proving that \(f\) is invertible on \(G'\). The right hand side of (2) is therefore uniform on \(G'\) when \([I]\) is uniform on \(G\).

For \(G=\mathcal H_K\), its fixed subgroup under \(\tau^k\) is exactly the extension of \(\mathcal H_{K_\ell}\) for \(K_\ell=K^{\langle\tau^k\rangle}\), the standard dyadic CM field of degree \(\ell\). For a fixed class, norm down and extend back to obtain its \((d/\gcd(k,d))\)-th power, and invert this power in the odd class group. The lower norm of a conjugation difference is a conjugation difference. Conversely extension is fixed and is injective by the same norm-power identity. The class formula in this tower gives
\[
             |G'|\ \ge\ n^{n/4}\ell^{-\ell/4}\exp(-O(n)).
\]
For the full class group its image contains that from \(\mathcal H_K\). These bounds use the established oddness, relative class formula to exponential precision and the subgroup of conjugation differences. [Relative class numbers](../../IDEAL_CLASS_MINIMUM.md) · [Extension and fixed-class calculation](../../SLOPE_IDEAL_DESCENT.md)

There are at most \(Y\exp(O(n))\) integral ideals of norm at most \(1\le Y\le n^{n/2}\). Indeed use Rankin's bound \(Y^s\zeta_K(s)\) with \(s=1+1/\log(2n)\). The distinct odd rational prime residue norms are distinct prime powers congruent to \(1\bmod 2n\), each with at most \(n\) prime sites. Their Euler log sum is at most \(O(n)(2n)^{-s}\zeta(s)=O(\log n)\); the one dyadic factor is bounded. Put \(Y=\epsilon^n n^{n/4}\ell^{-\ell/4}\) for sufficiently small absolute \(\epsilon>0\). An ideal \(C\) in this range accounts for just one image in (2). Its existence thus has probability \(\exp(-\Omega(n))\), with empty ranges immediate. There are at most \(O(n\log n)\) choices of \(d,k\). This proves (1). The assertion can be imposed simultaneously on the class \([I]\) and its metric dual class \(-[\bar I]\) by another union bound, since the latter map permutes both populations.

**Every translated quotient ball.** Let an arbitrary \(E\)-linear surjection of \(I\) have image \(Y\) of native rank \(1\le k<d\), in its exact physical quotient metric. Its ordinary dimension is \(q=km\). Under isometric identification with orthogonal projection, \(Y^\#\) is the section of \(I^\#\) in the rational row space. The physical dual is \((\alpha\bar I)^{-1}\) in the original metric and \(g(I^\#)=1/g(I)\). Since \(g(Y^\#)g(Y)=1\), (1) gives
\[
        g(Y)\ \le\ g(I)\, d^{1-1/k}
             \big(c\sqrt n\,\ell^{-\ell/(2n)}\big)^{-1/k}.           \tag{3}
\]
The first canonical term of \(Y^\#\) is stable under the lower root by uniqueness. Use (1) on that term with its actual native rank \(j\le k\). For all \(1\le j<d\) its lower field degree \(m\gcd(j,d)\) is at most \(n/2\). Thus, for large \(n\),
\[
                  s_1(Y^\#)\ \ge\
             \frac{(c n^{1/4})^{1/k}}{d\,g(I)}.                     \tag{4}
\]
This holds at all adaptive choices of fields, linear maps and physical centers.

For completeness put \(u=10(\log q+2)/\sqrt{s_1(Y^\#)}\). The [reverse Minkowski theorem](https://annals.math.princeton.edu/2024/199-1/p01) bounds the sum of \(\exp(-\pi u^2\|v\|^2)\) over the dual by \(3/2\). By shifted Poisson summation, for every target \(t\), the shifted sum \(\rho_u(Y-t)=\sum_{y\in Y}\exp(-\pi\|y-t\|^2/u^2)\) lies between \(u^q/(2\operatorname{covol}Y)\) and \(3u^q/(2\operatorname{covol}Y)\). The same estimates hold at \(\sqrt2u\). If \(R_t=\operatorname{dist}(t,Y)\), then \(\rho_u(Y-t)\le e^{-\pi R_t^2/(2u^2)}\rho_{\sqrt2u}(Y-t)\). Therefore the squared covering radius satisfies
\[
           \rho_{\rm cov}(Y)^2\ \le\
              \frac{u^2}{\pi}(q\log 2+2\log3)
              \ \le\ O_k\!\left(\frac{n g(I)\log^2(2n)}{n^{1/(4k)}}\right).
\]
For each fixed \(k\), this is \(o(n g(I))\) uniformly in the relative degree and the input choices. If \(B\ge b n g(I)\) for any fixed \(b>0\), the ball of radius \(\sqrt B-\rho_{\rm cov}(Y)\ge\sqrt B/2\) at an arbitrary \(t\) is covered by Voronoi cells of the points of \(Y\) through \(\sqrt B\) at that target. Use the inscribed ordinary cube to bound its volume, and divide by the lattice covolume. By (3), for every \(t\),
\[
 \log\#\{y\in Y:\|y-t\|^2\le B\}
 \ \ge\ \frac m2\log\!\big(d\sqrt n\,\ell^{-\ell/(2n)}\big)-O_{k,b}(m)
 \ \ge\ \frac m8\log n-O_{k,b}(m).                                 \tag{5}
\]
Every label counted is attained by the exact quotient homomorphism. The theorem does not assert that it lifts inside the original cap.

In the same typical subgroup classes a canonical integral self-dual representative has \(g(I)=1\) and \(\mu(I)\ge c_0 n\). Thus (5) applies through any fixed positive fraction of the **actual first grade**, even to a translated quotient ball. Enumerating every label passing the physical projection test already exceeds \(\exp(O(\log^2 n))\) when \(m/\log n\to\infty\) and joint reading rank \(k\) stays bounded. On the positive side, for a supplied attained quotient label the exact perpendicular cost is computable. The remaining affine fiber is completely listed by the [all-fixed-rank affine theorem](COMPLETE_AFFINE_BALLS_IN_EVERY_FIXED_CYCLOTOMIC_MODULE_RANK.md) whenever the residual squared cap is at most a fixed multiple of the kernel's measured \(s_1\), at fixed kernel native rank. Formula (1) applied to its first term gives the source-independent sufficient floor \(d^{-1}(c n^{1/4})^{1/j}g(I)\) for kernel rank \(j<d\). The menu lower bound applies before conditioning on a smaller source fiber. Additional symbol constraints, coupled compressed representations, or tests already proving a particular fiber contains a first have different hypotheses.

## Rank-proportional budgets and sums of exact nonzero minima

Take a retained unitary ideal \(I=I^\#\) with its canonical coefficient metric, \(g(I)=1\), and \(\mu(I)\ge c_0 n\). Consider a reading as in (3), with bounded native rank \(k\). Its dual first canonical term \(M'\) has native rank \(1\le j\le k\). Since \(M'\subset I^\#=I\), the elementary Minkowski bound \(\mu(M')\le jm\,g(M')\) gives \(g(M')\ge c_0d/k\). On the same term (1) gives
\[
 g(M')\ \ge\ d^{1/j-1}
       \big(c\,n^{1/2}\ell_j^{-\ell_j/(2n)}\big)^{1/j},
 \qquad \ell_j=m\gcd(d,j)\le \min(n/2,nk/d).
\]
Together these inequalities yield \(s_1(Y^\#)=g(M')\ge c_k n^{1/(4k)}\) uniformly in \(d\), as follows. When \(d<2k^2\), use \(\ell_j\le n/2\) and absorb the bounded power of \(d\). When \(d\ge n^{1/(4k)}\), use the Minkowski bound. In the remaining range \(2k^2\le d<n^{1/(4k)}\), the second bound on \(\ell_j\) gives \(n^{1/2}\ell_j^{-\ell_j/(2n)}\ge n^{1/2-1/(4k)}\). The prefactor \(d^{1/j-1}\) is at least \(n^{-(k-1)/(4k^2)}\). Taking the \(1/j\) power in the parenthesis now gives the claimed exponent, uniformly for \(j\le k\). Constants can depend on \(c_0,k\).

The determinant and covering arguments above now give
\[
 g(Y)\le C_k n^{-1/(4k)},\qquad
 \rho_{\rm cov}(Y)^2\le C_k q\log^2(2n)n^{-1/(4k)},\qquad q=km.
\]
For any fixed \(b>0\), all sufficiently large \(n\), every center \(t\), and every \(B\ge bq\), the same Voronoi argument gives
\[
 \log\#\{y\in Y:\|y-t\|^2\le B\}
          \ \ge\ \frac{q}{8k}\log n-O_{k,b}(q).
\]
This allows budgets proportional to the number of real coordinates in the individual reading.

Finally take any finite bank of nonzero \(E_i\)-linear surjections \(f_i\) on the same source, chosen using the Gram if desired. Allow different proper standard CM subfields and different native ranks \(k_i\le k_0\), each strictly below \([K:E_i]\). Write \(Y_i=f_i(I)\), \(q_i=\dim_\mathbb R Y_i\), \(h_i\) for the physical quotient metric, and \(H_i\) for arbitrary positive definite real target metrics. Suppose that the exact real quadratic-form inequality \(\sum_i H_i(f_i x)\le q_I(x)\) holds. The trace on the original Euclidean space of \(H_i\circ f_i\) equals \(T_i=\operatorname{tr}(h_i^{-1}H_i)\), by restricting \(f_i\) to the orthogonal complement of its kernel. Thus \(\sum_i T_i\le n\). In any target basis the physical determinant changes by \(\det(h_i^{-1}H_i)^{1/q_i}\). Applying Minkowski and then arithmetic-geometric mean in the target gives
\[
 \mu(Y_i,H_i)\le q_i g(Y_i,H_i)\le T_i g(Y_i,h_i),
 \qquad
 \sum_i\mu(Y_i,H_i)\le C_{k_0} n^{1-1/(4k_0)}=o(\mu(I)).
\]
This bounds even the sum of all the exact block minima, without needing to decide which readings are nonzero on a particular original word. The statement concerns additive lower prices obtained from a real quadratic-form certificate and unconditional nonzero block minima. Actual label-dependent prices or additional simultaneous congruences can contain more information. For single native rows compare the [earlier separate-image estimate](SEPARATE_SUBFIELD_IMAGE_MINIMA_ON_CANONICAL_UNITARY_IDEALS.md).
