# Finding an ordinary neighbor with a root by sampling the source lattice

Alexander Kolpakov

Let \(L\) be an even positive definite unimodular lattice of ordinary dimension \(D\ge8\), with written Gram and dyadic cyclotomic marking of fixed field rank. The algorithm below constructs an ordinary \(p\)-neighbor with an explicit vector of squared length two. The odd prime \(p=D^{O(1)}\) is fixed from the dimension alone. Preprocessing costs expected quasipolynomial quantum time. Subsequent samples and verification cost expected polynomial bit time. A supplied basis of polynomial Gram–Schmidt length dispenses with the quantum step.

The algorithm samples the original lattice at squared length \(2p^2\) and then constructs a neighbor containing the scaled word. On high-minimum sources, uniform ordinary neighbors with roots are extremely rare. [Uniform neighbor walks and first-shell detection](LEVEL_ONE_NEIGHBOR_FIRST_SHELL.md)

Chenevier and Allombert–Chenevier use deliberately biased neighbor enumeration in their classifications, including selection by roots visible in the intersection. Here the planted root lies outside the intersection. The estimate below prices how to acquire it from an arbitrary marked source at a dimension-polynomial prime. [Chenevier, *Unimodular hunting*](https://doi.org/10.14231/ag-2025-022) · [Allombert and Chenevier, §5](https://doi.org/10.1017/fms.2025.10058)

## A uniformly large source shell

Write \(k=D/2\) and let \(a_m\) count words with squared length \(2m\). Put \(F=\Theta_L-E_k\), with the level-one Eisenstein series of constant term 1. Since \(4\mid k\), the main term is positive. In the classical Hecke normalization one has
\[
 \left|a_m-\frac{(2\pi)^k\sigma_{k-1}(m)}{(k-1)!\zeta(k)}\right|
 \le (100D)^{3D}\tau(m)m^{(k-1)/2}.
\]
Here \(\tau(m)\) counts divisors. Indeed \(a_j\le(1+2\sqrt j)^D\le3^D j^k\) by packing, and the Eisenstein coefficient is at most \(2(2\pi)^k j^{k-1}\). Each positive Fourier coefficient of \(F\) therefore has absolute value at most \(4^D j^k\). On the fundamental domain \(y\ge\sqrt3/2\), this gives \(|F(x+iy)|\le 4^D2^kk!e^{-\pi y}\) using \(\sum_{j\ge1}j^k2^{-j}\le2^kk!\). Integration against \(y^{k-2}dx\,dy\) gives \(\|F\|_{\rm Pet}\le(20D)^{2D}\). Conversely the full cusp strip of width one and height \(1\le y\le2\) gives \(|a_1(U)|\le e^{4\pi}\|U\|_{\rm Pet}\). Apply this to \(T_mF\), whose first coefficient equals \(a_m(F)\). By self-adjointness and Deligne's bound, its operator norm is at most \(\tau(m)m^{(k-1)/2}\). [Level-one normalizations](https://www.wstein.org/books/modform/modform/level_one.html) · [Ramanujan–Petersson bound, §3.3](https://math.bu.edu/people/jsweinst/Teaching/MA843/ModFormsIntro.pdf#page=11)

Take the first prime \(p\ge(100D)^{32}\). Bertrand's bound and deterministic primality testing cost polynomial time in \(D\). At \(m=p^2\) the error bound is at most \((100D)^{-D}\) times the main term, using \(k-1\ge3D/8\), \(\tau(p^2)=3\) and the leading contribution from \(p^{2k-2}\). Thus \(a_{p^2}=(1+o(1))(2\pi)^k p^{2k-2}/((k-1)!\zeta(k))\), uniformly as \(D\) grows. At most \(a_1\le3^D\) such words belong to \(pL\).

## Drawing the word and constructing its neighbor

Every integral sublattice has integral positive Gram determinant, and \(L\) has determinant one. Its canonical filtration slopes are all one. Theorem B(b) yields \(D\) independent words \(w_i\) of lengths at most \(\Phi_D=(\sqrt D+7)^2/(2\pi)\). Check independence and the rational length bound \(10D\), retrying failed calls. Form the saturated flag \(L\cap\operatorname{span}_{\mathbb Q}(w_1,\dots,w_i)\) by integer normal forms and choose an adapted integral basis. The projected \(i\)-th basis vector generates the one-dimensional quotient, so its length is at most that of the projection of \(w_i\). All Gram–Schmidt lengths are at most \(10D\). Equivalently, in \(W\)-coordinates clear the denominator of \(W^{-1}L\supset\mathbb Z^D\), use upper triangular column HNF, and undo the denominator. Each diagonal entry has integral reciprocal. The HNF construction gives polynomial bit heights. [Pinned short-frame guarantee and cost](../../PUBLISHED_BOUNDARY.md)

Use the discrete Gaussian proportional to \(\exp(-\pi\|z\|^2/s^2)\) at \(s^2=2\pi p^2/k\). Gram–Schmidt sampling with the prepared basis approximates this law at the implemented width to total variation \(p^{-4}\) in polynomial bit time. At each coordinate the ratio of width to projected basis length exceeds a fixed multiple of \(\sqrt{\log(Dp)}\). Poisson summation on the line bounds the relative change of its normalizer over all shifts by \(O(\exp[-\pi(s/(10D))^2])\). Multiplying the bounds over coordinates gives the standard wide-Gaussian sampler. One can implement rational \(s^2\) of relative error \(O(1/k^2)\), which changes the following shell probability by a factor \(1+o(1)\), and compute one-dimensional samples with polynomially many guard bits. [Gentry, Peikert and Vaikuntanathan, Gaussian sampling with a short basis](https://web.eecs.umich.edu/~cpeikert/pubs/trap_lattice.pdf)

Since \(L=L^\#\), its Gaussian normalizer is \(s^D(1+o(1))\) by Poisson summation. The dual tail is at most \(\sum_{j\ge1}3^Dj^k e^{-2\pi s^2j}=o(1)\), uniformly. Accept when \(\|z\|^2=2p^2\) and \(z\notin pL\), testing both in the original coordinates. For the ideal width the acceptance probability is
\[
 \frac{(a_{p^2}-a_1)e^{-k}}{s^D(1+o(1))}
   =(1+o(1))\frac{\sqrt{k/(2\pi)}}{\zeta(k)p^2}.
\]
Stirling's formula gives the last equality. The sampling error is smaller than the acceptance probability. Repeating independently has expected polynomial cost, and every accepted word satisfies both tests exactly.

Put \(K=\{x\in L:\langle x,z\rangle\equiv0\bmod p\}\) and \(L'=K+\mathbb Z z/p\). Nondegeneracy modulo \(p\) gives \([L:K]=p\), and \(z\in K\). Thus \([L':K]=p\). The new generator has squared length two and pairs integrally with \(K\), giving an even unimodular lattice with the explicit root \(z/p\). HNF gives its basis in polynomial bit time. The neighbor is ordinary. Its defining isotropic line need not be invariant under \(J\).

## Implications for source search

Suppose \(\mu(L)\ge\alpha D\) and one \(p\)-neighbor contains \(j\) independent vectors of squared length at most \(A\). Their generated lattice has Gram determinant at most \(A^j\). Intersecting with \(L\) costs index at most \(p\). The Hermite bound gives
\[
                       \mu(L)\le \gamma_j A\,p^{2/j}\le jA\,p^{2/j}.
\]
With \(p\le D^C\), polylogarithmic \(A\), and fixed \(j>2C\), this contradicts \(\mu(L)\ge\alpha D\) for sufficiently large \(D\). Thus one selected neighbor can contain an explicit root while its vectors under the small cutoff span only bounded dimension. A fully marked orbit of degree growing with \(D\) cannot lie in that low-energy span. The source word delivered by the algorithm has prescribed large norm. How to select a direction yielding a shortest vector of the original lattice remains open. [Marked reflective neighbors with a spanning hypothesis](../../REFLECTIVE_NEIGHBOR_SVP.md)


A small exact check used $E_8=D_8^+$, $p=3$, and $z=(4,1,1,0,0,0,0,0)$. Its squared length was 18. HNF gave kernel index three and an even Gram of determinant one for the neighbor. The coordinates of $z/3$ in that neighbor were integral and its squared length was two. Direct membership testing excluded it from the source. This finite check tests the construction after selection of the word.

## A logarithmic path at one fixed prime

Fix a prime \(\ell\), choose the least \(e\) with \(d=\ell^e\ge(100D)^{32}\), and sample at \(s^2=2\pi d^2/k\). Accept \(Q(z)=d^2\) and \(z\notin\ell L\). There are \(a_{d^2}-a_{(d/\ell)^2}\) acceptable words. The cusp errors in both terms are negligible compared with \((2\pi)^k d^{2k-2}/((k-1)!\zeta(k))\) by the displayed Hecke bound and \(\tau(d^2)=2e+1\). The Eisenstein terms subtract exactly using
\[
 \sigma_{k-1}(\ell^{2e})-\sigma_{k-1}(\ell^{2e-2})
        =d^{2k-2}(1+\ell^{-(k-1)}).
\]
The expected trial count is \(O(d^2/\sqrt k)\). Every accepted \(z\) is primitive because any common content \(a>1\) would give \(a^2\mid Q(z)=\ell^{2e}\).

For \(0\le i\le e\), set \(K_i=\{x\in L:\langle x,z\rangle\equiv0\bmod\ell^i\}\) and \(L_i=K_i+\mathbb Z z/\ell^i\). Primitivity and unimodularity give \([L:K_i]=\ell^i\) and \(L\cap L_i=K_i\). The new generator pairs integrally with \(K_i\) and has even squared length \(2\ell^{2(e-i)}\). Thus each \(L_i\) is even unimodular. The intersection of consecutive lattices is \(K_i+\mathbb Z z/\ell^{i-1}\) since \(z/\ell^{i-1}\) is already in \(L_i\). It has index \(\ell\) on both sides. The HNF descriptions give \(O(\log D)\) ordinary \(\ell\)-neighbor steps from \(L\) to an explicit root \(z/d\). The preceding dimension bound holds with endpoint index \(d\). For \(\ell=3\) this is the same prime schedule on which uniform walks from high-minimum sources almost never see a root. The construction also works at \(\ell=2\) by direct integrality and index arithmetic.

