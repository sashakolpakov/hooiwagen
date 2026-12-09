# A Gaussian lower bound for covers by projected exclusions

Alexander Kolpakov

Let \(L\) be a Euclidean lattice of dimension \(n\) and covolume one. Write \(\mu=\min_{0\ne x\in L}\|x\|^2\). Suppose \(\mu\ge\alpha n\) for fixed \(\alpha>0\). A primitive vector here is nonzero and primitive in the ordinary additive lattice. For each fixed \(\eta>0\), consider the finite candidate domain
\[
 \mathcal D_\eta=\{x\in L:x\text{ primitive},\ \|x\|^2\le(1+\eta)n/(2\pi)\}.
\]
Fix \(0<\delta<1\). To certify for every vector of this domain that some orthogonal projection has squared length at least \(\mu/2\), a collection of planes of dimension at most \((1-\delta)\pi\mu\) needs \(\exp(\Omega_{\alpha,\delta}(n))\) members. The same lower bound holds for the total weight of a fractional cover. Requiring the certificate on only one representative of each signed cyclotomic rotation orbit loses a factor of at most \(2n\). The planes can be arbitrary real subspaces chosen using the complete lattice, metric and marking. The result applies, in particular, to canonical integral self-dual unary ideals with \(\mu\ge\alpha n\), which have polynomial-bit examples. [High-minimum canonical ideals](../../IDEAL_CLASS_MINIMUM.md)

## A distribution on the enlarged domain

Write \(\rho_s(x)=\exp(-\pi\|x\|^2/s^2)\), sum this function over a set to define its Gaussian mass, and sample \(X\) from the centered discrete Gaussian on \(L\) of parameter \(s\). Poisson summation gives \(\rho_s(L)\ge s^n\) and \(\rho_s(L+z)\le\rho_s(L)\) for every real translate \(z\). Completing the square therefore gives, for every real vector \(v\),
\[
 \mathbb E\exp\langle v,X\rangle\le \exp(s^2\|v\|^2/(4\pi)).
\]
These inequalities require no bound on the dual minimum. [Micciancio and Peikert, §2.4](https://people.csail.mit.edu/cpeikert/pubs/trap_lattice.pdf#page=10)

For every ordinary integer \(t\ge2\), comparison of the summands for \(tx\) and \(x\ne0\) gives
\[
 \Pr[X\in tL\setminus\{0\}]
 \le e^{-\pi(t^2-1)\mu/s^2}\Pr[X\ne0].
\]
Use \(s=\exp(1/\sqrt n)\). Then \(\Pr[X=0]\le e^{-\sqrt n}\), and summing over \(t\ge2\) shows that the probability of a nonzero imprimitive vector is \(e^{-\Omega_\alpha(n)}\). For comparison, on a self-dual lattice \(\Pr_{\sqrt2}[X\in2L]=2^{-n/2}\) exactly by Poisson summation. At \(s\ge4/\sqrt\alpha\) the same formula reads \(2^{-n}\rho_{2/s}(L)/\rho_{1/s}(L)=2^{-n}(1+O(e^{-10n}))\). Indeed shells \(j\sqrt\mu\le\|x\|<(j+1)\sqrt\mu\) contain at most \((2j+3)^n\) points by packing, and for \(j\ge1\) each contributes at most \((2j+3)^ne^{-4\pi n j^2}\) to the dual tail.

For a \(k\)-plane \(W\), integrate the linear moment bound against a standard real Gaussian on \(W\). For \(0<\lambda<1\) this yields
\[
 \mathbb E\exp\bigl(\pi\lambda\|P_WX\|^2/s^2\bigr)\le(1-\lambda)^{-k/2}.
\]
At threshold \(T>0\), put \(u=2\pi T/(ks^2)\). When \(k>0\) and \(u>1\), choosing \(\lambda=1-1/u\) gives
\[
 p(k,T,s):=(u e^{1-u})^{k/2}\ \ge\ \Pr[\|P_WX\|^2\ge T].             \tag{1}
\]
Use \(p=1\) for \(u\le1\) and \(p=0\) for \(k=0\). In the full space, with \(T=(1+\eta)n/(2\pi)\), (1) makes the upper tail \(e^{-\Omega_\eta(n)}\) for all sufficiently large \(n\). Consequently \(\Pr[X\in\mathcal D_\eta]=1-o(1)\).

At \(T=\mu/2\), write \(a=\pi\mu/s^2\) and \(y=k/a\). If \(k\le(1-\delta)\pi\mu\) then \(y\le1-\delta/2\) for all sufficiently large \(n\). The negative logarithm of (1) is \(a(1-y+y\log y)/2\), at least \(a\delta^2/16\) by \(1-y+y\log y\ge(1-y)^2/2\) on \(0<y\le1\). Thus a single such plane reaches the threshold with probability \(e^{-\Omega_{\alpha,\delta}(n)}\).

## What a cover has to certify

More generally, let \(\mathcal D\) have Gaussian mass \(\nu\), and let a finite group \(G\) of orthogonal isometries preserve the lattice. A member of the cover may impose any further conditions, including an arbitrary modulus and an affine residue class. The only geometric hypothesis is that every vector it rejects has \(\|P_Wx\|^2\ge T\) for its associated plane. For example, a certified lower bound from minimizing a projected lift is admissible whenever the physical vector being considered is itself an allowed lift. This hypothesis must also be checked for measurements shifted by an affine center.

If some representative of each orbit meeting \(\mathcal D\) receives total covering weight at least one, then
\[
                  |G|\sum_j w_j\,p(k_j,T,s)\ \ge\ \nu .              \tag{2}
\]
Indeed the union of the \(G\)-translates of the region certified by plane \(j\) has mass at most \(|G|p(k_j,T,s)\). Integrate the weighted covering inequality over \(\mathcal D\). Taking the identity group gives the version for literal vectors. Signed scalar rotations in the dyadic degree-\(n\) field form a group of order \(2n\). The same proof integrates an arbitrary finite positive measure on a bank of planes when the rejection sets are measurable.

Formula (2) prices the distinct choices or their fractional covering weight. A succinct rule can describe many different planes. The theorem uses a domain whose Gaussian mass has been proved large. For an algorithm that first restricts candidates by a different test, (2) uses the mass of the remaining candidates. In particular the physical ball strictly below \(\mu\) contains no nonzero lattice points, and the argument gives no positive mass bound for a first-shell-only search. Earlier product-body arguments on systematic graphs count losing input labels ahead of every shortest vector under an output projection score. An individual input there can still have a short exact projection certificate. [Native graph score order](PHYSICAL_OUTPUT_PROJECTION_DECOYS.md) · [Pointwise certificates](POINTWISE_CARRY_PROJECTION_CERTIFICATES.md) · [Projected sphere moments and full-lift cutoffs](SPHERICAL_PROJECTION_PRICING.md)
