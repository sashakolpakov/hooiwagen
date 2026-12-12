# The denominator of an affordable Hermitian profile ratio

Alexander Kolpakov

Independent proof audit, 6 December 2026. The first proof below is elementary and gives exponent \(n/4\). The separately audited refinements at the end give exponent \(n/3\) by a sharper elementary count and \(n/2\) using stable-lattice covering. This is a class-counting result, not an algorithm for obtaining a minimum.

Put \(K=\mathbb Q(\zeta_{2n})\), \(F=K^+\), \(\tau(\zeta)=-\zeta\), and \(E=F^\tau\), with dyadic \(n\ge8\). Thus \([F:\mathbb Q]=n/2\) and \(d=[E:\mathbb Q]=n/4\). Count classes uniformly in \(\mathcal H=(1-\mathrm{conj})\mathrm{Cl}(K)\). Their canonical unitary representatives \(I\) satisfy \(I\bar I=R\), have integral unimodular coefficient metric, and have squared minimum at most \(n\).

There are absolute constants \(a,b>0\) such that, for sufficiently large \(n\), outside a fraction \(e^{-bn}\) of these classes, every nonzero \(w\in I\) with \(q(w)\le n\) satisfies
\[
 N_K\operatorname{den}_R\!\left(\frac{w\bar w}{\tau(w\bar w)}\right)
 > n^{n/4}e^{-an}.                                      \tag{1}
\]
The cap is essential: a nonzero rational integer in \(I\) has ratio one, but need not be affordable.

## A shape-independent count using integral inner products

For any positive definite integral Gram of rank \(d\), the shell of squared norm \(j\ge1\) has at most \(\binom{d+2j}{2j}\) points. For each shell point \(v\), the polynomial
\[
 P_v(X)=\prod_{k=-j}^{j-1}(\langle v,X\rangle-k)
\]
vanishes at every other shell point and is nonzero at \(v\). These polynomials are linearly independent in the degree-at-most-\(2j\) polynomial space. Hence the whole ball through squared norm \(4n\), for \(d\le n\), has at most \(e^{O(n)}\) points. This counts points; it does not enumerate them.

Let \(t\in E\) be totally positive and \(J\) a fractional ideal with \(tJ^2\subseteq O_E\). In unnormalized real embedding coordinates consider
\[
 \Lambda=\{(\sqrt{\sigma t}\,\sigma y)_\sigma:y\in J\}.
\]
The bilinear form \(\operatorname{av}_E(t yz)\) on \(J\) is integral. Normalized trace takes \(O_E\) into \(\mathbb Z\): in the real dyadic integral basis \(1,\xi^j+\xi^{-j}\), \(1\le j<d\), it extracts the constant coefficient.

Tile the embedding coordinates by half-open cubes of side \(\ell=\lceil\sqrt n\rceil\). The ball \(\sum_\sigma|z_\sigma|\le dn\) meets at most \((C\sqrt n)^d\) cubes, by counting integer cube labels in an \(\ell_1\) ball. Within each occupied cube subtract one lattice point. Every difference has squared normalized length at most \(\ell^2\le4n\), so the integral-shell bound gives at most \(e^{O(n)}\) points per cube. Therefore
\[
 \#\{y\in J:\operatorname{av}_E(\sqrt t\,|y|)\le n\}
 \le n^{n/8}e^{O(n)}.                                  \tag{2}
\]
This is uniform in the ideal index, the size of \(t\), and its embedding anisotropy. It requires neither a supplied short vector nor a bound on a fundamental cell's diameter.

The originally proposed counting proof also passes: if the least mean absolute length exceeds \(\sqrt n\), use packing. Otherwise a short \(y\in\Lambda\) gives a multiplication sublattice \(yO_E\). Its random centered Chebyshev-basis cell has expected mean absolute length \(O(\sqrt d\,\operatorname{av}|y|)=O(n)\). A fixed fraction of the cell lies in a mean ball of radius \(O(n)\). Translation multiplicity is at most \([\Lambda:yO_E]\), which cancels the covolume factor. Together with \(\det\Lambda\ge\sqrt{\operatorname{Disc}E}\), this gives the same count. The short vector in that argument is existential, not an acquired algorithmic input.

## A fixed literal ratio ideal covers few classes

For an affordable profile \(h=w\bar w\), fix the literal fractional ideal
\[
 D=(h/\tau h)\quad\text{in }F,\qquad u=h\,\tau h\in O_E.
\]
At a split prime of \(E\), the valuation of \(u\) is the sum of the two valuations of \(h\); its parity is prescribed by their difference in \(D\). At an inert prime it is even. Only the unique dyadic ramified prime leaves a free parity.

The real dyadic field \(E\) has odd class number, and every totally positive unit is a square. A valuation-parity pattern therefore specifies at most one positive squareclass in \(E^\times/E^{\times2}\): if a positive quotient generates a square ideal, that ideal is principal by absence of class-group two-torsion, and the remaining positive unit is a square. There are at most two squareclasses for \(u\). These are unconditional Weber theorems, not the conjecture that the real class number is one. [Odd class numbers: Miller, §2](https://www.impan.pl/shop/publication/transaction/download/product/83125) · [Positive units: Davis–Milgram, Theorem 3.11 and Corollary 3.12](https://jfdavis.pages.iu.edu/books/Spherical_space_forms.pdf#page=42)

Choose a positive representative \(t\) of either nonempty squareclass and write \(u=t y^2\), \(y\in E\). Integrality puts \(y\) in the fractional ideal with prime valuations at least \(\lceil-v_{\mathfrak p}(t)/2\rceil\); this satisfies \(tJ^2\subseteq O_E\). Also
\[
 \operatorname{av}_E\sqrt u\le\operatorname{av}_F h\le n.
\]
Count the signed lattice vector \(\sqrt t\,y\) using (2); do not choose signs independently at the embeddings. The possible \(u\)'s number at most \(n^{n/8}e^{O(n)}\).

Given \(D,u\), the identity \((h)^2=(u)D\) fixes the ideal \((h)\), not necessarily its generator. For counting source classes the ideal suffices. Its extension to \(K\) has norm at most \(n^n\), so it has at most \(e^{O(n)}\) integral ideal divisors. The actual cofactor \(A_w=(w)I^{-1}\) is one of them, since \(A_w\bar A_w=(h)\). Each divisor specifies an inverse source class. Thus a fixed literal \(D\) covers at most \(n^{n/8}e^{O(n)}\) source classes with affordable words. [Divisor and class-number estimates](../../IDEAL_CLASS_MINIMUM.md)

## Norm conventions and scope

Let \(B=\operatorname{den}_{O_F}(h/\tau h)\). Since \(D\,\tau D=O_F\), its reduced denominator determines it: \(D=\tau B/B\). Moreover
\[
 \operatorname{den}_R(h/\tau h)=BR,\qquad N_K(BR)=N_F(B)^2.
\]
There are at most \(Y e^{O(n)}\) integral \(O_F\)-ideals of norm at most \(Y\le n^{n/2}\). Apply the Euler product at \(s=1+1/\log n\): degree-one odd primes satisfy \(p\equiv\pm1\bmod2n\), contributing \(O(\log n)\) to \(\log\zeta_F(s)\); residue degree at least two contributes \(O(n)\), and the dyadic factor contributes \(O(1)\). Also \(Y^{s-1}\le e^{O(n)}\).

Hence ratios with \(N_F B\le Y\) cover at most \(Y n^{n/8}e^{O(n)}\) source classes. Compare with \(|\mathcal H|\ge n^{n/4}e^{-O(n)}\), and take \(Y=n^{n/8}e^{-cn}\) for sufficiently large absolute \(c\). The covered fraction is exponentially small. Squaring the norm proves (1).

Every prime in \(B\) lies over an odd \(p\equiv\pm1\bmod2n\). Indeed \(\operatorname{Gal}(F/\mathbb Q)\) is cyclic of power-of-two order. Every nontrivial decomposition subgroup contains \(\tau\), so a moved prime must have residue degree one. The dyadic prime is fixed and contributes nothing.

No earlier repository proof of this fixed-literal-profile-ratio-ideal bound was found. [SLOPE_IDEAL_DESCENT.md](../../SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor) bounds a word cofactor; conjugate factors can cancel in the profile ratio. [FOLDED_MINIMUM_CLASS_BOUND.md](../../FOLDED_MINIMUM_CLASS_BOUND.md) treats products rather than quotients. A fixed ratio element is easier to count than a fixed ratio ideal, because units can change the element.

This excludes uniform coverage by a search confined to small ratio denominators. It does not lower-bound an input-adaptive algorithm that acquires a large denominator. A large norm alone does not imply many allocations or hard factorization. The unrestricted minimum-retaining acquisition problem remains open.

## Stronger bounds and a shorter covering proof

Two further counts have now passed independent audit. Write \(m=n/4\) and \(H=N_F B\). The [elementary twisted-cell proof](SHORTEST_PROFILE_RATIO_IDEALS.md) retains the exact determinant
\[
 \det\Lambda=\sqrt{|\Delta_E|}\sqrt{2^\epsilon H}.
\]
Set \(a=H^{1/(2m)}\in[1,n]\) and split at mean absolute length \(\sqrt{na}\). Both packing and the short-vector cell argument then give
\[
 e^{O(n)}n^{n/8}H^{-1/4}
\]
classes for a fixed literal denominator. The index in the cell argument cancels exactly. Rankin summation gives an exceptional proportion at most \(e^{O(n)}n^{-n/8}X^{3/4}\) for \(H\le X\). This proves the intermediate bound \(N_K(BR)\ge n^{n/3}e^{-O(n)}\).

The stronger [stable-lattice count](SHORTEST_PROFILE_TWISTED_BOX_COUNT.md) gives, for one denominator,
\[
 e^{O(n)}(1+n^{n/8}H^{-1/2}).                         \tag{3}
\]
The audited source has SHA-256 4df0ae0c037a4d620bd8cee0107d946635c66ba746460827c7a5c68e16d1fa1d. Its normalization and covering argument are valid. For a fractional ideal \(J\) of \(E=\mathbb Q(\xi_{4m})^+\), positive real scales \(b_\sigma\), and \(A=(N_EJ\prod_\sigma b_\sigma)^{1/m}\), use the normalized Euclidean metric \(m^{-1}\sum_\sigma|v_\sigma|^2\). The real lattice \(L=(b/A)J\) has determinant \(2^{(m-1)/2}\). Its CM extension has real rank \(2m\), determinant one, and an irreducible isometric scalar action; the canonical minimum-slope subspace must therefore be the whole space, proving stability.

Regev–Stephens-Davidowitz, Theorem 6.7, bounds the covering radius of this extension by \(\sqrt{6m}\,L_{2m}\). Klartag–Lehec, Theorem 1.2, proves an absolute bound on the isotropic constants \(L_d\). Approximating a real target \(y/2\) in the CM lattice and taking relative trace gives a point of \(L\) within \(C\sqrt m\) of \(y\). The trace belongs to \(J\), not just \(J/2\), and the coordinate scales commute with conjugation. This establishes the asserted log-free covering estimate. [Regev–Stephens-Davidowitz](https://arxiv.org/pdf/1611.05979#page=32) · [Klartag–Lehec](https://arxiv.org/pdf/2412.15044#page=2)

The count can be proved directly from that covering estimate, without the source's dyadic boxes. Put \(\ell(v)=m^{-1}\sum_\sigma|v_\sigma|\le\|v\|\). Every Euclidean Voronoi cell centered at a point with \(\ell(v)\le T/A\) lies inside
\[
 \ell(v)\le T/A+C\sqrt m.
\]
In the normalized Euclidean volume, this cross-polytope has volume
\[
 \frac{2^m m^{m/2}}{m!}(T/A+C\sqrt m)^m.
\]
The cells have disjoint interiors and volume \(\det L\ge1\). Consequently
\[
 \#\{z\in J:\operatorname{av}(b|z|)\le T\}
 \le [C'(1+T/(\sqrt m A))]^m.                         \tag{4}
\]
This proves the same estimate uniformly in all positive scales. It is a volume argument; it does not construct the Voronoi cells or find a nearby lattice point.

There is also an independent covering source already used in [PROJECTED_TRIT_BLOCKS.md](../../PROJECTED_TRIT_BLOCKS.md). The dual of \(L\) has geometric scale \(2^{-1+1/m}\); the same CM argument shows that every subgroup of \(2L^*\) has determinant at least one. Letwin–Reis–Rothvoss, Theorem 1.2, applied to \(L/2\), gives \(\mu(L)\le2\sqrt{2e/\pi}\sqrt m\), with an explicit absolute constant. This is a second justification for (4), not a new sampling or decoding algorithm. [Primary theorem](https://arxiv.org/html/2610.29238v1#S1.SS1)

For the profile count, \(T=n\) and \(A=(2^\epsilon H)^{1/(2m)}\). Equation (4), followed by the same ideal-divisor count, gives (3). Summation over \(H\le X\) gives
\[
 e^{O(n)}(X+n^{n/8}\sqrt X).
\]
Comparing with \(|\mathcal H|\ge n^{n/4}e^{-O(n)}\) and taking \(X=n^{n/4}e^{-Cn}\), with a sufficiently large absolute \(C\), proves
\[
 N_K(BR)\ge n^{n/2}e^{-O(n)}
\]
outside an exponentially small fraction. This includes every shortest word in each remaining class.

The elementary source separately proves that some supporting rational prime exceeds \(n^{4/3}\) and is congruent to \(\pm1\bmod 2n\). This is a lower bound on a prime already forced by a profile, not an efficient construction of primes in any upper-bounded interval. It does not discharge the prime-supply hypothesis in the conditional hardness reduction.

The degree-eight GP file checks the ideal identities, the norm conversion \(257\mapsto66049\), and the two dyadic parities. Its chosen word has energy five in a cube of minimum one; it is not a numerical test of typical shortest profiles or of the asymptotic lower bound. No new numerical experiment was run for this audit. [Arithmetic replay](../../../code/research-audits/dyadic-single-row/check_profile_ratio_ideals.gp)

## Does the covering proof supply a vector?

The answer supplied by the cited proof is existential. In its full-rank step, Letwin–Reis–Rothvoss choose a positive semidefinite matrix by maximizing \(\log\rho_A(\Lambda)/\operatorname{tr}A\). Their curvature bound uses stationarity at a maximizer; substituting a scalar matrix only bounds the optimal value. A rank-deficient maximizer leads to a lattice subspace and quotient recursion. No uniform bit-cost bound is given for finding the matrix or that subspace.

Even given a full-rank \(A\), the density is
\[
 f(x)=\frac{\rho_A(x)}
            {\det(\Lambda)\rho_A(x+\Lambda)}.
\]
Its denominator is a shifted lattice-Gaussian sum. Conditional on a uniform torus representative, its lift is precisely the shifted discrete Gaussian. Thus this construction does not supply a priced sampler or evaluator from a rational Gram matrix. The paper proves the geometric existence statement needed above; exploiting it for unrestricted SVP still requires an algorithmic step. [Density and optimization, §§3.1–3.2](https://arxiv.org/html/2610.29238v1#S3.SS1)
