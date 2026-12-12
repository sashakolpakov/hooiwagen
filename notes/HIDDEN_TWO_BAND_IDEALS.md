# Recovering an ideal over a hidden subfield from a two-band metric

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), with \(n\) dyadic. A marked rank-one Gram matrix gives a fractional ideal \(I\) and \(q(x)=\operatorname{av}_K(\alpha x\bar x)\), \(\alpha\in K^+\) totally positive. The average is the normalized absolute trace. Taking the scalar orbit of a rational basis vector gives these coordinates by rational linear algebra. Write \(\beta\) for the input bit length.

Fix the standard CM subfield \(E=\mathbb Q(\zeta^e)\) of degree \(d\ge2\), \(e=n/d>1\), and let \(\sigma(\zeta)=\zeta^{1+2d}\), a generator of \(\operatorname{Gal}(K/E)\). Suppose that in some unknown coordinates
\[
       I=c B R,\qquad \alpha c\bar c=\alpha_E h
\]
for a fractional \(O_E\)-ideal \(B\), \(\alpha_E\in E^+\) totally positive, and \(h\in K^+\) totally positive. Assume that for some real \(s_0>0\), each embedding of \(h/s_0\) is within \(\delta=2^{-48}\) of either \(1/8\) or \(8\). The scale, the choices of bands, the ideal \(B\), the lower metric, and \(c\) may all be unknown. There is no bound on their sizes beyond their contribution to the written input when they are given.

**Theorem.** A quantum algorithm on the marked Gram produces a bounded list of relative scalars and at most \(6n\) candidate \(E\)-lines, one equal to \(cE\), with constant success probability. If the Fourier inequalities (2) below hold on that line, the complete original shortest shell is obtained in expected time
\[
       \bigl(n^{O(\log n)}+2^{O(d)}\bigr)\operatorname{poly}(\beta)
\]
with zero output error. The ideal class and the normalized minimum are unrestricted. All standard \(d\le C\log^2(2n)\) may be tried within the stated quasipolynomial bound at fixed \(C\). The random example below verifies the inequalities on an open set of metrics over every unknown base ideal and metric.

## Recovering the relative scalar

Compute the polarization ideal \(V=\alpha I\bar I\) and the quotient \(D=V/(\sigma V)\). The common lower ideal cancels:
\[
   V=h(\alpha_E B\bar B)R,\qquad
   D=uR,\quad u=h/(\sigma h),\qquad N_KD=1.                         \tag{1}
\]
Here and below \(N_K\) on ideals denotes absolute norm. In particular the algorithm can work with nonprincipal \(V\). Its target \(u\) is totally positive of geometric mean one. Each conjugate \(t\) of \(u\) is close to one of \(c_0=1/64,c_1=1,c_2=64\): writing numerator and denominator relative to their band centers gives
\[
           |t/c_i-1|\le\frac{16\delta}{1-8\delta}<2^{-43},
           \qquad |t-c_i|<2^{-37}.
\]
This holds for every assignment of the bands.

Let \(P(T)=\prod_{i=0}^2(T-c_i)\), and let \(L_i\) be the three quadratic Lagrange cardinal polynomials at the ordered nodes \(c_i\). In the polynomial module
\[
        M= R\oplus D^{-1}T\oplus D^{-2}T^2\oplus D^{-3}T^3
\]
use the coefficient metric making \(L_0,L_1,L_2,P/\epsilon\) orthonormal at each embedding, with \(\epsilon=2^{-18}\) and normalized trace across embeddings. If \(\Delta=\prod_{i<j}(c_j-c_i)<4096\), the determinant of these basis polynomials in the monomials is \(1/(\epsilon\Delta)\), by the Vandermonde determinant and the leading coefficient of \(P\). The coefficient ideals all have absolute norm one. Thus the normalized covolume of \(M\) is \((\epsilon\Delta)^{1/4}<2^{-3/2}\).

At a correct \(t\), the other two factors of \(P(t)\) have magnitude less than 65, hence \(|P(t)/\epsilon|<1/100\). Each \(|L_i'(T)|\) is less than 270 on \([0,65]\): its denominator is at least \((63/64)^2\) and its numerator is \(2T-c_j-c_k\). The first three evaluation coordinates therefore differ from a standard unit vector by at most \(270\,2^{-37}\) each. The whole evaluation row has Euclidean norm below two, at every embedding.

Take the first nonzero canonical filtration term \(S\) of \(M\). It has normalized covolume at most that of \(M\), is semistable, and is \(R\)-stable since scalar rotation preserves both the metric and \(M\). Polynomial evaluation at \(u\) maps \(M\) integrally to \(R\) by (1). If it were nonzero on \(S\), the quotient by its saturated kernel would have field rank one and normalized covolume at most that of \(S\). This last inequality follows from semistability of \(S\) on the kernel and multiplicativity of covolumes for the quotient metric. The per-embedding bound of two gives normalized covolume of the image at most \(2(\epsilon\Delta)^{1/4}<1\). An integral nonzero ideal in the coefficient metric has normalized covolume at least one. Thus every polynomial in \(S\) vanishes at \(u\). Factor any nonzero one over \(K\); there are at most three linear roots. Check positivity, the ideal equality in (1) and \(N_{K/E}u=1\). This is a ring-rank-four canonical-filtration call on a rational Gram, which can be cleared of denominators. The older scalar interpolation theorem already deals with negative logarithmic energy, including atomic limits. Here the cubic and its constants apply directly to the quotient ideal. [Canonical filtration, Corollary 9.9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L385) · [Scalar evaluation argument](TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration) · [Atomic interpolation](HYBRID_TRACE_LINE_SVP.md)

For comparison, when \(V=hR\) and the normalized embeddings of \(h\) themselves are in the two narrow bands, a quadratic detects \(h\) directly. Choose a rational \(s\) of fixed high relative accuracy to \(g=N_K(V)^{1/n}\), so \(s/g\le2\) and \(t=h/s\) lies within \(\epsilon/32\) of its band center. On \(\bigoplus_{j=0}^2(sV^{-1})^jT^j\) use the orthonormal basis \(1,T,(T-8)(T-1/8)/\epsilon\). Its normalized covolume is \((s/g)\epsilon^{1/3}\), its evaluation rows have norm below ten, and their product with the normalized covolume is less than one. The same argument returns \(h\) among at most two roots after restoring the scale. This replaces the rational relative trace and trace-height scan in the earlier example. Formula (1) removes principality of \(V\) and absolute normalization of the original two bands. [Earlier rational-trace construction](LOW_DIMENSIONAL_NORM_WINDOW.md#a-nonprincipal-family-of-unbounded-normalized-minimum)

## Identifying a line and certifying its entire shell

For each proposed \(u\) put \(J=I/(\sigma I)\). Test for a generator \(z\) of \(J\) with \(z\bar z=u\,\sigma(\alpha)/\alpha\) by the deterministic prescribed-generator algorithm. The true value admits \(z=c/\sigma c\). Other generators with that same absolute square differ by a root of unity. Try its \(2n\) rotations, retain those with \(N_{K/E}z=1\), and solve \(l=z\sigma(l)\) by rational linear algebra. Hilbert 90 gives an \(E\)-line. The actual \(z=c/\sigma c\) is tried whenever the scalar call succeeds. Check \(I=\bigoplus_{j=0}^{e-1}\zeta^j(I\cap lE)\) by HNF. All the operations after the fixed-rank filtration and before terminal SVP have polynomial cost in the marked input. This is the same line reconstruction used in the earlier near-isometry algorithm. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/html/1706.07373v3) · [Subfield reconstruction](NEAR_ISOMETRY_TOWER.md#finding-the-change-of-coordinates)

For each surviving \(lE\), set \(C=I\cap lE\), \(a=\alpha l\bar l\), and \(H=e^{-1}\operatorname{Tr}_{K/E}a\). Compute
\[
 \begin{split}
  r&=\min_{\rho:K\hookrightarrow\mathbb C}\rho(a/H),\qquad
       k=\min(e,\lfloor 1/r\rfloor),\\
  \xi&=\max_{\substack{\omega:E\hookrightarrow\mathbb C\\1\le j<e}}
     \frac{|\omega\operatorname{Tr}_{K/E}(a\zeta^j)|}{e\,\omega H},
       \qquad 2\big(1-(k-1)\xi\big)>1 .                         \tag{2}
 \end{split}
\]
The last inequality is the acceptance test. These are exact real algebraic comparisons at polynomial bit cost. In \(I/l=\bigoplus_j\zeta^j(C/l)\) every single block has the same metric given by \(H\). The true metric is at least \(r\) times the orthogonal sum of these block metrics, so any word through the child minimum occupies at most \(k\) blocks. The pairing between different blocks has absolute value at most \(\xi\) times the product of their lengths in the child metric by the trace formula and Cauchy–Schwarz over \(E\). A word occupying \(b\le k\) blocks therefore has squared cost at least \(1-(b-1)\xi\) times the sum of the occupied block energies. Under (2) a word with two or more blocks costs strictly more than the child minimum. The complete original shell is exactly \(\bigcup_{j=0}^{e-1}\zeta^j\operatorname{Min}(C)\), with the given physical metric on \(C\).

In dimension \(d\), deterministic Voronoi computation returns the child shell in \(2^{O(d)}\operatorname{poly}(\beta)\) time. For example, solve a nearest-point query on each class modulo \(2C\), ignoring the zero class, and include both signs at the least nonzero energy. Two distinct nonantipodal shortest vectors cannot share a class: their two half-sums would be nonzero lattice points whose squared energies sum to the squared minimum. The HNF check, (2), and the terminal computation certify every returned answer regardless of the tentative scalar. On a promised input repeat the scalar step until a candidate passes, giving the stated expected time and zero output error. [Micciancio and Voulgaris, deterministic single-exponential CVP](https://eccc.weizmann.ac.il/report/2010/014/) · [General block certificate](LOW_DIMENSIONAL_NORM_WINDOW.md#a-nonprincipal-family-of-unbounded-normalized-minimum)

## Random band choices and perturbations

Assign \(8\) or \(1/8\) independently with equal probabilities to the real places of \(K^+\), using the same value on conjugate complex embeddings of \(K\). Call the result \(v_\rho\). For \(e\gg\log n\), with probability tending to one the following statement holds simultaneously for every field multiplier with \(|\rho h/s_0-v_\rho|<\delta\) at all embeddings and every positive lower metric \(\alpha_E\). Each fiber mean of \(h/s_0\) lies within \(O(\sqrt{\log n/e})+\delta\) of \(A=(8+1/8)/2=65/16\). Each nonconstant normalized fiber Fourier coefficient has magnitude \(O(\sqrt{\log n/e})+\delta\). In fact in each complex fiber over \(E\) the \(e\) assignments are independent, since conjugation takes that fiber to the distinct conjugate fiber. For a nonconstant frequency the expected coefficient is zero by the root sum. Hoeffding's inequality on the real and imaginary parts, followed by a union bound over at most \(n\) coefficients, gives the bounds with failure \(O(n^{-2})\) after choosing an absolute constant. Arbitrary perturbations within the indicated widths change any normalized coefficient by at most \(\delta\).

Consequently on the correct line \(k\) in (2) is at most 34 for sufficiently large \(n\), and \(\xi\le(O(\sqrt{\log n/e})+\delta)/(A-O(\sqrt{\log n/e})-\delta)\); (2) holds. The unknown positive factor \(\alpha_E\) cancels within each fiber. Field multipliers realizing these assignments exist with polynomial bit length by taking the inverse Fourier transform, rounding the power coefficients to sufficiently fine dyadic rationals and averaging over conjugation. A common denominator may be cleared. Thus each good assignment supplies a nonempty open set in the real space of invariant positive metrics, with the conclusions holding on its rational points. The runtime guarantee is conditional on an individual input passing the certificate on the true line. A sampler with the exhibited chart may reject failed assignments at expected constant cost; high probability alone does not bound the mean cost of a generic fallback on failed assignments.

For a canonical base \(B\bar B=O_E\) there are polynomial-bit nonprincipal examples with \(\mu(B)=\Theta(d)\), which remain nonprincipal on extension by the odd class number and the extension–norm identity. Take \(\alpha_E=1\). The true child metric has scale \(s_0(A+O(\delta)+o(1))\) uniformly across its embeddings. The geometric mean of \(h/s_0\) is \(\exp(O(\delta)+o(1))\) with high probability, by the empirical frequency of the two bands. Therefore \(\mu(I)/(\det G)^{1/n}=\Theta(d)\), including \(d\asymp\log^2 n\). One may also choose the base class so every word's principal cofactor has absolute norm at least \(d^{d/8}\exp(-O(d))\). [Canonical high-minimum classes](IDEAL_CLASS_MINIMUM.md) · [Cofactor and extension facts](SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)

The original top word-line test misses every minimizer on this exhibited family for large \(n\). For \(\tau\zeta=-\zeta\) the cofactor of a pure word extends from \(E\), so its asymmetric ideal factor is one. Its log ratio \(\ell\) of paired Hermitian values is the log ratio for \(h/\tau h\). Across the \(n/4\) independent pairs of real places, its empirical probabilities tend to \(1/4,1/2,1/4\) near \(-2\log8,0,2\log8\), each within \(O(\delta)\). Thus \(\frac14\mathbb E|\ell-\ell'|=\frac38\log8+O(\delta)+o(1)\), for independent draws from the empirical distribution. The perturbation in this quantity is at most \(9\delta\), since each individual log band value moves by at most \(9\delta\). The line score exceeds two. The earlier large-jump test also requires \(2a\ge H\) pointwise; the low band and the actual fiber mean violate that inequality in the exhibited chart. The respective earlier ingredients are scalar interpolation, Hilbert 90 with prescribed generators, and the exact block inequality. The relative scalar (1) and the explicit rank-four interpolation combine them for unpaired spectra and an arbitrary lower value ideal. [Projective word-line score](PROJECTIVE_RATIO_NORM_DESCENT.md) · [Earlier near-isometry condition](NEAR_ISOMETRY_TOWER.md)
