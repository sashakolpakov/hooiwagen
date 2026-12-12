# Decoding an arbitrary shifted ball in a totally real ideal

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\), \(F=K^+\), \(m=n/2\), with \(n\ge2\) dyadic. Given a fractional \(O_F\)-ideal \(\mathfrak a\), an arbitrary center \(t\in F\), and totally positive \(\beta\in F\), put
\[
 q_\beta(y)=\operatorname{av}_F(\beta y^2),\qquad
 \kappa=(N_F\mathfrak a)^{1/m}(N_F\beta)^{1/(2m)} .
\]
For every fixed rational \(0<c<e^{1/4}=1.2840254\ldots\), a zero-error expected quantum \(n^{O_c(\log n)}\operatorname{poly}(S)\) algorithm lists every \(x\in\mathfrak a\) with \(q_\beta(x-t)\le R^2\), for rational \(0\le R^2\le c^2\kappa^2\). The list length is bounded by a constant depending only on \(c\). \(S\) includes all written data and the center's denominator. The scale \(\kappa\) uses the ideal norm. The normalized determinant of the real lattice in this metric has the additional factor \(2^{(m-1)/(2m)}\). The centered positive-trace algorithm previously gave a larger centered range. Here the translate is arbitrary and the elements can have both signs. [Filtration evaluation and centered threshold](../../TRACE_BOUND_EXACT_SVP.md) · [Real determinant convention](REFLECTION_CHILD_PRICING.md)

## A shared polynomial for the whole list

Cohn and Heninger use an auxiliary polynomial to decode translates of number-field ideals, including targets with denominators. Their estimates control the error at each embedding. Here the hypothesis bounds a weighted mean square over all embeddings and the running time accounts for growing field degree. [Cohn and Heninger, Theorem 1.3 and §5.4](https://arxiv.org/pdf/1008.1284#page=4)

Handle \(R^2=0\) by ideal membership. Fix rational \(0<r<1\), integer \(k\ge1\), and \(\lambda=k(1+r)/(2rR^2)\). Use the marked module \(M=\bigoplus_{j=0}^k(\mathfrak a O_K)^{-j}T^j\). Its polynomials evaluate integrally at every \(x\in\mathfrak a\). At an embedding form \(H_j=(\lambda\beta)^{-j/2}\mathrm{He}_j(\sqrt{\lambda\beta}(T-t))\) using the monic probabilists' Hermite polynomials. These polynomials belong to \(F[T]\) by the monic recursion
\[
 H_0=1,\quad H_1=T-t,\quad H_{j+1}=(T-t)H_j-\frac{j}{\lambda\beta}H_{j-1}.
\]
For coordinates in this basis use the local Hermitian squared norm \(\sum_j j!(\lambda\beta)^{-j}|z_j|^2\). Normalized trace gives a rational marked Gram on \(M\). The triangular change has determinant one even at a fractional center. Since \(N_K(\mathfrak a O_K)=(N_F\mathfrak a)^2\) and \(O_K\) has coefficient covolume one,
\[
 \operatorname{nd}(M)^2=(\sqrt{\lambda}\,\kappa)^{-k}
          \left(\prod_{j=0}^k j!\right)^{1/(k+1)}.
\]

At real \(x\) the local squared evaluation norm is \(\sum_{j=0}^k\mathrm{He}_j(z)^2/j!\) with \(z=\sqrt{\lambda\beta}(x-t)\) at that embedding. The diagonal Mehler identity bounds this by \(r^{-k}(1-r^2)^{-1/2}\exp(rz^2/(1+r))\), since the full series with weights \(r^j\) sums to this expression without \(r^{-k}\). The averaged value of \(z^2\) is at most \(\lambda R^2\). Hence the squared normalized determinant times the geometric mean of squared evaluation norms is at most
\[
 E_k=(1-r^2)^{-1/2}
 \left(c\sqrt{\frac{2e}{k r(1+r)}}\right)^k
 \left(\prod_{j=0}^k j!\right)^{1/(k+1)}.                     \tag{1}
\]
The center's denominator does not enter the radius. [Mehler's formula, DLMF 18.18.28](https://dlmf.nist.gov/18.18.E28)

Stirling summation gives \(\sum_{j=0}^k\log(j!)/(k(k+1))=\frac12\log k-\frac34+O(\log(k+1)/k)\). Consequently \(k^{-1}\log E_k\) tends to \(\log c-\tfrac14+\tfrac12\log(2/(r(1+r)))\). Choose \(r<1\) sufficiently close to one, then a fixed \(k\), to get \(E_k<1\).

Compute the first nonzero canonical filtration term of \(M\). At each point in the requested ball, evaluation vanishes on that same term. Otherwise its image is a nonzero integral \(O_K\)-ideal. Its normalized determinant is at least one, whereas semistability, passage to the saturated-kernel quotient and the local evaluation norms bound it by \(\sqrt{E_k}<1\). Pick a nonzero polynomial in the term, factor it over \(K\), and check its at most \(k\) field roots for membership in \(F,\mathfrak a\) and the shifted ball. All operations apart from the filtration have polynomial bit costs for fixed \(k\). Scaling the rational Gram to clear denominators preserves the filtration. Retry a recognized failure of the published filtration routine. [Corollary 9.9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L385) · [Evaluation lemma details](../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration)

For a finite certificate take \(c=5/4,\ r=999/1000,\ k=256\). Raise (1) to power \(2(k+1)\) and use \(e<27183/10000\). The resulting exact rational upper bound is strictly below one. In particular there are at most 256 points at this cutoff in every dimension. For \(\mathfrak a=O_F,\ \beta=1,\ n\ge8\), take \(t=(\zeta+\zeta^{-1})/2\). There are exactly six points within \(5/4\). In the basis \(1,\zeta^j+\zeta^{-j}\) the distance squared is \(a_0^2+2(a_1-1/2)^2+2\sum_{j\ge2}a_j^2\). Four points have distance \(\sqrt{3/2}>1\). The finite check verifies the constant and this example. The quantum filtration is used in the theorem. [Exact arithmetic check](../../../code/research-audits/dyadic-single-row/shifted_real_radius_check.py)

There is an independent cardinality check using the classical Hermite-polynomial characterization of the extrema of the Vandermonde determinant on the sphere. [Lundengård, Österberg and Silvestrov, Theorem 2.3](https://arxiv.org/abs/1312.6193)

Suppose the ball contains \(\ell\ge2\) distinct \(x_i\) and put \(p=\ell(\ell-1)/2\). For \(y_{\sigma i}=\sqrt{\sigma\beta}\,\sigma(x_i-t)\), each pairwise difference has geometric mean over embeddings at least \(\kappa\), by ideal membership. Among \(\ell\) real coordinates with mean square one, the maximum of the absolute Vandermonde is
\[
 V_\ell=(\prod_{j=1}^{\ell} j^j)^{1/2}(\ell-1)^{-p/2}.
\]
Indeed a maximizer has distinct coordinates and zero mean. Lagrange multipliers give the zeros of the monic \(\mathrm{He}_\ell\) scaled by \(1/\sqrt{\ell-1}\): for their monic root polynomial \(f\), \(f''(y_i)/(2f'(y_i))=\sum_{j\ne i}(y_i-y_j)^{-1}\) is proportional to \(y_i\). Summing the equations after multiplication by \(y_i\) determines the constant. The Hermite recurrence and \(\mathrm{He}'_\ell=\ell\mathrm{He}_{\ell-1}\) give the discriminant \(\prod j^j\). Apply this maximum at each place after normalization by its local RMS, take geometric means, then bound the mean local squared RMS by \(R^2\). It follows that
\[
 R/\kappa\ \ge\ V_\ell^{-1/p}
      =\frac{\sqrt{\ell-1}}{(\prod_{j=1}^{\ell}j^j)^{1/[\ell(\ell-1)]}}
      \longrightarrow e^{1/4}.
\]
This checks the threshold for a constant list by another argument. It does not prove its sharpness for dyadic ideals. At the larger radius \(\sqrt2\kappa\) the centered unweighted real ring already contains all \(m-1\) distinct elements \(\zeta^j+\zeta^{-j}\) for \(1\le j<m\).

## Searching a neighborhood of a Gram-derived profile space

On a saturated marked line with coefficient ideal \(I\) and metric \(h\), take \(P=hI\bar I\), \(\mathfrak a=P\cap F\) and \(\beta=1\). Every possible Hermitian value \(b\) is in \(\mathfrak a\). In fact \(P\) is the extension of \((h)N_{K/F}(I)\), so \(\mathfrak a O_K=P\). Thus \(\kappa=(N_KP)^{1/n}\) is exactly the line's squared determinant scale. A physical energy bound \(\operatorname{av}_F b\le B\) for positive \(b\) gives \(\|b\|_{\mathrm{RMS}}\le\sqrt m\,B\).

Let \(W\) be a written rational affine \(s\)-plane, possibly computed from the full Gram, and fix \(0\le c_0<c_1<e^{1/4}\) rational. One can list all positive \(b\in\mathfrak a\) through \(B\) at RMS distance at most \(c_0\kappa\) from \(W\). Let \(t_0\) be the orthogonal projection of zero to \(W\). The projection of each possible \(b\) is within \(\sqrt m B\) of \(t_0\). Cover this part of \(W\) by a rational grid with covering radius \(\eta\kappa\), for fixed \(\eta>0\) with \(c_0+2\eta<c_1\). Rational Gram–Schmidt gives orthogonal directions. Approximate their lengths and \(\kappa\) within fixed factors by dyadics and choose grid spacing comparable to \(\eta\kappa/\sqrt{s}\) along the normalized axes, small enough to obtain the covering radius. The grid has \((1+O_{c_0,c_1}(\sqrt{sm}\,B/\kappa))^{O(s)}\) points. For \(s=0\) use one center. At each center call the shifted decoder at a rational squared radius between \((c_0+\eta)^2\kappa^2\) and \(c_1^2\kappa^2\). Comparisons can be made exactly by raising to power \(m\). Deduplicate and test positivity, physical trace and the exact distance to \(W\). The entire grid has quasipolynomial cost for \(s=O(\log n)\) and \(B/\kappa=\operatorname{poly}(n)\). A weighted plane admits the same covering argument with a measured upper bound for weighted RMS magnitude.

The earlier affine search required exact membership in a plane. This gives an input-scaled tolerance above \(\kappa\) and permits adaptive centers whose construction and heights can be priced. Recovering a physical complex word from a listed value still needs norm realization. For unrestricted exact SVP one must also show that the regions selected from the input collectively contain an affordable first-shell value. [Affine search and physical lifting](AFFINE_HERMITIAN_PROFILE_SEARCH.md) · [Earlier nets for nearby coefficient subspaces](../../UNMATCHED_ANCHOR_TUBES.md)

The tolerance can be tested against a specific metric-dependent rule. Use the overideal \(I\) in the visible split construction with its coefficient norm guard 6, and use the band multiplier \(\alpha=7+5P(\zeta+\zeta^{-1})\) from the \(M=2\) spectrum example. It has embedding floor \(283/4\). From the root anchor 1, an improvement has squared cost below 342, so its coefficient energy is below \(1368/283<5\). The guard then makes it an integral word. The band-shell calculation gives minimum 336 and a single improving relative profile \(U=3-\phi_1-\phi_2+\phi_3\), where \(\phi_j=\zeta^j+\zeta^{-j}\). The physical scale is \(\kappa=\mathrm{GM}(\alpha)(NI)^{2/n}=\Theta(\log n/n)\). [Guard and scale](GAUSSIAN_PHASE_DISPERSION.md#all-winning-phases-need-a-large-denominator-away-from-the-input-prime) · [Band-shell comparison](PHASE_PROFILE_SELECTION_AUDIT.md#an-arbitrarily-accurate-anchor-can-still-miss-every-proper-phase-field)

Consider a predicted physical profile \(\alpha A(\alpha)/D(\alpha)\), where \(A,D\) together use \(o(n)\) real-power terms, with coefficients and exponents chosen using the input, and \(D\) is nonzero at all physical eigenvalues. The spectral response proof supplies an ordered sequence of \(\Omega(n)\) distinct eigenvalues where \(U\) alternates above 4 and below 2. Pair successive sites disjointly. If the response has error below one at both sites of a pair, then \(A-3D\) or \(D\) has a zero in that interval. A real linear combination of \(h\) distinct powers on the positive axis has at most \(h-1\) zeros unless identically zero, by Rolle's theorem. A response identically equal to 3 fails at all the selected sites. Therefore \(\Omega(n)\) embeddings have error at least one in the relative profile. The physical RMS error is at least \((283/4)\Omega(1)\), which is \(\Omega((n/\log n)\kappa)\). Thus for large \(n\) the entire decoder neighborhood of any such response misses the only strict improvement. The three marked lags recover that improvement exactly. This is a one-step comparison from the specified anchor. [Alternating spectral branches](SHARP_SPECTRAL_PROFILE_RESPONSE.md#even-sparse-arbitrary-powers-have-a-cost)

## Why complex words require another step

Take the coefficient ideal \(O_K\) and the rational center \(1/q\). For any \(c>1\) and \(q>1/(c-1)\) all \(2n\) roots of unity belong to the ball of radius \(c\). If \(f(U,V)\) has total degree \(k<n\) and vanishes on \((x,\bar x)\) for all these words, then \(U^k f(U,U^{-1})\) has degree at most \(2k\) and vanishes on every \(2n\)-th root. It is identically zero. The kernel of substituting \(V=U^{-1}\) is the ideal \((UV-1)\). Thus even the space of **all** such bounded-degree equations leaves the entire norm-one curve. A finite set of real candidates comes from a univariate polynomial in the real decoder. A general complex decoder has to price the lattice points on components that remain. This example has a growing list of roots and is readily solved directly.
