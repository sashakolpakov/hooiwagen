# Half-ball Fourier filters on a restricted bank of affordable slopes

Let \(p\) be odd, \(\sigma:\mathbb Z^n\to\mathbb F_p\) the original row, and \(\mu\) the first nonzero squared coefficient energy in its kernel. At any integer decision cap \(1\le B\le\mu\) take \(U=\{u:\|u\|^2\le\lceil B/2\rceil\}\), \(N=|U|\), and \(K=2n+1\). For an input physical source \(X\subseteq\{y:0<\|y\|^2\le B\}\) count each physical word once. This applies to a grade, to sublevels with zero removed and to their physical prefixes. Define \(e_p(x)=\exp(2\pi i x/p)\) and

\[
                P_t(y)=\frac1N\sum_{u\in U} e_p(t\sigma(y)\sigma(u)).
\]

The complete-ball comparison gives \(|X|\le N^2\), and every fiber of \(\sigma\) on \(U\) has size at most \(K\). For the latter, two distinct words with a common residue have squared distance at least \(B\). Their inner product is at most \(1/2\), hence at most zero by integrality. The bound of \(2n\) for nonzero pairwise nonpositively inclined vectors and the additional zero give \(K\). For the former, split each integer digit among two pockets initially of capacities \(\lceil B/2\rceil\). If the remaining capacities \(c_1,c_2\) sum to at least \(a^2\) for a digit of magnitude \(a\), then \(\lfloor\sqrt{c_1}\rfloor+\lfloor\sqrt{c_2}\rfloor\ge a\). Otherwise \(c_1+c_2\le(a-1)^2+2(a-1)<a^2\). Assign \(a\) between the two allowed magnitudes and spend at most \(a^2\) total capacity. This decomposes the whole word as a sum of two elements of \(U\). [Allocation and calibrated-frame proofs](QUADRATIC_PHASE_ALLOCATION_TEST.md)

## How rare may the computable slopes be?

Suppose we can draw a slope in a bank for which every point probability is at most \(1/(\alpha p)\). A uniform draw from a set of size \(\alpha p\) is one example. A native word has \(P_t(y)=1\) for every \(t\). For a fixed foreign word, character orthogonality under a uniform slope gives

\[
       \mathbb E_{\rm uniform}|P_t(y)|^2
        =N^{-2}\sum_{s\in\mathbb F_p}|\{u\in U:\sigma(u)=s\}|^2
        \le K/N .
\]

Nonnegativity transfers the bound to \(K/(\alpha N)\) under the new sampler. For \(r\) independent draws the expected *total* squared weight left on foreign words is at most

\[
                N^2\left(\frac K{\alpha N}\right)^r .                 \tag{1}
\]

In particular if \(\alpha\ge N^{-1+\xi}\) for fixed \(\xi>0\), choose any integer \(r\ge 2/\xi\). The right side is at most \(K^r\), independent of the original native density. When \(r>2/\xi\), it is below \(1/16\) unless \(N^{r\xi-2}\le16K^r\), in which case the original ball has polynomial size for fixed \(r,\xi\) and can be enumerated with its energy-indexed prefix counts. Otherwise Markov gives squared leakage below \(1/4\) with probability at least \(3/4\). This controls every prefix at once. If a contraction gives each unnormalized squared prefix mass to absolute error at most \(1/8\), rounding gives its exact native count on this event. Independent banks and median amplification provide the desired decision confidence. More generally (1) with quasipolynomial right side suffices for inverse-quasipolynomial verified mass if the weighed physical state can be prepared. The cost of generating a slope in the restricted bank counts. Rejection sampling from the full field would cost \(1/\alpha\).

## Sampling a rare set of slopes in polynomial bit time

Given written nonzero residues \(\beta_1,\ldots,\beta_s\) and rational widths \(0<\delta_j\le1/3\), require \(\|t\beta_j/p\|_{\mathbb R/\mathbb Z}\le\delta_j\) simultaneously. Use the scaled lattice

\[
      \Lambda=\operatorname{diag}(\delta_j^{-1})
               \left(\mathbb Z^s+\mathbb Z(\beta_1,\ldots,\beta_s)/p\right).
\]

Its determinant is \(1/(p\prod_j\delta_j)\). Obtain a rational basis by HNF and apply ordinary \(3/4\)-LLL after clearing a common denominator. Call its rescaled basis \(b_1,\ldots,b_s\). Draw independent integer coefficients uniformly from \(0,\ldots,\lfloor1/(s\|b_i\|)\rfloor\) and add their basis vectors. The resulting length is at most one. Undo the scaling to recover a point in the specified box, and recover \(t\bmod p\) by using one nonzero \(\beta_j\). Two coefficient tuples cannot give the same \(t\): their unscaled difference would be integral with every coordinate of absolute value at most \(2/3\). Thus the procedure is uniform on a written set of \(V\) slopes. All the integer coefficient cutoffs can be obtained by comparing rational squared lengths.

The measured \(V\) can be used directly in (1) with \(\alpha=V/p\). Independently of basis quality beyond LLL it satisfies

\[
      V\ \ge\ \frac {p\prod_j\delta_j}{s^s 2^{s(s-1)/4}} .
\]

Indeed size reduction and the Lovász condition give \(\|b_i\|^2\le2^{i-1}\|b_i^*\|^2\), where \(b_i^*\) are the Gram–Schmidt vectors. Use \(\prod_i\|b_i^*\|=\det\Lambda\) and \(\lfloor x\rfloor+1\ge x\). With no width constraints draw directly from \(\mathbb F_p\). This proof charges the bit lengths of the lattice and its sampled coefficients even at exponentially small density.

## Contracting a bilinear character on score progressions

The following is a sufficient physical input interface. There are disjoint indexed contributions for \(Y=\sigma(y)\) and \(Z=\sigma(u)\) with integer progression coordinates
\(Y=a_i+h_i x\bmod p,\ |x|\le X_i\), and \(Z=b_j+k_j z\bmod p,\ |z|\le Z_j\). Records may have multiplicities on these progressions. The representation must price the actual marginal sums of a polynomial in the progression coordinate times a specified additive character and the few specified small residue tests. For \(Y\) include physical prefix pins, other parent constraints and any desired bounded mark. For \(Z\) include the light-ball cap. A containing interval for attainable scores alone supplies no such weighted marginal counts.

For each pair \(i,j\) choose an integer \(1\le q_{ij}\le Q\). If \(t\) satisfies

\[
    \left\|q_{ij}t h_i k_j/p\right\|_{\mathbb R/\mathbb Z}
         \le q_{ij}T/\max(1,X_i Z_j),
\]

there is an integer \(a\) with \(|t h_i k_j/p-a/q_{ij}|\le T/\max(1,X_i Z_j)\) after choosing consistent real representatives. The numerator is computed by nearest integer rounding. Split off the constant and linear phases of \(e_p(tYZ)\). The remaining factor is a periodic phase \(\exp(2\pi i a xz/q_{ij})\) times \(\exp(2\pi i \theta xz)\) with \(|\theta xz|\le T\). Split the first factor by \(x\bmod q_{ij}\). Expand the second into a Taylor polynomial of degree \(O(1+T+\log(1/\varepsilon))\) with uniform error \(\varepsilon\), using the exponential-series tail bound. Each term now has separate polynomial and phase weights on \(x,z\). The phases must be priced to the summed absolute precision. The expansion's absolute coefficients on the bounded domains have total at most \(\exp(2\pi T)\) per selected residue before rounding.

To contract the squared product in (1), expand one \(Y\) and \(2r\) independent light-ball records, with signs paired in each factor. A term involves at most \(2r\) denominators and one \(Y\)-piece. Thus their common small-counter cost is at most \(Q^{2r}\) before any simplification. Denominators on other rectangles incur no product in this term. The Taylor truncation error after the \(N^{-2r}\) normalization is at most \(|X|((1+\varepsilon)^{2r}-1)\), uniformly on prefixes. Taking \(\varepsilon\le1/[64r\max(1,|X|)]\) makes it less than \(1/16\). One can replace \(|X|\) by \(N^2\) here. Charge the piece choices, the marginal oracle, the expanded terms and arithmetic precision, including cancellations. For constant \(r\) the number of terms is polynomial in the numbers of pieces, \(Q\), \(T+\log N\) and the per-interaction Taylor degree. This prices the required *unnormalized* counts before a native word is selected.

The necessary curvature check can be done before any product of marginal moment tables. For a proposed small basis of Bohr directions \((\beta_v,\delta_v)\), test independently at each rectangle whether there are \(q\le Q\) and integers \(a_v\) such that

\[
       qh_ik_j=\sum_v a_v\beta_v\bmod p,\qquad
       \sum_v|a_v|\delta_v\le qT/\max(1,X_iZ_j).
\]

Every sampled slope then passes that rectangle, by the triangle inequality on the circle. With coefficient cap \(A\), enumeration costs \(Q(2A+1)^s\) per rectangle. One can also take each nonconstant interaction as a separate direction with \(q=1\) and its literal width clipped at \(1/3\). The test and the lower bound on \(V\) apply equally to a dictionary chosen from the input. Searching \(s\) observed stride products and dyadic widths down to \(1/[O(p)]\) costs a power \(O(s)\) of the number of products and \(\log p\), without a winning word or optimal numerator. Width constraints below \(1/p\) on a nonzero direction leave only \(t=0\); the sampler size detects that case. The criterion is sufficient. An arbitrary input need not present score pieces with affordable exact marginal moments, or a bank of the required volume. The unrestricted contraction remains open.

## Long light-side progressions at unrestricted slopes

There is a different linear-window interface when a light-side piece has a polynomial count \(P(j)\) of degree \(d\) on \(b+kj,\ 0\le j<L\). Signed decompositions are allowed with the absolute weights and bit lengths charged. At a physical score \(Y\) retain \(e_p(tbY)\) and put \(s=\operatorname{center}_p(tkY)\), \(w=e_p(s)\). Consider the finite sum \(\sum_{j<L}P(j)w^j\).

On the central interval \(|s|L\le p\), expand \(\exp(2\pi i js/p)\) directly to degree \(O(1+\log((1+\sum|P(j)|)/\varepsilon))\). Each coefficient is a polynomial moment of \(j\) over its full integer interval, computed by finite power sums. This interval includes zero and permits a single formula across it. In particular it can contain exponentially many residues if \(L\) is well below \(p\).

Elsewhere repeated finite differences give

\[
             \sum_{j<L}P(j)w^j=
                (A(w)+w^L B(w))/(1-w)^{d+1}.
\]

The numerator is found by multiplying the finite sequence by \((1-w)^{d+1}\). Interior coefficients vanish, so only the first and last \(d+1\) coefficients are needed. If these ranges overlap, use the at most \(d+1\) original terms directly. On each sign and dyadic size interval for \(s\ne0\), approximate the reciprocal by a polynomial in \(s/p\). To see the bit cost, \(g(z)=z/(1-\exp(2\pi i z))\) extends analytically through zero and is bounded on \(|z|=3/4\). Its Taylor truncation converges geometrically on \(|z|\le1/2\) and its coefficients are computed by local division of exponential series. On \([a,2a]\), expand \(1/z\) about \(3a/2\) with contraction ratio at most \(1/3\); reflect the negative intervals. Since \(a\) can be taken at least \(1/(2p)\), the degree and coefficient bit costs for prescribed absolute accuracy are polynomial in \(\log p\) and the precision bits. Raising the approximation to \(d+1\) costs another \(O((d+1)\log(2p)+\log(d+2))\) guard bits, besides the numerator heights. This gives any desired absolute accuracy for the light response. The numerator phases are ordinary linear characters on \(Y\).

For the squared product use only \(2r\) such linear windows per term, before applying the physical-prefix constraint. This removes the small-curvature condition for the polynomial light-side pieces. The remaining price consists of marked physical moments in simultaneous *linear* wrapped intervals with a linear twist. For example, if the remaining variables are a fixed number of integer parameters in explicit named progressions with polynomial weights, add one integer wrap per window and one for the remaining linear twist. On each resulting rational polytope the wrapped scores are affine. Approximate the last exponential on the centered unit interval by its Taylor series, then use fixed-dimensional polynomial-weighted lattice-point summation. Its cost is polynomial in the input bit lengths, numeric degree and precision bits in fixed dimension. [De Loera et al., weighted lattice-point sums](https://www.math.ucdavis.edu/~deloera/RECENT_WORK/fptasNLIP.pdf)

Charge the number of pieces, the \((1+\log p)^{O(r)}\) intervals, their absolute coefficient bounds and all surviving exterior constraints. An arbitrary physical transfer can have costly wrapped intervals. When a full exact outer score histogram is already available the native coefficient at zero can also be read directly. The reduction is of interest for physical sources that expose these conditional linear moments while their joint bilinear response has yet to be computed.
