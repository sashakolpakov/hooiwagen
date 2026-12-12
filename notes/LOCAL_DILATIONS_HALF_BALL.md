# Separate Fourier dilations on light-word windows

Fix an integer decision cap \(1\le B\le\mu(\ker\sigma)\) for the ordinary coefficient norm and an additive prime row \(\sigma:\mathbb Z^n\to\mathbb F_p\). Write \(e_p(s)=\exp(2\pi i s/p)\). Suppose the physical words under consideration have a disjoint input partition \(X_i\). For each \(i\) choose a written menu of nonempty light-word sets \(U_{ij}\) contained in the ball of squared radius \(\lceil B/2\rceil\). They may overlap or come from different partitions. Write \(N_{ij}=|U_{ij}|\). Each set inherits the bound \(K=2n+1\) on the size of a prime fiber. This follows because distinct representatives in such a fiber have nonpositive integer inner products. [Half-ball lemma](QUADRATIC_PHASE_ALLOCATION_TEST.md)

For each \((i,j)\) take a distribution of dilations \(t_{ij}\in\mathbb F_p\) with largest atom at most \(1/(p\alpha_{ij})\). Take separately uniform shifts \(r_{ij}\in\mathbb F_p\), mutually independent for fixed \(i\) and independent of all dilations. For nonnegative weights \(w_{ij}\) summing to one in each physical part, the single response on \(y\in X_i\) is

\[
  H(y)=\sum_j w_{ij} e_p(r_{ij}\sigma(y))
              \frac{1}{N_{ij}}\sum_{u\in U_{ij}}
                    e_p(t_{ij}\sigma(y)\sigma(u)).
\]

Every native word has response one. For fixed foreign \(y\), averaging the shifts removes every cross term between different light sets, including two sets with shared physical records. On each diagonal, averaging a uniform dilation counts only equal light-word residues, giving a normalized squared mean at most \(K/N_{ij}\). Domination by \(1/\alpha_{ij}\) times the uniform distribution, and the pointwise bound one, therefore give

\[
      \mathbb E|H(y)|^2\le\sum_j w_{ij}^2 c_{ij},\qquad
      c_{ij}=\min(1,K/(\alpha_{ij}N_{ij})).
\]

The dilations within one copy can be correlated. Taking \(D_i=\sum_j c_{ij}^{-1}\) and \(w_{ij}=c_{ij}^{-1}/D_i\) attains the smallest bound \(1/D_i\) by Cauchy–Schwarz. A rectangle whose joint calculation is expensive may instead use \(t_{ij}=0\) and \(c_{ij}=1\). It then needs only the physical linear character. When all \(j\) have distinct field labels, it suffices to draw one uniform shift \(r_i\) and use \(r_{ij}=j r_i\) since the proof uses only the vanishing of the pairwise cross terms.

Use \(m\) independent copies of this entire construction. Their product \(H^{(1)}\cdots H^{(m)}\) has expected total squared weight on all foreign words at most

\[
                    \sum_i |X_i|D_i^{-m}.
\]

All sets and weights can be chosen before seeing a word, using upper bounds on \(|X_i|\) if necessary. If the sum is at most \(1/16\), Markov's inequality gives total leakage at most \(1/4\) with probability at least \(3/4\), simultaneously for every physical prefix. If the sum is at most \(C\), with probability at least \(3/4\) the normalized product assigns probability at least \(1/(1+4C)\) to the native words of an occupied source. The error bound makes no assumption on the number of minimizing words or where they fall in the physical partition.

### Acquiring and pricing the separate dilations

Suppose on one rectangle the two raw residues are \(a+hx\) and \(b+kz\) modulo \(p\), with \(|x|\le X\), \(|z|\le Z\). Assume the two marginals support linear twists, the physical prefix, polynomial moments and named small counters as in the [progression contraction](DENSITY_PRICED_HALF_BALL_PHASES.md). If \(hk=0\) in the field, the bilinear phase separates for all dilations. Otherwise fix the allowed denominator cap \(Q\) and a residual curvature cap \(T\), and put \(\delta=T/\max(1,XZ)\). On the cyclic interval \([0,1)\) merge the arcs of radius \(\delta\) about all \(a'/q\) with \(1\le q\le Q\) and \(0\le a'<q\). Compute the grid intervals of integers \(v\) with \(v/p\) in this union, including interval endpoints according to the non-strict curvature bound. Sorting endpoints, integer rounding and merging require \(O(Q^2\log(2Q))\) comparisons with polynomial bit complexity. Their exact total number \(V\) gives \(\alpha_{ij}=V/p\). Select a uniform grid rank, recover \(v\) from the cumulative interval lengths and take \(t_{ij}=v/(hk)\) in the field. Retest the \(Q\) denominators to find a rational approximation. This samples directly at the measured density even when the arc union occupies an exponentially small part of the circle.

For this rectangle the nonseparable phase after removing its linear factors is the product of a periodic phase of denominator at most \(Q\) and \(\exp(2\pi i\theta xz)\) with \(|\theta xz|\le T\). Splitting by \(x\bmod q\) and taking a Taylor polynomial gives separated moments. The extra shift contributes only a linear twist on \(y\). In the joint squared-mass calculation an expanded term visits one physical piece and at most \(2m\) light pieces. The corresponding small-counter factor is at most \(Q^{2m}\). To achieve unnormalized absolute error \(1/8\) on every prefix it suffices to take the pointwise phase errors \(\varepsilon\le 1/[64m\max(1,|X_{\rm all}|)]\), because each response is a convex combination of normalized light averages. The Taylor degree is \(O(1+T+\log(1/\varepsilon))\). Charge the pieces, all selected denominators and linear twists, marginal moment computation, requested numerical precision and bit lengths. For constant \(m\) these costs and the measured \(D_i\) give a direct sufficient state-preparation test on the input. Different physical pieces can also use different copy counts if each copy count and its expansion are charged. An arbitrary input need not admit pieces meeting both the cost and leakage bounds.

### An upper bound on what the progression-area certificate can prove

Suppose \(hk\ne0\) and the written coordinate ranges are integral with \(X,Z\ge1\). The raw scores on the light side occupy at most \(\min(p,2Z+1)\) field residues. Thus \(N_{ij}/K\le\min(p,2Z+1)\). Each of the \(O(Q^2)\) rational arcs meets at most \(2pT/(XZ)+O(1)\) sampled grid points when clipped or wrapped on the circle. Consequently

\[
     \frac{\alpha_{ij}N_{ij}}{K}
       \le O(Q^2)\min(p,2Z+1)
                     \left(\frac1p+\frac{T}{XZ}\right)
       \le O\bigl(Q^2(1+T/X)\bigr).
\]

A constant light residue contributes at most one to \(D_i\). A constant physical residue can be classified directly. On the other rectangles with \(J_i\) light pieces, this density argument gives \(D_i=O(J_iQ^2(1+T))\). Hence quasipolynomially many parts, quasipolynomial \(Q,T\), and a polylogarithmic number of copies cannot make the displayed density-only upper certificate \(\sum_i|X_i|D_i^{-m}\) small on an exponentially large unresolved physical source. This limitation also applies to a common bank required to pass all the rectangle curvature tests, since it is contained in every individual bank. It concerns an upper certificate for the leakage. The actual contracted weights can be much smaller. The explicit linear-character shifts and rectangle-specific denominator banks still price those actual weights.

One can test the actual leakage before preparing a state whenever the physical marginal price allows one more small-modulus counter. For an integer lift \(S\) of the native row with \(|S|\le Hp\), use each carry \(j\in[-H,H]\) or the corresponding finite carry polynomial. The [small-prime discrepancy tests](HADAMARD_SHARED_KEY_WINDOWS.md) provide a written average \(w\) that vanishes on native words and lies in \([1/2,1]\) on foreign words, using one small counter per summand. Apply the joint contraction to \(w|H^{(1)}\cdots H^{(m)}|^2\). Twice this measured sum bounds the actual total foreign mass, with numerical intervals rounded outward. This test can succeed outside the density bound. Its failure alone yields no assertion about whether a minimum exists.
