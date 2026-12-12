# Width of a physical Fourier phase on dense prime inputs

For the original square coefficient energy, even a tree interleaving all main and light digits faces an obstruction when it contracts an unpruned bilinear prime character using bounded lifts. The argument applies to every nonzero slope at once. It leaves open methods which first sum over the light words or impose restrictions on the attained physical digits.

Put \(n=2^a\), fix \(c>0\), and consider primes \(e^{cn}\le p\le 2 e^{cn}\) with \(p\equiv1\bmod 2n\). For any primitive \(2n\)-th root \(\omega\bmod p\), take \(\sigma(x)=\sum_i\omega^i x_i\bmod p\). Write \(\mu\) for the first nonzero squared length in its kernel. On all but an exponentially small fraction of these primes, the following holds at the first-shell cap. In fact the proof already uses a fixed linear-size cap below the minimum on the retained primes.

Take one or more auxiliary copies and some nonzero slope. Suppose a physical implementation uses a bounded real lift and an optional dyadic term as in the [physical phase calculation](PHYSICAL_PHASE_CUT_RANK.md). Assume the magnitudes of the real entries are at most \(M\). Write \(k\) for the maximum, over edges of any tree of physical individual digits, of rational cross rank plus the base-two log size of the finite cross image. There is a constant \(a_c>0\) such that, for sufficiently large \(n\),
\[
 k\ \ge\ \frac{a_c n}{\log(2+nM+n)}.
\]
Changing coefficients by integers or selecting the tree using \(p,\omega\) is allowed. The same argument covers trees whose leaves are bundles containing at most one main digit each, with the cut functions evaluated on the full bundles. This includes bundling all copies of a physical site together.

## Uniformly many labels on two half-coordinate sets

Use natural logs and put
\[
 H(b)=\inf_{\lambda>0}\left(\lambda b+\log\sum_{j\in\mathbb Z} e^{-\lambda j^2}\right).
\]
For fixed \(b>0\), the \(m\)-dimensional integer ball of energy \(bm\) has size \(\exp(mH(b)+o(m))\). The exponential upper bound follows by weighting the ball by \(e^{-\lambda q}\). For the lower exponent choose the one-coordinate tilted law proportional to \(e^{-\lambda j^2}\) with mean squared digit \(b'<b\). By concentration, an interval of sample means about \(b'\) has probability tending to one, and the probability of each word there is bounded above in terms of its lower energy endpoint. Shrink the interval and let \(b'\uparrow b\). The optimizing \(\lambda(b)>0\) is unique since the derivative of the mean with respect to \(\lambda\) is minus the positive variance of the squared digit. Thus \(H'(b)=\lambda(b)>0\). The range of \(H\) is \((0,\infty)\), by considering the limiting tilt at the ends.

For cosine bound \(s>0\) sufficiently small, a spherical code in dimension \(m\) has asymptotic log cardinality per dimension at most \(K(s)=O(s^2\log(1/s))\). In the Kabatiansky–Levenshtein formula this follows by substituting \(\sin\theta=\sqrt{1-s^2}\) into the two entropy terms. Here \(s\) is held fixed as \(m\) increases. [Cohn and Zhao, equation (2.6)](https://arxiv.org/pdf/1212.5966#page=5)

Let \(H(b_*)=c\). Choose a sufficiently small fixed \(\eta>0\) and then a fixed \(b<b_*\) close enough that
\[
 \tfrac12\big[H(b)+H((1+2\eta)b)-K(2\eta/(1+2\eta))\big]>c .
\]
This is possible because at \(b_*\) the increase from the energy tilt is linear in \(\eta\) with positive derivative, while \(K(2\eta/(1+2\eta))=o(\eta)\). The primes admitting any nonzero word through energy \(bn\) are at most \(\exp(nH(b)+o(n))\) in number. Indeed each such prime divides the nonzero integer norm of the word in the cyclotomic field, bounded in absolute value by \((bn)^{n/2}\) by Parseval and arithmetic-geometric mean. Each word thus charges at most \(O(\log n)\) interval primes. This covers every root choice. Siegel–Walfisz gives \(\exp(cn-o(n))\) split primes in the interval since \(2n=O(\log p)\). [Prime count in the native progression](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

On a retained input \(\mu>bn\), take arbitrary sets \(I,J\) of exactly \(m=n/2\) coordinates on the main and one light copy, respectively. On \(J\), words of energy at most \(bn/2\) give at least \(\exp(mH(b)+o(n))/(2n+1)\) distinct syndromes by the obtuse-set bound. On \(I\), use the larger energy \(E=(1/2+\eta)bn\), which still fits the main cap. In one syndrome all pairwise squared distances are at least \(bn\). Map \(x\) to \((x,\sqrt{E-\|x\|^2})/\sqrt E\) on the unit sphere in dimension \(m+1\). Distances before the common scaling can only increase, giving pairwise cosine at most \(1-bn/(2E)=2\eta/(1+2\eta)\). Thus the multiplicity costs at most \(\exp(mK(2\eta/(1+2\eta))+o(n))\). The two attained sets \(T_I,T_J\) obey \(|T_I||T_J|\ge p e^{a'_c n}\) for a fixed \(a'_c>0\) and all sufficiently large \(n\). The estimates use only the sizes of the coordinate sets, so there is no union bound over layouts.

The positive exponent margin persists on two sets of size \(m=\lfloor(1/2-\delta)n\rfloor\) for sufficiently small fixed \(\delta>0\). With \(\alpha=1/2-\delta\) and the same two absolute energy caps, the resulting lower exponent is
\[
 \alpha\,[H(b/(2\alpha))+H((1/2+\eta)b/\alpha)-K(2\eta/(1+2\eta))].
\]
This is continuous at \(\alpha=1/2\). Choose \(\delta\) once from \(c,\eta,b\) so that the exponent still exceeds \(c\) by a fixed amount.

## A near-bisection from a constant number of tree edges

Weight each main leaf by one and all others by zero. In a subcubic tree, a fixed number of removed edges leaves a union of components containing between \((1/2-\delta)n\) and \((1/2+\delta)n\) main sites. To see this, aim for weight \(n/2\). Take a connected remaining component with main weight \(w\ge2\) and split it by an edge with side weights between \(w/3\) and \(2w/3\). Such an edge exists at a weighted centroid by taking its largest adjacent component, handling weight two directly. Include or exclude one side permanently and recurse only on the other for the remaining desired count. Stop when the desired weight is attained or when the remaining component has weight at most \(\delta n\); assigning that entire component to one side then changes the target count by at most \(\delta n\). Each recursive weight shrinks by a fixed factor, so only \(O(\log(1/\delta))=O_c(1)\) edges are removed. Original degree at most three suffices even after previous edge removals.

For any normalized symmetric submodular connectivity of width \(k\) on the original tree, the resulting union has connectivity at most \(2k\) times the number of cut edges. The complement of each component is a disjoint union of the original far sides of its boundary edges. By subadditivity its connectivity is at most the sum of the boundary widths. Sum over included components, counting each removed edge at most twice. Orient the cut so that at least half of the chosen light copy lies opposite the selected main side. Take \(m=\lfloor(1/2-\delta)n\rfloor\) sites there for \(J\) and the same number of main sites for \(I\). The resulting real rectangle rank \(a\) and dyadic rectangle log image size \(g\) satisfy \(a+g=O_c(k)\).

## Comparing the two dimensions

Choose one bounded physical representative per syndrome on each side. The exact matrix of phases is an \(|T_I|\times |T_J|\) submatrix of the unnormalized prime Fourier matrix up to permutations. Its Frobenius norm squared is \(|T_I||T_J|\) and every singular value is at most \(\sqrt p\). The dyadic factor has rank at most \(2^g\), since there are at most that many distinct finite images from one side. For the real lift, use the rank-\(a\) factorization of the rectangle. The scalar phase magnitude is at most \(2\pi ME(bn/2)\), as integral \(\ell_1\) norms are bounded by energies. Taylor degree \(d=O(1+Mn^2)\) gives a uniform error at most \(1/2\), with separable rank at most \(\binom{a+d}{a}\). Multiplying entrywise by the exact dyadic phase preserves the error and gives a rank at most \(2^g\binom{a+d}{a}\) approximation.

Comparison with the discarded squared singular values yields
\[
 (3/4)|T_I||T_J|\le p\,2^g\binom{a+d}{a}
                  \le p\,2^g(d+1)^a.
\]
The last inequality counts degree-\(d\) monomials in \(a\) variables inside the box of all individual degrees at most \(d\). Substitution of the attained label product and the cut bounds proves the asserted width lower bound. It excludes quasipolynomial-height real lifts with polylogarithmic combined width on the original unrestricted physical carrier. The width criterion depends only on the chosen coefficient matrix and tree. It remains large even if a particular outer grade is exact rather than a ball. A compiler that exploits exact grade-dependent vanishing before forming this matrix, aggregates an entire auxiliary sum first, or uses a different physical source has a different width to analyze.

## Bond dimension on genuine physical assignments at an exact energy

The prime Fourier submatrix also obstructs direct approximation of the raw phase tensor independently of its representation by lifted forms. Fix a tree on the physical digit registers as above. Suppose a tree tensor network of maximum bond dimension \(R_*\) approximates the complex integrand on **every legal physical assignment** at the trial energy to pointwise error at most \(1/2\). The network may take arbitrary values outside those assignments. Legality here imposes the physical energy tests, with the native equation being implemented by the separate Fourier filter. It does not prefilter for \(\sigma(x)=0\).

For an exact main energy \(B=\mu\), group the representatives on \(I\) by their energies \(0\le e\le E\). Some one grade retains at least \(|T_I|/(1+\lfloor E\rfloor)\) different labels. Fix all main coordinates outside \(I\) to a single word of energy \(B-e\); the four-squares theorem supplies one since there are at least four free sites. For a light ball, fix its complement to zero. If the selected light copy is instead required at the top light grade \(R=\lceil B/2\rceil\), likewise choose a common grade retaining at least \(|T_J|/(1+\lfloor bn/2\rfloor)\) labels and use a fixed four-squares filler outside \(J\). Other auxiliary coordinates can be fixed to allowed words. Every assignment in this rectangle now has the stated exact physical grades. Main and light shifts from the fillers multiply the character matrix by unit diagonal factors on each side and a scalar. Other fixed auxiliary copies introduce only an additional such factor. The Fourier operator-norm bound and the exponential cardinality-product excess survive both pins.

Deleting the \(O_c(1)\) separator edges from the tensor tree and summing over their bond indices writes its matrix on the two sides as a sum of at most \(R_*^{O_c(1)}\) outer products. This applies to the union-of-components cut and survives fixing all other digits and restricting to the selected representatives in each half. A rank-\(s\) approximation with entrywise error at most \(1/2\) to the pinned character matrix requires \(s\ge 3|T_I'||T_J'|/(4p)=\exp(\Omega(n))\) by the same singular-value argument, where primes denote the retained sets. Thus every such raw-phase approximation needs
\[
 R_*\ \ge\ \exp(\Omega(n))
\]
on these typical inputs, for every ordering and even at exact main energy. The same inference applies to any approximation with the corresponding absolute Frobenius error on that pinned rectangle. The argument neither lower-bounds the price of first summing the auxiliary registers nor bounds the error of an estimator that is only accurate in mean on a different source.

The same rectangle gives a quantitative lower bound on the mean squared error, with the uniform measure on the whole physical product. Take the selected light copy to be the ball \(U\) of size \(N\) used in the mask. For each of the \(N^{2r-1}\) written assignments of the other light copies the restricted tensor has the same rank cap, and each new integrand is only a diagonal twist of the same Fourier submatrix. At bond \(R_*=\exp(o(n))\) the squared Frobenius error on each of these disjoint rectangles is at least \(|T_I'||T_J'|/2\). Thus on \(X\times U^{2r}\),
\[
 \mathbb E |\widehat F-F|^2
       \ \ge\ \frac{|T_I'||T_J'|}{2\,|X|\,N}.
\]
For the nonzero ball \(N\le |X|+1\). Also for exact main grade \(X\), forgetting the last four digits of every light word gives at most \((2\sqrt R+1)^4\) light words per retained prefix, and every such prefix admits a completion to energy \(B\) by four squares. Hence \(N\le(2\sqrt R+1)^4 |X|\). On the stated prime interval \(B=\mu=O_c(n)\): a fixed-size digit alphabet with more than \(e^c\) choices per site gives two words of equal syndrome by pigeonhole, and their difference has linear energy. The rectangle has more than \(p\exp(\Omega(n))\) entries after grade pigeonholing. The root mean squared error therefore exceeds \(\exp(\Omega(n))/|X|\). In particular a low-bond raw tensor cannot justify a constant absolute error in the \(N^{-2r}\)-normalized root sum by the general Cauchy bound \(|X|(\mathbb E|\widehat F-F|^2)^{1/2}\). Cancellations specific to the aggregate could make its signed error smaller than this sufficiency test.
