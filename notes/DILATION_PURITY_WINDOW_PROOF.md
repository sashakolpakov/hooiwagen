# Recovering native labels from average Fourier overlap

At a prime check, an input graph may emit a different affine prediction on each of many branches. A bound on the overlap of groups of actual graph labels forces all of them into a small union of transverse affine lines. Their slopes may differ. One monic polynomial recovers the native intersections without learning the slopes. The proof allows full exact Fourier rank.

## The one-check theorem

Let \(V=\mathbb F_q^N\), with \(q\) a prime power, and let the wanted labels be in \(C=\ker\sigma\subset V^*\) for a nonzero linear functional \(\sigma\). Put \(D=C^\perp\subset V\). A section \(E\) takes at most one point per coset of \(D\). Write \(|E|=\alpha q^{N-1}\), and let \(\psi\) be a nontrivial additive character of \(\mathbb F_q\). An additive DAG emits the set \(Y\subset V^*\) of distinct terminal path sums.

Fix an integer \(R\ge1\). For \(U\subseteq Y\), form the unit vectors \(\phi_{u,t}(s)=|E|^{-1/2}\psi(t\langle s,u\rangle)\) for \(s\in E\) and \(t\ne0\). Let \(\rho_{U,t}=|U|^{-1}\sum_{u\in U}\phi_{u,t}\phi_{u,t}^*\). Assume that every \(4R\)-element subset \(U\) satisfies

\[
                 \mathbb E_{t\in\mathbb F_q^\times}
                 \operatorname{tr}(\rho_{U,t}^2)\ \ge\ 1/R .                 \tag{1}
\]

If \(\alpha q>8R^2\), all terminal labels are covered by at most \(16R^2\) affine lines or points with directions disjoint from \(C\). From just the graph, \(R\), and \(\sigma\), one can compute at most \(16R^2\) candidate labels in \(C\) containing every point of \(Y\cap C\). The bit cost is polynomial in \(R,N,\log q\) and the written graph size, in expected time for finite field construction and factoring. The algorithm can also use the candidate count as its input cap. It never constructs the witness \(E\).

The condition can hold with large numerical errors in a rank approximation. For example, suppose that on each \(4R\)-element subset, the sum of the largest \(r\) eigenvalues of \(\rho_{U,t}\) has mean at least \(\eta\). Cauchy–Schwarz and Jensen give (1) for \(R\ge r/\eta^2\). The approximating subspace can depend on the subset and the dilation. At prime \(q=p\), an exact complex rank bound on the one section \(E\) implies the same rank bound at every nonzero dilation by Galois conjugacy. Thus the theorem also replaces the factorial dependence in the [exact rank inverse](DUAL_SECTION_RANK_INVERSE.md) by polynomial dependence for a large single prime.

**Proof of the cover.** Define

\[
 k(v)=\mathbb E_{t\ne0}\left|\mathbb E_{s\in E}\psi(t\langle s,v\rangle)\right|^2 .
\]

Averaging over all \(t\), including zero, proves
\[
 \Pr_{s,s'\in E}[\langle s-s',v\rangle=0]
             ={1+(q-1)k(v)\over q}.
\]
The left side is \(\sum_a\Pr[\langle s,v\rangle=a]^2\) and is bounded above by the largest slice probability. On a set of \(m=4R\) labels, the left side of (1) is \(m^{-2}\sum_{u,w\in U} k(u-w)\); the diagonal contributes \(1/m\). Consequently some distinct pair has \(k(u-w)\ge(m/R-1)/(m-1)>1/(2R)\). Call a projective direction heavy if one of its affine hyperplanes contains at least a fraction \(\theta=1/(2R)\) of the section.

A native normal has slice mass at most \(1/(\alpha q)\): each slice contains at most \(q^{N-2}\) dual-line cosets. When \(N=1\) there is no nonzero native normal. Thus every heavy direction is transverse. Hyperplanes with nonparallel normals intersect in at most \(q^{N-2}\) points. If there were \(4R\) distinct heavy directions, take one heavy slice per direction. The sum of their probabilities is at least two and the sum of all pairwise intersection probabilities is at most \(\binom{4R}{2}/(\alpha q)<1\). The two-term inclusion–exclusion bound would give union mass greater than one. There are therefore fewer than \(4R\) heavy directions.

Choose greedily a maximal subset of \(Y\) no two of whose points differ in a heavy direction. It has fewer than \(4R\) points by (1). Every other point lies on a heavy line through one of these centers. This proves the cover; the centers and the lines are used only in the proof. Small \(Y\), including the case of no heavy directions, is covered by points.

For all \(q\), there is also a raw bound \(|Y|\le\max(4R,2Rq/\alpha)\). If \(|Y|\ge4R\), average (1) over all subsets of that size: the mean off-diagonal \(k\) on the full set exceeds \(1/(2R)\). For any fixed \(w\), \(\sum_{u\in Y} k(u-w)\le q/\alpha\) by Parseval on \(V\). This proves the bound. If \(q\alpha\le8R^2\) and \(1/\alpha\) is quasipolynomial, ordinary capped propagation can use the raw bound. At a trimmed vertex, adding a fixed completing suffix preserves distinct prefix labels, so layer costs are bounded by the terminal cap.

## Reading the intersections of the unknown flats

Here the native check can have \(d\) components \(\sigma:V^*\to\mathbb F_q^d\) of rank \(d\). Suppose \(Y\) is contained in \(K\) affine flats whose direction spaces meet \(\ker\sigma\) only at zero. Encode each full label injectively by the linear map \(e:V^*\to F=\mathbb F_{q^N}\) using a field basis. On a transverse flat \(e(y)\) is an affine-linear function of \(\sigma(y)\): invert \(\sigma\) on the flat direction and extend the resulting linear map from its image. Its coefficients may lie in \(F\). Multiplying the \(K\) graph equations (padding with a power of \(Z\) if necessary) gives a polynomial \(P(U,Z)\) of total degree at most \(K\), monic of degree \(K\) in \(Z\), that vanishes on every attained \((\sigma(y),e(y))\).

Compute a basis of actual evaluation rows for the monomials \(U^a Z^j\) with \(|a|+j\le K\) at each vertex, beginning at zero. Adding an edge label translates the arguments and acts linearly by the binomial theorem. Taking a basis of the incoming translated rows preserves their full span by induction. Over \(F\), solve the terminal equations with the coefficient of \(Z^K\) fixed to one. A monic relation exists under the cover just proved. A direct solve for a degree cap may also succeed without any affine cover. Path multiplicities never cancel a value in this calculation because it propagates evaluation spaces.

The univariate \(P(0,Z)\) is monic, so it yields at most \(K\) possible native labels after finite-field root finding and reversing the encoding. Keep only labels that pass the original checks. Roots may be unattained by the graph. For SVP, a root that lifts to a verified affordable native word is already usable, even with no graph parse. Physical energy bounds must give a unique lift or the original named-residue solver must be charged. Uniform preparation on the deduplicated list assigns mass at least \(1/K\) to each covered native label. If the graph covers one minimizing word, the cheapest verified lift is a minimum. The cost is polynomial in the graph size, \(N,\log q\), and \(\binom{K+d+1}{d+1}\). Field algorithms can verify a proposed irreducible modulus and the entire list of roots by computing the squarefree part that splits over \(F\).

If the degree cap fails, a basis of at most \(\binom{K+d+1}{d+1}\) actual terminal path rows witnesses the inconsistent monic equations. Hence that same finite set rules out all putative transverse covers of size \(K\). At \(d=1,\ K=16R^2\), it also rules out **every** section satisfying the large-\(q\) density and purity hypotheses on those paths. This failure certificate concerns the attempted graph. It does not by itself constrain where a shortest physical word lies.

If actual graph membership or path probabilities are needed, there is a separate exact physical-shell test. Suppose path outputs are additive integer words of quadratic energy at most \(b\), and a candidate \(x\) has energy \(b\). The linear score \(\langle x,y\rangle_G\) is at most \(b\), with equality precisely at \(y=x\). A longest-path computation and equality-edge counts give the exact multiplicity and suffix counts for \(x\). If the additive labels are only modular but all centered outputs satisfy \(\|y\|_\infty\le H< p/4\) over a prime field, fix a completing suffix at every live vertex. The difference between the two corresponding virtual completions across an edge has size at most \(2H\) per coordinate and is determined modulo \(p\); centering gives its common exact integer increment. This recovers the required additive physical graph up to a known initial offset. Without a physical or other applicable membership test, the conclusion concerns a containing list.

## A minimum assembled from several foreign child outputs

For this extension use the prime field \(\mathbb F_p\) and physical labels in \(\mathbb F_p^N\). Let \(Y_i\) be the terminal labels of \(h\) input graphs. A desired integral word \(x\) has \(\|x\|^2\le B\), \(2\sqrt B<p\), and satisfies the actual native checksum. Suppose
\[
                    x\bmod p=\sum_{i=1}^h c_i y_i,\qquad
                    y_i\in Y_i,\quad c_i\in\mathbb F_p.
\]
The coefficients and the paths can all be unknown. The individual \(y_i\) may be tall and may all be foreign. Suppose \(Y_i\) has a cover by \(K_i\) affine flats of dimension at most \(a_i\). These covers may come from separate purity arguments or other input information. They need neither common directions nor transversality to the native check. There is a joint readout costing quasipolynomial time when \(h,a_i,\log K_i,\log(B+1)\) are polylogarithmic in the input size and the graphs have quasipolynomial size.

Here is the proof with the sketch and tensor costs. The whole sum cloud is contained in \(K=\prod_iK_i\) linear spaces of dimension at most \(t=\min(N,\sum_i(a_i+1))\). Use the span of the selected affine flat in each summand. When the coefficients are fixed, affine translates suffice and the dimension bound drops to \(\sum_i a_i\). These spaces only prove existence. Write \(H=2Kt+1\) and suppose first \(t>0,\ p\ge H\). Choose \(t\) rows \(A\) with entries independently uniform in \(\{0,\ldots,H-1\}\). With probability at least one half their common map is injective on every direction space in the cover. On a fixed space of dimension \(r\), the determinant using its basis and the first \(r\) random rows is a nonzero polynomial of degree \(r\). Polynomial root counting on this grid and a union bound give a failure probability at most \(Kt/H\). Thus the joint encoded label \(Z=e(x)\) is an affine function of \(Ax\) on each space. One monic polynomial \(P(Ax,Z)\) of degree \(K\) vanishes throughout the sum cloud. If \(t=0\) there are at most \(K\) points and no sketch is needed.

The test for this polynomial operates directly on the children. For each child compute an actual attained basis of the evaluations of monomials in \((Ay,e(y))\) of degree through \(K\). For a fixed scalar \(c\), scaling those basis labels acts diagonally on the monomials by their degrees and gives a spanning set for \(cY_i\). Try only \(\min(p,K+1)\) distinct scalars. If that is fewer than \(p\), interpolation in \(c\) spans every remaining scaled evaluation since its degree in \(c\) is at most \(K\). To add children, take the evaluations on sums of pairs of basis representatives and reduce back to a basis. The binomial identity makes the map on the two evaluation rows bilinear, so the result spans all evaluations on the true sumset. Iterate this operation for all \(h\) children. The maximum row length is \(\binom{K+t+1}{t+1}\) and the pair step costs polynomial in this length. This is the compressed tensor calculation. It avoids the \(p^h\) scalar choices and any expansion of paths.

Solve for the monic relation in that last span. Each actual integer sketch entry satisfies \(|(Ax)_j|\le (H-1)\sqrt{NB}\). Try those bounded integer readings, reduce them modulo \(p\), and take the at most \(K\) roots at each reading. Center each candidate and test the original lattice and energy. A successful monic solve is a certificate that this list includes **every bounded represented word**, for any choice of \(A\). The list has size at most \(K(2\lfloor (H-1)\sqrt{NB}\rfloor+1)^t\) before deduplication. Uniform preparation on the list gives an absolute inverse-list-size mass on each covered word. The integer bound applies only to the final word. No individual foreign contribution is centered or enumerated.

If \(p<H\), choose the smallest extension field \(\mathbb F_Q\) with \(Q\ge H\), so \(Q\le H^2\). Extend the putative directions by scalars, choose \(A\) uniformly there, and encode vectors by a field basis of the degree-\(N\) extension of \(\mathbb F_Q\). Try all \(Q^t\) readings. The original arm scalars still range over \(\mathbb F_p\), and root checks retain physical words over \(\mathbb F_p\). The same determinant estimate holds. Each trial has bounded cost even on an unsuccessful graph. On a covered instance \(j\) independent trials fail to produce a certifying relation with probability at most \(2^{-j}\).

For a fixed additive tower split, a physical word is identically the sum of its embedded children. A graph covering each of its actual child words therefore supplies the required representation with all \(c_i=1\), even if every embedded child fails the parent checksum. The cost bound also accommodates arbitrary foreign templates whose linear combination equals the word. For bounded child digits a line cover already limits each child's distinct raw labels, since a nonconstant coordinate on a line is injective. The joint sketch is useful in the more general case where the templates themselves have unbounded coordinates. Learning polynomial identities for unions of hidden linear spaces has a precedent in generalized principal component analysis. Here the identities are obtained from the implicitly generated sum cloud and the output is read only at bounded physical sketches. [Vidal, Ma and Sastry](https://pubmed.ncbi.nlm.nih.gov/16355661/)

## Several simultaneous checks

For \(d\ge1\), replace \(|E|\) by \(\alpha q^{N-d}\); \(E\) takes at most one representative per \(D=(\ker\sigma)^\perp\) coset. Retain (1). Suppose
\[
                     \alpha q>(4R)^{d+1}.
\]
Put \(M=\lceil 4(d+1)/\theta\rceil\), \(\theta=1/(2R)\). The heavy directions are contained in a union of at most \((M+1)^{d(d+1)/2}\) transverse linear subspaces. Thus at most \(4R(M+1)^{d(d+1)/2}\) transverse affine flats or points cover \(Y\). Apply the same monic readout. For fixed \(d\) the bounds are polynomial in \(R\); for polylogarithmic \(d,\log R\) the costs remain quasipolynomial. The raw bound at a smaller field is \(\max(4R,2Rq^d/\alpha)\), by the same Parseval argument. When the displayed inequality fails and \(1/\alpha\) is quasipolynomial, this is also quasipolynomial for those parameters.

To prove the direction bound, start in \(W=V^*\). In any current space \(W\) put \(s=\dim\sigma(W)\). If \(W\cap\ker\sigma=0\), retain \(W\). If \(s=0\) and \(W\) is nontransverse, it contains no heavy direction. Otherwise greedily select a heavy normal of \(W\) outside all spans of at most \(s\) previously chosen normals, preserving independence of every \(s+1\) of them. Let \(m_s=\lceil4(s+1)/\theta\rceil\). These cannot number \(m_s\). Indeed any \(s+1\) independent normals in \(W\) specify simultaneous affine slices whose intersection occupies at most \(1/(\alpha q)\) of \(E\): the common kernel has codimension \(s+1\) and contains a subspace of \(D\) of dimension at least \(d-s\). In the consistent case count cosets of that subspace, and in the inconsistent case the intersection is empty.

Choose one heavy hyperplane per selected normal. If there were \(m_s\) of them, the incidence count \(X\) of a random section point would have mean at least \(m_s\theta\). Discrete convexity of \(\binom{X}{s+1}\) gives
\[
 \binom{m_s}{s+1}(\theta/2)^{s+1}
 \ \le\ \binom{\lfloor m_s\theta\rfloor}{s+1}
 \ \le\ \mathbb E\binom{X}{s+1}
 \ \le\ {\binom{m_s}{s+1}\over\alpha q},
\]
a contradiction. On termination all heavy directions of \(W\) belong to the spans of at most \(s\) selected normals. There are at most \((M+1)^s\) such spans, each of dimension at most \(s\); in every nontransverse child the syndrome rank strictly decreases. Multiplying the bounds for \(s=d,d-1,\ldots,1\) proves the claim.

## Using different windows on different child blocks

For each block \(j\), a graph can emit the pair \((u,t_j)\) of the original mismatch and that block's desired scalar reading. Different blocks may have unrelated source graphs and dual sections. If the same minimum is represented on the native fiber of each required graph, the univariate readout gives its scalar readings in separate lists. For \(b-1\) blocks try all list tuples. When their readings use different sites, first decode the physical block words at their respective named sites. Evaluate those words at the native site. Only then does the original native equation name the remaining block's reading there, provided its coefficient is nonzero. The number of tuples is at most \(K^{b-1}\) for a uniform list cap \(K\). Each tuple pays for the physical decoders and the original energy check. For example, \(p^{1/m}>3\sqrt B\) suffices for the radius-\(\sqrt B\) single-site decoder on the degree-\(m\) split-prime block. More generally use the original tower's recursion if an interface creates further named instances. This step needs coverage of one common minimizing word across the requisite graphs. [Independent-site decoder](INDEPENDENT_NATIVE_HALF_SITES.md)

The general tower theorem still needs an input-derived source satisfying such a condition on a minimizing decomposition, or a different preserving cut on each unresolved branch. In particular (1) concerns **every** \(4R\)-point subfamily of the chosen graph. High average purity on one arbitrarily weighted training population cannot imply the claimed coverage of a rare minimizing label.
