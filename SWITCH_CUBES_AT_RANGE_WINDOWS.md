# A native difference or three exceptional pairs at a range window

Let \(L\) have any positive definite rational metric \(q\) and threshold \(E>0\). Suppose independent finite local choices have additive integer raw score and physical vector readout (with fixed affine offsets allowed). Every history in the accepting raw interval gives a nonzero word of \(L\) of energy at most \(E\); two different such histories give different words. To decide the whole threshold one needs a covering presentation or family. The native difference itself can arise in any sound restricted presentation.

For the canonical full-metric verifier, each physical bit contributes its place value times a basis vector, other choices contribute zero, and the offset handles signed physical coordinates. Wire and gate-pin disagreements packed in a balanced base provide a single raw target. Every word fixes its bits, wires and gates uniquely. A deterministic range test can be included in that verifier. [Canonical full-input encoding](PARITY_CUT_COMPLEXITY.md)

## The input operation on a matched pair

Use a bijection of the actual labeled choices of two factors. Write their scores \(u_i(c),v_i(c)\) and physical readouts \(a_i(c),b_i(c)\) on the common choice index set. Suppose first that \(v_i(c)=u_i(c)+s_i\) for every \(c\). In a history taking choices \(c,d\), a swap preserves the raw score and changes the physical vector by
\[
                    w_i(c,d)=a_i(d)+b_i(c)-a_i(c)-b_i(d).
\]
Scan these at most \(s^2\) input vectors per matched pair, where \(s\) bounds the number of choices. Test actual membership in \(L\), nonzero norm and \(q(w_i)\le E\). A hit answers the original threshold before any occupied branch is identified.

After a failed scan, **every accepting history has unequal choices on at most three disjoint matched pairs**. Indeed let \(w_1,\ldots,w_r\) be the switches of its unequal pairs. Swapping any subset preserves the accepting raw score, so all \(2^r\) histories give words of \(L\) of energy at most \(E\). Each \(w_i\) is in \(L\), and is nonzero by uniqueness on accepting histories. Additivity gives exactly the words \(f+\sum_{i\in S}w_i\). Their mean energy is
\[
            q\!\left(f+\tfrac12\sum_i w_i\right)
                         +\tfrac14\sum_i q(w_i)\le E .
\]
Four or more switches would imply some \(q(w_i)\le E\), contrary to the scan. Thus one enumerates at most three unequal sites and their two choices, synchronizing every other matched pair. The inequality needs no knowledge of \(\mu\), no parity access and no Hadamard independence hypothesis beyond the available disjoint swaps. At the true first shell four switches force the center to be zero and all four switch vectors themselves to minimize. A successful difference can lie outside the particular range window being explored while it solves the original threshold.

## Pricing an acquired hierarchy

Let \(P\) be a power of two greater than the full **ordinary score width** \(W=\sum_\alpha(\max u_\alpha-\min u_\alpha)\) and \(Q=P/K\) with \(K\) a chosen power of two. Group the local choice multisets modulo \(Q\) up to translation, retaining choice bijections also for duplicated residues. Sparse sorting and trying shifts acquires the pairs, with one leftover per odd class. On each pair all integer differences \(v_i(c)-u_i(c)\) are congruent modulo \(Q\). If nonconstant they vary by at least \(Q\), whereas their range is at most the sum of the two factors' raw score ranges. Summing shows there are at most \(\lfloor W/Q\rfloor<K\) such disjoint pairs. Identify and expand both indices of those pairs. The remaining pairs match by literal integer translation, so the preceding swap scan applies. Direct grouping of integer score multisets up to integer translations also works.

Fix the unpaired factors, the known nonliteral pairs and at most three unequal pairs among the literal ones. For each other pair keep a single factor with choice \(c\), score \(u_i(c)\), and physical contribution \(a_i(c)+b_i(c)\). The old total raw is \(2x+z\), with \(z\) a known shift and \(x\) the new total. Pull the interval back by integer endpoint rounding. Every surviving history expands uniquely to one in the parent. All hypotheses of the physical scan persist. The sum of the ranges of retained scores is at most \(W/2\) because their paired old factors had equal ranges.

For explicit accounting construct a fixed plan on the raw catalog alone. At level \(j\) group modulo \(P_j/K\), where \(P_j=P/2^j\). Discard the planned singletons and the identified nonliteral pairs from the next catalog, keeping one representative from each literal pair. When \(P_j\le K\) use ordinary integer-translation pairing with its own singles. Stop at zero or one representative. Write \(l\) for the total number of planned singletons, \(h\le\lceil\log_2(2m)\rceil\) for the height and \(m\) for the original factor count. At a particular search node some representatives are absent because their unequal antecedent pair was fixed earlier. If \(t_j\) are missing, at most \(t_j\) unexpected singleton choices must be expanded; each lost planned pair removes at most one next representative. Thus \(t_0=0\), \(t_{j+1}\le t_j+3\). An absent member of a planned nonliteral pair just reduces its expansion.

The total number of leaves is at most
\[
                   m^{O(h)}s^{O(l+Kh+h^2)}.
\]
Each level chooses at most three exceptional sites and fixes at most \(K\) nonliteral pairs. The omitted representatives cost at most \(\sum_j t_j=O(h^2)\) further explicit choices. Work per node is polynomial in the input bit length and sparse factor counts. Physical payloads are sums of original entries from disjoint leaf blocks. Ordinary exact grouping alone has the same bound without the \(K\) term, with its measured singleton count. With polylogarithmic \(K,l\), these are quasipolynomial bounds even when the original metric coefficients have exponential numerical height.

If the measured condition holds at the covering threshold presentations in bisection, this algorithm decides the original optimum with logarithmically many threshold calls. The proof of the bound does not guarantee such a hierarchy on every original lattice. A presentation with many allocations per word also needs canonicalization or a separate bound on swaps of zero physical difference.

## A common foreign residue on only a fraction of the corners

The swaps need not all preserve the residue. Suppose an input bank of \(M\) signed physical displacements contains the axes \(w_1,\ldots,w_r\) of a possibly unknown cube \(f(x)=f_0+\sum_i x_iw_i,\ x_i\in\{0,1\}\). Use uniform independent bits. Assume physical injectivity on this cube, or the collision condition below. Let equality of the measured residue imply that the difference of the corresponding physical words lies in \(L\). It suffices, for example, to use the actual quotient by \(L\). Fix any residue \(b\), with no requirement that it is native. Write \(\alpha\) for a proposed lower bound on the **unconditional** fraction of corners of residue \(b\) having energy at most \(E_0\); the others may have any residue or energy.

Choose an integer \(t\ge1\) with \(4E_0/t\le E\), and an integer \(s_0\) with \(t2^{-s_0}<\alpha^{2^t}\). If \(r\ge ts_0\), an input-only scan of all nonzero signed sums of at most \(s_0\) distinct bank occurrences either returns a member of \(L\) at energy at most \(E\), or certifies that no such fraction was attained. The assertion is simultaneous over cube centers, axis choices from the bank, and residues \(b\). The scan costs \(M^{O(s_0)}\) ordinary membership and quadratic tests for \(M\ge2\). When the particular axes and their positions are known, the scan can use any \(t\) disjoint blocks of \(s_0\) positions and at most \(t3^{s_0}\) signed sums. For \(E_0=E/2\), two blocks suffice. For \(E_0=E\), four suffice. At constant \(E_0/E\) and inverse-quasipolynomial \(\alpha\), the scan costs quasipolynomial work on a quasipolynomial bank.

For the proof fix \(t\) disjoint blocks, take a setting of the remaining coordinates with conditional density at least \(\alpha\), and denote the indicator of the affordable class by \(F\). Take two independent block choices \(x_i^0,x_i^1\) for each block. The complete box inequality is
\[
 \mathbb E\prod_{\epsilon\in\{0,1\}^t}
 F(x_1^{\epsilon_1},\ldots,x_t^{\epsilon_t})
 \ \ge\ (\mathbb EF)^{2^t}.
\]
At each stage square the previous expectation, condition on all currently sampled variables except the next unduplicated block, and apply Jensen to duplicate that block inside the product. Repeating \(t\) times proves the bound. This is the product-space box-norm inequality. [Gowers on the box norm and four-cycle counts](https://www.ams.org/bull/2017-54-01/S0273-0979-2016-01550-3/S0273-0979-2016-01550-3.pdf)

Since the chance of an equal pair of choices in any block is at most \(t2^{-s_0}\), some box has different choices in every block and every corner affordable at the same residue. Each block displacement \(v_i\) is then nonzero by physical injectivity, belongs to \(L\) by comparing two corners, and is a signed sum on at most \(s_0\) positions. Averaging the \(2^t\) energies around their physical center gives \(\sum_iq(v_i)/4\le E_0\). Some nonzero \(v_i\) has energy at most \(4E_0/t\). For noninjective cubes or other independent block laws the same proof works when the sum of the \(t\) collision probabilities for the **physical block payloads** is strictly below \(\alpha^{2^t}\). Many distinct histories concentrated on a single physical word cannot provide this step.

There is a window consequence at a prime residue. After a failed scan let \(\nu(b)\) be the unconditional mass of affordable cube points carrying label \(b\), and \(\zeta=\sum_b\nu(b)>0\). The bound is \(\max_b\nu(b)<\alpha\), for all the cubes to which the scan applies. For an affine image \(a b+c\) with uniform \(a\ne0,c\in\mathbb F_p\) and an interval of density \(\rho\), the admitted mass \(Z\) has mean \(\rho\zeta\). Distinct labels are negatively correlated under a random affine image, so
\[
       \operatorname{Var} Z\le \rho\sum_b\nu(b)^2
                      \le \rho\alpha\zeta,\qquad
       \Pr(Z<\rho\zeta/2)\le \frac{4\alpha}{\rho\zeta}.
\]
Thus for any \(T\) such proposed windows the probability that one fails this mass condition is at most \(4T\alpha/(\rho\zeta)\). Their choices need only have correct individual marginals; selection of the cheapest after seeing all prices is allowed. This is a next-window coverage guarantee on a fixed exposed cube. Pricing its joint conditional mass on an entire tree, or supplying such a cube of appreciable affordable mass at every remaining node, is a separate requirement. Equal residues in distinct unsynchronized child experiments do not meet the physical box hypothesis.

### A single exposed face at the usual caps

For an injective cube there is a stronger bound at \(E_0\le E\). Fix just one set of \(s_0\) axes and scan the \(3^{s_0}\) signed sums they generate. After failure, fix any setting of the outside coordinates and any residue. Distinct affordable physical words at that residue in the face differ by a scanned nonzero native sum, hence have pairwise squared distance greater than \(E\). Project orthogonally onto the span of the \(s_0\) axes. The common perpendicular component cancels, and the projected points have squared lengths at most \(E_0\) and unchanged pair distances. At \(E_0\le E/2\) they have strictly negative mutual inner products, so their number is at most \(s_0+1\). To see this, an affine dependence among \(s_0+2\) points equates positive weighted sums on disjoint nonempty sides. Their inner product would be both nonnegative and strictly negative. Thus every residue has unconditional affordable mass at most \((s_0+1)/2^{s_0}\), uniformly across outside settings. [Previously used ambient obtuse-set argument](MIDPOINT_FACET_SEARCH.md)

For \(E_0\in(E/2,2E)\) write \(\lambda=E/(2E_0)\). Sphere-lift a projected point \(z\) by appending \(\sqrt{E_0-q(z)}\) after Euclidean isometry. All lifted points now have length \(\sqrt{E_0}\) in dimension \(s_0+1\), and their distances have not decreased. In a spherical cap at normalized inner product at least \(\sqrt{1-\lambda}\), the points lie within distance \(\sqrt{E/2}\) of the cap pole scaled by \(\sqrt{E_0(1-\lambda)}\). The same obtuse-set argument bounds every such cap by \(s_0+2\) points. Its normalized measure is at least \(c_\lambda \lambda^{s_0/2}/(s_0+1)\) for fixed \(\lambda\). Indeed, for \(d=s_0\ge2\) the density of the first coordinate of a uniform unit vector in dimension \(d+1\) is proportional to \((1-z^2)^{(d-2)/2}\) with normalizer at least \(1/2\). Integrate from \(c=\sqrt{1-\lambda}\) to \(c+(1-c)/(2d)\), where \(1-z^2\ge\lambda(1-1/d)\). The one-dimensional case can be absorbed in \(c_\lambda\). Averaging over random poles bounds the size of the whole code by \(O_\lambda((s_0+1)^2\lambda^{-s_0/2})\). In particular the affordable mass in *any* one residue at \(E_0=E\) is \(O((s_0+1)^2 2^{-s_0/2})\). The scan supplies the needed pair-distance separation at the actual threshold, independently of the unknown global minimum.

### The edge test with error in the physical readings

There is a robust edge test for a physical cube that is only approximately affine. Let \(F\) be its word as a function of \(h\) fair switch signs. Suppose \(\mathbb E q(F)\le E_0\) and the best affine approximation in these signs has mean squared physical error at most \(\eta\). With \(x^{(i)}\) denoting a single sign flip, Walsh orthogonality in the original inner product gives
\[
 \frac1h\sum_i\mathbb E q(F(x)-F(x^{(i)}))
    =\frac4h\sum_T |T|q(\widehat F(T))
    \le\frac4h\big(E_0+(h-1)\eta\big).
\]
Indeed the affine residual consists of degrees at least two, of total squared mass at most \(\eta\). Any written affine fit with this error suffices. Let \(\gamma\) be the fraction of directed edges joining distinct physical words of the same residue. If \(\gamma E>4(E_0+(h-1)\eta)/h\), at least one of those differences is nonzero native with energy strictly less than \(E\). An input menu that contains every physical edge difference of the proposed face lets the algorithm test this implication before naming a residue or choosing a cube corner. When the scan fails it gives the reverse bound on \(\gamma\). For example, at \(h=8,E_0=E\), mean squared error below \(E/7\) suffices when all edges are nondegenerate and residue-preserving. Walsh coefficients of the **physical** words enter here. Orthogonality of scalar comparison masks on unrelated records does not give this bound. [Walsh expansions and Parseval](https://arxiv.org/abs/2105.10386)

### Bounded ambiguity on a single covered word

For the additive physical readout the exact-pair method also admits multiple histories per word. If one covered feasible word has at most \(J\) histories in the original unconditioned query, at most \(\lfloor\log_2 J\rfloor\) of its unequal pairs at any visited descendant can have zero physical displacement. Swapping any subset of those pairs yields distinct histories of that same word in the original query. Every other unequal pair has nonzero displacement, and the averaging argument on just these pairs forces at most three after a failed native scan. On this one covered word the algorithm may therefore use \(3+\lfloor\log_2J\rfloor\) exceptions per level in place of three. At height \(h\) this adds at most a factor \(m^{O(h\log(2J))}s^{O(h^2\log(2J))}\) to the displayed work bound. No multiplicity bound on the other admissible words is required. A known quasipolynomial ambiguity budget can be tried with the input hierarchy before the identity of its covered word is known.
