# Contracting physical prefixes after the light words are summed

Take any of the written half-ball mask banks. At a named scalar difference \(s\), the complete light-ball factor \(P_t(s)=N^{-1}\sum_{u\in U}e_p(ts\sigma(u))\) is one additive-character energy dynamic program. The squared product
\[
 k(s)=\prod_{j=1}^r|P_{t_j}(s)|^2
     =\mathbb E_{h\sim\nu}e_p(hs),\qquad
 h=\sum_jt_j(\sigma(u_j)-\sigma(v_j)),
\]
is positive definite, \(k(0)=1\), with independent uniform light words in its spectral law \(\nu\). There is no need to enumerate that law. Writing \(\chi_a(h)=e_p(ah)\), the expectation of a named character is \(k(a)\) and its Hermitian Gram entry against \(\chi_b\) is \(k(a-b)\). These two operations use the *whole* light radius and do not require a physical bilinear-phase tensor. [Mask and separation theorem](QUADRATIC_PHASE_ALLOCATION_TEST.md#three-ordinary-half-ball-responses-suffice)

## Local character lists and their observable discrepancies

Choose a bounded-height binary tree on the physical digits of the main word, of height \(H\). The grade \(e\) is ordinary squared energy. For each node \(v\) and grade \(e\le B\), obtain the physical count \(C_{v,e}\) by ordinary grade convolution. Define
\[
 F_{v,e}(h)=\sum_{x\in v,\ q(x)=e}\chi_{\sigma(x)}(h).
\]
These functions are only conceptual on large nodes. Choose an explicit positive list \(G_{v,e}=C_{v,e}\sum_{a}w_a\chi_a\) with nonnegative rational weights summing to one and support at most \(K\). Set empty grades to zero. The choices do not have to approximate all \(F_{v,e}\) individually. Let \(F_v,G_v\) be the generating polynomials with coefficients at their grades, working modulo \(z^{B+1}\). At a binary node \(v=L\sqcup R\) put \(D_v=G_LG_R-G_v\); at a leaf use \(D_v=F_v-G_v\). In particular, \(D_{v,e}\) is an explicitly written signed character list of size \(O((B+1)(K+1)^2)\), even when the subtree admits exponentially many physical keys. Its normalized version \(d_{v,e}=D_{v,e}/C_{v,e}\) is defined at nonempty grades. The positivity of the lists gives coefficientwise \(|F_{v,e}|,|G_{v,e}|\le C_{v,e}\) at every \(h\).

Possible lists can be acquired from the known provisional cloud \(G_LG_R\) in each grade. For example, normalize the provisional weights to one. The weighted covariance of its characters in \(L^2(\nu)\) has the same nonzero eigenvalues as the Gram matrix with entries \(\sqrt{w_aw_b}\,k(a-b)\). On the span of its leading \(d\) complex directions, keep the \(2d\) real and imaginary mean coordinates plus the mean squared residual norm as the \(2d+1\) real features. Carathéodory elimination gives at most \(2d+2\) original keys with convex weights preserving these features. The residual norm of the new mean and that of the old mean are each at most the square root of the tail trace. Thus the new mean differs by at most twice that square root in \(L^2(\nu)\). Selecting rational trial weights, normalizing, and recomputing the actual discrepancy with the named Gram entries yields a certified result without an assumption about an eigenvalue gap. Alternatively search all subsets of at most \(d\) in an affordable provisional cloud and fit the mean on their simplex. Any actual lists from any input rule may be used in the joint bound below. Its guarantee is a posteriori.

## A finite expansion and a positive error bound

The coefficientwise telescoping identity
\[
 F_v-G_v=D_v+(F_L-G_L)F_R+G_L(F_R-G_R)
\]
uses \(F_v=F_LF_R\) at an internal node. Iterating *on the single difference* expresses \(F_v\) as \(G_v\) plus one term for each candidate node \(u\) in the subtree: take \(D_u\) and the siblings along the path from \(v\) to \(u\), using \(G\) for siblings to the left and \(F\) for siblings to the right. There is no approximation in this identity.

Start with \(F_{\mathrm{root}}\). Resolve pending \(F\)-factors in left-to-right order by this formula. Compute each term that has no unresolved factor, selecting at most \(J\) discrepancies along that term. Stop immediately on the \((J+1)\)-st discrepancy, including when it would have completed the term. The discrepancies are on disjoint subtrees and appear in increasing physical order. A specified ordered antichain can occur on at most one stopped term: at a pending subtree take \(G\) if it precedes the next discrepancy, and otherwise that discrepancy determines the unique branch. The other factors of every stopped or completed term partition its outside sites into at most \(1+(J+1)H\) subtrees.

For a completed term and a grade assignment its integral against \(\nu\) is a finite weighted sum of named \(k(\sum a_i)\). To bound a stopped term with antichain \(A\), apply Cauchy–Schwarz to its discrepancy product, bounding all other normalized factors by one. For total grade \(E\le B\) define
\[
 U_J(E)=
 \sum_{\substack{A\text{ a tree antichain}\\ |A|=J+1}}
 \ \sum_{(e_u:u\in A)}
 C_{\mathrm{out}(A),\, E-\sum_u e_u}
 \left(\prod_{u\in A} C_{u,e_u}\right)
 \left(\mathbb E_\nu\left|\prod_{u\in A} d_{u,e_u}(h)\right|^2\right)^{1/2}.
\]
Omit empty or invalid grades. Here the outside count is on all physical sites outside the selected subtrees, with no hidden syndrome condition. It is obtained from the ordinary energy transfer. The joint squared norm is evaluated by expanding the \(J+1\) local short lists and their conjugates, using \(k\) on sums of their signed addresses. The total error of the completed-term answer to \(\sum_{x:q(x)=E} k(\sigma(x))\) is at most \(U_J(E)\). In particular, arbitrarily many subsequent discrepancies are already covered by the bounded, unexpanded genuine factors on each stopped term. There is no exponential tail term for their possible later expansions.

## One certificate for all prefixes

For a physical digit prefix in the tree's left-to-right leaf order, the remaining suffix consists of at most \(H+1\) intact tree subblocks. Each fixed digit contributes a unit phase, whose product is a single named character, and the selected prefix energy is subtracted in the remaining grade. Run the same left-to-right expansion on this forest. Every stopped antichain already occurs among those in the root bound. Outside-grade choices compatible with the prefix have at most the corresponding cardinality in \(C_{\mathrm{out}(A),E-\sum e_u}\). Thus **the same \(U_J(E)\) bounds the absolute error on every physical prefix**, even a prefix whose actual key distribution differs greatly from that at the root. For a single query one may use a tighter stopped-term bound by retaining the squared product of any explicitly named outside \(G\)-factors in its computed norm. The uniform root certificate simply bounds all such factors by one after normalization.

The cost of constructing \(U_J(E)\), all local lists for a written rule, and one prefix integral, besides the selection rule's own cost, is bounded by \((2+n(B+1)(K+1))^{O((J+1)(H+1))}\) named-kernel and arithmetic operations. The stop antichains and error-grade assignments account for \(n^{O(J+1)}(B+1)^{O(J+1)}\); a completed term enumerates the written lists and grades only on its present fringe. Taking \(H=O(\log n)\) and polylogarithmic \(J,\log K,\log(B+1)\) gives quasipolynomial time. Full-word count bit lengths and the logarithms of the term counts suffice for certified additive computations. For a square root near zero, carry the squared norm to the square of the desired absolute tolerance. Weighted lists must have affordable written bit heights.

For instance \(U_J(E)<1/8\), with the arithmetic error charged separately, suffices together with a three-mask bank of total foreign weight below \(1/4\) to recover exact native prefix counts by rounding. This application still needs a good bank; selecting only the banks with small measured \(U_J\) can change their leakage law. If a complete trial is repeated independently and checked for an affirmative physical witness, the relevant success event is the intersection of the price and leakage conditions. The residual criterion uses measurements after the complete auxiliary summation. It establishes no uniform upper bound on \(U_J\) on a dense prime input.

An exact-disjointness shortcut would be too strong over the scalar prime. With rational coefficients and sum zero, a nonzero character list after merging equal residues is nonzero at every nonzero \(h\): its degree-less-than-\(p\) coefficient polynomial could vanish there only if divisible by the prime cyclotomic polynomial. The measured small joint norms are numerical conditions, and exact list identities are a separate possibility.

## Fitting separate spectral windows from light-only transfers

The argument needs only \(|G_{v,e}(\xi)|\le C_{v,e}\), and integrals of short products involving the chosen functions. Here \(\xi\) denotes the tuple of all independent light words and \(h=h(\xi)\) its spectral value as above. Each main node can use a different finite label \(T_v(\xi)\), with no requirement that all labels be stored on one pass. For instance \(T_v\) can be a small modulus of an integer sum of per-digit functions of the light tuple, including a rounded linear angular reading, or a short tuple of such counters. For a specified collection of labels and a named shift \(a\), compute
\[
 \mathbb E_\xi\!\left[\chi_a(h(\xi))\prod_{v} {\bf1}_{T_v(\xi)=b_v}\right]
\]
by a light-only transfer keeping the requested counters and light energies. The character separates into additive per-digit phases. Equivalently sum the individual copies through their caps and join their counters. Charge the product of the ranges of the labels in this particular term. Exact label probabilities omit the character.

One explicit fitting rule uses a single bounded complex value \(g_{v,e}(T_v)\) on each bin. At a leaf set \(g_{v,e}(b)\) to the conditional mean of its normalized physical character sum given \(T_v=b\). At an internal node use the conditional mean of
\[
 \sum_{e_L+e_R=e}\frac{C_{L,e_L}C_{R,e_R}}{C_{v,e}}\,
                   g_{L,e_L}(T_L)g_{R,e_R}(T_R)
\]
given \(T_v=b\). Use any value in the unit disk on an empty bin. This program reads the joint law of only \(T_L,T_R,T_v\) at the internal fitting step. At a leaf it needs one label with a named character for each allowed digit. Each fitted value lies in the unit disk, and the exact normalized local difference has conditional mean zero given \(T_v\). Use \(G_{v,e}=C_{v,e}g_{v,e}(T_v)\) in the preceding expansion. Alternatively one can use separate convex character lists in the different bins. Either choice admits direct evaluation of a stopped squared norm or a completed-term mean by expanding a small number of bin tests and evaluating the displayed marked light integrals. The true unresolved \(F\)-factors are still bounded by their physical counts, regardless of how the bins depend on the light words.

The resulting algorithm builds all its trial coefficients from the actual input before selecting a physical prefix. It can try any written bank of window choices, charging that bank. With height \(O(\log n)\), polylogarithmic \(J\), and quasipolynomial cost for the resulting joint light-only counter products, both the certificate and each prefix price are quasipolynomial. This permits many distinct, node-specific spectral windows across the entire main tree. No term in the bound carries them all. Very small nonzero label probabilities have numerators at least one in the underlying finite light-tuple count, so their logarithmic reciprocal is bounded by the written light count bit length. Finite precision implementations may round the fitted values to complex rationals inside the unit disk and recompute the measured bounds for these actual choices. The telescoping certificate still applies even when the rounded innovations have a small conditional bias.

For conditionally chosen **rational convex character lists** there is also a finite exact test. In each realized triple of local bins, merge the signed rational coefficients at equal prime residues in \(D_{v,e}\). Call the node formally active when this vector is nonzero. At \(h=0\) the discrepancy is always zero by its zero coefficient sum. At \(h\ne0\) the prime cyclotomic polynomial shows that it vanishes precisely when the node is formally inactive. The latter check uses only the local bin values, the selected grades, and the written coefficient lists. It has no dependence on the numerical value of \(h\). If for every eligible antichain of size \(J+1\) and its grades there is no light tuple that makes all of its nodes formally active, every stopped term is zero. This sufficient condition can be tested by Boolean feasibility on the same light grade transfers with only the local label counters for those nodes and their children. Allowing \(h=0\) in the Boolean test can cause an unnecessary failure, but never a false success. In particular a realization may have arbitrarily many active nodes along a chain. This test makes no claim that an affordable list policy can force the required antichain condition for every input.
