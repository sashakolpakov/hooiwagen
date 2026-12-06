# A queried tree marginal and a sufficient test for the omitted subtrees

Consider the depth-\(h\) balanced allocation tree with \(m=2^h\) leaves. Each node \(v\) with word \(w\) splits its \(i\)-th digit into \(u_i,w_i-u_i\), with \(u_i\) an integer rounding of \(w_i/2\). An internal window tests \(A\sigma(u)+U_v\in I_v\) in \(\mathbb F_p\), using the written shifts and intervals. The original native root equation may be imposed as a named equality in addition to the windows. The bounds below distinguish a marginal on this actual tree from the assertion that every written window has been imposed. [Allocation and fixed-window definitions](NESTED_SHARED_WINDOW_COVERAGE.md)

## One marked branch with unrestricted neighbors

Here is an explicit normalized history transfer. Give the root a nonnegative grade-restricted law proportional to \(\prod_i a_i(f_i)\), with its normalization priced on the ordinary additive energy tape. Physical digit pins can be included. At every split use independent fair choices on odd digits and the unique choice on even digits. For a tuple of fixed Fourier characters at selected windows, compute a scalar message at each site. On a leaf the unrestricted message is one. At an internal node and site \(i\) the recurrence at incoming digit \(d\) is
\[
 Z_{v,i}(d)=\sum_{a} P_d(a)
      e_p(t_v A\omega^i a)\,
      Z_{v_L,i}(a)\,Z_{v_R,i}(d-a),
\]
where \(P_d\) is the stated rounding law and \(t_v=0\) on an unqueried node. The shift contributes the single known factor \(e_p(t_vU_v)\) for that node, outside the product over sites. Include a root character by a phase on its digit. Multiply the site messages on the grade tape and divide by the original root normalization. Every conditional message has modulus at most one and so does the result. The computation is polynomial in the written tree, \(n\), the digit ranges and the numerical grade budget. An entirely unrestricted subtree has message one. One queried leaf-energy range can also be priced: attach its character to the square of that leaf's digit, and use a cyclic modulus exceeding the maximum accumulated leaf energy. Simultaneous exact energy equalities work in the same way. Additional nonlocal physical constraints require their own transfer.

For a cyclic interval of length \(L\) in a group of order \(q\), the unnormalized character sum has absolute value at most \(L\) at zero and at most \(\min(L,q/(2|t|_q))\) elsewhere. A dyadic envelope has uniform mean \(O(1+\log q)\) and admits efficient importance sampling. An exact named equality has mean absolute Fourier multiplier one. Therefore a joint return on \(k\) selected AP windows, one exact root equality and any other priced exact additive equalities has additive error \(\epsilon\) with failure probability \(\zeta\) at
\[
 O\!\left(\epsilon^{-2}\log(2/\zeta)
                   \prod_{i=1}^k O(1+\log q_i)^2\right)
\]
bounded-transform evaluations. The same price applies to other evaluable bounded transfers. It concerns normalized amplitude or mass as specified by the transfer. Normalizing after an exponentially rare root event would require its own accuracy or conditional source. The elementary nonnegative fair-history law on known root inputs can also be sampled directly to additive error, even with all the tests. Neither operation provides relative accuracy on a rare complete history. [Dirichlet sampler and two-copy contraction](COINED_HALF_PACKET_JOIN.md#A-classical-price-for-the-joint-return-on-a-whole-interval)

In particular a root-to-leaf chain of intervals plus \(s\) additional queried nodes costs \(k\le h+s\) interval factors. Sibling messages in this assertion are unrestricted unless their restricted transforms have already been obtained at stated cost for the incoming characters and digits needed here. One may contract a paid, uniformly bounded restricted sibling message in place of the unrestricted one, provided its interface retains all correlations needed by the parent. For example, an aggregated subtree transform conditional on its *whole input word* cannot be multiplied as if it were a product of scalar site messages unless that factorization or another common transfer is supplied. Uniform clipped-message errors \(\eta_j\) in a unit-norm contraction tree accumulate by at most their sum for each named character, by telescoping. Multiply that error by the absolute Fourier envelopes when using a signed interval estimator.

## Completing omitted windows from one-node marginals

For a **nonnegative** law on full physical histories, let \(E\) include the exact root target, physical pins, and \(k\) committed intervals. Let \(G_v\) be each still-omitted window or leaf test. Set \(a=\Pr(E)\) and \(b_v=\Pr(E\cap G_v^c)\). On the actual common law,
\[
             \Pr(E\cap\bigcap_v G_v)\ \ge\ a-\sum_v b_v.             \tag{1}
\]
Every term uses at most one additional range and the same physical root. Thus a positive margin in (1) proves occupancy of the complete fixed tree at the declared confidence. For total margin \(\Delta\), price \(a\) and the \(m'\) omitted terms to absolute error below \(\Delta/(4(m'+1))\), with a simultaneous failure budget. The number \(m'\) of tested nodes is paid outside the interval exponent. If \(a\) is appreciable and the certificate fails because \(\sum b_v\) is large, a maximizing \(b_v\) names an omitted test violating at least its proportional share of this measured upper bound. Adding that test preserves all full solutions. Repeating the price pays for the number of simultaneously retained tests, which can grow beyond the height.

The union bound can be applied to boundaries instead of completed histories. Suppose a partial skeleton carries the actual shared physical boundary data. At each disjoint unresolved subtree \(j\) assume a paid function \(g_j\ge1\) on boundary records for which the subtree has no permitted completion, with \(g_j\ge0\) elsewhere. It suffices that \(\Pr(E)>\sum_j\mathbb E[1_E g_j]\). Some reached skeleton then has an actual extension in every subtree. Independent gluing is valid if the boundary contains all shared data and there are no further cross-subtree conditions. For an algorithmic witness one must locate such a skeleton and fill its subtrees. For instance with a positive lower bound on the success of unconditioned skeleton proposals and an efficient verified fill procedure at each tested boundary, sampling and verified restarts give a priced construction. Alternatively, recompute (1) or another sufficient certificate on proposed pins. If every reached proper pin window has a detectable positive successor certificate at the published precision and price, commit a successor; at a complete history verify the original problem. The initial positivity of (1) alone does not ensure that all successor *union bounds* stay positive at an inverse-quasipolynomial scale. Algebraic additivity guarantees a positive signed successor when the same signed certificate is held fixed, but its numerical margin may shrink.

## Signed amplitudes and disturbance estimates

Signed one-failure amplitudes cannot simply replace the terms \(b_v\) in (1). Three records with two failure bits \(10,01,11\) and amplitudes \(1,1,-1\) have total amplitude one. The sum on each single failure is zero and no record passes both tests. Scaling all entries by a constant gives the same example at bounded total variation. It also defeats squaring the two individual postselected failure amplitudes. A priced dominating nonnegative path law can instead bound the absolute mass removed, with its actual normalization included.

A stronger estimate is available when the guards are literal orthogonal projections along a common unitary implementation. Move them into the interaction picture of the unguarded circuit. Write them \(P_1,\ldots,P_t\), let the unguarded input be a unit vector \(\psi\), and set \(q_j=\|(I-P_j)\psi\|^2\). Then
\[
                 \|\psi-P_t\cdots P_1\psi\|^2\le \sum_jq_j.          \tag{2}
\]
Indeed set \(\psi_0=\psi,\ \psi_j=P_j\psi_{j-1}\), \(d_j=\psi_{j-1}-\psi_j\) and \(L=1-\|\psi_t\|^2=\sum_j\|d_j\|^2\). Since \(d_j=(I-P_j)d_j\),
\[
 1-\operatorname{Re}\langle\psi,\psi_t\rangle
 \le\sum_j\sqrt{q_j}\|d_j\|\le\sqrt{L\sum_j q_j}.
\]
Subtracting \(L\) from twice this inequality gives (2) and also \(L\le4\sum_j q_j\). A final contracted detector with baseline success probability \(a\) therefore has full-guard success probability at least \((\sqrt a-\sqrt{\sum q_j})_+^2\). A common unitary dilation may retain flags of previously committed tests and read them in that final detector. The \(q_j\) must be genuine individual premeasurement losses on that common unguarded circuit. They are not squared amplitudes after postselecting the terminal outcome.

The two-copy bounded-character formula prices such a \(q_j\) when the relevant prefix really implements the measurement on a live additive register and has a bounded transform evaluator. Many balanced split histories with the same terminal physical root need not retain their internal words in that register. Attaching a new path register and measuring it may destroy interference present in the proposed baseline. A price for a classical-history single marginal alone does not establish a quantum implementation of the projection in (2).

## Recursive price for every window on an additive join tree

There is a depth bound when the incoming data admit a local contraction. Let the entire restricted transform on a node be \(F_v(t)\). For independent additive child sources, a sum of the child scores in the parent, and a restriction \(A r_L+U_v\in I_v\) on the left score, Fourier inversion gives
\[
 F_v(t)=F_R(t)\sum_k d_{v,k}\chi_k(U_v)F_L(t+Ak),\qquad
 d_{v,k}=|G|^{-1}\sum_{x\in I_v}\overline{\chi_k(x)}.               \tag{3}
\]
Here the displayed scalar convention is for the cyclic score group. A homomorphism to a cyclic reading shifts the incoming character by its pullback. Additional additive marks on child scores are allowed. The dyadic frequency proposal \(P_v\) above gives \(|d_{v,k}|/P_v(k)\le S=O(1+\log |G|)\). A named root equality uses one further uniform character with weight of modulus one.

More generally, suppose every node at every queried incoming handle has a formula
\[
 F_v(b)=\mathbb E[W F_L(b_L)F_R(b_R)],\qquad |W|\le S,\quad S\ge1 .
\]
Generating the local proposal, both child handles and \(W\) must have a stated cost. This includes an additional local signed interface with total importance bound \(\Lambda\), at \(S=O(\Lambda(1+\log |G|))\) for one interval per node. Suppose first that the *restricted* transforms satisfy \(|F_v(b)|\le1\) at all nodes and handles on the fixed instance. This holds for characteristic transforms of positive subprobability laws. Start at leaves with unbiased evaluators of second moment at most two. At each internal node average \(q=\lceil4S^2\rceil\) independent proposals. For *each* proposal make two fresh independent recursive estimates of its child values and multiply by its sampled weight. The estimate \(X_v\) is unbiased. If the child second moments are at most two, the single-proposal value \(Y\) has \(\mathbb E|Y|^2\le4S^2\). Hence
\[
 \mathbb E|X_v|^2
 =|F_v|^2+q^{-1}(\mathbb E|Y|^2-|F_v|^2)\le2 .                   \tag{4}
\]
All randomness here is estimator randomness with the same fixed input. Reusing a child's random estimate across several proposals requires a separate covariance bound. At depth \(h\), median-of-means for the real and imaginary parts costs
\[
 O\big(\epsilon^{-2}\log(2/\zeta)(2q)^{h+1}\big)
\]
local operations to reach additive error \(\epsilon\) with failure probability \(\zeta\). This price includes *every* written node window. A bounded deterministic leaf evaluator suffices. With bounded leaves and elementary weights approximated numerically, each sample is an average of monomials of at most \(2m-1\) bounded local factors for \(m\) leaves. Perturbing each factor by \(\eta\le1\) incurs absolute error at most \((2m-1)\eta(S+1)^{2m-2}\) when leaf factors are at most one. Thus polynomial bit precision in the tree size and \(\log(1/\epsilon)\) suffices; sampling approximations may instead charge their total variation over the stated number of proposals. Other local numerical solvers and random leaf estimators must charge their own precision. When known local envelopes \(B_v\) replace one, apply (4) to \(F_v/B_v\), paying the local factor \(B_L B_R/B_v\) in its importance bound and requiring root accuracy \(\epsilon/B_{\rm root}\).

## Independent random shifts on signed additive trees

For the particular convolution (3), a weaker bound suffices if the shifts are drawn independently uniformly at all internal nodes. Condition on the common multiplier and prescribed input data, which must be independent of those shifts. Suppose the leaf transforms have modulus at most one. At each predetermined incoming character \(t\), conditional orthogonality in \(U_v\) kills the off-diagonal terms \(k\ne k'\) in the square of (3). The two child shift families are independent. By induction using \(\sum_k |d_{v,k}|^2=|I_v|/|G|\),
\[
 \mathbb E_U |F_v^U(t)|^2
 \le \prod_{w\text{ internal in the subtree at }v}|I_w|/|G|\le1.  \tag{5}
\]
This permits signed leaf sources with bounded transforms even when a particular restricted transform on a particular shift instance exceeds one.

Run the preceding estimator with the given shifts retained at every recursion and every root repetition. Conditional on those shifts, each estimate remains unbiased. Average its conditional variance formula over the shifts. For one proposal at a fixed incoming character its child handles depend on the proposed frequency, independently of the child shifts. Their estimators are independent under their disjoint shift families and their fresh calculation seeds. Consequently their averaged second moments multiply, the single proposal has second moment at most \(4S^2\), and (4) averaged over shifts follows from (5). With \(K\) independent root estimates made at the *same* random shift instance,
\[
 \mathbb E_{U,\xi}\left|K^{-1}\sum_{i=1}^K X_{\rm root}^{U,\xi_i}
                 -F_{\rm root}^U(t)\right|^2\le2/K .                \tag{6}
\]
This controls the quenched answer for a jointly random instance and calculation. For failure probability \(\zeta\) at absolute tolerance \(\epsilon\), \(K=\lceil2/(\zeta\epsilon^2)\rceil\) suffices. A finite declared menu of probes can use a union bound. A probe selected using these same shifts may need control of the whole menu; the pointwise estimate (5) does not give a uniform bound over adaptive probes. Multiple copies reusing the same shifts need their own joint calculation or a suitable higher-moment estimate. Formula (5) also quantifies why the success of a binary occupancy test can be much harder than an absolute-amplitude estimate when many interval densities are small.

The physical site recurrence at the beginning of this note is a bounded evaluator for one *whole tuple of fixed characters*. That property alone does not furnish the child-local factorization (3). A balanced physical split couples the full child words through coordinate rounding, and a parent's Euclidean grade includes their cross term. When a complete parent word is already in the handle and its split law can be sampled, a positive full-history probability is obtained directly by recursive sampling, including every guard. For an input-samplable root law, a certified unconditional success margin \(\Delta\) then yields a verified sample with expected \(1/\Delta\) trials. On marginalized or signed physical inputs one must either exhibit the local interfaces in (3)–(4) or apply the one-branch marginal and positivity tests above. An additive approximation to a normalized amplitude does not decide exact emptiness without a lower gap.

The small-signal side of (5) also applies directly to a single global bounded character evaluator, even if it has no child-local interfaces. Condition on the common multiplier. Suppose \(C(k_1,\ldots,k_t)\) is the transform before the independent shifts are drawn, possibly already containing the exact root test and a fixed distinguisher, with \(|C|\le1\). The fully restricted amplitude is the Fourier sum of \(C(k)\prod_{v} d_{v,k_v}\chi_{k_v}(U_v)\). Parseval in the joint shift tuple gives its exact mean square as \(\sum_k |C(k)|^2\prod_v|d_{v,k_v}|^2\le\prod_v\rho_v\), where \(\rho_v=|I_v|/|G|\). In particular the chance of an amplitude above \(\eta\) in absolute value is at most \(\eta^{-2}\prod_v\rho_v\). A bank of \(N\) probes fixed independently of the shifts costs just a union factor \(N\) in this inequality. Occupancy of a representation and a detectable normalized marked amplitude can therefore behave differently on the very same input-chosen schedule. Probe banks fitted to the shifts on a larger domain, or a changed conditional state preparation, need their own price.

## A local quantum join with the physical balancing rule retained

Let \(D(f)=2^{\nu(f)}\) count the balanced digit splits of the word \(f\). Use large enough finite digit registers to hold every represented sum. The isometry
\[
 V|f\rangle=D(f)^{-1/2}\sum_{u+v=f,\ |u_i-v_i|\le1\ \forall i}|u,v\rangle
\]
has an explicit inverse on its image. First compute the sum into a register, mark coordinatewise legality, and encode which child received the ceiling at each odd coordinate. Apply Hadamard at those odd coordinates and test for the all-zero bit string. The other garbage can be reversibly erased from the retained sum and choices. Distinct sums have disjoint split supports.

At a node with normalized physical child states \(a(u),b(v)\), impose a diagonal pair filter \(P\) that may test the prime window, the actual parent Euclidean energy, and any other cheaply evaluated local condition. The heralded parent amplitude is
\[
 z(f)=D(f)^{-1/2}\sum_{u+v=f,\ |u_i-v_i|\le1}P(u,v)a(u)b(v),\qquad
 q_v=\sum_f|z(f)|^2 .                                                \tag{7}
\]
Heralding both the filter and the inverse split test produces exactly \(z/\sqrt{q_v}\) when \(q_v>0\). Thus the actual physical child compatibility can be imposed by a local circuit even when its *classical scalar* interface would be expensive. If \(q_v\ge\eta_j>0\) for every needed node on level \(j\), new child preparations and local retries until success have expected total work at most
\(2^{O(h)}\prod_j\eta_j^{-1}\) times the maximum local or leaf cost. Indeed one attempt costs the sum of the two independent child preparations and the local checks. The expected number of attempts is \(1/q_v\), with preceding failures discarded. The root can include exact nonzero native membership in its filter. Alternatively a separately verified root event of probability \(p_*\) costs a further expected factor \(1/p_*\). Finite positive leaf amplitudes ensure an admitted history contributes positively to its root amplitude, but give no lower bound of the required size on these sampled probabilities.

There are two checkable limits on this use of the physical Hadamards. Write \(N_P(f)\) for the number of splits of \(f\) that pass the filter. The rows of \(V^*P\) have disjoint supports and squared norms \(N_P(f)/D(f)\). Hence its whole operator norm squared is exactly \(\max_f N_P(f)/D(f)\) on the retained parent range. Moreover, if the two child states use their descendant shifts and the shared multiplier but are independent of the fresh shift \(U_v\), then
\(q_v\le\|P(a\otimes b)\|^2\) and \(\mathbb E_{U_v}q_v\le|I_v|/p\). A typical independently shifted narrow interval therefore has a small success ceiling even if the *number* of its balanced representations for a minimum is large. Preparing the children conditional on the incoming interval, or writing the shift coherently from the existing physical score, changes this inequality's premise. Those are substantive places where an input-dependent source could improve (7). For a coherent procedure to transport a shift sampled from a walk, including its state-dependent error test, see [moving sampled windows](COHERENTLY_SHIFTED_PRIME_WINDOWS.md).

## What a retained Hadamard window reveals about a split

Fix a parent \(f\). For a balanced left choice \(u\) write \(x_u=A\sigma(u)\). A window of length \(L\) has the state-drawn shift register \(|S_u\rangle=L^{-1/2}\sum_{s\in x_u-I}|s\rangle\). After writing this shift, the inverse balanced Hadamard maps each physical split to \(|S_u\rangle/\sqrt{D(f)}\) at output \(f\). Its squared operator norm on that fiber is exactly
\[
 {\lambda_{\max}(K_f)\over D(f)},\qquad
 K_{u,u'}={|I\cap(I+x_u-x_{u'})|\over L}.                         \tag{8}
\]
This norm bound also holds with arbitrary entangled spectator registers. At a true coefficient minimum each left residue occurs at most twice by the balanced-split difference argument. For uniformly chosen \(A\in\mathbb F_p^\times\) and any pair with different residues the difference of the readings is uniform nonzero. The mean over nonzero shifts of the overlap fraction in (8) is \((L-1)/(p-1)\le L/p\), and the squared overlap is at most the overlap. Thus
\[
 \mathbb E_A{\operatorname{tr}K_f^2\over D(f)^2}\le {2\over D(f)}+{L\over p},
 \qquad
 \mathbb E_A{\lambda_{\max}(K_f)\over D(f)}
 \le\sqrt{2/D(f)+L/p}.
\]
The bounds concern one fixed minimum and uniform multiplier even when the incoming amplitudes depend on it. They do not sum for free over an unknown family of minimizers. Reading the exact shift in its Fourier basis has a different effect. The outcome has the known squared interval Fourier law, independently of the reading, and contributes a known character of \(x_u\) up to a global phase. When the physical split is still present, correcting that character exactly restores the untagged split state.

One can retain just a coarse label and erase the fine shift. Partition the shifts into bins \(C_j\) and set \(p_j(u)=|C_j\cap(x_u-I)|/L\). Compute \(j\) on the shift register, then, controlled by \(u,j\), undo preparation of the uniform shift in that intersection. This produces the unit tag \(t(u)=\sum_j\sqrt{p_j(u)}|j\rangle\). Consecutive cyclic bins admit interval counting and rank/unrank in polynomial bit time. Measuring \(j\) implies the genuine window \(x_u\in I+C_j\). Among coherent tags with those prescribed classical outcome probabilities this construction gives the largest possible pairwise overlaps simultaneously. Indeed for any recording states \(t_u\) and readout effects \(M_j\) summing to the identity,
\[
 |\langle t_{u'},t_u\rangle|
 \le\sum_j\|M_j^{1/2}t_{u'}\|\,\|M_j^{1/2}t_u\|
 =\sum_j\sqrt{p_j(u')p_j(u)} .
\]
The positive construction attains equality. Nonnegative entrywise dominance also bounds the operator norm of any other recorded fiber by this one, using the componentwise absolute value of a trial vector in the Rayleigh quotient.

More generally suppose \(a_r\ge0\) are all original history amplitudes meeting at a chosen physical output, with the successful erase operation linear in these amplitudes. Retain one positive unit tag \(t(r)\) with at most \(J\) outcomes throughout that final summation. Its squared output mass is at least
\[
 \left\|\sum_r a_r t(r)\right\|_2^2
 \ge J^{-1}\left(\sum_r a_r\|t(r)\|_1\right)^2
 \ge J^{-1}\left(\sum_r a_r\right)^2 .                             \tag{9}
\]
Hence a single coarse report can be measured jointly with the physical answer, charging its number of outcomes once. This guarantee needs constructive interference on the measured output, or an independently priced substitute for it.

For example, on a *written coherent physical history*, mark a single additive checksum in a group of size \(J\) of the independent window shifts over the whole tree. For each node and supplied physical reading compute the counts of admissible shifts giving each local checksum symbol. For ordinary cyclic bins or residues these are integer interval counts. Convolve their histograms on the group by a dynamic program in \(O(mJ^2)\) arithmetic operations with \(O(m\log p)\)-bit counts. Conditional on the checksum, the same prefix/suffix counts rank and unrank the shift tuples, including the choices within a symbol class. They therefore erase all the fine shift addresses and produce the positive unit tag of that *one* checksum. A direct preparation from the computed checksum probabilities is equivalent. This construction assumes that the simultaneous physical history is accessible before its coherent erasure. Producing those histories at a particular earlier cost or reporting all individual shifts would require further work. A checksum of all shifts also need not identify a narrow interval at any one node.

## One streaming report with arbitrary interfering amplitudes

There is a different encoding with a uniform guarantee for signed and complex histories. Write \(K_j\) for the successful linear maps giving the reported outcomes \(j\), and \(U\) for the unmarked calculation. It suffices that \(\sum_{j=1}^J K_j=U\). For every physical output event represented by an orthogonal projector \(E\),
\[
 \sum_{j=1}^J\|E K_j\psi\|^2\ \ge\ J^{-1}\|EU\psi\|^2 .        \tag{10}
\]
This follows by vector Cauchy–Schwarz after summing the amplitudes. A known physical output word compatible with at most \(d\) outcomes incurs only \(1/d\) for its own squared amplitude. Thus the number of possible labels on unrelated output words need not enter this estimate. If all histories use the same label for each measured word, the word probabilities are preserved exactly.

For an arbitrary history-dependent probability vector \(p_j(r)\), tag preparation, copying the label and reversing the tag preparation on its first register gives the clean-flag amplitude \(p_j(r)\). The amplitudes sum to one on each history, which proves the premise of (10), with unsuccessful work flags discarded. The distribution after that herald can differ from the prescribed classical law. Its reports retain the same feasibility implication.

For additive reports the implementation can stream a single \(J\)-element group register through all checkpoints, with no need to store their physical histories simultaneously. Initialize it in the uniform character superposition. At checkpoint \(v\) with current physical reading \(x\), apply the scalar
\[
              c_v(k,x)=\sum_j p_v(j\mid x)\chi_k(j)
\]
on the clean work flag for character \(k\). One may prepare the local probability law, apply its character and unprepare; the cost of this operation is charged. When a local report is deterministic this is just a controlled phase, without work postselection. After the inverse character transform, the successful path amplitude at a global label equals the probability of that checksum under the local report laws along this path. Summing over its labels gives one. Equivalently, the trivial-character arm runs the original unmarked circuit exactly. Hence (10) pays one factor \(J\) over the whole sequence. It includes all local heralds and requires the local tests to act while the corresponding readings are accessible. The circuit may use arbitrary intervening linear or unitary segments that are common to the contributing histories. No method for preparing an originally rare signal is implicit in (10).

A particularly direct deterministic report stores the index of the **first failed window** in an ordered sequence of \(m\) checkpoints, with zero for complete success. At step \(v=1,\ldots,m\), on failure swap report labels \(0\) and \(v\); on success take the identity. Label \(v\) is unoccupied before that step, so the reversible operation implements precisely the intended first-failure update and freezes every earlier nonzero outcome. In the path expansion this is a partition into \(m+1\) mutually exclusive records; their linear maps sum to the original map. For any final detector with original probability \(P\), reading the detector and a genuine first-failure report has joint success probability at least \(P/(m+1)\). More quantitatively, if the jointly measured all-pass mass is less than \(P/(2(m+1))\), the sum of the failing masses is at least \(P/(2(m+1))\), so at least one named first failure has joint mass at least \(P/(2m(m+1))\). Each such outcome certifies that its preceding windows passed on every contributing history, and the tested window failed. Splitting the failure reports into predeclared bins costs the resulting report count in (10). This can select a violated window without knowing the physical minimum when an independently detectable, input-prepared original event already has appreciable mass. It does not force the all-pass outcome or increase the original signal. It also does not turn a record index into a full physical history.

## Fourier cost of the one-shot expansion

On formal leaf labels in \(\mathbb F_p^m\) the map to the root sum and the left-child sum at every internal node is invertible: each parent sum and its left sum determine its right sum. Independent fixed interval tests on these coordinates consequently have **product** Fourier \(L^1\) norm on the ambient group. For \(L=(p-1)/2\), the geometric sum at odd \(1\le k\le p/2\) has numerator \(|\cos(\pi k/(2p))|\ge1/\sqrt2\) and denominator at most \(\pi k/p\), hence normalized Fourier \(L^1\) norm \(\Omega(\log p)\). With \(m-1\) such intervals the full norm is \(\Omega(\log p)^{m-1}\). The balanced physical histories occupy a restricted domain; this computation neither asserts that they realize arbitrary formal leaf labels nor rules out a smaller decomposition restricted to their support. It rules out an automatic depth-only saving from the laminar index set in the absolute Fourier expansion. Averaging independent shifts of unqueried windows is a different operation: for each one history it replaces each such test by its interval density, and cannot certify the corresponding fixed-shift tests.
