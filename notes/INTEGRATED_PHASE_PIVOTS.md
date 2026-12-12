# Choosing pivots after summing the light words

Let \(P_t(s)=|U|^{-1}\sum_{u\in U}e_p(ts\sigma(u))\). Fuse the *unsquared* responses of a fixed bank into \(\kappa(s)=\prod_{j=1}^r P_{t_j}(s)\). This is the characteristic function of \(\nu\), the law of \(\sum_j t_j\sigma(u_j)\) for independent uniform light words. At any named \(s\), computing \(\kappa(s)\) costs \(r\) ordinary additive-character grade transfers. In \(L^2(\nu)\) write \(v_s(h)=e_p(sh)\), using the Hermitian inner product conjugate-linear in its first argument. All these vectors have norm one, with \(\langle v_s,v_t\rangle=\kappa(t-s)\). Only named values of this integrated kernel are used below. [Half-ball mask proof](QUADRATIC_PHASE_ALLOCATION_TEST.md)

Suppose the physical word has an unambiguous tree representation of height \(h\), with additive prime scores and finitely many attained local transitions. On each fixed transition the two children are independent. Count each physical word once. Energy grades, windows and imposed tests that define the intended source are included in its states. For each incoming shift \(c\) and this transition, choose up to \(k\) pivot residues \(q_i\), and a positive rational regularizer \(\lambda\). The desired function on the pair with child scores \(a,b\) is \(\kappa(c+a+b)\). The pivots may vary by transition, node and incoming shift. They can be tested and renewed from the input.

## A projected scalar with a two-sided error estimate

Set \(\Phi e_i=v_{q_i}\), \(G=\Phi^\dagger\Phi\), \(M=(G+\lambda I)^{-1}\), \(P=\Phi M\Phi^\dagger\). Then \(0\preceq P\preceq I\), including when the Gram is singular. Define the two exact feature columns \(u=\Phi^\dagger v_{c+a}\), \(v=\Phi^\dagger v_{-b}\). These consist of \(\kappa(c-q_i+a)\) and \(\overline{\kappa(q_i+b)}\), respectively. The scalar splits into \(v^\dagger M u\) and the residual
\[
 \big\langle (I-P)^{1/2}v_{-b},(I-P)^{1/2}v_{c+a}\big\rangle .
\]
Thus its residual squared is at most \((1-\|u\|_M^2)(1-\|v\|_M^2)\), where \(\|z\|_M^2=z^\dagger Mz\). This bound exploits good representation on either side of the *same* transition.

Compute approximate child feature columns \(\tilde u,\tilde v\) recursively at these named shifts. At a leaf the score is named, so use its integrated kernel directly. Each scalar child approximation comes with a nonnegative pointwise upper budget on its squared error. Sum the \(k\) left error budgets and divide by \(\lambda\) to define \(e_A\), and use the analogous \(e_B\) on the right. These bound \(\|\tilde u-u\|_M^2,\|\tilde v-v\|_M^2\) because \(\|M\|_{\rm op}\le1/\lambda\). Put \(t_A=\|\tilde u\|_M^2\), \(t_B=\|\tilde v\|_M^2\).

Take \(0<\gamma_A,\gamma_B\le1\), fixed for the transition and its shifts. Young's inequality gives the nonnegative upper bound
\[
 1-\|u\|_M^2\le d_A=1-(1-\gamma_A)t_A+e_A/\gamma_A .
\]
Define \(d_B\) likewise. If a child feature is exact, use \(d=1-t\) on that side. The retained scalar is the bilinear expression \(\tilde v^\dagger M\tilde u\). A pointwise upper budget for its squared error is
\[
       E(a,b)=3\big[d_A(a)d_B(b)+e_A(a)+t_A(a)e_B(b)\big].            \tag{1}
\]
Indeed the scalar difference has absolute value at most \(\sqrt{d_A d_B}+\sqrt{e_A}+\sqrt{t_A e_B}\), by the residual identity, \(\|v\|_M\le1\), and Cauchy–Schwarz. Interchanging the roles gives another valid budget. A rule can choose one orientation before imposing any additional physical prefix pins. All estimates are valid in exact arithmetic. Bounded leaf evaluation errors can be included as leaf budgets.

## Price all prefixes with the same pivots

The sum of (1) is computable on the actual physical tree. Every displayed product uses factors on different children. The sums of \(d_A,e_A,t_A\) require only counts, sums of child error budgets, and first and second mixed moments of the retained child scalar outputs. For each state, store the vector of retained functions for the shifts queried at that state. Each component on a transition is bilinear in the two corresponding child vectors, allowing conjugation. Counts and all moments through degree two, including mixed and conjugated moments, propagate by products between children. The recurrence for the error uses no higher moment of an error budget. Cubic moments of the retained scalar can be propagated in the same way if integer rounding is wanted.

If each node has at most \(W\) possible transitions, the number of incoming shift contexts for a node is at most \((1+2kW)^h\) per initial root shift, even when its dictionaries differ from its siblings'. All simultaneous fixed-degree moments cost a fixed power of the number of contexts. This is quasipolynomial for \(h=O(\log n)\) and quasipolynomial \(k,W\), including ordinary costs of the written states, light DPs and precision. Matrices of size zero give zero retained scalar. The bounds assume \(\log(1/\lambda),\log(1/\gamma)\), pivot heights and local input bit lengths are affordable. Work with certified approximations to the named kernels and positive regularized inverses. For explicit roundoff costs, compute all finite arithmetic expressions with interval enclosures, including upper budgets and the retained polynomial sums. The regularized inverse has norm at most \(1/\lambda\). Bounds obtained by expanding products across the finite tree give polynomial precision in the node count, the logarithms of the context count and of \(1/\lambda,1/\gamma\), leaf bit bounds and the requested absolute precision bits. In particular a product uses one factor from each child, while the polynomial degree in leaf values and budgets grows at most linearly in the subtree size for each fixed retained moment order. A decision at a numerical threshold needs its stated safety margin.

Keep dictionaries and all budget parameters fixed during prefix readout. Then the root budget on any pinned prefix is the sum of the very same nonnegative pointwise \(E\) over its own words. At a fixed depth these sums add to the root budget \(E_*\). This permits an output-sensitive use even if a uniform pointwise approximation is unaffordable.

On the event that total foreign \(\sum|\kappa|^2<1/256\), let \(I\) be the native indicator. Then \(\|\kappa-I\|_2<1/16\) on the entire physical source. The usual three-mask estimate achieves this event with probability at least \(3/4\) if \(N>1024(2n+1)^3\); otherwise the ordinary ambient ball can be enumerated in polynomial size. If a queried prefix has budget below \(1/256\), its retained real scalar \(T\) has \(\|T-I\|_2<1/8\) there. For \(H(t)=3t^2-2t^3\), the integer count is the nearest integer to \(\sum H(T)\) since \(|H(t)-b|\le(3+2|t-b|)|t-b|^2\) at \(b=0,1\). Branch above the budget threshold and verify the original word at leaves. There are at most \(256E_*\) heavy prefixes per digit depth. This is a post-integration prefix price. If a method selects only banks that pass the budget test, any randomized success theorem must charge its intersection with the low-leakage event.

## Discover a further attained pivot

To choose a pivot on a side, use the lower bound
\[
 1-\|u\|_M^2\ \ge\ 1-(1+\gamma)t_A-(1+1/\gamma)e_A .
\]
It follows by applying Young's inequality to \(\|u\|_M\le \|\tilde u\|_M+\sqrt{e_A}\). Its sum over any physical prefix is priced by the same child tables. If the sum after subtracting a threshold \(\theta>0\) per record is provably positive, recursive positive-prefix descent finds an actual left record with \(1-\|u\|_M^2>\theta\). Its score \(a\) is now known, so check directly with the integrated Gram and insert \(q=c+a\). On the other side use \(q=-b\). No minimizing word or supplied residue is needed.

Each accepted insertion multiplies \(\det(I+G/\lambda)\) by \(1+(1-\|u\|_M^2)/\lambda\), by the Schur complement. For example, if all the attained pivot vectors lie within distance \(\delta\) of an unknown \(d\)-dimensional subspace and there are \(m\) insertions with the same \(\lambda\), then
\[
 m\log(1+\theta/\lambda)
 \le d\log(1+m/\lambda)+m\delta^2/\lambda
\]
for an initially empty dictionary. Split the Gram into its orthogonal projection and residual, use its trace at most \(m\) on the first part and at most \(m\delta^2\) on the second, and bound \(\log\det(I+A)\le\operatorname{tr}A\) on the latter after whitening. This prices insertions on each context with a positive gap in this inequality. Recomputations, alternate contexts and candidate searches must be counted. Absence of a positive lower pivot test does not establish a small upper error budget. No all-input bound on the remaining budgets or insertions has been shown.

There is a cut on a failed *normalized* joint estimate. Denote uniform averages on the two fixed nonempty child families by bars, and set \(\gamma_A=\gamma_B=\eta\le1/8\). If \(\bar e_A,\bar e_B\le\eta^2\), Minkowski gives \(\bar t_i\le(1+\eta)^2\) on either side. We have \(\bar d_i\le1+\eta\) and \(\bar d_i-\bar l_i\le5\eta\), where \(l_i=1-(1+\eta)t_i-(1+1/\eta)e_i\) is the lower pivot test. Indeed this difference is \(2\eta\bar t_i+(1+2/\eta)\bar e_i\). Consequently if the mean of the computed budget (1) on the attained rectangle exceeds
\[
         3\big[(\theta+5\eta)(1+\eta)+(1+(1+\eta)^2)\eta^2\big],
\]
both \(\bar l_A\) and \(\bar l_B\) exceed \(\theta\). Each side can then acquire an actual pivot by positive descent, and either verified new pivot gives the determinant increase above. If a normalized inherited error exceeds \(\eta^2\), the construction names the side and its priced descendant errors instead. This alternative uses no estimate of the true joint oscillatory sum. To reach an absolute-error target on a large rectangle, the required \(\theta,\eta\) can be very small. The displayed per-dictionary potential gives no uniform bound across all such renewals.

## Compiling a different favorable child at every junction

There is a hereditary sufficient condition with no supplied subspaces and no prescribed choice of the favorable side. Build from the leaves upward. At a transition try a left-anchored dictionary and a right-anchored dictionary as separate trials. For the left trial take \(q_i=c+p_i\) where the \(p_i\) are obtained from actual left scores. Its Gram and its own-side feature entries \(\kappa(a-p_i)\) are independent of \(c\). For the right trial use \(q_i=-p_i\) with the \(p_i\) actual right scores. Its own-side features are conjugates of \(\kappa(b-p_i)\) and are again independent of \(c\). Thus selecting the side and its pivots can be done once per attained transition, before any ancestor is priced. Adding a shift to all character indices is unitary multiplication in \(L^2(\nu)\), and negation is conjugation, so both preserve distances to a corresponding subspace.

At level \(j\) from the root take a desired **mean** squared-error budget \(\varepsilon_j\le1\), \(\theta=\lambda=\varepsilon_j/32\), and \(\eta=\theta/16\). Assume the compiled children deliver their mean budgets \(\varepsilon_{j+1}\) at *every* incoming shift. For a trial of at most \(m_j\) pivots require \(m_j\varepsilon_{j+1}/\lambda\le\eta^2\). This gives \(\bar e_A,\bar e_B\le\eta^2\), regardless of \(c\). If the own-side upper deficit is at most \(3\theta\), (1) has mean at most \(\varepsilon_j\) for every \(c\). Otherwise the own-side lower test finds an actual pivot, by the estimate \(\bar d-\bar l\le5\eta\). For precision, \(\bar d\le3\theta\) and \(\bar d>2\theta\) afford an overlap for the two actions. In the latter case one may search by the maximum *conditional mean* of \(l\) under successive digit pins. Named shifted child models and their parameters remain fixed on the entire search. An additive error \(O(\theta/n)\) per step preserves a positive margin above \(\theta\) at the final word. Its true residual is also checked there.

Suppose at every nontrivial transition the entire character family on at least one of its two children lies within distance \(\sqrt{\lambda\log(2)/2}\) of some complex subspace of dimension \(d\). The favorable child and the subspace may differ at every transition. Run each of the two trials up to a cap \(m_j=O(d[\log(d+2)+\log(1/\lambda)]+1)\) with a sufficiently large absolute constant. For the favorable trial every insertion draws only from the near-subspace family, and has residual greater than \(\theta=\lambda\). The determinant estimate gives \(m\log(2)/2\le d\log(1+m/\lambda)\) after \(m\) successful insertions. Thus the favorable trial passes before its cap. Arbitrary insertions from the other side cannot spoil this argument since the trials are kept separate. A successful *measured* upper deficit is sufficient, irrespective of whether the dimension hypothesis holds.

For explicit precisions put \(\varepsilon_j=2^{-L_j}\), \(L_{j+1}=8L_j\). Taking \(L_0\ge\log_2(1024\max(1,|X|))+C\log_2(d+n+2)+C\) for a sufficiently large constant \(C\) ensures \(m_j\varepsilon_{j+1}/\lambda\le\eta^2\) throughout. An upper bound on \(|X|\) suffices. A tree of height \(O(\log n)\) uses polynomially many bits in these tolerances and in the regularizers. The resulting mean root budget yields an absolute budget below \(1/256\). Building each dictionary needs at most its two trial caps times polynomially many signed child prefix queries and arithmetic operations. Already fitted descendant transitions remain fixed during those queries. Evaluating any requested shift uses at most the context cost described above, including the fixed-degree mixed child moments. This gives a quasipolynomial contraction and prefix readout under the stated conditions when \(W,d\) are quasipolynomial in the input size. The small distance appearing in the hypothesis is part of the sufficient condition.

## Selecting a light-only window after a failed pivot test

There is another action on a newly discovered physical score \(s\). For any priced light-only label \(J(\xi)\), where \(\xi\) is the tuple of the independent light words, let \(p_b=\Pr[J=b]\), discard empty bins, and compute
\(\kappa_b(t)=\mathbb E[\chi_t\mid J=b]\). A small additive counter of the light tuple gives all of these at a named \(t\) by an ordinary marked light transfer. This can be done under already selected light conditions. The original characteristic kernel is the mixture \(\sum_b p_b\kappa_b\). Define \(G_b,u_b\) by the conditional Gram and the conditional feature column for \(s\), and \(c_b=(G_b+\lambda I)^{-1}u_b\). Let \(c=(G+\lambda I)^{-1}u\) be the coefficient vector before the split.

The measured residual \(d(s)=1-u^\dagger(G+\lambda I)^{-1}u\) is the minimum over \(c'\) of
\(\mathbb E|v_s-\Phi c'|^2+\lambda\|c'\|^2\). Write \(d_b(s)\) for its conditional analogue. Completing the square in each bin gives the exact drop
\[
 d(s)-\sum_b p_b d_b(s)
   =\sum_b p_b(c_b-c)^\dagger(G_b+\lambda I)(c_b-c).
\]
Thus every chosen split weakly decreases this regression residual for **every** \(s\). On a failed actual pivot all terms are computable from named kernels and the light-only label; there is no joint physical count in this window test. Choose the label attaining the greatest certified gain in a written bank. A weighted bank of already attained pivots gives the same identity after averaging. A measured gain of at least \(\delta\) can occur at most \(1/\delta\) times on a fixed weighted pivot bank with the same dictionary and regularizer as bins are refined. The number and joint cost of the retained bins must also be paid.

Failure of this test has a specific meaning. In bin \(b\), the coefficient gradient divided by two, up to sign, is \(g_b=u_b-(G_b+\lambda I)c\). If the gain is at most \(\delta\), then \(\sum_b p_b\|g_b\|_{(G_b+\lambda I)^{-1}}^2\le\delta\). Consequently any bin-dependent adjustment \(w_b\) has
\(\left|\sum_b p_b w_b^\dagger g_b\right|\le\sqrt{\delta}\left(\sum_b p_b\|w_b\|_{G_b+\lambda I}^2\right)^{1/2}\).
Testing affordable tuples of labels as single joint labels covers their interactions as well. The statement at a named pivot does not assert the same gain for the full set of physical words.

For a budget on the entire child, the split residual averages over records by exactly the same formula. If the old and trial-bin child scalar models are available at the required shifts, the upper and lower residual sums from (1) and from the lower-pivot test enclose the aggregate gain. A *lower* gain bound then certifies a reduction over the whole attained side. The conditional models have their own costs. In a height-\(h\) recursive query one may pick a separate light label at each visited transition, split the incoming conditional kernel as above, and combine the retained amplitudes with the exact conditional probabilities. Convexity bounds the squared error of their mixture by the corresponding weighted budgets. The transition's children inherit its spectral bin, so a branch carries at most \(h\) node-local label conditions. Charge every tested conditional tree, the light-only products on its inherited bins, and all shift contexts. Readout still uses the low-leakage event only on the initial mixture. No drop bounded away from zero on an arbitrary dense input follows from the formula.

### A two-outcome light window with a guaranteed gain

The failed pivot itself supplies a window. Keep at least one reference character \(v_q\) in the dictionary, adding the constant character at initialization if necessary. At a failed score \(s\) put \(z=\overline{v_q}v_s=\chi_{s-q}\). Consider two trials for an auxiliary bit \(J\in\{-1,1\}\). Given the light tuple, its conditional mean is either \(\Re z\) or \(\Im z\). This is a genuine probability kernel since both lie in \([-1,1]\). For either outcome \(j\) and any named shift \(a\),
\[
 \mathbb E[{\bf1}_{J=j}\chi_a]
     =\tfrac12\mathbb E[(1+j\,\mathbb E[J\mid\xi])\chi_a]
\]
is a linear combination of \(\kappa(a),\kappa(a+s-q),\kappa(a-s+q)\). The window needs no light counter, and previous such bits can be priced by at most three named shifts per inherited bit per term, as long as the fresh bits are conditionally independent given their light tuple and the past. Coefficients and shifts may depend on the previously selected outcome.

Write \(r=v_s-\Phi c\), \(d=d(s)\), and let \(c_q\) denote the coefficient of the chosen reference. The normal equations give \(\mathbb E[\bar v_q r]=\lambda c_q\), \(\mathbb E[\bar v_s r]=d\), and \(\lambda|c_q|\le\sqrt{\lambda d}\). Put \(Z=\bar v_q r-\lambda c_q\). We have
\[
 \big|\mathbb E[(\Re z)Z]-i\,\mathbb E[(\Im z)Z]\big|
       =|d-\lambda c_q\mathbb E[\bar z]|
       \ \ge\ d-\sqrt{\lambda d}.
\]
For at least one of the two trials, \(|\mathbb E[JZ]|\ge(d-\sqrt{\lambda d})/2\). In its bin \(j\) allow just the coefficient of \(q\) to change by \(j\alpha\). Expanding the average regularized loss gives a possible drop of \(|\mathbb E[JZ]|^2/(1+\lambda)\) after optimizing the one scalar \(\alpha\). Therefore, whenever \(\lambda\le d/16\), the better of these two input-priced windows guarantees
\[
        d-\sum_b p_b d_b(s)\ \ge\ \frac{9d^2}{64(1+\lambda)} .
\]
No source-specific angular concentration is assumed for this inequality. Refitting in bins still weakly improves every other named score. It is a guaranteed improvement on the score revealed by the failure, and gives no uniform bound on how many different failing scores must be addressed.

For a fixed failed direction the bits also admit a short representation through many repetitions. Run \(H\) real probes and \(H\) imaginary probes of the same \(z\), conditionally independently. Only the two counts of positive outcomes matter. Their \((H+1)^2\) bins have likelihoods which are Laurent polynomials in \(z\) of absolute degree at most \(2H\), including the binomial multiplicities. Marked kernels use at most \(4H+1\) shifts per bin, with polynomial bit costs in \(H\). Let \(\widehat z\) be the sample mean of the real outcomes plus \(i\) times the sample mean of the imaginary outcomes. Conditional independence gives \(\mathbb E[\widehat z\mid\xi]=z\) and \(\mathbb E[|\widehat z-z|^2\mid\xi]=1/H\). Fitting the single coefficient \(\widehat z\) on \(v_q\) gives aggregate new ridge loss at most \(1/H+\lambda(1+1/H)\), for any spectral law before these probes. This charges the precision numerically through \(H\). Running many unrelated failed directions or requiring an exponentially small error is a separate cost.

A multiscale construction gives a constant *relative* variance decrease for a single reference at arbitrary precision, with a sparse deterministic spectral window. [Posterior phase variance proof](MULTISCALE_POSTERIOR_PHASE_WINDOWS.md#a-deterministic-window-removing-a-constant-fraction)
