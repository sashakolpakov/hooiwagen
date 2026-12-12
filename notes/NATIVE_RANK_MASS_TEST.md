# Testing and isolating heavy native field spaces by projected rank

Write \(S=\mathbb Z[Z]\) for a dyadic cyclotomic ring of degree \(m\), \(F=\mathbb Q(Z)\), and express a physical word as \(x\in S^k\). Use coefficient squared length \(q(x)\le B\) with \(B\ge1\). Work on a priced source of nonzero words with positive native mass. Its normalized native law \(\nu\) may include weights and repeated words. At the original first shell, every native word in this law is a minimum. The input supplies a priced transfer for several additive counters and an affordable bound on its foreign-to-native weight ratio. The positive character filter converts these transfers to approximate native histograms. Only root histograms are used. [Pricing and normalization](SINGLE_MARK_NATIVE_RECOVERY.md)

## Measuring rank over the number field

For \(1\le r<k\) put \(\ell=r+1\) and let \(\Gamma_\ell\) be the probability that \(\ell\) independent draws from \(\nu\) are \(F\)-dependent. Use pairwise distinct auxiliary degree-one split places \(\mathfrak q\) of \(S\). Write \(q_{\mathfrak q}=N\mathfrak q\), \(W=\sum_{\mathfrak q}\log q_{\mathfrak q}\), and \(q_{\min}=\min_{\mathfrak q} q_{\mathfrak q}\). At one place and one choice of controls \(t_1,\ldots,t_\ell\in S/\mathfrak q\), query the joint histogram of the \(\ell\) additive marks
\[
           x\longmapsto
           \left(\sum_{i=0}^{k-1} x_i t_j^i\right)_{j=1}^{\ell}
                    \pmod{\mathfrak q}.
\]
Take \(\ell\) independent samples from this small histogram by its finite product, and compute their rank-defect probability at that place. Average over every choice of controls to get \(D_{\mathfrak q}\). A histogram of total variation error at most \(\xi\) gives error at most \(\ell\xi\) in this probability, by coupling the independent samples. One can achieve the specified total variation by pricing all \(q_{\mathfrak q}^\ell\) bins to sufficient precision and using the positive cyclic filter at error proportional to \(\xi/(1+E/N)\), where \(E/N\) is the certified fitted ratio. All controls, histograms, finite products and failed trials cost \(q_{\mathfrak q}^{O(\ell^2)}\) times polynomial written precision and transfer costs per place.

With exact histograms, put \(D=W^{-1}\sum_{\mathfrak q}D_{\mathfrak q}\log q_{\mathfrak q}\). Then
\[
       \Gamma_\ell\le D\le
       \Gamma_\ell+\frac{m\ell\log B}{2W}
                        +\frac{\ell(k-1)}{q_{\min}}.
\]
Every \(F\)-dependent tuple has all minors zero, so its projected reductions are dependent. For a true independent tuple choose one nonzero \(\ell\)-minor \(\Delta\). At each embedding its absolute value is bounded by the product of its rows' Euclidean norms. AM–GM on the embeddings and Parseval give \(|N_F(\Delta)|\le B^{m\ell/2}\). Therefore its total bad prime log norm is at most \((m\ell/2)\log B\). At every other prime the evaluation matrix has a determinant that is a nonzero polynomial in the controls. The coefficient of the monomial formed by the selected pivot positions is precisely their minor. Its total degree is at most \(\ell(k-1)\). The polynomial root bound gives the false-dependence probability at that prime. Average over tuples to obtain the estimate. A numerical interval for \(D\) of error \(\ell\xi\), together with outward rational log bounds, yields a certified interval for \(\Gamma_\ell\).

Let \(\beta_r\) be the maximum native mass of an \(F\)-linear subspace of rank at most \(r\). Then
\[
                            \beta_r^\ell\le \Gamma_\ell\le r\beta_r.
\]
The lower bound counts tuples lying entirely in one maximizing space. For the upper bound, choose the first time that a sample lies in the span of the earlier ones. At each of the last \(r\) draws this conditional probability is at most \(\beta_r\) on the independent prefix. Thus excess rank defect can certify the existence of a heavy space without naming its pivot. Small rank defect also gives an upper certificate on \(\beta_r\). Affine rank can be tested by replacing \(x\) by \((1,x)\) and increasing the squared bound to \(B+1\).

## A sharper bracket via training samples

Fix \(0<\eta<1/4\) and a trial lower bound \(\beta_0>0\). Draw \(t\) training samples and \(s\) test samples independently. Let \(P_{t,s}\) be the probability that the training span has rank at most \(r\) and contains all the test samples. Then \(P_{t,s}\le\beta_r^s\). On a maximizing space \(U\), condition the training samples to lie inside \(U\). Until their span contains at least \(1-\eta\) of \(U\)'s conditional mass, the rank increases with probability at least \(\eta\) at every draw. The expected stopping time is at most \(r/\eta\), since at most \(r\) rank increases suffice. Thus \(t=\lceil2r/\eta\rceil\) gives
\[
             P_{t,s}\ge \tfrac12\beta_r^t\bigl((1-\eta)\beta_r\bigr)^s .
\]
For \(s\ge4(t\log(1/\beta_0)+\log 2)/\eta\), \(P_{t,s}^{1/s}\) is between \((1-2\eta)\beta_r\) and \(\beta_r\) when \(\beta_r\ge\beta_0\).

To price this event, use the same projection with \(r+1\) marks and the \((t+s)\)-fold product of its histogram. Compare the ranks of the training tuple and the entire tuple, each truncated at \(r+1\). For each of these two tuples one nonzero maximal minor up to size \(r+1\) suffices to witness the true truncated rank. Apply the norm and projection bounds to these two minors. The resulting absolute error is at most \(m(r+1)\log B/W+2(r+1)(k-1)/q_{\min}+(t+s)\xi\). The first term accounts for sporadic bad places. The second accounts for the compressed evaluation map. The last pays the approximate histogram product. Take this error much smaller than \(\tfrac12\beta_0^t((1-\eta)\beta_0)^s\) for a certified bracket. All costs are quasipolynomial when \(r,1/\eta,\log(1/\beta_0)\) are polylogarithmic, the underlying transfer and relative leakage are affordable, and the finite precision parameters have the displayed sizes. The available auxiliary places are an input construction. A larger lower bound on \(q_{\min}\) is obtained by increasing the number of distinct residue classes in the split-prime construction and excluding the smaller primes. [Generating the split panel](HERMITIAN_SCALAR_PROFILE_READOUT.md#constructing-a-sufficient-panel-from-the-input)

## Isolating an unnamed heavy subspace with one projected gate

Assume \(\beta_r\ge\beta>0\). There exists a priced gate on at most \(r+1\) small additive marks whose native law lies in an \(F\)-space of rank at most \(r\) apart from an arbitrary prescribed inverse-quasipolynomial error \(\delta\). This gives another way to turn the mass certificate into an exact proper cut. It avoids separate field-ratio lists for each coordinate.

Let \(U\) be a \(\beta\)-heavy space and shrink it to the span of its actual native inliers. Its rank \(e\) satisfies \(1\le e\le r\). Choose \(e\) independent inliers to define a matrix \(A\) of bounded rows. These choices are used only in the proof. Take \(e+1\) positional evaluation controls at each auxiliary place. Call an image good for \(U\) if the projected \(A\) has rank \(e\). This implies an invertible pivot minor in the unprojected reduction of \(A\). Every integral inlier then reduces into the row span, since its coefficients in the chosen basis are integral at that place by the pivot equations. Thus the projected image of \(A\) gives one \(e\)-dimensional gate retaining every inlier.

For each \(x\notin U\) use the nonzero minor bound for the rows \([A;x]\). The probability over the weighted places and uniform controls that its projection is dependent is at most
\[
                \varepsilon=\frac{m(e+1)\log B}{2W}
                                  +\frac{(e+1)(k-1)}{q_{\min}}.
\]
This bounds the average mass of outsiders retained on good images. The same upper bound controls the probability of a nongood image by applying the proof to \(A\) alone. Choose \(\varepsilon\le\delta\beta/8\). By Markov's inequality some good image has outsider mass at most \(\delta\beta\). Its conditional law has outsider mass at most \(\delta\), while it retains at least \(\beta\) of the original native weight. The gate's fitted foreign-to-native ratio is at most \((E/N)/\beta\).

Enumerate every \(e\le r\), place, control tuple and \(e\)-plane in \((S/\mathfrak q)^{e+1}\), using at most \(q_{\mathfrak q}^{O(e^2)}\) trials per place. Only the projected histogram and the additional mark gate are priced. The correct image is included without knowing the inlier basis or selecting a physical word. The already proved covariance method converts the gate with sufficiently small \(\delta\) to a rank-\(e\) cut preserving a native word. The cost pays every trial and every actual child search. An explicit lower bound on the original normalized native mass supplies a positive lower bound for the promised gate. At the minimum, the exact cuts preserve a global shortest word. There is no claim that \(\Gamma_\ell\) is uniformly large or that a gate is affordable at arbitrary foreign leakage. [Exact covariance rank cut](COVARIANCE_FIELD_RANK_CUT.md)

## Finite native check

On the ungated degree-eight \(p=881\) shell, use the two quartic slots without compression since \(k=\ell=2\). From 5,504 grade-seven physical paths and 44 split places, compute the rank-defect probability using two additive evaluations per place. The replay contracts finite weighted histograms with certified interval arithmetic. A squared positive filter and its root count give the leakage bound before the independent check. The independent original shell contains 16 minima and its exact ordered-pair rank-defect probability is \(1/2\). The diagnostic encloses this value and certifies line mass greater than 0.45 via the lower bound on \(\Gamma_2\). The 88 tested one-prime gates also contain eight native paths each, verified after the projected readout. This finite check evaluates the histogram numerically over the small written catalogue. It does not supply a uniform native weight bound for a large input. [Replay](../code/experiments/native_rank_mass_test.py)
