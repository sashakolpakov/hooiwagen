# Recovering a native word from approximate scalar histograms

Let a finite path source emit integral physical words \(x=(x_0,\ldots,x_{n-1})\), with \(|x_i|\le D\). Each coordinate is additive along edges. An additive integer \(a(x)\) defines native paths by \(a(x)=0\bmod p\). The path weight \(w(x)\) is written through a priced transfer. On native paths it may be one, or it may favor an input-selected gate. Repeated paths with the same physical output contribute their combined weight. Let \(N>0\) and \(E\) be the native and foreign total weights. Restrict the source to a specified energy grade or verify the grade after decoding.

Suppose one physical native word has probability at least \(\tau>0\) in the conditional native distribution. All such words can be recovered using approximate histograms of **one additive scalar mark per query**. A histogram error of \(\tau/4\) per bin suffices. The word, its coordinates and any covering space may all be unknown. No prefix counts enter the procedure.

## Histograms using additive phases

For completeness, an explicit positive filter can be used when the transfer prices characters of additive scores. For \(0<\epsilon<1/2\), take \(L_0=\lceil2\log_2(p)/\epsilon\rceil\) small distinct primes \(\ell\) coprime to \(p\), and put \(b=\lceil\log_2(2/\epsilon)\rceil\). Use the average over these \(\ell\) of
\[
       \left|\frac1\ell\sum_{j=0}^{\ell-1}
                       \exp(2\pi i j\ell^{-1}a/p)\right|^{2b}.
\]
Denote this average by \(K(a)\). At the target it is one. At a nonzero residue, at most \(\log_2 p\) of the small primes divide its nonzero centered lift \(A\). At every other prime, write the argument of the geometric sum as \((A/p+k)/\ell\) with \(k\not\equiv0\bmod\ell\). Its distance from the nearest integer is at least \(1/(2\ell)\). The normalized sum has absolute value at most \(1/(\ell\sin(\pi/(2\ell)))\le1/\sqrt2\). Hence \(0\le K(a)\le\epsilon\) off the target. The Fourier expansion has a polynomial number of rationally weighted terms in \(\log p,1/\epsilon\), since each power has at most \(2b(\ell-1)+1\) frequencies.

Multiply by one scalar character of the mark and use its ordinary inverse DFT to price each bin with weight \(wK\). Both character phases split on additive edges. If \(E/N\le R\) and \(\epsilon\le\tau/(8(1+R))\), the normalized bin probabilities differ from true native bin probabilities by at most \(\tau/8\). This follows by viewing the filtered distribution as a mixture with foreign weight at most \(\epsilon E\). Numerical interval widths of \(\tau/8\) in normalized probabilities then suffice. Root estimates also give \(E\le (N+E-\sum wK)/(1-\epsilon)\) and a corresponding lower bound on \(N\). A geometric sequence of filter accuracies through a written budget can certify \(R\) when the promise holds. Charge all trials and use the measured positive root lower bound for normalization. An empty or diffuse source may give no word under that budget.

## Recovering the full physical key

Put \(L=\lceil4/\tau\rceil\). Choose a small prime \(q>\max(2D,8(n+1)L)\). For \(t\in\mathbb F_q\), use the single mark
\[
                       M_t(x)=\sum_{i=0}^{n-1}x_i t^i\bmod q.
\]
Include a value in the list \(A_t\) if its measured probability is at least \(\tau/2\). True bin probabilities of these values are at least \(\tau/4\), so \(|A_t|\le L\). Every word of mass at least \(\tau\) has its mark in the list for every \(t\). A bin histogram can be obtained from \(q\) scalar characters of this one mark, with charged numerical precision.

Find a nonzero \(Q(T,Y)\in\mathbb F_q[T,Y]\) with degree in \(Y\) at most \(2L\), degree in \(T\) at most \(q-1-2L(n-1)\), and \(Q(t,b)=0\) for every \(b\in A_t\). The number of coefficients is greater than \(qL\), so ordinary linear algebra suffices. Write \(P_x(T)=\sum_i x_i T^i\). For every heavy word, \(Q(T,P_x(T))\) is zero at all \(q\) field elements and has degree below \(q\), so it vanishes identically.

One can list all polynomial roots of degree less than \(n\) by elementary power series lifting. Remove each current polynomial's common \(T\)-power, find the roots \(c\) of its remaining \(T=0\) coefficient, and branch by substituting \(Y=c+TY'\). After \(n\) steps test the resulting polynomial root by substitution. If \(c\) has multiplicity \(d\), the next normalized \(T=0\) coefficient has degree at most \(d\): the \(Y'^d T^d\) term from the old constant coefficient is nonzero, and terms with \(Y'\)-degree above \(d\) have \(T\)-degree above \(d\). Thus the sum of branch degrees never increases and every level has at most \(2L\) live branches. Field factoring may also be replaced by checking every \(c\in\mathbb F_q\). Lift the recovered coefficients to \([-D,D]\), and verify the original lattice congruence, nonzero condition and energy. All outputs accepted by these checks are original witnesses.

This costs \(\operatorname{poly}(n,D,1/\tau,1+R,\log p)\) times the charged transfer and numerical cost. If an unknown rational subspace of ordinary dimension \(d\) carries at least \(\beta\) native mass, some physical word has mass at least \(\beta/(2D+1)^d\). Indeed some set of \(d\) physical coordinates determines each point of that subspace. An \(F\)-rank-\(r\) profile after a split has ordinary dimension at most \(mr\). Thus polylogarithmic \(mr\), quasipolynomial numerical \(D\) and inverse-quasipolynomial \(\beta\) suffice for a full witness with any such positive inlier mass. At large \(m\), extracting a field relation can be cheaper than enumerating heavy physical words. [Covariance field-rank cut](COVARIANCE_FIELD_RANK_CUT.md)

## Native marked replay

At \(n=8,p=881,\omega=767\), restrict the grade-seven ball to \(x_0=-1,x_1=1\), a gate chosen on this already studied fixture. It has 312 physical paths. The replay contracts the marked histograms by explicitly enumerating those paths and applying a positive product of five geometric-sum filters, with interval arithmetic. This is a finite histogram implementation. The general transfer cost uses the positive filter and additive phases above.

The reader receives 131 single-mark lists with 512 listed values in total. Its 927-column system and power series lifting recover all four physical minima in the gate. Independent enumeration of the full original ball gives 16 minima. Combining the most frequent value at each individual coordinate in a fixed tie order gives a word outside the verified original shell. The replay certifies the correlated readout from approximate data. A uniform bound on the required heavy mass and fitted relative leakage remains open. [Exact readout and interval replay](../code/experiments/native_mark_list_recovery.py)
