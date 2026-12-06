# Preparing a native shell from additive Fourier queries at its prefixes

Fix an ordinary physical word domain, for example the integer shell \(q(x)=e>0\) in the native coefficient norm. Each word has its *full* syndrome \(s\in\mathbb F_p\), including the contribution of all pinned digits. For a prefix \(v\) write \(h_v(s)\) for its completion counts, \(M_v=h_v(0)\), and \(A_v=\sum_s h_v(s)\). An additive Fourier query returns
\[
   F_v(t)=\sum_s h_v(s)\exp(2\pi i ts/p)
\]
to a requested absolute accuracy. For the ordinary shell a suffix energy transfer computes this quantity at any written \(t\), together with the known prefix phase. \(A_v\) is an ordinary integer count. Let \(A_*\ge1\) bound the full domain size and \(D\) bound the number of legal next digits. A numerical cap \(B\) gives \(D=2\lfloor\sqrt B\rfloor+1\) and \(A_*=D^n\). On a different projected domain, the cost of the corresponding prefix queries must be included. [Ordinary physical shell transfer and earlier positive Fourier filters](FOURIER_SHELL_SELECTION.md)

The construction estimates the *native* child counts \(M_{va}\). It can use a different small multiplicative subgroup at every prefix and child, without knowing any of their orders in advance. Its cost depends on the deviations of foreign counts after averaging within subgroup orbits. The ratio \(M_{\varnothing}/A_{\varnothing}\) does not appear in the cost.

## Averaging the foreign counts

Choose an input bound \(Q\ge1\). For each \(q\le Q\) dividing \(p-1\), let \(H_q\) be the multiplicative subgroup of order \(q\). Average the histogram over its action, writing \(h^{(q)}(s)=q^{-1}\sum_{u\in H_q}h(us)\). On the Fourier side this requires \(q\) queries at the frequencies \(ut\). It preserves \(h(0)\), \(A\), and the mean foreign count \(b=(A-h(0))/(p-1)\). Use
\[
         c=h(0)-b,\qquad h(0)=\frac{A+(p-1)c}{p}.
\]
At every \(t\ne0\), the averaged reading equals
\[
         c+\sum_{s\ne0}(h^{(q)}(s)-b)\exp(2\pi i ts/p).
\]
Neither \(b\) nor \(c\) is supplied. Enumerate the admissible orders through \(Q\) by trial division of \(p-1\) by the candidates. To construct \(H_q\), raise a random unit to power \((p-1)/q\) and check for order exactly \(q\) using the prime factors of the small integer \(q\). The success probability is \(\varphi(q)/q\ge 1/q\). Retries and confidence amplification have polynomial cost in \(Q,\log p\) and the desired confidence bits.

**Prefix hypothesis.** For each child of every parent with \(M_v>0\), assume some admissible \(q_*\) makes the centered foreign histogram \(h_{va}^{(q_*)}(s)-b\), \(s\ne0\), the sum of its restriction to at most \(k\) sites and a remaining vector of squared Euclidean norm at most \(R M_v^2\). This includes the children with zero native count. The heavy sites, subgroup and tail can vary across children. An empty ordinary domain can be returned immediately from \(A_{va}=0\).

For any other tested \(q\), averaging again gives precisely \(h^{(\operatorname{lcm}(q,q_*))}\). The group has at most \(Q^2\) elements. The extra averaging contracts the tail's Euclidean norm. The heavy part now occupies at most \(kQ\) sites and its one-norm is at most \(2A_*\), since \(\sum_{s\ne0}|h^{(q_*)}(s)-b|\le 2A\). These two bounds hold for every pair involving the unknown good order.

## Estimating the central count while suppressing unknown heavy sites

Take \(0<\eta<1\) as the desired count accuracy in units of the parent count \(M_v\). Choose
\[
 T=\lceil1024(1+kQ+R/\eta^2)\rceil,\qquad
 m=\lceil\log_4(64(A_*+1)/\eta)\rceil,\qquad L=2m(T-1)+1 .
\]
If \(p\le64L\), sum the \(p\) Fourier readings and divide by \(p\). This is within the written budget and gives \(h(0)\) by rounding when each reading has absolute error below \(1/4\). Otherwise choose \(g\) uniformly among nonzero residues and \(a\) uniformly in \(\mathbb F_p\). Use the positive function
\[
 P(x)=\left|\frac1T\sum_{j=0}^{T-1}\exp(2\pi i jx/p)\right|^{2m}
     =\sum_{|j|\le m(T-1)} w_j\exp(2\pi i jx/p).
\]
There are \(L\) nonnegative rational weights summing to one. Ordinary multiplication of Laurent polynomials gives all weights with \(O(m\log(2T))\)-bit numerators and a common denominator \(T^{2m}\). The single progression costs \(O(mT)\) frequencies even when the filter power is large.

Flag a trial and return a fixed value for it if \(a+jg=0\) for any sampled frequency. This event has probability at most \(L/p<1/64\). Otherwise, on each tested subgroup or pair, return the real part of \(\sum_j w_j F^{(q)}(a+jg)\), with \(q\) here denoting the order actually queried. For the probability analysis define an ideal extension to frequency zero by the same centered formula as for nonzero frequencies. Its weighted reading is
\[
      c+\sum_{s\ne0}(h^{(q)}(s)-b)\exp(2\pi i as/p)P(gs).
\]
The input oracle agrees with this calculation on all unflagged trials. In particular no large unknown value at frequency zero enters the estimate.

For a good subgroup or a pair containing it, the probability that some heavy site has \(\|gs/p\|_{\mathbb R/\mathbb Z}<1/T\) is at most \(3kQ/T\). Outside this event the geometric sum and \(|\sin(\pi x)|\ge2\|x\|_{\mathbb R/\mathbb Z}\) give \(P(gs)\le4^{-m}\) there. The entire heavy contribution has absolute value below \(\eta/32\). For a tail \(d_s\), orthogonality in \(a\) removes the cross terms. Since \(P^2\le |T^{-1}\sum_{j<T}\exp(2\pi i jx/p)|^2\), Parseval and uniform \(g\ne0\) give
\[
   \mathbb E_{g,a}\left|\sum_s d_s e^{2\pi i as/p}P(gs)\right|^2
              \le \frac{p}{(p-1)T}\sum_s |d_s|^2
              \le \frac{2R M_v^2}{T}.
\]
Markov's inequality bounds the probability of a tail error above \(\eta M_v/4\) by \(32R/(T\eta^2)\). Query errors below \(\eta/32\) remain below that bound after the two convex averages. Since \(M_v\ge1\), the median of independent trials estimates \(c\) to absolute error \(\eta M_v\) except with probability exponentially small in the number of trials.

## Selecting the subgroup separately at every child

Compute median estimates \(X_q\) for all admissible orders and \(X_{q,q'}\) for the pairwise joined subgroups. Reuse the same reading when two orders coincide. Select an order minimizing
\[
                          \max_{q'} |X_q-X_{q,q'}|.
\]
When \(q_*\) and all its pair estimates are accurate, its discrepancy is at most \(2\eta M_v\). The chosen order has at most that discrepancy. Its pair with \(q_*\) is accurate, so its own estimate is within \(3\eta M_v\) of \(c\). This step only needs accuracy on pairs containing the hidden good order. Convert the estimate to \(h(0)\) by the displayed formula and clip to the nonnegative reals. Both operations preserve the error bound. This comparison pays for at most \(O(Q^2)\) candidate pairs at one prefix. The search over orders does not branch through the physical tree.

There is an exact special case even for arbitrarily large counts. Suppose one unknown subgroup makes the *total* foreign weight the same on every nonzero orbit. Then the averaged foreign counts are constant. A single nonzero additive frequency gives \(c\) on that subgroup and every pair containing it. The same discrepancy rule estimates \(c\) to at most three times the arithmetic error, using no random windows. Absolute query error below \(1/16\) permits integer rounding of \(h(0)\). The original counts may vary arbitrarily within those equal-total orbits.

One can test this exact case independently of the promise. For each \(q\), round the real part of \(qF^{(q)}(1)\) to an integer \(N\). If the subgroup leaves equal foreign totals then \(qF^{(q)}(1)\) is rational and an algebraic integer, so this rounding is exact. Verify the proposed equality at independent uniform nonzero additive frequencies. The differences are conjugates of the same algebraic integer, of absolute value at most \(J=2qA_*+2\). If it is nonzero its integral norm shows that at least half of the differences have magnitude above \(1/(2J)\). Query precision \(1/(16qJ)\) suffices for this test. If it passes, compute \((qA+(p-1)N)/(pq)\) and require an integer in \([0,A]\). Charge \(O(\log(1/\delta'))\) trials per equality to give false acceptance probability at most \(\delta'\), and budget confidence over the calls. Exact rationality forces all foreign orbit totals to agree by the minimal polynomial \(1+X+\cdots+X^{p-1}\). A general relation search can also test rational combinations of the written subgroup sums. [Conjugate tests for exact rational relations](NATIVE_TENSOR_CONTRACTION.md)

## Preparing a pure physical state

Choose \(\eta=\epsilon/(8nD)\) for \(0<\epsilon<1\). Fix the random trial seeds once, before the coherent circuit. Use \(O(n\log(D+1)+\log((Q+1)/\delta))\) independent trials per median. The probability bounds and a union bound over all ordinary prefixes and pairs imply, with probability at least \(1-\delta\), the required count estimates at *every* child of every positive native parent. The seeds can be reused across all prefixes. The circuit recomputes the estimates for the current digit prefix and reverses its scratch computation. The costs include all \(D\) child queries, the subgroup averages of size at most \(Q^2\), the \(L\) Fourier weights, arithmetic precision and conditional state synthesis.

Use the clipped estimates as relative digit probabilities. On a positive parent, their one-norm error is at most \(3D\eta M_v\); normalization gives conditional total variation at most \(3D\eta\). Sum the conditional error over the \(n\) levels by coupling to the ideal walk. On a prefix that has zero ideal probability, any defined digit distribution is sufficient. Thus the output distribution is within \(\epsilon\) total variation of uniform on the native words in the chosen physical domain, allowing the remaining error budget for arithmetic and gate synthesis. With nonnegative square-root amplitudes and no retained scratch registers, the idealized pure preparations have trace distance at most \(\sqrt{2\epsilon}\); an additional prescribed synthesis error in trace distance can be charged separately. For a desired trace tolerance one may set the distribution tolerance quadratically smaller. The confidence statement is over the initial seed choice. Verifying a measured physical word requires only its energy and the native prime check.

The procedure only uses the supplied complexity bounds \(Q,k,R\). They may be chosen from the input size in advance, or tried on a budgeted geometric schedule. The actual \(M_v\), costs of individual deviations and the good orders occur only in the proof. An input incumbent \(B_0\) allows choosing the shell energy uniformly in \(1,\ldots,B_0\). If the prefix hypothesis holds at the minimum, the unconditional probability of returning a minimum is at least \((1-\delta)(1-\epsilon)/B_0\) before an additional synthesis loss. Other shells can emit arbitrary candidates for physical verification. Quasipolynomial bounds on these parameters, \(D,n,B_0,\log A_*\), and the required Fourier queries suffice for quasipolynomial preparation. The argument supplies no such tail bound for every growing native lattice.
