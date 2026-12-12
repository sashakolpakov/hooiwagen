# A global cost for posterior phase fitting on an exact physical grade

In a light-word transfer let \(H\in\mathbb F_p\) be the final spectral key, with probability law \(\nu\). It may be a sum of several independent physical light scores. For a main score \(s\), the function to fit is \(\chi_s(H)=\exp(2\pi i sH/p)\). Allow arbitrary light-side windows, including stochastic and adaptive ones. In each terminal outcome \(b\), choose any complex linear fitting space of dimension \(r_b\) in the conditional light law, and allow the coefficients to be different for every main score. The actual total fitted dimension is \(R=\sum_b r_b\). The law of the windows and the choice of spaces are common within the current physical source. Different physical sections can use unrelated laws and spaces at their own charged cost.

## Weighted variance cannot drop at every attained score

For each score \(s\), write \(W_s\ge0\) for its total actual physical weight. This includes multiplicity in a whole exact-grade source if each word has unit weight. Put
\[
   N_{\mathrm{main}}=\frac{(\sum_s W_s)^2}{\sum_s W_s^2},
   \qquad
   N_{\mathrm{light}}=\frac1{\sum_h\nu(h)^2}.
\]
Let \(d(s)\) be the least mean squared residual of fitting \(\chi_s\) across the posterior outcomes, weighted by their actual probabilities. Any additional nonnegative ridge or fitting penalty only increases \(\sum_s W_sd(s)\). The bound is
\[
\frac{\sum_s W_sd(s)}{\sum_s W_s}
    \ \ge\ 1-\sqrt{\frac{pR}{N_{\mathrm{main}}N_{\mathrm{light}}}} .
\]
In particular, constant-accuracy global variance reduction with a diffuse light law requires dimension comparable to the effective number of main scores.

For the proof, use the joint Hilbert space of the spectral record and its posterior label. The space of all terminal fits is the direct sum of the conditional spaces. Thus fitting every main score is orthogonal projection onto a single subspace of dimension \(R\). The covariance of the weighted family \(\sqrt{W_s}\chi_s(H)\) has the same nonzero singular values as its Hermitian Gram matrix
\[
                 K_{st}=\sqrt{W_sW_t}\widehat\nu(t-s).
\]
Its trace is \(\sum_s W_s\). Cauchy–Schwarz for the trace bounds the captured mass by \(\sqrt R\|K\|_{\mathrm{HS}}\). For any cyclic difference \(a\), Cauchy–Schwarz in the score weights gives \(\sum_s W_sW_{s+a}\le\sum_s W_s^2\). Summing over \(a\) and applying Parseval to the probability law gives
\[
           \|K\|_{\mathrm{HS}}^2
               \le \left(\sum_s W_s^2\right)p\left(\sum_h\nu(h)^2\right).
\]
The argument sees only the unconditional marginal law of \(H\). It permits completely unrelated references in different bins, random outcomes at a fixed \(H\), arbitrary adaptivity of the light windows and score-specific coefficient choices in that same family of spaces.

## A rank certificate for a diffuse law

There is a stronger form when the law is nearly uniform. Suppose \(E=\{h:\nu(h)\le C/p\}\) has \(\nu\)-mass at least \(1-\epsilon\). Restrict each fitting function and target to \(H\in E\). The fitting space still has dimension at most \(R\). For any coefficients \(c_s\),
\[
   \mathbb E[\mathbf{1}_E|\textstyle\sum_s c_s\chi_s(H)|^2]
                    \le C\sum_s|c_s|^2
\]
by domination by a uniform law and orthogonality. Thus the covariance of any distinct-score list on this restricted law has operator norm at most \(C\). Its trace is at least \((1-\epsilon)|S|\) for a list \(S\). Comparing with rank \(R\) gives
\[
                 \sum_{s\in S}d(s)\ \ge\ (1-\epsilon)|S|-CR .
\]
For the weighted version, replace the last term by \(CR\max_s W_s\) and the leading \(|S|\) by \(\sum_sW_s\).

If the residual bound \(d(s)\le\tau<1-\epsilon\) holds throughout a set of attained scores, that set has at most \(CR/(1-\epsilon-\tau)\) members. The same conclusion holds with an average over the distinct scores. When the entire trimmed source is an additive path graph, a cap at this bound acquires every score: a set of score prefixes at a fixed reachable state injects into the terminal set by appending one common suffix. This gives a way to use the success of a global low-rank fit as a terminal certificate. A per-score fit alone gives no such conclusion.

For several physical contexts, charge the dimensions of all their fitting spaces. The inequality adds over contexts. Even if a score may choose from overlapping contexts, assign each successfully fitted score to one of its successful contexts in the proof and sum the same bound. Thus allowing an input menu of many local cuts can increase total effective dimension by the menu size, without a common orientation assumption. This formulation concerns fits on the attained scores kept by the actual contexts. It does not require revealing which of them have native membership.

## Injective source subsets on the actual first grade

In the dyadic hard interval \(p\asymp e^{cn}\), for all but an exponentially small fraction of eligible primes, the native first nonzero energy \(B=\mu\) satisfies \(B\ge b n\) for some fixed \(b>0\). This follows from the count of short coefficient words and the nonzero norm of each one. A bounded coordinate alphabet and a repeated syndrome give \(B=O_c(n)\) on the entire interval. [Native energy and prime count](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

At the exact first grade, take \(s=\min(\lfloor B/8\rfloor,\lfloor n/2\rfloor)\) fixed unit positions with arbitrary signs. Use four other positions and a fixed sum-of-four-squares representation to fill the remaining energy \(B-s\). The \(2^s\) words have distinct scores, since equal scores would give a nonzero native difference of energy at most \(4s<B\). All the words are in one physical parity class. Choosing the unit positions in a single written conductor lane and putting the filler outside it places the cube in one exact local grade profile as well, with \(s\) decreased if needed to fit the lane.

Under a polylogarithmic number of polynomial-height affine readings, there are at most quasipolynomially many distinct transcripts on this source. Every integer normal row of height \(H_0\) takes values of absolute size at most \(H_0\sqrt{nB}\). This bound applies at every branch even if the rows are selected from earlier transcripts. At least one attained section therefore contains exponentially many distinct scores. If the prime remains invisible in the tested projections, every source word in that section supplies an actual viable integral prefix and the projected exact grade checks retain it. [Live native affine prefixes](LIVE_PRIME_SHELL_BRANCHES.md)

For the natural light law, take an integer light ball \(U\) through \(B/2\). Each native light residue has multiplicity at most \(2n+1\) by the obtuse-set bound, and \(|U|\ge e^{c' n}\) for some \(c'>0\). For each independent random dilation \(t\in\mathbb F_p\), the expected squared Fourier modulus of the dilated light law at a nonzero frequency is at most \((2n+1)/|U|\). For the sum of \(L\) independently dilated light scores,
\[
  \mathbb E\big[p\textstyle\sum_h\nu(h)^2-1\big]
          \ \le\ (p-1)((2n+1)/|U|)^L.
\]
Taking a sufficiently large constant \(L\) makes this exponentially small. Markov and Cauchy–Schwarz make the realized law exponentially close to uniform with exponentially high probability. For instance set \(C=2\) and discard the light keys with mass above \(2/p\), which together have mass at most twice the total variation distance. This probability statement uses the independent dilation law. A procedure that selects a very rare family of cheaper masks needs a separate guarantee for its resulting conditional law.

On those diffuse trials a quasipolynomial total fitting dimension leaves nearly unit squared residual on average over the attained injective cube, despite allowing a different posterior space at every charged context. This shows why a guaranteed gain at a single failed score does not imply global progress for a certificate that sums positive per-score residuals. It leaves open a direct contraction of the averaged scalar that uses cancellation between scores. For example, for the exactly uniform light law the scalar mean of \(\chi_s(H)\) is already zero at every nonzero score even though the average squared residual of a low-dimensional fit can be close to one.

## Native check

The replay enumerates the exact degree-eight grade six on \((n,p,\omega)=(8,337,191)\). It independently excludes all nonzero native words through five and checks the 16 first-shell words. The full grade has 3,136 physical words at 337 distinct scores. The exact three-copy spectral histogram starts from a 577-word physical light ball. Six posterior bins use unrelated references. The measured weighted residual is 0.943 at total fitted dimension 18, with a proven lower bound 0.761. Adding one failing character to every bin raises the total dimension to 24 and reduces that score's residual from 0.920 to numerical zero. The measured global residual stays at 0.926, with lower bound 0.724. The small prime and numerical orthogonal fit are used for this audit. [Replay](../code/experiments/global_posterior_gram_limit.py)
