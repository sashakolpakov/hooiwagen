# Audit of bounded trials with a uniform residual

Alexander Kolpakov

The significant-Fourier-coefficient search used here is established machinery, not a new sparse Fourier algorithm. Akavia, Goldwasser and Safra give the general finite-abelian-group result with query access and explicit dependence on the function bounds; Galbraith, Laity and Shani explain its scope and limitations. This independently audits the conditional sampler in [the signed-character primary](SIGNED_CHARACTER_SEARCH_COST.md#direct-estimation-from-uniform-physical-words), including noisy evaluations, adaptive queries and failed work. [Akavia–Goldwasser–Safra, §§1.1.4 and 7](https://www.cs.tau.ac.il/~safra/PapersAndTalks/hardcore.pdf) · [Galbraith–Laity–Shani](https://arxiv.org/abs/1607.01842)

## The residual law and its Fourier mass

Let \(G=(\mathbb Z/Q)^n\), \(Q\ge2\) dyadic, \(N=|G|\), and
\[
 T(x,y)=y-Hx\pmod Q,\qquad
 \chi_a(t)=\exp(2\pi i\,a\cdot t/Q).
\]
The matrix \(H\) is the full written input; it need not be invertible for this sampler. Take \(Z=(x,y)\) uniformly from \(G^2\). For any supplied function \(f:G^2\to\mathbb C\) with \(|f|\le1\), define
\[
 g(t)=\mathbb E[f(Z)\mid TZ=t],\qquad
 B(a)=\mathbb E_t g(t)\chi_a(t).
\]
The function may depend on the full input. Its evaluation cost and the proof of its pointwise bound are part of the supplied description. There is no promise yet that a shortest-word label has a large coefficient.

The residual is exactly uniform: sample \(t,x\) independently and set \(y=Hx+t\). Consequently
\[
 \sum_a|B(a)|^2=\mathbb E_t|g(t)|^2\le\mathbb E|f(Z)|^2\le1.       \tag{1}
\]
More generally, for any trial law with residual probabilities \(p(t)\) and \(\mathbb E|f|^2=1\),
\[
 \sum_a|\mathbb E[f(Z)\chi_a(TZ)]|^2
 =N\sum_t p(t)^2|\mathbb E[f\mid TZ=t]|^2
 \le N\max_t p(t).                                             \tag{2}
\]
Uniform residuals remove the factor \(N\max p\), but do not establish a signal at an unknown minimum. Samplability of a general trial law alone would not supply samples conditional on two prescribed residuals.

## A bounded estimator for every subgroup bucket

For a frequency subgroup \(W\le G\), its annihilator is
\(W^\perp=\{h:\chi_w(h)=1\text{ for all }w\in W\}\).
Orthogonality gives the exact identity
\[
 \sum_{a\in a_0+W}|B(a)|^2
 =\mathbb E_{\substack{t\in G\\h\in W^\perp}}
       g(t)\overline{g(t+h)}\,\overline{\chi_{a_0}(h)}.           \tag{3}
\]
Here and below uniform variables in a displayed product are independent.
Sample \(t,h,x,x'\), and set
\[
 z=(x,Hx+t),\qquad z'=(x',Hx'+t+h).
\]
The real part of
\[
 f(z)\overline{f(z')}\,\overline{\chi_{a_0}(h)}
\]
is an unbiased estimator of (3) in \([-1,1]\). Independent \(x,x'\) are essential. This samples the desired pair of residual fibers directly; it neither estimates \(g\) separately nor waits for a residual collision between two unconditioned trials.

For \(0<\tau\le1\), \(0<\eta<1\), let \(L=n\log_2Q\). Use a subgroup chain
\[
 G=W_0\supset W_1\supset\cdots\supset W_L=\{0\},
 \qquad [W_j:W_{j+1}]=2.
\]
A concrete chain fixes the low bits of one frequency coordinate at a time. Its buckets are affine cosets, not ordinary intervals of most-significant-bit prefixes. Sampling each annihilator is coordinatewise modular arithmetic.

Start with the root bucket. At each level estimate the two children of every retained bucket to absolute error
\(\epsilon=\tau^2/8\), keeping those with estimate at least \(\tau^2/2\).
Impose the deterministic cap \(K=\lceil4/\tau^2\rceil\) on the number retained per level; exceeding it reports failure and stops. There are at most \(2KL\) estimates, even on unsuccessful runs.

Use fresh samples for each estimate. Hoeffding's inequality, conditional on the entire past, and a union bound over this fixed query budget give simultaneous accuracy with probability at least \(1-\eta\), using
\[
 O\!\left(\tau^{-4}\log\frac{2L}{\eta\tau}\right)
\]
samples per bucket. On that event a bucket containing \(|B(a)|\ge\tau\) has mass at least \(\tau^2\) and survives. Every retained bucket has true mass at least \(3\tau^2/8\); disjointness and (1) give fewer than \(K\) such buckets. Thus the cap never triggers on the good event.

The final list contains every coefficient of magnitude at least \(\tau\), has \(O(\tau^{-2})\) entries, and every listed coefficient on the good event has magnitude at least \(\sqrt{3/8}\,\tau\). Total sample cost, including failed tests, is
\[
 O\!\left(L\tau^{-6}\log\frac{2L}{\eta\tau}\right).               \tag{4}
\]
Each sample uses two evaluations of \(f\) and polynomially many bit operations in \(n,\log Q\) and the input height. Approximate the real sample to error at most \(\epsilon/2\), clip to \([-1,1]\), and reserve the other half of the error for sampling. Evaluating \(f\) and the root of unity to \(O(\tau^2)\) absolute accuracy suffices. This keeps (4) unchanged up to constants and charges the evaluation cost at that precision. A mere \(L^2\) bound with unbounded point values would not justify the same bounded-sample estimate.

For arbitrary binary-written \(Q\), an inverse-quasipolynomial threshold makes (4) quasipolynomial in \(n\) times a polynomial in \(\log Q\) and the evaluation cost. After recovery, apply the actual input's map from frequency labels to physical candidates and verify every output. The primitive does not provide a function \(f\) whose detectable labels include a minimum; it is a bounded-error recovery algorithm for a supplied bounded function, not a minimum certificate.

## Ordinary polynomial scores have exact spectral zeros

Suppose \(f\) is the evaluation of an ordinary polynomial of total degree at most \(k\) in fixed integer representatives of the physical coordinates. Its Fourier coefficient at a frequency with more than \(k\) nonzero coordinates is exactly zero. Each monomial omits at least one of those coordinates; averaging the nontrivial character over that omitted coordinate gives zero. The coefficients of the polynomial may depend on the entire input. This argument concerns ordinary polynomials on the physical product domain, not general arithmetic circuits or polynomials in wrapped readings.

The [one-delay unary compiler](ONE_DELAY_DYADIC_FIRST_MINIMUM.md#a-binary-modulus-with-a-prescribed-prefix) has every coefficient of the first input track nonzero at every minimum, with those coefficients strictly smaller than the modulus. Its scalar adjoint character readout therefore has at least \(n\) nonzero physical frequency coordinates. Ordinary scores of degree below \(n\) have zero correlation there. The primary's independent [sign-orbit argument](SIGNED_CHARACTER_SEARCH_COST.md#sign-symmetries-at-the-true-minimum) applies to further nonpolynomial scores with the stated sign symmetries.

## Quadratic phases have explicitly computable flat support

This classification is separate from the sampling proof. Let \(\mathcal G=(\mathbb Z/Q)^D\), and let \(q:\mathcal G\to\mathbb Q/\mathbb Z\) be a written, well-defined quadratic function. Set
\[
 \beta(z,h)=q(z+h)-q(z)-q(h)+q(0),\qquad
 R=\{h:\beta(z,h)=0\text{ for every }z\}.
\]
For \(f(z)=\exp(2\pi i q(z))\) and our positive-exponent Fourier convention,
\[
 \left|\mathbb E_z f(z)\chi_a(z)\right|^2
 =\frac1{|\mathcal G|}\sum_{h\in R}
       \exp(2\pi i(q(h)-q(0)))\,\chi_a(h).                     \tag{5}
\]
The restriction \(q-q(0)\) is a character of \(R\). Thus (5) is either zero or \(|R|/|\mathcal G|\). The support is one affine coset of \(R^\perp\), of size
\(M=|\mathcal G|/|R|\).

Compute the polar kernel by Smith or Hermite arithmetic. On generators \(r_j\) of \(R\), the support conditions are
\[
 a\cdot r_j=-Q(q(r_j)-q(0))\pmod Q.                           \tag{6}
\]
The right sides are integers modulo \(Q\), since the restricted character has exponent dividing \(Q\). This does not divide by two and therefore includes dyadic moduli and quadratic functions naturally written with denominator \(2Q\).

For the residual \(T:\mathcal G\to G\), replace \(a\) in (6) by \(T^{\mathsf T}a\). This computes the affine intersection with the residual frequencies. Since \(T\) is surjective here, \(T^{\mathsf T}\) is injective. If \(M>\tau^{-2}\), no residual coefficient is \(\tau\)-heavy. Otherwise the entire intersection, of size at most \(M\), is enumerable and repriceable in \(\tau^{-2}\operatorname{poly}(\text{written bits})\) time. The quadratic function may be chosen from the full input.

For a chirp supported on a written affine coset \(z_0+P\), with nonzero amplitude \(\alpha\), let \(R\) be the polar radical inside \(P\). Its full support size is \(M=|\mathcal G|/|R|\), and each nonzero squared Fourier coefficient equals
\[
 \frac{\|f\|_2^2}{M},\qquad
 \|f\|_2^2=|\alpha|^2|P|/|\mathcal G|.
\]
The same linear arithmetic applies. Normalizing a small coset to \(L^2\)-mass one can make \(|\alpha|\) large, which must be charged for bounded-sample access. Flat support does not prove that one of its labels is a physical minimum.

## A supplied feature bank without a supplied combination

Let \(\phi\in\mathbb C^p\) be pointwise evaluable on the same uniform physical domain. Suppose its priced Gram satisfies \(G_\phi=\mathbb E\phi\phi^*\succeq\lambda I\), with certified \(\lambda>0\), and \(\sup\|\phi\|^2\le M^2\). Put \(\psi=G_\phi^{-1/2}\phi\). Then \(\mathbb E\psi\psi^*=I\) and \(\sup\|\psi\|\le R=M/\sqrt\lambda\).

If any unit-\(L^2\) linear combination in this span has residual Fourier correlation at least \(\tau\) at a label, Cauchy–Schwarz implies that some coordinate \(\psi_i\) has correlation at least \(\tau/\sqrt p\) there. Run the bounded recovery algorithm on each \(\psi_i/R\) at threshold \(\tau/(\sqrt p R)\), charging numerical whitening and all evaluations. The total price is polynomial in \(p,M^2/\lambda,\tau^{-1},n,\log Q\) and the evaluation/Gram bit costs. This covers coherent combinations without naming the combination or the label. It requires the stated envelope and conditioning bounds; a tiny Gram eigenvalue cannot be ignored.

This is the finite-bank counterpart of the comparison already in [physical leverage preparation](../../PIVOT_LEVERAGE_STATE.md). Neither construction supplies minimum-specific correlation. In particular a pointwise feature evaluator does not by itself price its Gram.

There is now a distinct readout for banks of affine-supported quadratic or polynomial phases on the label group. Under the stated first-shell coverage hypothesis, [multi-bit support recovery](POLYNOMIAL_PHASE_SUPPORTS_AT_THE_FIRST_MINIMUM.md) uses only their affine supports and is insensitive to coherent conditioning. It includes Fourier-transformed physical quadratic chirps. The [exact spectral-pencil construction](EXACT_SPECTRAL_SHELL_PENCILS.md) gives separate moment prices; these must not be inferred from pointwise feature evaluation or from the bounded-sampling argument above.

## Relation to the existing signed-filter operations

The [signed residual pencil](../../RESIDUAL_PENCIL_STATE.md) already prices joint moment matrices and positive-prefix extraction on product trial boxes. [Physical leverage preparation](../../PIVOT_LEVERAGE_STATE.md) and [detectable-shell recovery](../../CERTIFIED_SHELL_PREPARATION.md) price further readouts when their cross-Grams are available. In contrast, this audit supplies the explicit conditional physical sampler behind (3); no exact bucket-mass or joint-theta oracle is assumed.

No bound on individual positive masses rules out cancellation in a signed combination. Conversely, bounded total Fourier mass and a priced significant-coefficient search do not prove minimum-specific signal. Supplying such a function uniformly from the unrestricted input remains the missing step. No numerical experiments were used for this audit.
