# Choosing a tensor state by its native probability

Consider a finite energy shell or a window graph with one path for each physical word being counted. An additive integer path score \(a(x)\) gives the target condition \(a(x)=0\bmod p\), with \(p\ge2\) any written modulus. For the native problem \(p\) is the given prime. Let \(v(x)\in\mathbb Q^s\) be a written tensor of physical features. Assume the Gram and prefix Grams can be contracted with a phase \(\exp(2\pi i t a(x)/p)\) for a specified \(t\). This costs one scalar multiplier on each edge of a linear sum transfer, since the phase splits across the additive increments. The threshold transfer on the entire native coefficient shell has this property. A graph with repeated physical outputs gives the corresponding result on its path distribution.

Several written integer equalities can use this same filter. Translate each bounded additive difference so its target is zero. Pack differences \(d_i\) bounded by \(H\ge1\) into \(a=\sum_{i=0}^{u-1}d_i(2H+1)^i\). Its zero is equivalent to the joint zero by uniqueness of balanced digits. Choose a power of two larger than the bound on \(|a|\). All bit lengths are \(O(u\log(2H+1))\). This applies to a tower verifier with a priced transfer on its actual assignments, with the cost of generating those assignments retained. [Canonical bounded verifier](FULL_INPUT_ROOT_READOUT.md)

For any accuracy \(0<\epsilon<1/2\), a polynomial number of such contractions in \(\log p,1/\epsilon\) and the tensor dimension finds a state whose native probability is within \(O(\epsilon)\) of the **best native probability over all linear combinations of the features**. The same computation bounds that optimum on both sides. No occupied target, minimum count or choice of coefficients is required. A second conclusion prepares the exact uniform conditional distribution to prescribed state accuracy when a fitted amplitude equals one on every native word and its relative foreign squared mass is affordable. The two proofs use the following elementary version of the small-bias construction for cyclic groups. [Explicit small-bias sets on cyclic groups and Bohr sets](https://www.sciencedirect.com/science/article/pii/S0020019014000970)

## A positive character filter of polynomial written size

Write \(e_p(z)=\exp(2\pi i z/p)\). Choose \(L=\lceil 2\log_2(p)/\epsilon\rceil\) distinct ordinary primes \(q\) coprime to \(p\), taking the smallest available, and \(m=\lceil\log_2(2/\epsilon)\rceil\). Define
\[
 D_q(a)=q^{-1}\sum_{j=0}^{q-1}e_p(jq^{-1}a),\qquad
 K(a)=L^{-1}\sum_q |D_q(a)|^{2m}.
\]
In \(e_p\), \(q^{-1}\) is the modular inverse. Then \(K(0)=1\) and \(0\le K(a)\le\epsilon\) for every \(a\ne0\bmod p\).

Indeed take the centered integer representative \(A\) of a nonzero \(a\). At most \(\log_2 p\) of the \(q\)'s divide \(A\). For each other \(q\), write an integer lift of \(q^{-1}a\) as \((A+kp)/q\). Here \(k\not\equiv0\bmod q\), so \((A/p+k)/q\) has distance at least \(1/(2q)\) from the nearest integer. The geometric-sum formula gives
\[
 |D_q(a)|\le [q\sin(\pi/(2q))]^{-1}\le1/\sqrt2 .
\]
The last inequality follows by monotonicity of \(\sin u/u\) on this interval and \(q\ge2\). The bad primes contribute at most \(\epsilon/2\) to the average and the others at most \(2^{-m}\). This proves the bound for every residue simultaneously.

Each \(|D_q|^{2m}\) has at most \(2m(q-1)+1\) written characters. Its coefficients count sums and differences of \(m\) consecutive digits and follow by univariate polynomial multiplication. They are nonnegative rational numbers summing to one. Sieving the first \(L+\lceil\log_2 p\rceil\) primes, testing coprimality by gcd, and generating these coefficient arrays cost \(\operatorname{poly}(\log p,1/\epsilon)\). This estimate also holds for the written Fourier expansion of \(K^2\) by pairwise multiplication. Coincident frequencies may be merged. No character register of size \(p\) is needed.

## Simultaneous optimization

Let \(G=\sum_x vv^\mathsf T\), \(G_0=\sum_{a(x)=0\bmod p}vv^\mathsf T\), and \(G_K=\sum_x K(a(x))vv^\mathsf T\). The last matrix is obtained by the phase contractions above. Pointwise positivity proves
\[
          G_0\ \preceq\ G_K\ \preceq\
          G_0+\epsilon(G-G_0).
\]
If \(G\ne0\), on its image put \(\lambda_*=\max_c(c^\mathsf T G_0c)/(c^\mathsf T Gc)\) and compute the corresponding top quotient \(\lambda_K\) of \(G_K,G\). Then
\[
 \max(0,(\lambda_K-\epsilon)/(1-\epsilon))\ \le\lambda_*\le\lambda_K .
\]
The very same lower bound holds for the actual native probability of the maximizing trial \(c_K^\mathsf T v(x)\). Indeed the matrix inequalities hold on **every** direction, including one chosen after all the contractions. With a certified numerical quotient within \(\eta\) of the maximum, subtract \(\eta\) from the numerator of the lower bound. Taking \(\eta=O(\epsilon)\) gives the claimed approximation. Only \(G_K,G\) are used to choose the state. Its prefix probabilities are obtained from the rational prefix Grams with a rational approximation of the chosen direction.

For bit costs first choose independent feature coordinates, so that the restricted rational \(G\) is positive definite. Its entries and those of the contraction maps have polynomial bit length in the threshold transfer. A determinant and trace bound gives a polynomial-bit lower bound on its smallest eigenvalue. Enclose each phase by interval arithmetic and increase precision until the absolute matrix error is at most \(\eta\lambda_{\min}(G)/O(s)\) in every entry, or use a smaller certified bound. The required precision includes the logarithm of the path count and a bound on growth along the linear transfer. For a finite layered rational transfer these follow by multiplying bounds for the norms of its edge maps and the branching at each layer. Rational eigenspace approximation to additive Rayleigh error suffices, including in a multiple top eigenspace. Positive lower certificates allow numerical slack.

Taking \(\epsilon,\eta\) a sufficiently small constant multiple of a trial \(1/Q\) therefore discovers any inverse-\(Q\) optimum at \(\operatorname{poly}(Q,\log p,s)\) times the contraction price. This avoids a dimension loss in the probability of the selected state. A written menu of tensors can be tried with all its failed contraction costs included. A small upper certificate diagnoses an inadequate feature space even on a shell whose occupancy is unknown.

## Counting and preparing uniform native words

Suppose a priced rational amplitude \(r(x)\) is exactly one at every native word, as in the threshold least-squares fit. Write \(N_\pi\) for the unknown native count below a prefix, \(E_\pi\) for the sum of \(r^2\) on its foreign words, and \(U_\pi=N_\pi+E_\pi\). One twisted contraction per written character gives \(C_\pi=\sum_{x\succeq\pi}K(a(x))r(x)^2\), with
\[
 N_\pi\le C_\pi\le N_\pi+\epsilon E_\pi,\qquad
 (1-\epsilon)E_\pi\le U_\pi-C_\pi\le E_\pi.
\]
At the root take a fixed coarse accuracy, say \(1/4\). This supplies a verified upper bound \(\overline E\) for *foreign* mass even when the true count is enormous. Use absolute numerical error \(<1/16\) in the sums and round bounds outward. One can take \(\overline E\le(4/3)E_{\rm root}+1\). Next choose \(\epsilon<1/[4(1+\overline E)]\). Every prefix count is the nearest integer to its computed \(C_\pi\), since its foreign bias is \(<1/4\). This gives exact conditional counts, including exact emptiness, in \(\operatorname{poly}(1+E_{\rm root},\log p,s)\) times the transfer cost per prefix. The dependence on \(N_{\rm root}\) enters through bit lengths. Conditional rotations give the uniform state on an occupied native shell; their circuit precision can be chosen independently of the exact count arithmetic.

For approximate preparation even a relative bound suffices. On an occupied shell let \(E_{\rm root}\le C N_{\rm root}\). Use the amplitude \(r(x)K(a(x))\). Every native amplitude still equals one and the total foreign squared norm is at most \(\epsilon^2 E_{\rm root}\). The trace distance of its normalized pure state from the uniform native state is thus at most \(\epsilon\sqrt C\). Its normalization and prefix squared norms are priced via \(K^2\). This prepares the state directly even though the unfiltered shell may have exponentially many words. For a target distance \(\delta\), it suffices to use \(\epsilon<\delta/(2\sqrt{1+C})\) and allow the remaining error for circuit synthesis. The sign of the real rational \(r(x)\) can be applied reversibly on a completed word, or one can use absolute amplitudes with the same bound.

Tiny prefix masses need only absolute accuracy. If the alphabet has size \(b\ge2\) and the depth is \(n\), enclose each child mass to additive error \(\xi\), clip at zero, and normalize the child vector. If all computed children are zero use any fixed branch there. At a positive-mass prefix the resulting conditional total variation error is at most \(2b\xi\) divided by that prefix's mass. Weighting by the true prefix probability cancels this denominator. The root squared mass is at least one on an occupied shell. Summing over prefixes and levels therefore bounds the total variation error by \(2n b^{n+1}\xi\). For square-root amplitudes the squared Euclidean error is at most twice the total variation error. Thus the required bit precision increases by \(O(n\log b+\log(n/\delta))\), independently of the smallest nonzero conditional probability.

If \(C\) is unknown, decrease \(\epsilon\) geometrically. At each trial the second displayed pair of inequalities gives outward upper and lower bounds on \(E_{\rm root}\) and \(N_{\rm root}\). In particular the lower bound \(N_{\rm root}\ge (C_{\rm root}-\epsilon U_{\rm root})/(1-\epsilon)\) becomes positive and comparable to \(N_{\rm root}\) once \(\epsilon(1+C)\) is sufficiently small. On an occupied shell the price to certify and use a sufficient relative bound remains polynomial in \(1+C,1/\delta\) and the other written parameters. On an empty shell the absolute-mass count above applies.

These guarantees concern the original shared residue on all paths simultaneously. They identify the best state in a priced feature space and certify an attained leakage bound. Establishing that every hard input has an affordable tensor with enough native mass, or a preserving tower cut whenever the measured mass is small, remains open. [Whole-shell tensor and residual fit](THRESHOLD_PRODUCT_TRANSFER.md) · [Field-kernel cover](SINGLE_CHARACTER_KERNEL_COVER.md)
