# A positive Gaussian tail whose relative precision only uses one isolated first word

Let \(L\) be an arbitrary positive integral unimodular lattice of dimension \(N\). There is a randomized classical polynomial-time shortest-word reduction using one positive Gaussian at polynomial numerical inverse temperature \(t\) per trial. It also has a different oracle formulation: ask for **only relative accuracy on the nonzero tail** at the given center and temperature. With absolute constant probability the one term corresponding to a unique first word already meets that relative accuracy. The same center selects the same signed word in both formulations. This avoids decoding higher-shell information as part of the readout.

Geometric Gaussian displacement and coarse/fine isolation are existing mechanisms. The point here is a single positive scalar, including a bound on the contribution of *all* omitted nonzero terms, and a word-grade check that remains sound on failed isolation draws. Contrast the reciprocal near-unit-time reader, whose specified accuracy also recovers the complete ordinary modular coordinates. [Geometric isolation](../../GEOMETRIC_ISOLATION.md) · [Integer coarse/fine encoding](../global-unconditional-audit-2026-12-06/COARSE_SCORE_FINE_CODE_QUADRATIC_ISOLATION.md) · [Near-unit-time reader and reduced coordinate bounds](ONE_NEARLY_CENTERED_GAUSSIAN_VALUE_FOR_A_SHORTEST_WORD.md)

Use the ordinary LLL basis, signed positional integer \(b(x)\), bound \(B_b\), and rounded uniform-cube direction from the near-unit-time proof. Write that direction \(a=A/D\) with an integral covector \(A\) and dyadic denominator \(D\). Thus \(\|a\|_*\le 2\sqrt N\) on every draw. On a set of absolute constant probability its best score on the signed first shell exceeds every competing score by at least \(\sqrt\mu/(32N)\), where \(1\le\mu\le N\) is the unknown minimum. Let \(H_0\) be a power of two greater than \(400N(1+B_b+\|b\|_*)\). Take a dyadic \(\eta\in[1/(512N),1/(256N)]\) and put
\[
       l=a+b/(D H_0),\qquad c=\eta l^\#,\qquad E(x)=\|x\|^2-2\langle c,x\rangle .
\]
Using rational upper bounds in these choices is sufficient. All the binary lengths are polynomial in \(N\) after basis reduction. The extra term changes each first score by at most \(1/(400N)\), so on a good draw the least \(E\) among firsts is attained by a single \(x_*\); all other firsts cost at least \(E_*+\Delta\), where \(\Delta=\eta/(40N)\) is a valid conservative bound. On every draw let \(E_*\) denote the least \(E\) among firsts. Since \(\|c\|\le1/(32\sqrt N)\) and the shell is antipodal, \(\mu-1/16\le E_*\le\mu\). At a higher grade \(h=\mu+r\), \(r\ge1\), one has \(E(x)-E_*\ge r/2\): the loss is at most \(2\|c\|\sqrt{\mu+r}\le r/2\).

Write \(W=\sum_{x\ne0}e^{-\pi t E(x)}\). For a good draw,
\[
  0\le W e^{\pi t E_*}-1\le
       3^N e^{-\pi t\Delta}
         +\sum_{r\ge1}(1+2\sqrt{N+r})^N e^{-\pi t r/2}.                \tag{1}
\]
The first term counts the other firsts by minimum separation, and the higher-grade count uses integrality and packing. Bound \(1+2\sqrt{N+r}\le(3+2\sqrt N)2^r\). Choose \(\varepsilon=\eta/(100 D H_0)\), and choose an integer \(t\) so the right side of (1) is \(\le\varepsilon/8\) by the geometric series. One can ensure \(t\ge 10N\log(3+2N)\) and take \(t=O(\Delta^{-1}(N\log(3+N)+\log(2/\varepsilon)))\). This is polynomial numerical temperature. In particular the single term \(e^{-\pi t E_*}\) approximates \(W\) to the requested relative error on the good event.

Request \(W\) with relative error at most \(\varepsilon\). From an ordinary positive scalar \(Z=\sum_x e^{-\pi t\|x-c\|^2}\) the identity \(W=e^{\pi t\|c\|^2}Z-1\) gives the same guarantee using \(O(t(N+1)+\log(2/\varepsilon))\) fractional bits and guard precision. Here \(W\ge e^{-\pi t N}\) on all trials. Keeping the nonzero-tail formulation separate avoids assigning its relative-error promise to a sampled or low-precision ordinary Gaussian.

Compute \(E'=-\log(W_{\rm approx})/(\pi t)\) with numerical error at most \(\varepsilon\). On good draws \(|E'-E_*|<\eta/(8D H_0)\). On *every* draw, replace the first term of (1) by \(3^N\) and retain the same upper bound on the higher grades. Consequently \(0\le\log(W e^{\pi t E_*})/(\pi t)\le\log(3^N+2)/(\pi t)<1/8\). The nearest integer to \(E'\) is always \(\mu\), even if the top score is shared. On a good draw rounding
\[
                       \frac{D H_0}{2\eta}(\mu-E')
\]
gives \(H_0 A(x_*)+b(x_*)\). Reduce to the centered remainder modulo \(H_0\), decode its positional digits and verify the original grade \(\mu\). A wrong trial cannot produce a false success because the grade was determined on every draw. This proves the constant expected number of scalar calls and all stated bit prices.

The one-term approximation has a useful exact geometric description. On the same good draw an exact minimizer of the ordinary rational form \(q'(x)=\|x\|^2-\gamma l(x)^2\) gives \(x_*\) after choosing the sign with positive \(l\). Choose rational \(\gamma>0\) with \(\gamma\|l\|_*^2\le1/(4(N+1))\). A higher original grade has \(q'(x)\ge(1-1/(4(N+1)))(\mu+1)>\mu\), whereas on the first shell this perturbation maximizes \(|l|\). Computing that minimizer is itself an optimization problem, and this one-direction perturbation generally breaks the cyclotomic mark. The estimates above provide a first-grade target for a forward algorithm. They do not compute the tail on an unrestricted input.
