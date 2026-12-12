# Preparing a native shell from broad character windows

Let \(X\) be a duplicate-free physical digit source at a fixed cap, equipped with its original syndrome \(s(x)\in\mathbb F_p\). Write \(A\ge |X|\) for any input-computed upper bound. Energy grades and literal prefixes restrict the same source. The desired state is uniform on the physical words with syndrome zero at the least positive occupied grade. The following reduction uses character-weighted outer moments on broad intervals. Its error bound applies to every physical prefix on the same random tape.

## An arithmetic progression suffices as the probe

For \(2\le M\le p\), set
\[
 K_M(z)=\left|\frac1M\sum_{a=0}^{M-1}e_p(az)\right|^2,
 \qquad e_p(z)=\exp(2\pi i z/p).
\]
The probe progression need not be a set of physical words. It is a family of additive characters applied to the actual physical syndrome. For any foreign residue \(s\ne0\) and uniform \(t\in\mathbb F_p\), orthogonality gives \(\mathbb E K_M(ts)=1/M\). Take \(h\) independent multipliers and weight a word by \(K(x)=\prod_{j=1}^h K_M(t_js(x))\). All native weights are one and all foreign weights are nonnegative. Hence, with \(M^h\ge16A\),
\[
 \mathbb E\sum_{x\in X:s(x)\ne 0}K(x)\le 1/16,
 \qquad
 \Pr\left[\sum_{x\in X:s(x)\ne0}K(x)>1/4\right]\le 1/4.
\]
One successful draw bounds the foreign weight on **every** prefix and grade restriction by \(1/4\). If each corresponding weighted count is evaluated with additive error at most \(1/8\), rounding gives its exact native count on that draw. Use the median of the rounded counts across \(O(\log(1/\epsilon))\) independent draws. With probability at least \(1-\epsilon\), a majority of draws work across the entire domain. This avoids a union bound over prefixes and permits a single random tape for the reversible count oracle. A successful exact-count oracle identifies the least occupied grade and supplies conditional prefix rotations for uniform preparation there. The all-zero word is excluded by the initial source or by querying positive grades.

## Use one window per squared probe

For a trial word, put \(z_j=\operatorname{ctr}_p(t_js(x))\). On the central interval \(|z_j|\le p/M\), approximate the complex normalized geometric sum by a Taylor polynomial in \(z_j/(p/M)\). The normalized coefficients are obtained from integer power sums. The error at degree \(D\) is at most \((2\pi)^{D+1}/(D+1)!\), using the integral remainder along the real axis. Squaring the modulus on that real interval just multiplies two polynomial coefficient arrays.

Off the center, use \(u=e_p(z_j)\) and the expression
\[
 K_M(z_j)=\frac{2-u^M-u^{-M}}{M^2(1-u)(1-u^{-1})}.
\]
Bin the distances from zero separately on the two half circles into \(O(\log M)\) dyadic intervals. On an interval with distance from zero between \(a\) and \(2a\), both reciprocal factors are analytic in a disk of radius \(3a/4\) about the interval's midpoint. Their absolute values there are \(O(p/a)\). The bin's normalized radius is at most \(2/3\). Thus a Taylor polynomial for their product, including \(M^{-2}\), attains absolute error \(\nu\) at degree \(O(1+\log p+\log(1/\nu))\). Use either sign for the negative bins. If desired, merge a narrow last bin with its neighbor. The enlarged ratio is at most four, and a disk of radius four-fifths of the positive midpoint gives normalized radius at most three-quarters and stays a fixed fraction of that midpoint from the poles. When \(p/M\ge2\), this makes the **individual** bin widths \(\Omega(p/M)\), up to integral endpoint conventions.

Each numerator has at most three phase terms. For all \(h\) factors together the outer oracle therefore needs moments of the form
\[
 \sum_{x\in X_{e,\pi}}e_p(c s(x))\prod_{j=1}^h z_j^{a_j}
              \prod_{j=1}^h 1[z_j\in I_j].
\]
Here \(X_{e,\pi}\) uses the exact original energy grade and physical prefix. Use the bin shifts and scales in the polynomial coefficients, or have the oracle return the corresponding normalized moments. There are at most \((\operatorname{poly}(\log p,\log A,h))^{O(h)}\) calls per weighted count. Use per-factor uniform kernel error \(O(1/(hA))\), with a sufficiently small absolute constant, then compute the stated finite linear combination to enough precision that the total count error is at most \(1/8\). Degree, expanded coefficient bit heights and moment magnitudes have polynomial logarithmic bounds in the input and finite term counts. The squared probe needs one interval per multiplier because both conjugate factors depend on the same residue.

In the hard exponential prime band and a physical source of size at most \(\exp(O(n))\), one can pick constant \(h\) and the least integral \(M\) with \(M^h\ge16A\). Taking a larger constant \(h\) makes each required window as broad as \(p^{1-\eta}\), up to constants, for any fixed \(\eta>0\). Joint intersections of broad windows can still be tight. The theorem requires an affordable oracle for their **joint weighted moments** on the original physical source. Individual window widths do not give that bound. If the outer domain already consists of short weighted AP descriptions, the [fixed-frequency contraction](GEOMETRIC_FOURIER_CONTRACTION.md) supplies the moment price, and direct native counting may already be available on the same domain. The useful additional case is an outer transfer that prices these coarse moments before it can price an exact native slice.

Ordinary additive moments suffice on sources with a certified sparse boundary collar. At an unrestricted first-shell cut, individual random broad masks can instead have exponential rank and their collars can contain exponentially many actual words. [Boundary repair](BROAD_WINDOW_COLLAR_REPAIR.md) · [Stochastic rank bound](STOCHASTIC_BROAD_WINDOW_RANK.md)

## Finite physical check

The replay constructs the normalized squared-probe polynomials from the field and energy cap, accumulates finite weighted counts, then rounds and takes their common median on every physical prefix and energy grade. The degree-eight input \(p=337,\omega=191\) has 6,864 nonzero physical records through its input LLL cap. Nine draws of three length-48 probes recover all 16,762 grade-prefix counts and all 16 shortest words at grade six. The total foreign weights are between 0.00010 and 0.0530 on these draws. The finite outer oracle enumerates the physical records and serves the polynomial weights by their literal values on the bins. It tests recovery and precision on an actual input, with no claim of a general price for joint moments. [Replay](../code/experiments/broad_native_fourier_windows.py)
