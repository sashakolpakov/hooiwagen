# Exact hidden principal-ideal SVP at all ternary sparsities

Let $n$ grow through powers of two, $R=\mathbb Z[X]/(X^n+1)$, and choose the coefficients $f_j$ independently with probabilities $\theta/2,\theta/2,1-\theta$ for $1,-1,0$. Write $k=n\theta$. The input is a Gram matrix and marked scalar action of the free module with squared norm $\|fx\|_2^2$, in an arbitrary integral basis and with an optional unknown common positive rational scale. Neither $f$ nor its support is supplied.

**Theorem.** Conditional on $f\ne0$, with probability $1-o(1)$ uniformly over $0<\theta\le1$, the complete first shell and witnesses for all successive minima are recoverable in zero-output-error expected quantum time $\exp(O(\log^3(2n)))\operatorname{poly}(\text{input bits})$ on each good input. The algorithm need not know $\theta$. For $k\ge\log^2 n$ the generator-acquisition portion has time $\exp(O(\log^2 n))\operatorname{poly}(\text{input bits})$. This guarantee uses only one-frequency anti-concentration, followed by Markov's inequality for the reciprocal trace. The probability of a good sampled instance and the expected time for a fixed good instance are separate assertions.

## A one-frequency anti-concentration estimate

When $k\ge\log^2 n$, take $\omega=e^{a\pi i/n}$ with $a$ odd and $Z=k^{-1/2}\sum_{j<n}f_j\omega^j$. Uniformly in $z\in\mathbb C$ and $1/n\le s\le1$,
$$
                     \Pr(|Z-z|\le s)\le C s^2 .
$$
For $r=|\xi|$, $u=r/\sqrt k$ and a direction $\phi$, put $F(j)=u\cos(aj\pi/n-\phi)$. The characteristic function is $\prod_{j<n}(1-\theta+\theta\cos F(j))$. Each factor has absolute value at most
$$
 1-\theta(1-|\cos F(j)|)\le
                   \exp[-c\theta\,\operatorname{dist}(F(j),\pi\mathbb Z)^2] .
$$
For $u\le1$, summing the squared cosines gives $|\Phi(\xi)|\le e^{-cr^2}$.

For $1\le u\le c_1 n$, choose a shift $h$ for which the amplitude of $F(j+h)-F(j)$ belongs to $[1/8,1/4]$. As $ah$ runs through residues modulo $2n$, the amplitudes include $2u\sin(\pi l/(2n))$, $0\le l\le n$. This list starts at zero, ends at $2u$, and successive entries differ by at most $\pi u/n\le1/8$ for suitable absolute $c_1$. Thus the squared distance modulo $\pi$ of the difference equals its ordinary square, whose mean over the $2n$ sites is half the squared amplitude. Circle distance satisfies
$$
 \operatorname{dist}(F(j+h)-F(j),\pi\mathbb Z)
 \le \operatorname{dist}(F(j+h),\pi\mathbb Z)+\operatorname{dist}(F(j),\pi\mathbb Z).
$$
Squaring and averaging gives an absolute positive lower bound for the mean squared distance of $F(j)$. The average over $n$ sites agrees because $F(j+n)=-F(j)$. Hence $|\Phi(\xi)|\le e^{-c_2k}$ throughout the intermediate range for an absolute $c_2>0$. This argument covers negative factors in the characteristic function.

The product of two translated and scaled functions $(\sin v/v)^2$ majorizes the disk indicator up to an absolute constant and has Fourier transform supported on $|\xi|\le3/s$. Fourier inversion bounds the probability by $Cs^2\int_{|\xi|\le3/s}|\Phi(\xi)|\,d\xi$. The disk lies below $c_1n\sqrt{k}$ for sufficiently large $n$. The Gaussian controls the inner integral, and the remaining region contributes $O(n^2e^{-c_2k})=O(1)$. This proves the stated estimate from the microscopic amplitude scale $1/n$ upwards. [Smoothing argument for bounded filters](RANDOM_INTEGER_FILTER_SVP.md)

## Spectral transfer and exact enumeration

Put $H_a=|f(\omega_a)|^2/k$. At a frequency and its sign-flipped root the two complex Fourier sums converge to independent standard circular Gaussians. Likewise four sums from two frequency pairs disjoint up to complex conjugation have independent limits. Indeed the covariance of all real and imaginary components is exactly $I/2$ by discrete Fourier orthogonality. In these fixed dimensions the independent triangular-array summands have norm $O(1/\sqrt k)$, which gives Lindeberg's condition. Applying this argument to any sequence of admissible frequency choices also proves uniformity. Among ordered pairs of pairs, only $O(n)$ overlap up to conjugation. Thus expectations and variances give convergence in probability of empirical means for any fixed bounded continuous test of a pair.

The small-ball bound gives $\Pr(\min_a H_a<n^{-2})=O(1/n)$ and $\Pr(H_a\le t)\le Ct$ for $n^{-2}\le t\le1$. After clipping the $H_a$ below at $n^{-2}$, the expected contribution of negative logarithms above cutoff $L$ is $O((1+L)e^{-L})$. The same control applies to the sum at the paired roots since it dominates either summand. Upper log tails are uniformly integrable by their bounded first moments. Clipping and Markov's inequality therefore give $\operatorname{av}\log H_a\to-\gamma$ and $\operatorname{av}\log(H_a+H_{\tau a})\to1-\gamma$ in probability, where $\tau$ flips the root sign. Here the pair sum has a limiting gamma law of shape two. Parseval and the binomial variance give $\operatorname{av}H_a=\#\operatorname{supp}(f)/k\to1$ in probability.

These are precisely the hypotheses of the pointwise Chebyshev ratio criterion: the average log of $1+H_a/H_{\tau a}$ tends to one. For the true acquired ratio $y=h/\tau h$, the identity $(1+1/y)(h)=(h+\tau h)$ provides the positive-generator ideal. The average-to-geometric-mean ratio of $h+\tau h$ tends to $2e^{\gamma-1}<1.32$, so the trace algorithm recovers its planted generator among its candidates. Division and prescribed-norm testing supply and verify the hidden coefficient chart. Ratios and all normalized tests are independent of the unknown common scale. [Hidden ratio-to-sum theorem](RATIO_TO_SUM_FILTER_ACQUISITION.md) · [Explicit pointwise stencil](RECIPROCAL_RATIO_STENCIL.md)

Integrating the same one-frequency bound gives $\mathbb E\min(n^2,H_a^{-1})=O(\log n)$, including the possible zero event. Markov and the simultaneous no-clipping event give $\operatorname{av}H_a^{-1}=O(\log^2 n)$ with probability $1-O(1/\log n)$. The measured trace product $\chi=(\operatorname{av}H_a)(\operatorname{av}H_a^{-1})$ is invariant under common scaling. Following the verified-chart algorithm, impose a fixed $O(\log^2 n)$ cutoff and enumerate the whole Fincke–Pohst ball through the common squared length of the generating axes. The ball contains $n$ independent vectors. The dual-axis bound charges $n^{O(\chi)}$ nodes with polynomial exact bit work per node. Each accepted chart certifies the answer on the original input. Incomplete quantum acquisition passes may be repeated. [Isometry verification and exact enumeration](HIDDEN_RANDOM_PRINCIPAL_IDEAL_SVP.md)

## Hidden filters of small support

For $k\le\log^2 n$ let $s=\lceil D\log^2(2n)\rceil$ with a fixed $D>e^2$. Conditional on $f\ne0$, the probability of more than $s$ nonzero coefficients tends to zero uniformly. For $k\ge1$, use $(ek/s)^s$ as a binomial upper-tail bound and $\Pr(f\ne0)\ge1-e^{-1}$. For $k<1$ the denominator is at least $k/2$, leaving a bound $2(e/s)^s k^{s-1}$. The conditioning matters at very small $\theta$, when the zero polynomial can be common.

Enumerate every nonzero ternary $g$ of support at most $s$ and try a certified marked isometry to the model $gR$. If $G$ is the supplied Gram and $G_g$ its model counterpart in the rotation basis, the positive scale must be $c=(\det G/\det G_g)^{1/n}$. Test the rational root exactly, use the metric $c G_g$, and verify any proposed integral basis is unimodular and preserves both the marking and Gram. More explicitly, extract the marked ideal presentation $(I,q_\alpha)$ once. Set $w=cg\bar g/\alpha$, test $I\bar I=wR$, then use the deterministic polynomial-time prescribed-norm generator test for $I=vR$, $v\bar v=w$. A verified $v$ carries the template back to the supplied basis. Ideal operations and the prescribed-norm test have polynomial bit cost on both true and false templates. [Marked basis test](HIDDEN_RANDOM_PRINCIPAL_IDEAL_SVP.md) · [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373#page=2)

Any verified template suffices. Enumerate ordinary integer coefficient words in $\mathbb Z^n$ of squared length at most $\|g\|^2\le s$, and test membership in $gR$ using the inverse of its nonsingular integral multiplication matrix. The nonzero signed rotations of $g$ include $n$ independent vectors in this ball. Return all transformed shortest words and independent witnesses at each successive minimum, applying the verified common squared scale $c$. There are at most $n^{O(s)}$ templates and enumeration nodes, by encoding a coefficient vector using at most $s$ signed unit-coordinate increments. The small-support branch using the prescribed-norm test is deterministic classical. Dovetail the small-support and spectral algorithms so the running time on a good input is controlled by whichever guarantee applies.
