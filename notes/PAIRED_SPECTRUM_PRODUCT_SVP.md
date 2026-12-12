# A paired product finds a shortest value beyond the uniform determinant cutoff

Let L be uniform on [−a,a], a=21/10, and let X=exp(L+ε((L/a)²−1/3)), ε=1/500. Pair L with −L. The geometric mean of X is one and the paired log ratio is 2L. One fourth of the expected absolute difference of two independent log ratios equals a/3=0.7>log 2. The log energy of exp(L) equals
\[
 a/3-\pi^2/(6a)+(2a^2)^{-1}\sum_{k\ge1}(1-e^{-2ak})/k^3.
\]
Indeed the log difference of two exponentials equals max(L,L′)+log(1−exp(−|L−L′|)), and |L−L′| has density (2a−t)/(2a²). Using π²<10 and the first positive term gives a lower bound above 0.017. As a function of exp(L), X has derivative at least exp(−ε/3)(1−2ε/a), whose log exceeds −0.003. Thus X still has positive log energy. Its mean is between exp(−ε/3)sinh(a)/a and exp(2ε/3)sinh(a)/a, strictly between 1.90 and 1.93. Its nonconstant paired product is exp(2ε((L/a)²−1/3))<1.01.

**Realization.** In each dyadic degree n take the n/2 midpoint quantiles of L. Assign the pairs of opposite quantiles to the orbits of the half-turn τ on the real embeddings in random order and with independent uniform orientations. With probability tending to one all nonconstant power-basis coefficients of the assigned embedding values are o(1). Indeed each position has the same expected value. Each normalized nonconstant Fourier sum therefore has expectation zero, and transposing two pairs or flipping one orientation changes it by O(1/n). Exposing the permutation gives martingale differences of the same order by coupling the remaining completions by a transposition. Exposing orientations adds O(n) such differences. Bounded differences applied to real and imaginary parts and a union bound give failure probability O(n exp(−c√n)) at tolerance O(n^(−1/4)).

Round the independent inverse Fourier coefficients to multiples of n⁻³ and impose conjugation symmetry exactly. This gives a totally real α with embedding errors O(n⁻²) and polynomial bit length. Use av(αx x̄) on R, clearing denominators by a common scaling. Before scaling its diagonal is A=av(α), its maximum absolute off-diagonal is o(1), and the least eigenvalue is bounded away from zero. Hence a word through A has squared coefficient length at most a fixed K and coefficient ℓ₁ norm at most K by integrality. Its energy is at least A times its ordinary squared length minus o(1)K². Exactly the 2n signed axes minimize for large n.

For every shortest word the cofactor is one and the projective line score tends to exp(0.7)>2. Every fixed common scalar polynomial metric of rank d>1 on consecutive nonnegative monomials also fails its sufficient determinant inequality eventually. Hadamard applied at d independent limiting samples bounds the log normalized determinant plus expected log evaluation norm below by (d−1)/2 times their positive log energy. The integrand is continuous on the common compact support, so empirical averages converge. This applies to any fixed finite set of these metrics. It makes no inference from the negative-infinite log energy of the finite empirical law itself. [Line proof and comparison](PROJECTIVE_RATIO_NORM_DESCENT.md)

**Recovery.** For the physical value b of any minimizing axis, search first for w=bτb in the half-degree relative norm ideal of V. Its normalized mean is below 1.01. Given w, the congruence for b² selects a single affine class modulo (1−ζ)^(n/2)V, and the determinant gain of √2 permits the positive scalar trace step at 1.93g. The original normalized cofactor is below two, so prescribed-norm completion recovers a minimizing word. These steps use only the marked Gram. In each proposed generator's rotation basis check the spectral floor, diagonal, and maximum absolute off-diagonal. The displayed coefficient-norm argument gives an exact certificate that only signed axes attain the minimum; on the true branch it passes. Repeating until certification gives the complete shortest shell with zero output error in expected quantum quasipolynomial time on each promised input. [Product theorem and affine lift](RELATIVE_PRODUCT_VALUE_LIFT.md)

A second choice takes the increasing normalized Möbius transform from the [interval certificate](../code/experiments/mobius_trace_shape.py), again pairing opposite quantiles. The transformed law has a compact positive support, mean between 1.7348047 and 1.7349611, mean log zero, positive log energy and expected log-maximum exceeding log 2. Opposite order statistics give equality in the triangle bound for the actual projective score. The paired product mean is below 1.167338. The same realization and recovery work. These are families above the universal threshold. The interval calculations concern the limiting distributions and do not simulate the quantum algorithm.

## What a failure of the line test says about the product

There is a quantitative implication even when the pairing is unknown. Let X,Y be two positive variables of the same law, supported on [a,b] with a>0, and let T=log X and U=log Y. If primes denote an independent copy of the whole pair, put
\[
 d=\mathbb E\log\max(X,X')-\mathbb ET-\tfrac14\mathbb E|(T-U)-(T'-U')|.
\]
Let P₀ be the mean product in the opposite-quantile coupling of the marginal law. Then
\[
             0\le \mathbb E(XY)-P_0
                \le {b^2-a^2\over2}\sqrt{\log(b/a)\,d}.
\]
To prove it, the triangle deficit identity gives d=E min((T−T′)₊,(U−U′)₊). At thresholds s,t the excess H of the joint survival probability over its Fréchet lower bound is the smaller of the probabilities in the upper-right and lower-left rectangles. Its square is bounded by their product. Integrating this product on the log scale and using independent copies gives E[(T−T′)₊(U−U′)₊]≤log(b/a)d. The mean product excess on the physical scale is the integral of exp(s+t)H(s,t) ds dt. Cauchy–Schwarz gives the stated constant.

For the law used in the [marginal upper example](../code/experiments/hybrid_trace_marginal_limit.py), every pairing for which the actual line criterion fails has d≤J−log 2. The support bounds and an opposite-quantile quadrature then imply mean product below 1.644 on *every* such pairing. Thus the line or product test covers all couplings of this particular limiting law, which evaded the two marginal tests. The bounded support is important: a uniform proof for unrestricted metrics would have to control the contribution of rare large products. [Interval certificate with 4,096 quantile bins](../code/experiments/hybrid_pairing_rescue.py)


An independent outward-rounded quadrature on the same marginal gives the upper bound 1.642669261 whenever the line score reaches two. This certificate uses 32,768 angular cells for the antitone product and 4,096 quantile bins. [Standalone check](../code/research-audits/hybrid-trace-line/check_all_couplings.py)
