# Review of the actual midpoint parameters and two-sided error

The construction in [TWO_SIDED_BLOCK_FLOOR.md](TWO_SIDED_BLOCK_FLOOR.md), SHA-256 `a35aedd0e93f15bc13e5f8ea12dd3fe646b7be53c43862b897dda0a4a11d9be9`, passes this review. The conclusion is a conditional bounded-error randomized reduction, not the one-sided reduction proved at the earlier exponent. This note checks the primary's actual midpoint choice, which can exceed one half when the prime is small. The [earlier independent audit](TWO_SIDED_BLOCK_FLOOR_AUDIT.md) also gives a valid alternative choice below one half and a quantitative sparse-zero argument.

## Sparse zeros, uniformly over every affordable tag

For fixed coefficient one-norm bound W and desired zero density tau, the primary chooses a bounded dyadic P and an empty interval (D,PD] among the orders of ratios of occupied exponential bases. On a progression modulo D, exactly the ratios whose orders divide D are merged. Every merged amplitude, after a monomial factor, is a nonzero integer polynomial of degree below D at a primitive 2D-th root. Its integer field norm is nonzero and has absolute value at most W^D. Therefore it cannot vanish in characteristic p when p>W^D. This deals with cancellations within a group without a genericity assumption.

Every remaining ratio has order greater than P after passing to the progression. Positive zero density gives a positive shift h bounded in terms of that density with many zero pairs. The difference F(v+h)-lambda^h F(v) removes one term and leaves every other coefficient nonzero. The density recurrence delta -> delta^2/32 and the primary choice P>16/tau_W keep every shift below P. The progression length tends to infinity with k; the bounded number of shifts then leaves a nonzero one-term exponential with a zero, a contradiction.

All thresholds depend only on W and tau and are effective. For the application W=6 and tau=epsilon/1000, these bounds have very large constants. The small-degree replay of the older construction is not a finite test of this asymptotic probability guarantee.

## Checking both failure probabilities

Write A=log_n(p), gamma=epsilon/1000, L=(2-A)/(2+A), and U=3-2A. For 1<=A<=sqrt(2)-epsilon and 0<epsilon<1/10,

\[
U-L=\frac{2(2-A^2)}{2+A}>1.5\epsilon.
\]

The primary chooses c within gamma of the midpoint. Thus both c-L and U-c exceed 0.749 epsilon. Also 1/6<c<0.68. With a=ceil(cd), every affordable nonzero even tag has integer squared coefficient norm 2, 4 or 6. Its coefficient one-norm is at most six.

For each fixed tag y and residual x, every nonzero evaluation of y fixes one independent coordinate of the uniform multiplier. The sparse-zero lemma therefore bounds the probability by p^{-(1-gamma)l}, including the reciprocal case where each coordinate has p^2 elements and l=2k. There are at most (2n+1)^6 tags and (2n+1)^{d-a} residuals. The base-n logarithm of the union bound, divided by d, is

\[
-\frac{(2+A)(c-L)}2+\frac{\gamma A(1+c)}2+o(1),
\]

which is at most -epsilon/2 for sufficiently large source sizes. This bounds the probability of any spurious low word on a NO input. It is not a deterministic exclusion.

For any assignment the existing second-moment estimate has exponent, divided by d, at most

\[
-\frac{U-c}{2}+(2-A)\gamma+10\gamma+o(1).
\]

This is at most -epsilon/4 eventually. Since s/d<=gamma, multiplication by 2^s changes the normalized exponent by at most gamma log_n(2), which tends to zero. Completion of all assignments and absence of every affordable nonroot tag consequently hold together with probability 1-n^{-Omega_epsilon(d)}. Their failures are combined by a union bound; independence of these events is unnecessary.

The sparse-zero threshold, ceilings and the constants in Q_block=O(d^2) are absorbed by a fixed source-size threshold. A finite rational mesh with integer power comparisons can choose the price and a prime-search cutoff within the strict margins. Exact comparison to an irrational exponent is not required.

## Fractional tags, compilation, and the error model

The guard n>32(Q_block+l ceil(log_2 p)) gives squared coefficient norm greater than eight for every new fractional tag in I^{-1}. Since a>d/6 and a is integral, h+1=d+a+1<=8a. Thus all fractional tags start above h+1. The earlier full-space perturbation and determinant-one rounding bounds continue to exclude them. On the common good event the integral low words are exactly the scored floor words, so the free canonical and same-rank scalar graph constructions apply with their existing quantitative margins.

Two-sided error is necessary for the unfiltered sampler as written. At multiplier b=0, the word x=0, y=1-X^{Q_block} satisfies both original checks and has base energy 2a<h. The perturbation bounds keep it below the decision cutoff even on a NO source graph. This draw has positive probability p^{-l}. Its small probability is accounted for by the union bound; it cannot be described as impossible. This example does not exclude a different screening algorithm.

The output remains a two-track coefficient-norm graph with H=1 modulo 2R and polynomial numerical dyadic modulus. The separate direct-sum padding can impose degree N=Q. The uniform prime-supply assumption is still unproved. The exponent sqrt(2) is where these two sufficient inequalities meet, not a proved complexity threshold for lattices or a practical parameter guarantee. Published manuscripts and frozen experiments were not changed for this review.

## Exact-oracle calibration and a shrinking margin

The [calibration addendum](EXACT_TAG_CALIBRATION.md) gives a valid additional exact decision query. Lower the tag price by delta=1/32 and test through h-2delta. Every affordable nonzero even tag is retained. A zero tag remains excluded, and an odd tag costs at least h-delta. Conversely a word in this new ball has tag squared norm below eight; restoring the price gives original energy below h+1, hence at most h by integrality. A positive calibration answer can therefore return NO for the draw, and a negative one certifies the premise needed for the scored query. Both instances can be constructed before either answer arrives: accept precisely when calibration says NO and the scored query says YES. Thus this is a one-sided randomized reduction with two nonadaptive exact decision queries. It is not a cheap standalone test or a one-sided many-one reduction. A bounded-error implementation of the oracle adds its own error probability.

The free scalar-graph compiler also applies to the calibration query. Fractional tags have squared norm greater than eight, giving calibration energy greater than 8(a-delta)>=h+3/4. Integral calibration energies lie on the grid (1/32)Z. Adding 1/64 to the cutoff puts it midway between adjacent grades, leaving an inverse-polynomial relative-error budget for the determinant-one approximation. Thus the two calls use the same target class.

The [quasipolynomial-window addendum](QUASIPOLYNOMIAL_PRIME_WINDOW.md) also passes. Its hypothesis is log_2 n<=(log_2(s+2))^B and p<=n^{sqrt(2)}/(s+2)^{100000}, uniformly in sufficiently large source size s. Set S=ceil(log_2(s+2)), J=log_2 n, w=10000S/J, and gamma=w/1000. The rational acceptance test (ceil(log_2 p)/J+w)^2<=2 implies w<sqrt(2)-1 and forces J to exceed a fixed large multiple of S. The hypothesis ensures that a successful degree is reached with J<=S^{O(1)}. For the prescribed dyadic d, eventually log_2 d<=2S, log_n d<=gamma/5, wd>=1000s, 1/J=o(w), and 1/d=o(w). These inequalities price the padding errors uniformly as w tends to zero.

Squared-energy-two tags are signed pairs and vanish at no primitive odd check, so their probability estimate needs no shrinking sparse-zero threshold. Grades four and six use the fixed zero fraction 1/4 and have residual budget at most d-3a. Compared with the grade-two exponent they gain at least 2c-A(1+c)/8>0.03 under the displayed parameter bounds. Their sparse-zero threshold is therefore independent of w. Assignment completion has main margin (3-2A-c)/2 of order w and error O(gamma+1/d+1/J). Both failure probabilities remain n^{-Omega(wd)}, and the union over 2^s assignments is absorbed. The construction and the final degree padding have quasipolynomial cost in s. This is a quasipolynomial-time complexity implication under an unproved arithmetic hypothesis, not polynomial-time hardness under that larger window.
