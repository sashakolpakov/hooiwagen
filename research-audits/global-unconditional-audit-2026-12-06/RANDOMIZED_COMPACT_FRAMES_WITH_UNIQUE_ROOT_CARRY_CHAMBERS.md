# Randomized compact frames with unique root-carry chambers

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

An acquired unary frame can be perturbed by a small, explicitly sampled integral scalar so that a fixed unknown original first has a unique coefficient crossing. The perturbation is classical, and its effect on every original word and on the frame index is deterministic. A polynomial bank of positive half-integers then contains an adjacent root-carry chamber of that first. Repeating the construction covers all original firsts with declared confidence. No carry is observed merely by forming this bank, and no useful affine radius or original-word recovery probability is inferred.

The initial frame may be the shifted-Gaussian frame of Chapter 42. The new perturbation is not asserted to have the distribution of a narrower Gaussian on the original ideal. Its finite coefficient randomness and its inverse remainder are both paid directly.

## 1. Input and the operation

Let n>=2 be a power of two, K=Q(zeta_(2n)), and R=Z[zeta]. Let I be an actual fractional R-ideal with its original positive rational invariant metric. A unary marked lattice can be put in these written coordinates by exact field-linear algebra. Retain the original metric and every exact transport throughout.

Suppose an actual nonzero F0 in I has been acquired and certified, and put

    V0=F0^(-1) I,       Q0=[I:F0 R]^(1/n).

Assume the deterministic frame certificate implies

    q0(x/F0)<=1/4                                      (1)

for every original first x, where q0 is the coefficient norm. The accepted Chapter 42 construction supplies this, with Q0 polynomial in n at fixed declared parameters. It does not require the ideal to be principal or an original first to be supplied.

Choose the integers

    G=2^16 n^4,       A=8G n^2,                         (2)

and let M be the least power of two satisfying

    M>=2^20 G n^8.                                    (3)

The sampler below returns an integral scalar g in R or recognized failure. On every accepted branch it verifies

    ||g||_1<=A,

where this is the sum of absolute power-basis coefficients. Set

    F=F0(M+g),       V=F^(-1)I.                        (4)

All embeddings of M+g lie within A of the positive real number M. In particular M+g is nonzero. Write

    Q=[I:FR]^(1/n).

The following deterministic relations hold for every accepted output:

    (M-A)Q0 <= Q <= (M+A)Q0,
    q0(x/F) <= q0(x/F0)/(M-A)^2.                       (5)

The first follows from the absolute field norm of M+g. The second follows from multiplication at the complex embeddings. The exact original objective on V is still z -> q_I(Fz). Its rational Gram and the inverse transport are computed exactly. Thus no original first is lost in preprocessing.

If F0 was locally almost isometric after canonical scaling, multiplication by M+g changes those inequalities by the explicit factors M-A and M+A. Since A/M is smaller than an inverse polynomial, this remains a compact almost-isometric frame. In particular the new Q is polynomial in n whenever Q0 is. The relatively large polynomial in (3) is not claimed to preserve Chapter 42's sharper O(n sqrt(log n)) scale.

## 2. Finite coefficient randomness

For the probability proof let h_0,...,h_(n-1) be independent standard real Gaussians. The actual algorithm uses only finitely many uniform bits to construct rational approximations hhat_i, and then sets

    g_i=nearest_integer(G hhat_i),       g=sum_i g_i zeta^i.

There is a coupling under which

    |g_i-G h_i|<=1                                    (6)

whenever every |h_i|<=4 sqrt(n). Here and below the continuous variables are proof devices, not sampled real oracles.

For explicit bounded implementation, draw independent uniform b-bit midpoint indices, where

    b>=24n+ceil(log2(256G)).

Couple each midpoint to the uniform real number in its dyadic cell, apply the inverse normal distribution function, and approximate that inverse at the midpoint to absolute error at most 1/(128G). On the event |h_i|<=4 sqrt(n), the relevant cell stays in the slightly larger inverse-normal interval [-4 sqrt(n)-1,4 sqrt(n)+1]. There the inverse derivative is smaller than 2^(24n). The cell displacement and the stated approximation therefore give |hhat_i-h_i|<=1/(64G). Nearest-integer rounding then proves (6).

All finite midpoint quantiles lie in [-b-1,b+1]. On this interval the normal density has a computable lower bound 2^(-O(b^2)), so bounded bisection with a certified normal-CDF approximation computes the required quantiles in polynomially many bit operations. For example, Taylor approximation of exp(-t^2/2) on that bounded interval, with a proved remainder and a rational approximation to its normalizing constant, suffices. Comparisons near equality stop once the quantile interval has the required width; no exact transcendental sign oracle is needed. Every branch has polynomial height and a fixed polynomial clock.

Finally test ||g||_1<=A exactly. If the test fails, return recognized failure. On the Gaussian event

    Hgood={max_i |h_i|<=4 sqrt(n)},

equation (6) gives ||g||_1<=4G n^(3/2)+n<=A, so that event always passes. Also

    Pr(Hgood fails)<=2n exp(-8n)<1/128.                 (7)

Rejecting this written size test does not condition on an unknown first or a useful carry.

## 3. Quantitative anti-concentration with arbitrary means

Fix any nonzero x0 in V0 satisfying

    E=q0(x0)<=1/4.

For the application x0=x/F0, where x is any fixed original first. The argument is uniform in this x0 and hence remains valid conditional on any previously accepted F0.

The negacyclic multiplication matrix of x0 has rows which are signed rotations of its conjugate coefficient vector. Every row has squared norm E. For distinct rows r_i,r_j, either signed difference has squared norm at least

    ||r_i +/- r_j||^2 >= 4E/n^2.                       (8)

Indeed its norm is the norm of (1 +/- zeta^(j-i)) times a rotated conjugate of x0. At every embedding the first factor has absolute value at least 2 sin(pi/(2n))>=2/n. It never vanishes for 0<|i-j|<n. This proof needs no lower bound on the smallest embedding of x0.

Introduce the continuous linear approximation

    L=x0/M - G x0 h/M^2,

and the positive proof threshold

    Delta=G sqrt(E)/(128 n^3 M^2).                     (9)

For each i<j and either sign, L_i +/- L_j is a real Gaussian with an arbitrary mean and standard deviation at least

    2G sqrt(E)/(n M^2).

A real Gaussian of standard deviation s has probability at most 2d/(s sqrt(2pi)) in any interval of radius d, independently of its mean. Consequently

    Pr(|L_i +/- L_j|<Delta)<=1/(128 n^2).

There are n(n-1) such signed pairs, so with probability at least 127/128 all of them have absolute value at least Delta. No independence between pairs is used. In particular deterministic unequal coefficient means cause no problem.

## 4. Integral rounding and the nonlinear inverse

On Hgood, replace G h by the actual g. By (6), each coefficient of x0(g-Gh) has absolute value at most sqrt(n E). Thus the change in any signed coefficient pair of the linear approximation is at most

    2 sqrt(n E)/M^2 <= Delta/4.                        (10)

The last inequality follows from G=2^16 n^4; it is deliberately loose.

The exact inverse identity in the field is

    x0/(M+g) = x0/M - x0 g/M^2 + Remainder,
    Remainder = x0 g^2/[M^2(M+g)].                     (11)

On every accepted branch, multiplication by g has operator norm at most A in the coefficient metric and M>=2A. Therefore

    ||Remainder||_2 <= 2 sqrt(E) A^2/M^3.

The effect on any signed coefficient pair is at most 4 sqrt(E) A^2/M^3. From A=8G n^2 and (3),

    4 sqrt(E) A^2/M^3 <= Delta/4.                      (12)

For example (12) already follows from M>=2^17 G n^7, which is weaker than (3).

Write z=x0/(M+g)=x/F, and t=max_i |z_i|. Combining (9)--(12), on the joint good event every pair of distinct absolute coefficient values is separated by at least Delta/2, since

    ||z_i|-|z_j||=min(|z_i-z_j|,|z_i+z_j|).

Also

    t<=2 sqrt(E)/M.

The gap is therefore much larger than the square of the largest coefficient:

    (Delta/2)/t^2 >= G/(1024 n^3 sqrt(E))
                   >= G/(512 n^3)=128n>8.             (13)

In particular z has a unique largest absolute coefficient, and the gap to the second largest exceeds 8t^2. By (7) and Section 3 this event, together with acceptance of the written size test, has probability greater than 3/4. All constants and algorithmic choices are independent of E and x0; neither is computed by the sampler.

## 5. A unique first crossing at an acquired half-integer

Use coefficientwise centering in [-1/2,1/2). Suppose the event of Section 4 holds. Let t2 be the second largest absolute coefficient, and let b=1/(2t) be the first boundary time. If t2>0, (13) implies

    1/(2t2)-1/(2t)=(t-t2)/(2tt2)>1.                   (14)

When t2=0 the next boundary time is infinite. Thus no second coordinate can reach a boundary within one full step after the largest one. Here t<=1/M<1/18.

Choose a positive half-integer c as follows. If b is not a half-integer, take the preceding half-integer. If b is a half-integer and the unique largest coefficient is positive, take c=b-1. If that coefficient is negative, take c=b. These choices are only used to prove that the bank below contains a suitable c; the algorithm does not inspect z.

The endpoint convention gives cz already in the coefficient cube and

    y0=cz,       y1=[(c+1)z],
    w=(c+1)z-y1 in {+/-zeta^i:0<=i<n}.                (15)

Equation (14) excludes every other wrap. The winning coordinate crosses only once because (c+1)t<=1/2+t<3/2. This handles the included negative lower boundary and excluded positive upper boundary exactly.

The finite bank is source-computable. Choose an integer P0 with Q0<=P0<=2Q0 by ordinary integer root bounds, and put

    Qmax=(M+A)P0,
    Jmax=ceil(n Qmax/2)+2.                             (16)

For every nonzero z in V, the integral ideal (z)V^(-1) and AM--GM give q0(z)>=Q^-2. Hence t>=1/(sqrt(n)Q), so b<=sqrt(n)Qmax/2. Enumerate all c=j-1/2 with 1<=j<=Jmax. The c above is in this bank. Neither the numerical quotient order [I:FR] nor its individual cosets are enumerated.

If one instead samples the actual half-phase Fourier law, its unique crossing entry has the already proved mass at least 4/(pi^2 n Qmax^2), with that numerical accuracy charged. This is optional. The polynomial bank (16) requires no Fourier sampling at all.

The two carry sign conventions should not be conflated: (15) uses w=(c+1)z-y1. The functional y1-y0-z used by the affine unit-fiber reader equals -w. Both are signed roots, and the reader's single unit fiber handles their rotations.

## 6. All original firsts, confidence and costs

One accepted F0 simultaneously retains all original firsts in (1). Conditional on this F0, each fresh perturbation gives a root-carry chamber for each fixed first with probability at least 3/4. The first may depend on the original input, but not on the fresh perturbation. No ordering or tie choice is changed after that perturbation.

An ordinary n-dimensional lattice has at most 3^n shortest nonzero words: open balls of radius half the minimum length about those words are disjoint and lie in the ball of radius three halves that length. Thus K independent perturbations miss some original first with probability at most 3^n 4^(-K). Taking

    K=ceil(2n+log2(1/delta))+2

is sufficient for failure at most delta. A failed written size test simply contributes no frame in that trial. The lower probability already includes this possibility. Add the separately allocated recognized-failure budget of acquiring F0. These are bounded repetitions, not retries conditioned on an unobserved carry.

Each accepted frame has an exact rational original metric and index. Field multiplication, inversion, index computation and the list of pairs (F,c) have polynomial original bit cost. The coefficient random bits, scalar G, M, the bounded quantile computations, and every half-integer bank are polynomial in n and the written cap parameters. Since M<2^21 G n^8, Qmax is polynomial in n for the Chapter 42 starting frame at fixed accuracy parameters. The bound is independent of original metric spread. The original-height exponent is fixed.

Starting from the Chapter 42 frame, the only quantum work needed for this formation theorem is its already charged canonical/Gaussian preparation. The additional perturbation and chamber enumeration are classical. The total remains strict quasipolynomial in n and polynomial in original bit height and log(1/delta); at a supplied F0 it is classical polynomial under its polynomial-Q0 promise.

## 7. What this bank does and does not supply

The output is a finite source-derived bank of actual frames and adjacent scalar chambers. With the declared confidence it contains a unique-root first-crossing chamber for every original first. This is stronger than the previous paid nonzero-carry event, which allowed many simultaneous tied coordinates to wrap.

It does not output the unknown first, the actual centered tags, or a flag identifying the occupied chamber. In particular no expectation is conditioned on knowing the carry. A canonical section still has to retain that actual pair, and the original affine or quotient reader must pass its own metric/radius test. The diagonal neutral-line diagnostic still applies at a high normalized first minimum. Neither the frame's anti-concentration nor chamber enumeration supplies a lower bound for that additional joint event.

The present theorem therefore removes ties as a concrete formation obstacle. It is not a general original-shortest-word algorithm, a useful proper-ideal-rate theorem, or an assertion that all root crossings have short residuals.

## 8. Sources and readback

The initial source-wide frame is the proved [shifted module-Gaussian construction](SHIFTED_GAUSSIANS_AND_LOW_SCALE_CANONICAL_FRAMES.md), developed in [Chapter 42](../../manuscript/advent-2026-working/COMPACT_CANONICAL_FRAMES_AND_JOINT_FOURIER_EQUATIONS.md). The signed-row separation and bounded coefficient-Gaussian implementation are adapted from the earlier one-coefficient-wrap multiplier argument. Sections 2--4 give their complete proofs here, applied to an inverse frame with its exact second-order remainder explicitly bounded.

The half-open crossing convention and optional actual sine-law mass are those of the [adjacent-crossing proof](ADJACENT_FIRST_CROSSINGS_NEUTRAL_LINES_AND_AFFINE_CENTERS.md). The actual [affine unit-fiber reader](AFFINE_UNIT_CARRY_FIBERS_OF_JOINT_FOURIER_SECTIONS.md) and its remaining metric gate are kept separate.

This note supplies the classical post-perturbation, quantitative inverse analysis, finite Gaussian implementation, original-first quantifiers and complete formation cost. A polynomial chamber bank avoids a Fourier label lottery; it does not identify the occupied chamber or establish the separate affine gate.
