# Fixed-frequency bilinear sums over compressed arithmetic progressions

Let `e_p(z)=exp(2πiz/p)` for a written prime `p`. The expression

\[
S=\sum_{0\le x<N}e_p(\xi x)\prod_{j=1}^h\sum_{0\le y<M_j}e_p((b_j+a_jx)y)
\]

is computable to any additive error `delta` in polynomial bit time in the written data and `log(1/delta)` for every fixed `h`. No smallness assumption on `a_j N M_j / p` is needed. Signed AP list contractions expand linearly in the written term choices, and arbitrary AP offsets contribute only linear phases on the retained outer coordinate. Centered residues in this argument are local real variables of a scalar rational function.

## Geometric sum on dyadic modular bins

For `z=(b+a x) mod p`, use `G_M(z)=(1-e_p(Mz))/(1-e_p(z))` when `z` is nonzero and `G_M(0)=M`. More usefully, if `M≤p`, handle the entire central bin `|ctr_p(z)|≤floor(p/M)` by its direct Taylor sum

\[
G_M(z)=\sum_{k=0}^D \frac{(2\pi i z/p)^k}{k!}\sum_{y<M}y^k+R_D(z),
\qquad |R_D(z)|\le M (2\pi)^{D+1}/(D+1)!.
\]

The power sums have a recurrence from telescoping `(y+1)^(k+1)-y^(k+1)`. The center therefore requires only a broad modular window, including zero, rather than a special count of its zero residue. If `M>p`, a full cycle contributes `p * 1[z=0]`. A supplied exact outer AP representation also prices that congruence, and the residual length is at most `p-1`.

Away from the center, split positive distances on each half-circle into bins `[a,b]` with `1≤a≤b≤2a` and `b≤p/2`, and use the appropriate sign. In the local variable `w` centered at `c=(a+b)/2` with radius `R=3a/4`, the nearest poles are at distance at least `a/4` outside the disk. Indeed `Re(w)` lies in `[a/4,7p/8]` and `|Im(w)|≤3p/8`. The identity `|sin(u+iv)|²=sin²(u)+sinh²(v)` gives `|1/(1-e(±w/p))|≤4p/a` in this disk. The normalized variable `(w-c)/R` has magnitude at most `2/3` on the bin. Cauchy's estimate gives absolute Taylor tail at most `12(p/a)(2/3)^(D+1)`. The coefficients are computed by formal division of the power series of the denominator. The two numerator terms represent two linear phases in `x`. A product of `h` such expansions has at most `2^h` linear phases on each of `O(log p)^h` joint bins. A telescoping product bound incorporates the actual masses and signed coefficient heights by adding their logarithms to the required degree. Polynomial weights in inner index `y` use ordinary power sums in the center and the Euler operator `(u d/du)^ell` on `(1-u^M)/(1-u)` otherwise. The weighted numerator is a polynomial-size sum of powers of `u` or `u^M` times poles of order at most `ell+1`. Polynomial outer weights directly multiply the final moment weights.

## Contract the outer moments

For each bin system the exact outer moment is a polynomially weighted linear character sum over

\[
0\le x<N,\qquad l_j\le b_j+a_jx-pk_j<u_j.
\]

All wrap variables are unique. This is a bounded lattice polytope in dimension `h+1`, with logarithmic heights. The same construction works for a written low-dimensional outer polytope by replacing `a_j x` with an affine form on its coordinates. The inner progression endpoints are fixed. Compute the short rational generating function and apply Euler derivatives before specializing the variables to the desired `p`th roots of unity. To evaluate individual rational terms whose factors vanish, replace each argument by its root value times `exp(v_i t)` for an integer vector `v` nonorthogonal to every written denominator exponent. For example test points on the moment curve, avoiding at most one bounded-degree root set per factor. Take the constant Laurent coefficient of each term along this one-parameter path, then sum those coefficients. The full polynomial generating function is regular. A nonvanishing root denominator has absolute value at least `4/p`, while a vanishing factor has first nonzero coefficient an integer of magnitude at least one. The finite number of needed Taylor coefficients of all exponents and reciprocals therefore have polynomial-log heights in the data, degree and dimension, and certified approximations obtain the requested absolute accuracy. Pole orders are bounded by written denominator counts and mark degrees. Charge the individual coefficient magnitudes before cancellation.

With `h` polylogarithmic, use the dimension-explicit signed decomposition bound, rather than reasoning solely from fixed-dimensional polynomiality. For `O(h)` facets one has at most `binom(O(h),h)` normal cones after integer-equivalent simple perturbation. The arithmetic cost of classical signed cone decomposition is bounded by the normal-cone count times `2^O(h)·(log² Δ)^(h log h)` and written polynomial factors. The bins and mark monomials introduce powers `(poly(log p, log(1/delta), data))^O(h)`. See Gribanov, Shumilov and Malyshev, §1.4, equation (1), for the classical bound. [Dimension-explicit bound](https://arxiv.org/pdf/2110.01732)

## Elementary Euclidean formulas for one cut

Write

\[
F(a,b,m,N;U,V)=\sum_{x<N} U^x V^{\lfloor(ax+b)/m\rfloor}.
\]

Reduce `a,b` modulo `m`, with Euclidean quotients `a_q,b_q`. This transforms `U` to `UV^(a_q)` and multiplies the output by `V^(b_q)`. For normalized `a,b`, put `Y=floor((a(N-1)+b)/m)` when `N>0`. If `Y=0`, use the geometric sum. Otherwise

\[
F=\frac{1-U^N V^Y}{1-U}+\frac{V-1}{1-U}F(m,m-b+a-1,a,Y;V,U).
\]

To prove this, expand `V^k=1+(V-1)sum_{j=0}^{k-1} V^j`, exchange the finite sums, and use the lower threshold `x>=floor((m(j+1)-b+a-1)/a)`. After the next normalization the modulus follows the Euclidean algorithm. Empty sum is zero. For `r_x=(ax+b) mod m`, the shifted residue identity `r_x^(C)=(r_x-C) mod m=r_x-C+m1[r_x<C]` gives

\[
\sum_x U^x Z^{r_x}1[A\le r_x<B]
= \frac{Z^b}{Z^m-1}\left(F(a,b-B,m,N;UZ^a,Z^{-m})-F(a,b-A,m,N;UZ^a,Z^{-m})\right).
\]

Thresholds may include `A=0`, `B=m`. Taking derivatives at `Z=1` gives all polynomial moments. Generic perturbation `U→U exp(lambda t), Z→exp(t)` of the monomials makes all denominator velocities nonzero. The quotient/remainder transformations are unimodular on monomials, so each denominator velocity is a nonzero affine form in `lambda`. Expand the analytic result and interpolate the degree-`k` mixed moment in `lambda` to recover its value at zero. The number of excluded values of `lambda` is bounded by the number of Euclidean remainders. These two rational identities were checked on 20,000 exact random finite-field evaluations against literal sums, including negative slopes and offsets, and on four huge-width refinement identities for modulus `2^61-1` and `N=10^100+1`.

## What the result actually pays

The method uses a supplied written compressed outer domain or an independently priced joint twisted moment oracle on its modular bins. If the outer full score histogram is already exact AP, then direct native count was already cheap. A possible extension to harder domains is that the moment calls require coarse individual bins (central scale about `p/M_j`) rather than an explicit zero query. Their intersections can still be tight, and no uniform price for those joint moments follows solely from their individual widths. The procedure also handles polynomial APs derived from the cyclic Green inversion of a sparse high-order difference. Cross-testing learned sources then avoids expanding either the raw table or a long constant-run list.

The kernel can have large entrywise separation rank. For distinct residue rows and columns and nonzero `t`, its entries divided by `sqrt(p)` form a submatrix of a unitary matrix. Thus operator norm at most one and squared Frobenius norm `NM/p` imply any rank-`R` approximation with relative Frobenius error `eps` has `R ≥ (1-eps²)NM/p`. Entrywise absolute error `eps` before normalization suffices for the same lower bound. The geometric method computes the specified contraction directly.

## Numerical controls

A finite ball-arithmetic replay uses Euclidean floor generating functions and Taylor coefficients. On `p=337`, outer length 96 and inner length 79, the contracted result uses 14 bins and agrees to absolute error `1.19e-14` with explicit enumeration. A high-width control at `p=2^61-1`, outer length `p` and inner length `2^37`, with cross slope 711,577,736,181,785,429, uses 74 bins and agrees to `3.74e-42` with the complete-outer Fourier identity. In the latter control the outer moment is computed by a geometric quotient after the complete outer progression's affine residue permutation. These are correctness checks on supplied compressed factors, with no general outer-prefix pricing claim. [Replay](../code/experiments/geometric_fourier_contraction.py) · [Physical prefix reduction](BROAD_NATIVE_FOURIER_WINDOWS.md)
