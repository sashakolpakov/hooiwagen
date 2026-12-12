# Relative inverse gauges for exact cuts in a rounded overflow chart

Work on an already paid left/right chart of an overflowing rounded graph. Its actual records supply padded physical features $z=(x+y,1)$ and two additive scores $s(x),t(y)$. The original match in this chart is $\Delta=s-t=0$. A relative gauge uses a positive additive denominator $D=d_0+d_L(x)+d_R(y)$ with $1\le D\le T$ and $|\Delta|\le D$ on the product. For example, if $s_0,t_0$ are the respective minima,
\[
 D=1+|s_0-t_0|+(s-s_0)+(t-t_0).
\]
The upper-endpoint version is analogous. Independent additive scale marks can provide other denominators. The two child extrema are themselves computed on the actual paid graphs.

## Price relative jets by separate child transfers

Put $u=\Delta/D$ and take the Gram of $(z,uz,\ldots,u^d z)$. For order $k>0$ use
\[
 D^{-k}=\frac1{(k-1)!}\int_{-\infty}^\infty\exp(kv-D e^v)\,dv.
\]
The integral is priced by a positive exponential sum with a number of nodes polynomial in $k,\log T,\log(1/\epsilon)$ for relative accuracy $\epsilon$. Here is an explicit justification. If $f(v)$ denotes the displayed integrand with its factorial, shift the Fourier contour by $\pm i\pi/4$ in the direction of decay. On that line the integral of the absolute integrand is $2^{k/2}D^{-k}$. The Fourier transform is thus bounded by $2^{k/2}D^{-k}e^{-\pi|\xi|/4}$. Periodizing at mesh $h$ and summing the absolutely convergent Fourier series gives relative trapezoidal error at most
\[
 \frac{2^{1+k/2}}{\exp(\pi^2/(2h))-1}.
\]
The lower discrete tail is a geometric series in $\exp(kh)$. Take the least retained $e^v$ at most $\epsilon/(16T)$. The upper tail is decreasing once $D e^v\ge k$ and is bounded by its integral. The gamma tail bound $2^k e^{-D e^v/2}$ suffices once the greatest retained $e^v$ is at least $2(k+\log(16/\epsilon))$. The mesh and all endpoint comparisons can use certified interval arithmetic.

Each retained term is a written positive scalar times $e^{-r D}$ with $r=e^v$. Expand $\Delta^k=(s-t)^k$. Compute only the separate child powers through degree $k$ and their coordinate covariance marks, weighted by $e^{-r d_L}$ and $e^{-r d_R}$. An additive minimum-potential transform on each actual cone makes the local exponents nonnegative. For a shortest-path potential $m(v)$ and an oriented score increment $c_e$, use $c_e+m(u)-m(v)\ge0$. This keeps every evaluated edge weight bounded by one. Restore the written per-child shifts at the cone endpoint. Exponentials can be evaluated to certified precision with polynomial bit cost, accounting for the largest raw powers and path counts. The mixed binomial expansion contracts these independently priced moments. Nothing here enumerates raw score addresses or their pair differences.

Because $|\Delta|^k/D^k\le1$, relative accuracy $\epsilon$ in the inverse powers gives a per-Gram-entry absolute error at most $\epsilon$ times an explicit chart record bound and a physical coordinate bound. Add the computed arithmetic radii to the same entry budget. If the resulting rational approximate matrix is $\widetilde G$ of size $m$, with every entry error at most $\eta$, then $\widetilde G+2m\eta I$ dominates the exact Gram and is positive definite. Its exact Schur complement on the constant block upper-bounds the genuine Gram. An integer row with measured energy below one is consequently valid on every true pair. Apply the existing exact LLL readout to the rational upper form. Precision is charged through $\log(1/\eta)$, including the height of any proposed coefficient-vector witness.

## Relative gap and a separation from raw polynomial degree

Suppose a useful integer row $a\cdot z$ violates equality only when $|\Delta|\ge\gamma D$. The normalized Chebyshev polynomial in $u$, equal to one at zero, damps the entire violating set in degree polynomial in $1/\gamma$ and the logarithms of the chart count, row height and desired residual. This establishes the same kind of integer Schur cut as the raw-gap method, with a per-pair scale rather than the global raw range. A bounded number of isolated nonzero relative values can first be killed by explicit factors, with the degree increased for their written bit heights. The same contraction prices the signed guard $1-T^2u^2$ if a positive prefix readout is desired. Its foreign values are nonpositive, since a nonzero integer $\Delta$ has $|u|\ge1/T$.

One can also test a small collection of denominators jointly. For $r$ such gauges use $u=(\Delta/r)\sum_j D_j^{-1}$. All terms have the same sign, so any one relative gap $\gamma$ yields gap $\gamma/r$ in this average and $|u|\le1$. Mixed inverse powers are priced by the product of the corresponding one-dimensional quadratures. Expand the $k$-th power across the $r$ denominators and use the actual separate exponential graph shifts for each term. The cost remains quasipolynomial for $r$ polylogarithmic and polynomial values of the single-gauge budgets. An input menu can be scanned for an affordable subset. The bound below shows that this does not guarantee coverage of every near-violation graph.

There is a synthetic family with an exponential raw-degree separation. Use positive intervals $I_j=[3^j,2\cdot3^j]\cap\mathbb Z$, $0\le j\le k$. The left uses both signs of the even intervals, with two physical marks $+1,-1$ at every raw score. The right uses both signs of the odd intervals with mark zero. Add a neutral common score zero with mark zero on both sides. The physical feature vector here is just the signed mark and the constant. The input key representation can branch on interval and sign and then generate its binary digits in a compact interval graph, with $|s|$ or $|t|$ itself an additive positive reading.

Every marked left/any right pair has $1+|s|+|t|\le6|s-t|$. For equal signs compare the nearest endpoints of disjoint geometric intervals. Adjacent intervals give absolute differences covering $[3^{j-1},5\cdot3^{j-1}]$, so together they cover all integers from $1$ to $H=5\cdot3^{k-1}$. The mirrored signs give both positive and negative differences, and each such difference has both mark signs. The raw degree-$d$ vector fit for the mark is $P(\Delta)\,\mathrm{mark}+Q(\Delta)$ with $P(0)=1$. At each of these positive integers, the two mark signs contribute at least $2P(j)^2$. If the raw upper energy were below one, then $|P(j)|\le1$ on the grid $0,1,\ldots,H$. With $M=\sup_{[0,H]}|P|$, Markov's inequality yields $M\le1+d^2M/H$. When $d^2/H\le1/16$, this also gives $P(1)\ge13/15$ and $P(2)\ge11/15$, a contradiction to the squared-energy limit. Thus raw degree needs at least exponential growth in $k$ for this cut.

In contrast $D=1+|s|+|t|$ gives $|u|\ge1/6$ throughout the violating support. The explicit filter $(1-u^2)^r$ is one on the true chart and bounds the total marked upper energy by $N(35/36)^{2r}$. Since the input exponent and $\log N$ are linear in $k$, degree $O(k)$ suffices. At depth 32 the raw bound excludes every degree through 13,893,269, whereas relative degree 3,524 gives a rationally certified upper energy below $2^{-40}$. The wide replay checks the relative gap and count bound by exact interval arithmetic. It does not numerically build the full wide normalized Gram. This proves a strict difference of the two chart certificates with the stated physical feature dictionary. It is a synthetic chart, not a claim that all native overflows have this relative gap.

## Limit of a bank of global additive gauges

Two pairs with nearby keys can force any additive denominator serving both of them to have nearby centers. Suppose $D(s,t)=A(s)+B(t)\ge|s-t|$ holds on the whole product, and the pairs $(s,s+\delta)$ and $(s',s'+\delta)$ both have relative discrepancy at least $\gamma$. Their two diagonal denominator values sum to at most $2\delta/\gamma$. The same sum equals the sum at the crossed pairs by additivity, so
\[
 |s-s'-\delta|+|s'-s-\delta|\le2\delta/\gamma.
\]
In particular $|s-s'|\le\delta/\gamma$. This argument allows arbitrary separate functions $A,B$, even signed individually.

For a chart with both key supports $[0,H]\cap\mathbb Z$ and matched physical mark $\operatorname{parity}(s)-\operatorname{parity}(t)$, every adjacent pair violates the useful mark row. Each globally dominating additive gauge serves at most $1+\lfloor1/\gamma\rfloor$ adjacent starts, and covering them all requires $\Omega(\gamma H)$ gauges. Thus even an input-selected quasipolynomial gauge bank does not force a good relative denominator on dense interleaved supports of exponential range. This bound concerns a gap certificate on the whole product. Localized charts, arithmetic congruence cuts, and coupled denominator prices have different hypotheses.

## A native chart actually priced by the exponential transfer

On the first overflow at $(n,p,\omega)=(16,641,160)$, choose bridge $(1,0)$, terminal $(4,0)$, target $0$. The two paid child cones have two and four records. The replay uses the lower-endpoint additive denominator and 671 certified positive quadrature nodes, charging 18,816 weighted arc visits. The inverse-power relative error is less than $2^{-60}$ and the finite normalized Gram computations have entrywise interval radius less than $2^{-100}$. After the rational PSD shift, degree-one relative Schur and exact LLL add the row $1-f_{12}=0$ to the rank-15 degree-one raw chart. Its certified upper is about $4.025\cdot10^{-6}$, and original native HNF excludes the resulting chart. A separate direct pair audit is executed only after the cut and confirms the matrix errors and emptiness. The selected chart was identified in the small-fixture survey; raw degree two already had no measurable disadvantage under the gauges tried on these fixtures.

Run `python3 experiments/relative_overflow_gauge.py` for both the actual chart and the large arithmetic separation control. [Replay](../code/experiments/relative_overflow_gauge.py)

## Exact alternative using an unknown affine denominator

For a common rational predictor with affine denominator $Q(s)=s+c$, one can instead learn the equalities
\[
  (s+c)\ell_L(x)=P(s),\qquad
  (t+c)\ell_R(y)=C(t+c)-P(t).
\]
Separate raw power moments give the exact Gram, polynomial of degree at most two in the unknown scalar $c$. Over $\mathbb Q(c)$ find its generic kernel. Every numerator coefficient of a generic rational payload cut preserves the true pairs, since the ordinary equality holds at every specialization where the denominator and kernel basis are regular. A maximal nonzero minor and its rational roots cover all exceptional rank changes and can be processed exactly. Choose only $c$ for which $s+c$ cannot vanish in the common attained range. Alternatively the potentially singular key $-c$ is a named exceptional fibre to price separately. This avoids both a denominator height scan and numerical Gram approximations for this family.

Neither construction supplies a general reason an arbitrary wide native chart must have a relative gap or a common low-degree rational predictor.
