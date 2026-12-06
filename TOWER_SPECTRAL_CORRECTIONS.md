# Selecting one auxiliary metric for every conductor edge

A field line can be listed using an auxiliary metric and then optimized in the original metric. The following search chooses one metric for the complete rank-one conductor tower. Its size depends on the correction needed at the archimedean places. The finite prime indices are those of the chosen ideal guide.

Index the complex embedding pairs by $i$. For a prospective word $f$ write $h_i=\alpha_i|\sigma_i f|^2$. Partition the sites at depth $j$ by their restriction to the lower real places. Let $b_j(h)$ be the geometric mean over these groups of their arithmetic means. The archimedean factor of each edge is $b_{j+1}(h)/b_j(h)$. Its finite multiplier depends only on the ideals and the line. [Exact edge calculation](TOWER_PANEL_TRANSFER.md#the-line-search-on-the-auxiliary-ideal)

## Simultaneous approximation

Take a known dictionary of $m$ real embedding functions $\phi_\ell$, bounded by one and computable to $b$ bits in polynomial time in the input size and $b$. Examples include the real parts of powers of $\zeta$ at the embedding sites. Suppose some positive profile $h_0$ obeys
$$
 \log(h_i/h_{0,i})=d+\sum_\ell a_\ell\phi_\ell(i),\qquad \sum_\ell|a_\ell|\le A.
$$
Only the rational upper bound $A$ and the dictionary enter the search. The coefficients, constant and reference profile may all be unknown. Let $s=\log_2(n/2)$ be the number of edges. For $0<\eta<1$ take an integer $t$ rounded up from $2(1+A^2/\eta^2)\log(4(s+1))$. Exhaust the $(2m+1)^t$ ordered sequences $Y_1,\ldots,Y_t$ of signed atoms and zeros. Multiply the original metric by a positive field element whose embedding values approximate $\exp(-A\sum_l Y_l(i)/t)$ within factors $e^{\pm\gamma}$. One sequence inflates **every** edge ratio relative to $h_0$ on the same ideal path by at most $e^{2\eta+2\gamma}$. There is no spread bound on $h_0$. For $A=0$ the original metric suffices.

To prove coverage, give $\operatorname{sign}(a_\ell)\phi_\ell$ probability $|a_\ell|/A$ and zero the remaining probability. Sample $t$ times independently. Discard the additive constant and let $\Delta_i=\sum_\ell a_\ell\phi_\ell(i)-A\sum_lY_l(i)/t$. At each site $\mathbb E e^{v\Delta_i}\le e^{v^2A^2/(2t)}$ for every real $v$. Indeed the second derivative of the centered log moment-generating function of one draw in $[-1,1]$ is a variance under exponential tilting, at most one. Integrating twice and using independence proves the bound.

Within group $G$ set $p_{G,i}=h_{0,i}/\sum_{i'\in G}h_{0,i'}$. At level $j$ the log-height change is
$$
 L_j=\log\frac{b_j(h_0e^\Delta)}{b_j(h_0)}
     =\operatorname{mean}_G\log\left(\sum_{i\in G}p_{G,i}e^{\Delta_i}\right).
$$
For $v\ge1$, AM–GM across groups and convexity of $x^{v}$ and $x^{-v}$ inside groups give
$$
 e^{\pm v L_j}\le\operatorname{mean}_G\sum_{i\in G}p_{G,i}e^{\pm v\Delta_i}.
$$
Taking expectations and $v=\eta t/A^2\ge1$ gives $\Pr(|L_j|\ge\eta)\le2e^{-t\eta^2/(2A^2)}$. A union bound leaves positive probability that all $s+1$ heights change by at most $\eta$. Edge changes are differences of adjacent log heights. Relative numerical error adds at most $\gamma$ at each height.

Extend each candidate table to the $n$ sites by conjugation. Its entries lie in $[e^{-A},e^A]$. Use the inverse negacyclic Fourier transform, round the real power-basis coefficients to rationals, and average the result with its complex conjugate. Allowing total absolute error $\epsilon$ per coefficient incurs at most $n\epsilon$ at a site. Take $n\epsilon\le e^{-A}(1-e^{-\gamma})$ to obtain total positivity and the required relative error. Computation, including guard bits for the transform, has polynomial bit cost per trial in the input size, $t,A,\log^+(1/\gamma)$.

If the finite factors times the edge factors of $h_0$ are all at most $c_0$, choose $\eta,\gamma$ with $c_0e^{2\eta+2\gamma}<c<\sqrt e$. List lines in each auxiliary metric. Retain the original lattice intersection and optimize the Gaussian terminal lines with the original metric. Bound and refresh their basis heights using the original energy cap. The total cost is at most $(2m+1)^t$ times the tower cost per guide. At fixed margin, polynomial $m$ and polylogarithmic $A$ give quasipolynomial cost.

When $h_0$ is constant a shorter list suffices. For $h'=h_0e^\Delta$, Jensen applied to the logarithm and the moment bound at $v=1$ give
$$
 \mathbb E\log\frac{\operatorname{AM}(h')}{\operatorname{GM}(h')}
 \le A^2/(2t).
$$
Here $\mathbb E\operatorname{mean}\Delta=0$. Every archimedean log ratio is nonnegative and the sum telescopes to the displayed logarithm. One sequence thus makes every archimedean factor at most $\exp(A^2/(2t)+2\gamma)$ after rounding. This improves the search exponent when the finite factors alone leave a fixed margin.

## Positive factors in small field subspaces

Let $w_j$ be the normalized relative trace of $\alpha f\bar f$ at level $j$. Each positive ratio $u_j=w_{j+1}/w_j$ is a field element at level $j$, and the product of their lifts to the top field is $q(f)/(\alpha f\bar f)$. Suppose each $u_j$ or its reciprocal belongs to a positive cone in one of the searched rational subspaces of dimension $k_j$. This condition allows the product itself to be dense.

The spread of a true ratio has a polynomial-bit bound. Take $B$ to be the energy of a nonzero original basis word. The Gram of $fR$ is integral with nonzero determinant and trace $nq(f)\le nB$ at a minimum. Its eigenvalues are the $h_i$, each in $[(nB)^{-(n-1)},nB]$. Averaging at any depth preserves these bounds. Thus $\log(\max u_j/\min u_j)\le 2n\log(nB)$.

In coordinates of a chosen $k_j$-space, the embeddings of a candidate are real linear forms $\ell_i$. Within the positive cone compare $\ell_i$ with $(1+\varepsilon)^h\ell_{i'}$ for integer $h$ up to $\lceil 2n\log(nB)/\log(1+\varepsilon)\rceil+1$ in absolute value. Exhaust the open arrangement cells and include their closures when interpreting the comparisons. Identically zero comparisons are discarded. For a true point on a wall an incident open cell on the positive side suffices. Any positive representative of that cell approximates the true embedding ratios relative to a reference site within factors $(1+\varepsilon)^{\pm1}$. Rational interior representatives have polynomial bit height. Intersect with a coefficient cube, maximize the minimum signed slack, and bound a positive vertex slack below using denominators, field norms and the heights of the vertex minors. Then round to smaller error than this margin. The search takes $(\operatorname{poly}(S,1/\varepsilon))^{O(k_j)}$ time per space of polynomial written size. [Arrangement algorithm](ANCHOR_SUBSPACE_RECOVERY.md#enumerating-the-arrangements)

Multiply the selected factors, inverting the representatives for reciprocal spaces. The corrected spectrum has spread at most $(1+\varepsilon)^{2s}$, which bounds each archimedean factor. To allow a fixed margin, take $\varepsilon$ proportional to the log margin divided by $s$. Charge the product of the space counts and arrangement sizes. For example, searching supports of sizes $k_j$ in known field bases costs at most $n^{\sum_j k_j}$ space choices. Polylogarithmic $\sum_j k_j$ gives quasipolynomial work at fixed margin, including for a dense final metric.

These searches preserve the original objective at the terminal lines. Neither a uniform bound on the spectral description of a minimum nor a uniform method for obtaining its finite ideal guide follows from the rank-one assumption.

For metrics built from sums of short scalar filters, a separate support argument gives an exact optimizer on scalar extensions and bounded-glue modules. It also covers a growing proper-ideal family where the first isometry test fails. [Exact sparse conductor cuts](SPARSE_CONDUCTOR_CHANNELS.md)
