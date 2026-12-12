# Normalize each fitted physical prefix by the paid upper spectrum

Let \(n=2m\) be dyadic and \(R=\mathbb Z[X]/(X^n+1)\). A native grade is an exact coefficient energy \(e>0\) in \(P=(p,X-\omega)\). Use the actual rounded overflow charts and their already priced paired child moments. Each genuine physical word has one chart record. A fixed fit \(v_j(f,\Delta)=F_j(z,\Delta z,\ldots,\Delta^d z)\) obeys \(v_j(f,0)=f\). Put \(V_j=\sum_{f,\Delta}v_jv_j^{\mathsf T}\), and let \(M_W\) be half the signed cyclic average of \(\sum_jV_j\). On the \(m\) conjugate pairs of primitive roots its eigenvalues are \(W_i\). Any genuine word has profile \(h=f\bar f\) with \(h_i>0\), \(\sum_i h_i=me\), and \(\prod_i h_i=|N_K f|\ge p\).

The \(i\)-th real embedding pair is an orthogonal rank-two projector \(Q_i\), with entries \(2\cos(r_i(j-k)\pi/n)/n\) for an odd exponent \(r_i\) representing that pair. For real \(f\),
\[
            \|Q_i f\|^2=h_i/m,\qquad
            \operatorname{tr}(Q_i\textstyle\sum_jV_j)=4W_i.
\]
The first identity is the unitary physical Fourier transform. The second holds because \(Q_i\) commutes with the signed shift, has trace two, and the cyclic average has eigenvalue \(2W_i\) on its image. In particular a zero \(W_i\) immediately rules out the grade.

## One normalized source with no profile readout

Price a physical prefix by summing the nonnegative weights
\[
              w(f,\Delta)=v_j(f,\Delta)^{\mathsf T}M_W^{-1}v_j(f,\Delta)
\]
of its represented records. Nothing is fitted again after selecting the metric. The exact unconditional total is
\[
          \sum w=\operatorname{tr}(M_W^{-1}\textstyle\sum_j V_j)=2n.
\]
Each genuine word has weight
\[
             \frac{1}{m}\sum_i h_i/W_i
              \ \ge\ \left(\frac{p}{N_{K^+}W}\right)^{1/m}.
\]
This uses AM–GM and original ideal membership. No individual coefficient or divisor allocation of \(h\) is needed. Put \(D=(N_{K^+}W/p)^{1/m}\) and choose a rational upper bound \(\widehat D\in[D,2D]\) by rational powers using the squared determinant. If \(D<1\), exclude the grade because \(W\) dominates every integral profile. Otherwise retain each prefix of weight at least \(1/\widehat D\); there are at most \(2n\widehat D\) per layer across all charts. All genuine prefixes survive. Direct physical verification at leaves finds every genuine word or certifies that the grade is empty. The graph, fits, priced suffixes and branch outdegree remain explicit costs. Whenever \(D\) and those data are quasipolynomially bounded, so is the full physical readout.

The same tape prepares the normalized initial state. Draw chart and suffix path with squared amplitude equal to its weight divided by \(2n\). Verify the original grade and membership, then accept the verified word with probability \(1/(\widehat D\,w(f,0))\), which is at most one by the lower bound. The remaining words have equal amplitudes and the unique chart address of a genuine record can be recomputed from its physical word and erased. If there are \(N>0\) true words, the herald probability is \(N/(2n\widehat D)\ge1/\widehat D\), since all signed shifts of a nonzero word are distinct. The finite controls test exact prefix descent and do not simulate this circuit.

## Exact weighted conditional tapes

At a prefix, use the fixed fit \(F_j\). Shift the already priced suffix moments by the accumulated discrepancy and the physical prefix coordinates. The same block Gram \(G_{j,\pi}\) of \((z,\Delta z,\ldots)\) gives conditional weight
\[
          \operatorname{tr}\bigl(M_W^{-1}F_jG_{j,\pi}F_j^{\mathsf T}\bigr).
\]
The covariance order and retained moment degrees are unchanged. Every entry is rational in the usual single fit per chart case. At full depth genuine discrepancy is checked literally.

There is also an exact version for incomparable chart refinements. For each chart \(j\) and embedding \(i\), choose any already paid fit \(F_{ji}\) whose residual agrees with \(f\) on true matches. Define
\[
    w(f,\Delta)=\sum_i a_i
        \left\|Q_i F_{ji}(z,\Delta z,\ldots)\right\|^2,
    \quad
    W_i=\tfrac14\sum_j\operatorname{tr}(Q_i V_{ji}),\quad a_i\ge0.
\]
Genuine weight is \(\frac1m\sum_i a_i h_i\) and the unconditional total is \(4\sum_i a_iW_i\). Each summand is separately priced from the same child moments truncated to its fit degree. No cross terms or common fit are needed. For \(a_i=1/W_i\) this gives the normalizer \(2n\), with exactly the same determinant argument based on the scalar product of \(W_i\).

The projector entries and all \(W_i\), \(a_i\), and weights lie in one written real cyclotomic field of degree \(m\) with its designated real embedding. Field operations, inverse, and exact order comparisons are polynomial in the written heights and \(n\). For example the norm of a nonzero rational field word gives a separation bound once its denominator and the heights of its other conjugates are bounded. This permits certified polynomial-bit comparisons and approximation of amplitude ratios when preparing a quantum state. No rational power-coordinate interpolation of an embeddingwise blended envelope is required.

## Choose the best nonnegative weight from trace and norm

Let \(S=me\) and let \(\mathcal F=\{h_i>0:\sum h_i=S,\ \prod h_i\ge p\}\). This is convex and compact. If it is empty, the original grade is empty. If \(\mathcal F\) misses \(0<h\le W\), the paid Gram itself excludes the grade. Otherwise define
\[
               t_* = \min_{h\in\mathcal F}\max_i(h_i/W_i)\in(0,1].
\]
Then \(t_*\ge \max(e/\operatorname{mean}W,1/D)\). Moreover
\[
        t_*=\max_{\substack{a_i\ge0\\\sum a_iW_i=1}}\min_{h\in\mathcal F}\sum_i a_ih_i.
\]
This is the ordinary finite-dimensional minimax theorem applied to the simplex of \(a_iW_i\) and to \(\mathcal F\). The same value holds if \(\mathcal F\) is intersected with the already available caps \(W\).

For actual coefficients, try a rational \(t\), checking whether \(\mathcal F\) meets the caps \(tW\). If their sum is less than \(S\), the raw trace \(a_i=1\) gives \(\sum a_i h_i>t\sum a_iW_i\) directly. Otherwise maximize the product at trace \(S\) inside these caps by water filling,
\[
                   z_i=\min(tW_i,\xi),\qquad \sum_i z_i=S .
\]
Sort the caps and solve for the level \(\xi\) by subtraction. If the cap sum equals \(S\), the tuple is the cap vector and one can use \(\xi\) equal to its largest entry. If the maximal product is below \(p\), comparison with any \(h\in\mathcal F\) gives
\[
    0 < \log(p/\textstyle\prod z_i)
        \ \le\ \sum_i(h_i-z_i)/z_i
        \ =\ \sum_i a_i(h_i-z_i),\qquad a_i=1/z_i-1/\xi\ge0 .
\]
Only active caps have \(a_i>0\), so \(\sum a_i z_i=t\sum a_iW_i\). The logarithm is used only for the proof. The computation uses field operations and compares the product with the integer \(p\). If every \(a_i=0\) in this failure case, the unconstrained trace maximum product is already less than \(p\), and the grade is empty.

Start at \(t=1\) and halve until the cap fails. This picks \(t<t_*\le2t\) with a number of tests bounded by the bit lengths, since \(t_*\ge e/\operatorname{mean}W\). The resulting PSD spectral weights allow threshold \(t\sum_i a_iW_i/m\) against unconditional normalization \(4\sum_i a_iW_i\). Thus total candidate prefixes per layer are at most \(2n/t\) and the uniform verified-state herald probability is at least \(t\). Keep the better of tested trace, determinant and water-fill weights if desired. For an original invariant metric with diagonal \(g_i>0\), replace \(h_i,W_i\) in the cap calculation by \(g_i h_i,g_i W_i\) and replace the product bound \(p\) by \(p\prod_i g_i\).

## Relationship to chart selection

The cheapest selected options can be chosen from the directional budget algorithm in [SPECTRAL_CHART_PRIORITY.md](SPECTRAL_CHART_PRIORITY.md). Commit cost and preview cost are both charged there. Weighted normalization improves when the spectral cap becomes pointwise smaller. Even if the cap remains above the one-orbit determinant test, any quasipolynomial \(1/t\) gives a direct weighted search. This argument supplies no uniform bound on the starting envelope or the cost of obtaining such a bound.

[Exact physical-prefix replay](../code/experiments/normalized_spectral_prefix_source.py)

## Verified finite runs

The two ordinary weight runs use the actual upgrades chosen by the lazy determinant policy before either source is followed. At the degree-eight prime 337 the normalized source has total 16 and rational threshold \(1067/2048\), reads 182 prefixes, checks 18 leaves, and returns all 16 true words. The raw-grade baseline on the same fitted charts reads 162 prefixes and checks 16 leaves. At degree sixteen, prime 1153, the normalized source has total 32 and threshold \(65/128\), reads 721 prefixes, checks 38 leaves, and returns all 32 true words. The same-chart raw baseline reads 639 prefixes and checks 32 leaves. Exact independent half joins follow both runs. The spectral source is valid on both but takes more calls on these two envelopes.

For a strict directional control, use the actual degree-two Schur fits at three embeddings in the degree-eight instance. Keep the degree-zero fits at the largest measured degree-two embedding. This gives caps approximately \(3.11944,2.65522,107.23632,9.11047\). The different fits are selected before reading the true shell. Certified threshold-to-normalizer lower bounds from trace and determinant alone are respectively \(0.196525685\) and \(0.451744187\). Exact water filling in the real field gives \(0.686767578\) and zero weight on the coarse embedding. The normalized weighted prefix total is exactly 16. The source reads 150 prefixes and reaches exactly the 16 native leaves. No profile, nuisance vector from a known word, or ideal phase is used in the weighted transfer. This comparison measures thresholds on a deliberately mixed envelope, with both baseline data and the degree-two child tape paid. [Directional water-fill replay](../code/experiments/directional_waterfill_control.py)
