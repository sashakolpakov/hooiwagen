# Use local angular chart covariances before averaging

At a paid rounded overflow of coefficient energy \(e>0\), let \(V_j\) be the exact rational covariance of the fitted vector records of chart \(j\). Every genuine word has one chart record and its fitted vector there is the word itself. Let \(n=2m\), \(J\) be the signed cyclic shift, \(P=(p,X-\omega)\), and \(M_h\) the physical multiplication matrix of \(h=f\bar f\). For any genuine \(f\),
\[
        \sum_{k=0}^{2n-1}(J^kf)(J^kf)^{\mathsf T}=2M_h,\qquad
        h_i>0,\quad \sum_{i=1}^m h_i=me,\quad \prod_{i=1}^m h_i\ge p.
\]
The actual native orbit contributes once to the charts. Put \(V=\sum_jV_j\).

## An unrotated determinant gate

A native orbit implies \(2M_h\preceq V\), and \(M_h\) is positive definite, so a singular \(V\) excludes the grade. Otherwise choose the common physical metric \(G=V^{-1}\). The total fitted weight is \(\operatorname{tr}(GV)=n\). Every native orbit has total weight
\[
       2\operatorname{tr}(V^{-1}M_h)
        \ge 2n\left(p^2/\det V\right)^{1/n}.
\]
This is arithmetic-geometric mean on the eigenvalues of \(V^{-1/2}M_hV^{-1/2}\), whose determinant is \((N_{K^+}h)^2/\det V\). At least one of the \(2n\) orientations achieves the lower bound \((p^2/\det V)^{1/n}\) on one record's weight. Prefix weight is again obtained by a fixed metric on the original suffix Schur tape. Threshold descent therefore visits \(O(n(\det V/p^2)^{1/n})\) active prefixes per layer and can certify an empty grade. All leaf claims are exact original membership and grade checks. The cost bound is quasipolynomial when this written determinant ratio per dimension and the graph are quasipolynomial.

Cyclic averaging can destroy this certificate. Adding one large rank-one nuisance to a bounded positive definite covariance raises its determinant only linearly in the nuisance strength. A nuisance on a physical monomial becomes a uniform diagonal term under rotation averaging, raising the determinant to degree \(n\).

## A chart-coupled certificate

For one genuine orbit, write \(Y_j\) for the sum of its original outer products within chart \(j\). Then
\[
         0\preceq Y_j\preceq V_j,\qquad \sum_jY_j=2M_h.
\]
Both sums concern the same physical orbit. Let \(\mathcal C\) be any compact convex superset of its profiles, for instance positive vectors with the trace and product constraints above, optionally with known embedding caps. To lower-bound occupied orbit weight before selecting any native orientation, test whether
\[
        \{\,2M_h:h\in\mathcal C\,\}\ \cap\
        \sum_j\{\,Y:0\preceq Y\preceq tV_j\,\}
\]
is empty at a candidate \(t>0\). The sets are compact convex, so if disjoint they have a strictly separating symmetric matrix \(A\). Their exact separation takes the form
\[
 \min_{h\in\mathcal C}\operatorname{tr}(2AM_h)
     > t\sum_j\operatorname{tr}\!\left((V_j^{1/2}AV_j^{1/2})_+\right).
\]
Indeed, with \(Y=V_j^{1/2} ZV_j^{1/2}\), \(0\preceq Z\preceq I\) on the chart range, the support function is the sum of the positive eigenvalues on the right. Equivalently find rational PSD \(G_j\) with \(G_j\succeq A\) on \(\operatorname{im} V_j\), and verify
\[
            L>tT,\qquad L\le \min_{h\in\mathcal C}\operatorname{tr}(2AM_h),
          \qquad T=\sum_j\operatorname{tr}(G_jV_j).
\]
The positive part yields such \(G_j\) up to arbitrarily small strict slack. Exact certificates can be implemented without computing square roots. Take a rational basis \(B_j\) of the chart range and write \(V_j=B_jC_jB_j^{\mathsf T}\). A symmetric rational \(H_j\succeq0\) with \(H_j\succeq B_j^{\mathsf T}AB_j\), extended through a rational left inverse of \(B_j\), specifies \(G_j\). Its cost is \(\operatorname{tr}(H_jC_j)\). Positivity tests are exact rational congruences. Zero-rank charts cost nothing.

Weight a record in chart \(j\) by \(v_j^{\mathsf T}G_jv_j\). Its prefix contractions use the existing covariance tape. Every genuine orbit has weighted sum at least \(L\), since all its local outer products lie on chart ranges. Some orientation has weight at least \(tT/(2n)\). Thus \(O(n/t)\) prefixes per layer find a genuine word from each orbit or certify emptiness. Rotating each verified output gives the complete physical grade. For a quantum start, the verified amplitude has squared mass at least \(t\). To prepare the uniform entire grade if needed, evaluate the \(2n\) orientation weights of a verified word from its known original charts and fitted vectors. Canonicalize it to its signed-rotation orbit, uncompute its orientation distribution using those weights, and flatten the orbit weights by acceptance probability \(tT/\text{orbit weight}\). Append a uniform signed orientation and erase the orbit address. Every occupied orbit then contributes the same acceptance mass, so the true shell remains uniform. This uses polynomial operations for each verified word.

The single-cap relaxation \(2M_h\preceq t\sum_j V_j\) can miss a strict chart certificate. Positivity intervals for different matrices do not in general have the Riesz decomposition property. Keeping the intervals separate uses the actual chart ranges, even before chart assignments of the unknown rotation are determined.

## Computing the profile side and acquiring a certificate

Let \(Q_i\) be the rank-two real Fourier projectors and \(a_i=\operatorname{tr}(A Q_i)\), possibly negative. For any rational \(c\) with \(a_i+c>0\),
\[
   \min_{h\in\mathcal C}\operatorname{tr}(2AM_h)
       \ \ge\ 2m\left(p\prod_i(a_i+c)\right)^{1/m}-2cme.
\]
This is AM–GM on \((a_i+c)h_i\). With known caps \(h_i\le W_i\), for any \(\beta_i\ge0\) replace \(a_i+c\) by \(a_i+\beta_i+c\) and subtract \(2\sum_i\beta_i W_i\). A rational conservative bound is checked by a powered inequality in the real field. In the uncapped case the scalar bound is exact by optimizing \(c\), provided \(p<e^m\) and the \(a_i\) are not all equal. The optimizing tuple is \(h_i=S(a_i+c)^{-1}/\sum_j(a_j+c)^{-1}\) at \(S=me\), with product \(p\). Its product increases strictly and continuously from zero to \(e^m\). Differentiating the logarithm gives
\[
   -\sum_i d_i^{-1}+m\frac{\sum_i d_i^{-2}}{\sum_i d_i^{-1}}>0,
       \qquad d_i=a_i+c,
\]
by strict Cauchy–Schwarz. Bisection and powered inequalities suffice. The equal-weight and maximum-product boundary cases are immediate.

After normalizing \(T\le1\), searching over \(A,H_j,c\) and optional \(\beta_i\) is a convex semidefinite/geometric mean program. The dyadic geometric mean is a binary tree of constraints \(u^2\le ab\) with \(a,b\ge0\). An approximate solver can propose candidates and the rational PSD and powered tests certify each returned candidate. A polynomial weak-optimization guarantee requires a written margin/conditioning budget. The exact certificate and exact prefix transfer do not assume arbitrary SDP feasibility can be decided exactly in polynomial time.

A simpler support-only cut follows by rational elimination of \(B_j^{\mathsf T}AB_j=0\) for all charts. Every such \(A\) gives the exact real-field affine row \(\operatorname{tr}(AM_h)=0\). This can exclude a profile slice even if covariance eigenvalues inside each chart are large. No rank drop is guaranteed on arbitrary inputs.

## A direct way to price coupled rotated charts

For prescribed signed rotations \(J^{k_1},\ldots,J^{k_s}\), run all rounded graph views on the same physical digits. In original order the \(k\)-rotated view starts at its layer \(k\), so guess its state on that cut. Read layers \(k,\ldots,n-1\), check the terminal, reset to its fixed root at the wrap, read layers \(0,\ldots,k-1\), and require the same guessed state. Apply the sign reversal on digits after the wrap. The guesses, bridge and terminal states are uniquely determined by the word. The product width including chart addresses is the paid width of the original views to power \(O(s)\), so this is affordable for polylogarithmically many affordable views. This is one input construction for same-word charts. A target choice can repeat a foreign path if its terminal admits several raw targets. In the unique-target case each new view only restricts and partitions the original records. More generally weight any added view's copies by the reciprocal number of targets at the terminal when comparing against the old envelope. The resulting positive weight of a genuine record is at least the reciprocal product of those multiplicities, which must be charged when applying a source bound.

The additive discrepancies \(\Delta_k\) on that common tape give nuisance coordinates \(\Delta_k^a z\), \(z=(f,1)\), with \(a\ge1\). Fit against their joint span. The Gram needs only pair products \(\Delta_k^a\Delta_l^b zz^{\mathsf T}\). For each pair \(k,l\), a bivariate moments transfer prices the entries by binomial shifts and linear digit shifts, with \(O(s^2d^2 n^2)\) moment entries through maximum nuisance degree \(d\). On true matches every \(\Delta_k=0\). Thus the joint fit is preserving and has covariance no greater than any one-view fit on exactly the same conditioned records. Cross-view cancellation does not follow from this inequality.

## Exact controls

- [Coupled angular control](../code/experiments/coupled_angular_source_control.py). Start with the measured degree-one charts at \((n,p,\omega,e)=(8,337,191,6)\). On eight distinct charts add a deliberately large \(2^{80}\Delta u_j\) along independent directions near the first axis. This changes only foreign fitted vectors. The full and cyclic determinant ratios have base-two logarithms per dimension 172.37 and 174.95. A fixed comparator \(A=\operatorname{diag}(2-n,2,\ldots,2)\) has cyclic average \(I\). Choose each \(G_j\) using only the corresponding measured covariance, testing whether a rational projection perpendicular to its dominant first column can majorize \(A\). The replay uses exact PSD tests for the majorants. The final total angular proposal weight is 354.27, against a guaranteed orbit sum 96. Prefix descent makes 219 prefix calls and 21 final checks, directly returning 14 of the 16 native orientations. The others follow by rotation. Independent original half joining verifies all orientations. This is a controlled robustness test, with deliberately contaminated fits and no known native word in the selector.
- [Actual rotated joint charts](../code/experiments/rotated_chart_joint_schur.py). On the same untouched input begin with unilateral degree-one trace 170.881929. Jointing signed shift 1 yields 40 records in 40 bridge/terminal cells, with 503 product arc updates and peak 131 product states. Its exact covariance trace is 96 and determinant ratio \(N_F W/p=2\), versus the unilateral ratio 35.30. Exact rank-one cell tests recover one sign representative per original shift, eight physical words before expanding signs. Signed shifts 2, 3 and 4 also recover those eight representatives. On these fine cells the one-view degree-one correction already attains the joint covariance and no further improvement from cross-view Schur terms was observed. All candidate words are checked in the original grade. The two-view state costs are explicit and the examples do not establish a uniformly cheap crossing.

## High Fourier tails as exact preserving cuts

One can also skip the first-moment Gram when its spectral cap is very loose. Fix a physical Fourier embedding \(i\), a positive integer power \(r\), and a written scalar fit \(s_j(\Delta)\) on each already priced chart with \(s_j(0)=1\). Taking \(s_j=1\) is allowed. On every actual fitted-record path define
\[
    b_i(f)=\left|f(\zeta^{r_i})\right|^2,\qquad
    w_{i,r}(f,\Delta)=s_j(\Delta)^2 b_i(f)^r .
\]
Here \(r_i\) is the fixed odd exponent of the embedding. This is the raw Fourier evaluation, without the \(1/m\) factor of the physical orthogonal projection. On a genuine word \(b_i(f)=h_i\) and \(w_{i,r}=h_i^r\).

Price the root \(Z_{i,r}=\sum w_{i,r}\), and price the same weight under actual physical prefixes. This uses only three additive scalar axes: \(f(\zeta^{r_i})\), its complex conjugate, and \(\Delta\). Their rectangle of mixed powers is \(0\le a,b\le r,\ 0\le c\le2\deg s_j\). Each edge translates these moments by binomial formulas. Exact operations can be done in the dyadic field and a real weight is compared by its designated embedding. The moment dimension and bit heights are polynomial in \(n,r,\deg s_j\), graph size and written raw-score lengths. In particular a polynomial-sized \(r\) does not require an \(n^{O(r)}\) monomial inventory. An arbitrary written vector fit of degree \(d\) can be used with work polynomial in \(d,r\), too. Replace \(\Delta^a z\) by \(T^a z\) in the fit and denote the Fourier value by \(L_T(f)\). At each of \(2dr+1\) rational choices of \(T\), this is just one affine additive reading. On a prefix or the root, price the three-axis moments
\[
              M_k(T)=\sum |L_T(f)|^{2r}\Delta^k,\qquad 0\le k\le2dr.
\]
Each \(M_k(T)\) is a polynomial of degree at most \(2dr\) in \(T\). The weighted sum of actual records is exactly \(\sum_k [T^k]M_k(T)\), by substituting \(T=\Delta\) separately on every record. Interpolation is exact and uses only \(2dr+1\) scalar plots on the same graph. A true path has \(\Delta=0\) and the vector fit equals \(f\), so the native tail weight is still \(h_i^r\).

At a literal threshold \(T>0\), retain prefixes of weight at least \(T^r\). Any genuine word with \(h_i\ge T\) survives. Every layer has at most \(Z_{i,r}/T^r\) retained prefixes, and the final grade/membership check is exact. For a desired per-layer budget \(M\), choose an outward upper approximation of
\[
                      T=(Z_{i,r}/M)^{1/r}.
\]
This proves the same width bound \(M\). With \(Z_{i,r}=0\) the grade is empty because every native \(h_i\) is positive. Before any word is selected, test exponents from an affordable menu separately in each embedding, retaining the least certified cap and the corresponding paid transfer.

If the moment-limited tails contain no genuine words, all true profiles satisfy \(h_i<T_i\) at the tested embeddings. These are exact preserving cuts obtained without reading a phase or foreign key. Conversely if the simultaneous caps \(h_i\le T_i\) cannot accommodate both \(\sum_i h_i=me\) and \(\prod_i h_i\ge p\), every genuine orbit, if present, meets a paid tail. The feasibility test is the same water-fill maximum product under caps. Follow every selected tail with explicit width \(M\); each genuine orbit has a representative in one of them. Strict outward thresholds and product inequalities can be checked at a charged refinement precision. This yields no conclusion about profile sufficiency when that convex test passes.

For a sufficient exponent scale, suppose on one embedding every genuine \(h_i\le T\), while each foreign record with nonzero scalar weight has \(b_i\le(1-\gamma)T\). Let \(A\) bound the foreign sum of \(s_j(\Delta)^2\). Then \(Z_{i,r}/T^r\le N_{\mathrm{native}}+ A(1-\gamma)^r\). An exponent \(O(\gamma^{-1}\log(2+A))\) makes the foreign contribution constant, even if \(A\) is exponentially large in dimension. The implementation need not assume or detect this gap separately, because it tests the actual root \(Z_{i,r}\). When foreign words attain the same or larger Fourier magnitudes, no such suppression is guaranteed. The high-tail argument is a separate measured gate; the angular-control counts above do not test it.

In the [exact high-tail control](../code/experiments/high_fourier_tail_control.py), fix the degree-eight prime 337, the measured degree-one chart fits, Fourier exponent 5, and width budget 20. The first moment of the fitted embedding norm has root \(207.1661817219\) and outward cap \(663/64\). Its second moment has root \(1629.784682036\) and outward cap \(289/32\). Exact interpolation uses three and five nodes, respectively, and pays 13,692 and 22,820 moment-arc updates. The second-moment cap then needs 150 prefix calls and checks exactly 16 final paths, all genuine. The independent physical audit verifies that all 16 native words are above the second cap and below the first. This is a measured improvement in the fixed width tail test, with the second-order preparation cost separately accounted.

## Budgeted acquisition for the full angular determinant

For a nested family of measured Schur fits, \(V_j(d)\) is Loewner decreasing in its degree. Let a trial common budget \(B\) suffice for a witness plan of determinant at most a written positive rational threshold \(\theta\). Such a witness need not be known. At the current choice \(V\) with \(\det V>\theta\), take its per-chart degree maximum with the hidden witness. This is a hypothetical extra cost at most \(B\) and gives \(V'\preceq V,V_*\). Put \(D=V-V'\). Positivity gives eigenvalues \(\lambda_i\in[0,1]\) of \(V^{-1/2}DV^{-1/2}\), and
\[
   1-\operatorname{tr}(V^{-1}D)
       \le \prod_i(1-\lambda_i)=\det(V')/\det V
       \le \theta/\det V.
\]
The first inequality is the elementary product bound for numbers in \([0,1]\). Therefore a cost-\(B\) plan has aggregate inverse-trace gain at least \(1-\theta/\det V\).

The measured inverse-trace gain is a scalar sum across charts, even when chart matrices do not commute. Optimize its fractional menu by greedy upper concave hull slopes and round the one fractional chart upward, as in the directional budget proof. This costs at most \(2B\) and gives at least the same scalar gain. At every round compute the precise rational goal \(1-\theta/\det V\) and charge all previews. Lazy optimistic bounds for unknown improvements follow from \(0\preceq D_j\preceq V_j\). A failure to meet the scalar goal even in the fractional relaxation rules out every determinant witness of absolute cost \(B\).

For a successful round with new covariance \(V_{\mathrm{next}}\), use \(\prod(1-\lambda_i)\le\exp(-\sum\lambda_i)\). With \(x=\log(\det V/\theta)>0\), the new log ratio is at most \(x-1+e^{-x}\), or the new matrix is singular and the determinant threshold already holds. While \(x\ge1\), this decreases by at least \(1-e^{-1}\). When \(0<x\le1\) it is bounded by \(x^2/2\). If all measured candidate matrices and \(\theta\) have rational bit heights bounded by a declared \(L\) after forming determinants, any positive log ratio exceeds \(2^{-O(L)}\). Thus \(O(\max(0,\log(\det V_0/\theta))+\log(2+L))\) rounds force the exact threshold, including a witness at equality. Work per round charges the paid catalogue and previews, in addition to the \(2B\) hypothetical commit work. This converts a supplied affordable menu and unknown budget witness into a full angular determinant gate. It does not ensure such a witness on every input.

In the [full determinant budget control](../code/experiments/angular_det_budget_control.py), the exact measured degree-one and degree-two chart menu at prime 337 pays 760 child arc updates and 202 separate fits. There are 19 nonzero improvements. The degree-one full determinant ratio \((\det V/p^2)^{1/n}\) is 4.44708 and the all-degree-two ratio is 2.40839. The written threshold is three. Exact inverse-trace failure certificates exclude commit budgets one and two. With a round budget of four, two rounds commit eight choices and reach ratios 3.41427 and 2.76256. This measures a finite cost-gap selector with a separately paid complete preview; it does not claim an optimal common set of upgrades.
