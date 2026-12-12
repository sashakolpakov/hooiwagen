# Localized residual sources at a rounded overflow

One fit on a paired chart gives a residual vector \(v(f,\Delta)\) with \(v(f,0)=f\). Keeping that fit fixed, a small physical mark can select a cheaper normalization or exclude an entire bin. The required bin covariance comes from the same marginal transfers as the original fit. [Vector residual source](OVERFLOW_VECTOR_SOURCE.md)

## Unit weights selected by one child

Let \(B>0\) be the exact physical energy. A chart fixes the left and right grades \(B_L,B_R\) and has genuine records exactly at \(\Delta=0\). For any bin \(C\) write

\[
                         V_C=\sum_{(f,\Delta)\in C}v(f,\Delta)v(f,\Delta)^T .
\]

The whole-vector weight \(\|v\|^2/B\) equals one on every genuine record. Each nonzero child grade also gives a unit weight, \(\|v_L\|^2/B_L\) or \(\|v_R\|^2/B_R\). These are priced by the corresponding partial traces of \(V_C\). Include the whole-vector weight with every menu so taking a minimum can only improve the parent upper mass.

Suppose \(C\) fixes physical digits \(f_I=a\ne0\). Any \(c\in\mathbb Q^I\) with \(c^Ta=1\) gives another nonnegative unit weight \((c^Tv_I)^2\). Its optimal cost is the rational quantity

\[
               \lambda_C(a)=\min_{c^Ta=1}c^T(V_C)_{I,I}c .
\]

Put \(M=(V_C)_{I,I}\). If some \(u\in\ker M\) has \(u^Ta\ne0\), take \(c=u/(u^Ta)\). Otherwise \(a\in\operatorname{im} M\). Solve \(Mh=a\), then \(c=h/(a^Th)\) and \(\lambda_C(a)=1/(a^Th)\), by Cauchy–Schwarz in the induced inner product. This solve uses only \(|I|\) coordinates. Correlated residual noise can cancel. For example \(a=(1,-1)\) and \(M=\left(\begin{smallmatrix}H+1&H\\H&H+1\end{smallmatrix}\right)\) give both single-coordinate costs \(H+1\), but the combined cost is \(1/2\). A bin of cost below one is empty of genuine records, since each genuine record contributes one.

A convenient partition marks the first \(k\) nonzero digits of the left child in forward order, or the first \(k\) of the right child in backward order. A shorter mark includes every nonzero digit of that child. The finite-state transfer appends an occupied site and its signed digit until it has \(k\) entries. It costs at most

\[
                     P_k=\sum_{j=0}^{k}\binom{n}{j}(2\lfloor\sqrt B\rfloor)^j
\]

times the unmarked marginal transfer. The cross moment with the other unmarked marginal gives \(V_C\) by applying the original fit on both sides of its Gram. The two-child grade weights require only its block traces. The leverage weight requires only its marked principal submatrix. Keep all rejected-bin costs in the budget. One may compare several input panels and keep the one with least total surviving mass on each chart. Include the unsplit chart as an option.

In each surviving bin retain the selected unit weight and the fixed fit. Its physical mark is a list of ordinary digit pins and zeros skipped before the last marked site. Exact shifted suffix moments therefore price the selected weight at every prefix. Let \(U_*\) be the surviving mass over the chosen charts and bins. If \(N\) is the number of genuine words, the verified mass is \(N/U_*\), and accepted words are uniform. The bin and chart are computable from the genuine word and erase coherently. A deterministic traversal with weight at least one pays at most \(\lfloor U_*\rfloor\) surviving prefixes per layer across all selected bins, in addition to the selected-bin suffix preparation and their next-digit scans. The cost of acquiring the bins is paid even when \(U_*\) remains too large for this traversal.

The same marked transfer can price the positive modular mask of the vector source. Mark each selected unit weight by one written small modulus at a time. If the measured aggregate foreign-weight upper bound is affordable, prefix rounding gives exact native counts even when \(U_*\) itself is large. The mask prices and logarithmic approximation precision are charged in addition to the bin preparations.

## Measuring cut gains

For two unit-weight views with equal total \(U>0\) and bin marginals \(P,Q\), keeping the cheaper view on each bin has mass \(U(1-\operatorname{TV}(P,Q))\) before subunit bins are removed. The separated moments compute this gain exactly. The formula also applies to two unnormalized views by subtracting the sum of absolute bin-mass differences from the sum of their root masses and dividing by two.

At a recursively marked node \(C\), retain the inherited unit weight as an option in every child. If the selected child masses sum to \(W_C\le U_C\), sample its next bin by those child masses divided by \(W_C\). All these tests can be paid along one sampled branch, including the local failed alternatives. A terminal genuine word has proposal probability

\[
                Q(f)=\frac{1}{U_{\mathrm{root}}}
                        \prod_{C\text{ visited by }f}\frac{U_C}{W_C}.
\]

This follows by cancellation of child masses and the last word's unit weight. Thus the genuine success probability is at least

\[
          \frac{N}{U_{\mathrm{root}}}
             \exp\!\left(\mathbb E_{f\text{ uniform genuine}}
                          \sum_{C\text{ visited by }f}\log(U_C/W_C)\right).
\]

The bound uses mean gain on the genuine population. The gains themselves are input-computable at visited nodes. This version can have nonuniform masses on genuine words. A paid disjoint catalogue of terminal bins, sampled by their terminal masses as above, gives uniform accepted words.

## Dense cubes can retain large mass in every small mark

Use the actual \(s\)-block sign cube in [Dense Schur obstruction](SCHUR_DIFFERENCE_CUBE_LIMIT.md). A mark of the stated form fixes at most \(k\) of its block signs because each block has disjoint physical support and constant occupied positions across signs. Every compatible marked bin still contains an actual cube of at least \(s-k\) free signs. Write its normalized raw difference as \(c+X\), with \(X=\sum_i b_i\epsilon_i\), \(\beta\le |b_i|\le1\), and \(|c|\le k\).

The Walsh coefficient elimination in the dense obstruction bounds each coefficient of the gauged polynomials \(P_0(X),P_i(X)\) by \((Cs/\beta)^{C(d+1)^2}\) times the mean-square norm's square root. Evaluation at \(X=-c\) increases the bound by at most a factor \((1+k)^{d+1}\) after enlarging the absolute constant. For a unit marked scalar row all free-block coefficients vanish at this evaluation and the affine constant is one. In the gauge step \(P_*=0\), the subtracted pivot polynomial therefore has zero evaluation and the value one survives. For a whole-vector or child-block view, choose one nonzero physical output coordinate and pick the gauge pivot in a different free block. The same evaluation retains a nonzero integer coefficient or constant. This applies when there are at least \(d+2\) free blocks and at least two for the coordinate argument.

Consequently every compatible bin for these views has mass at least

\[
       \frac{2^{s-k}}
            {B\,(Cs/\beta)^{C(d+1)^2}(1+k)^{2(d+1)}} .
\]

The lower bound allows an independent degree-\(d\) fit on each bin. Under the parameters in the dense obstruction with \(k=\operatorname{polylog}(n)\), it remains exponential as long as \((d+1)^2\log n=o(s)\). The cut needs a different mark or another native constraint on those charts.

## Exact native checks

The replay fits one degree-one residual per chart. It prices both left and right order-two marks before making its choices.

| Native fixture | Raw whole-vector mass | Whole-vector mass after subunit cuts | Best unmarked block mass | Selected marked mass | Bins priced | Prefix prices |
|---|---:|---:|---:|---:|---:|---:|
| \(n=8,p=337,\omega=191,B=6\) | 28.4803 | 25.8732 | 18.2901 | **16** | 36 | 146 |
| \(n=16,p=641,\omega=160,B=4\) | 125.2488 | 120.2179 | 113.5458 | **96** | 264 | 1,508 |

All masses used to make decisions are exact rationals. The only full words reached by descent were the indicated 16 and 96. An independent native two-half enumeration through the cap returned the same sets and excluded all lower positive grades. An order-one mark already gives mass 16 on the first fixture and gives 107.2471 on the second. The degree-two unmarked vector masses before subunit cuts were 16.1915 and 97.1707. Thus a cheaper-degree fit reaches the exact proposal normalization on both fixtures after accounting for the local mark scans. These fixtures measure degree and the separate preparation operations, with no claim about wall-clock speedup. [Replay](../code/experiments/overflow_localized_vector_source.py)

At \(n=16,p=47809,\omega=21588,B=8\), an order-one mark reduces mass from \(37{,}864.7555\) raw or \(31{,}475.8703\) with the best unmarked block to \(26{,}636.2867\). The replay prices 19,158 bins, excludes 11,676 bins across the two inspected panels, and excludes 426 complete charts beyond the unmarked cuts. It caps prefix descent on this fixture. An independent exact audit finds 32 native words of grade eight and none below, so the measured preparation mass improves from \(0.000845\) to \(0.001201\). This is a finite reduction on a larger residual source.
