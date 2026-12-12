# Native mass from powers of small-prime pass counts

Use a paid physical prefix source with nonnegative weights \(W\). For the balanced application these are the equal-parent collision weights \(L_f^2\) from the synchronized product. Each record also has an integer mismatch \(\Delta\), with \(|\Delta|\le H\), and it is genuine exactly at \(\Delta=0\). For a native equation \(A(f)=0\bmod p\), attach a written candidate carry \(c\) and use \(\Delta=A(f)-pc\). On the canonical coefficient cap the carry range is polynomial in the numerical cap. The actual rounded chart can narrow it further. Every genuine physical word has one true carry. [Balanced collision source](BALANCED_OVERLAP_MOMENTS.md)

On a rounded chart of scale \(Q\), an arc changes its tick from \(t\) to \(t'\equiv t+z_i\bmod Q\). Its exact normalized increment is \(w_i f_i-p(t+z_i-t')/Q\). These increments telescope to \((\Delta_{\mathrm{raw}}+p t_{\mathrm{end}})/Q\) from tick zero. Subtract the candidate \(pc\) at the terminal. This gives the normalized mismatch by additive integer arc readings, even for a bank prime dividing \(Q\). Its counter does not need the factor \(Q\).

## Compile the low-degree moments

Fix \(L\) distinct small primes \(\ell_1<\cdots<\ell_L\) with product greater than \(H\). Let \(b\) count how many divide the record's mismatch. Define \(r\) to be the largest number of the smallest primes with product at most \(H\), allowing \(r=0\). A genuine record has \(b=L\). Every foreign record has \(b\le r<L\).

Price \(M_j=\sum W b^j\) through the desired degree \(s\). Equivalently, price each binomial moment by
\[
               \sum W\binom{b}{j}
                 =\sum_{|I|=j}\ \sum_{\prod_{i\in I}\ell_i\mid\Delta}W .
\]
The inner test is one composite residue constraint on the additive mismatch. Its counter has at most \((\max_i\ell_i)^j\) states. Each term uses the same synchronized graph with that one extra counter and the original physical prefix conditions. All prefixes, failed degrees and proposed banks must be charged. Expanding ordinary powers into these binomial moments pays a factor at most \((1+L\max_i\ell_i)^{O(s)}\) over the base contraction per prefix or root query. For polynomially bounded numerical primes and a polylogarithmic degree, this is quasipolynomial when the base contraction is. There is no counter of size \(p\). Integral \(b\) and rational \(W\) allow exact arithmetic. A full raw carry enters by its written bit height and its counted number of candidate intervals.

## Signed certificates need a positive value

On the finite alphabet \(0,\ldots,r,L\), solve the linear program
\[
 \max_{\deg F\le s}\ \sum W F(b),\qquad
               F(L)=1,\qquad F(j)\le0\quad(0\le j\le r).
\]
The objective is a linear combination of the paid moments. A positive value certifies a genuine record. Keep the same polynomial, price its signed sum on each child prefix, and follow one positive child. Additivity guarantees a positive child at every step. At a leaf the polynomial can be positive only at \(b=L\). Thus deterministic readout takes a single path even when the positive value is too small to give a useful probability. The same step can choose among candidate carries and charts before following digits.

There is an exact interpretation of a failed degree. Consider nonnegative hypothetical masses on \(0,\ldots,r,L\) with the measured moments. The minimum possible mass at \(L\) is the positive part of this optimum. This is finite linear-program duality. The unrestricted dual has \(F(L)\le1\). A positive separating polynomial must have \(F(L)>0\), because the actual source's scores lie in the known alphabet, so it can be normalized to one. Otherwise zero is a feasible dual objective. If the degree fails to certify mass, an entirely foreign measure reproduces the priced count moments. This statement is about these count moments. Individual prime identities and physical marks give further possible tests.

In particular, if the foreign scores include \(s+1\) distinct values \(b_0,\ldots,b_s\), let
\[
                         \lambda_j
                    =\prod_{i\ne j}\frac{L-b_i}{b_j-b_i}.
\]
For any polynomial of degree at most \(s\), its value at \(L\) equals the weighted sum of its values at the \(b_j\) with these coefficients. A native mass \(N\) can move to those foreign scores with increments \(N\lambda_j\), whenever their old masses can absorb all negative increments. This gives a concrete obstruction to low-degree positivity in a broadly populated foreign source. It also explains why small native mass alone cannot bound the required degree.

The corresponding positive envelope minimizes \(\sum W P(b)\) under \(P(L)=1\) and \(P(j)\ge0\) for all foreign scores, using the same moments. Its optimum is the largest possible native mass consistent with those moments. Sample physical prefixes with weights \(W P(b)\). The ratio of the certified lower envelope to the positive envelope is a certified native success probability. At \(s=r+1\), the polynomial \(\prod_{j=0}^{r}(b-j)/(L-j)\) prices exact native mass. For large \(r\) that terminal degree may be too expensive.

## A square fit can remove many score values at once

For degree \(d\), fit \(Q\) with \(Q(L)=1\) by minimizing
\[
                            D=\sum W(L-b)Q(b)^2.
\]
This is one positive semidefinite Gram solve using moments through \(2d+1\). The total filtered weight \(U=\sum W Q(b)^2\) is also measured. At every foreign score \(L-b\ge L-r\), so the foreign filtered mass is at most \(D/(L-r)\). The certified success probability is
\[
                        \max\left(0,1-\frac{D}{(L-r)U}\right)
                        \qquad(U>0).
\]
Equivalently the signed polynomial \((b-r)Q(b)^2/(L-r)\) has measured value \(U-D/(L-r)\) and obeys the signed readout condition above.

If the actual foreign score alphabet has at most \(d\) values, the fitted \(D\) is zero. The annihilator polynomial exists even when the actual raw residue support is huge and the possible scores \(0,\ldots,r\) are numerous. Zero defect is an input certificate, because every term at a foreign score is nonnegative and its multiplier \(L-b\) is positive. The observed fit can therefore price native prefixes exactly without knowing the foreign score values. Conversely, exact zero defect with a nonzero \(Q\) implies at most \(d\) attained foreign score values among positive-weight records. Multiple carry records at a native word do not inflate the accepted mass, since exactly one carry can attain \(\Delta=0\).

One can also replace an integer mismatch by its primitive content on a chart. Its attained affine path values have a computable containing coset \(a+g\mathbb Z\), found by tracking one path value and the gcd of path differences through each additive graph state. A constant mismatch gives an immediate test. For \(g>0\), if \(g\) does not divide \(a\), the chart has no native carry. Otherwise divide the mismatch by \(g\) and use the smaller range bound. To keep the increment additive, set a potential at each live vertex equal to one prefix value. Prefix differences at a live vertex are divisible by \(g\), since every such prefix extends by a common suffix. Adding the difference of these potentials to an arc makes its reading individually divisible by \(g\). Restore the terminal potential after the division. Zero and its physical lift are preserved.

## Exact low-purity replays

The test starts at the prescribed first rounded overflow. Its joint allocation source has degree zero, so all legal attained allocations begin with weight one. It projects to the two child marginals and forms the equal-parent collision weight. The input bank is fixed at \(2,3,5,7,11,13,17\), and all three fixtures give \(r=4\). The signed degrees run in order until the first positive certificate. The squared degrees run in order until the measured success lower bound passes \(0.95\).

| \(n,p,\omega\), exact grade | Physical reaches | Allocations per scanned pass | Ambient native fraction | Observed linear-mask fraction | First positive signed degree | Prefix prices | Certified squared-fit fraction | Observed squared-fit fraction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| \(16,1153,194\), 4 | 10,910 | 65,410 | .00303058 | .0149986 | 4 | 47 | .982537 | .987456 |
| \(16,4993,469\), 4 | 5,390 | 32,260 | .00601112 | .0281573 | 4 | 51 | .984277 | .987506 |
| \(16,47809,21588\), 8 | 155,892 | 9,440,312 | .000247674 | .00123480 | 5 | 55 | .978166 | .982190 |

All three linear masks give no positive lower certificate. On the first two fixtures the degree-four lower and upper polynomial envelopes certify success at least .586103 and .741497 from the same low-degree moments alone. On the third, degree five prices an exact native-only weighted source. Independently, after the signed readout, a two-half audit finds 32 original shortest words and excludes lower positive grades on each fixture.

This replay explicitly scans attained grade paths and their legal allocations to evaluate the moments. Its prefix sums use their stored finite records. The quasipolynomial conditional bound instead prices the moments through the synchronized graph and the stated residue-counter budgets. The small numerical ranges in these fixtures also permit direct raw or modular alternatives. The finite sweep demonstrates its stopping certificates and their mass gains without a speed comparison. A uniform bound forcing an affordable measured degree at arbitrary overflows remains open. [Exact replay](../code/experiments/balanced_residue_power_envelope.py)
