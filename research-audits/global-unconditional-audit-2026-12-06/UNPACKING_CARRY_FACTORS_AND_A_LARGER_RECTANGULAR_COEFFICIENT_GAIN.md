# Unpacking carry factors and a larger rectangular coefficient gain

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. The sources 92fd9133 and cae53733 remain unchanged. This proof strengthens the positive-density lower bound for the complete rectangular \(3\)-local coefficient module without computing any Smith normal form. It explicitly pays for every later carry destroyed when a raw terminal factor is recovered.

## 1. The actual product decomposition

Use the skipped-step basis \(B_b\) for \(s\) consecutive variables \(X_i=\sigma_3^i u\), with \(0\le b_i\le k\), \(\nu=(k+1)^s\), and leading coefficient \(3^{-e(b)}\). Put \(E_k=\sum_b e(b)\). Its actual allocation rules and the original coefficient/evaluation normalization are the ones in the grade-ten source c724a758.

Every final column is a literal product of atoms of the following forms:
\[
 X_j,\qquad F_{j,l},\qquad D_{j,l}.
\]
Each atom has a unique assigned leading origin \(j\), though its polynomial may involve later variables. Write its leading term as \(X_j^m/3^e\). The explicit recurrences give
\[
 \begin{array}{c|c|c}
 \text{atom}&m&e\\ \hline
 X_j&1&0\\
 F_{j,l}&3^l&(3^l-1)/2\\
 D_{j,l}&3^{l+2}&(3^{l+1}-1)/2 .
 \end{array}                                             \tag{1}
\]
In each case the denominator clears every coefficient, the atom is integral on the actual tuple at every prime above \(3\), its degree at the origin is exactly \(m\), and it has no earlier variables. In particular
\[
                 0\le e\le(m-1)/2,\qquad m\le M_s:=3^{s-1}.
                                                               \tag{2}
\]
The latter bound follows because the atom's terminal coordinate is still in the length-\(s\) window. All transformations used to construct the old basis preserve the total leading mass at each origin. Thus final atoms assigned to origin \(j\) have total mass \(b_j\).

Replacing a whole atom by its raw leading monomial \(X_j^m\) is called unpacking. It preserves its degree at \(j\), deletes all dependence on later variables, and loses exactly \(e\) denominator powers. For a product this never increases the degree at any coordinate. This is a statement about the entire old factor as a polynomial, not only one term in its expansion.

## 2. A sharper exact offer bound

At site \(i-1\), let \(A_{i-1}\) be the accepted first-priority offers and \(f_{i-1}\) the fresh first carries formed from raw \(X_{i-2}\). Then
\[
 t_{i-1}=A_{i-1}+f_{i-1},\qquad
 u_{i-2}=b_{i-2}-3f_{i-1}.
\]
The next first-priority offers satisfy
\[
 \begin{split}
 p_i&\le t_{i-1}/3+u_{i-2}/9\\
    &=A_{i-1}/3+b_{i-2}/9
      \le p_{i-1}/3+k/9.
 \end{split}                                             \tag{3}
\]
Floors in the counts of each type only reduce the first line. Starting with zero missing inputs and queues gives the exact discrete bound
\[
                              p_i\le k/6.                \tag{4}
\]
No limit or independence assumption enters this estimate.

## 3. A good triple and available first carries

Take \(k\) a positive multiple of \(288\), set \(a=k/32\), and use disjoint consecutive triples \((X,Y,Z)\). A leading pattern is good when
\[
        b_X\ge2k/3,\qquad b_Y\le13k/32,\qquad
        b_Z\ge23k/24.                                   \tag{5}
\]
All statements below are uniform in coordinates outside the triple and in the fixed ordering of the old factor types.

At \(Y\), first-priority offers are at most \(k/6\) and fresh offers at most \(k/3\), while available headroom is at least \(19k/32>k/2\). All fresh offers are accepted. In particular at least \(2k/9\) literal factors
\[
                            F_0=(X^3-Y)/3
\]
are formed, and \(t_Y\le k/2\). At \(Z\), at most \(k/24\) continuations can be accepted, each consuming three of these factors. Hence at least
\[
                  2k/9-k/8=7k/72>3k/32=3a             \tag{6}
\]
literal \(F_0\)'s remain. By the chronological rule they have no subsequent continuation opportunity.

This proves the supply of \(F_0^{3a}\) in the final old product. We no longer impose restrictions on the next two sites to keep raw \(Z\) unused.

## 4. Recovering raw \(Z\), with all losses charged

The final atoms with origin \(Z\) have total mass \(b_Z\ge a\). Select whole atoms in any fixed written order until their total mass \(q\) first reaches \(a\). By (2),
\[
                a\le q<a+M_s,\qquad
                L:=\sum_{\text{selected atoms}}e\le q/2.
                                                               \tag{7}
\]
Unpack these selected atoms into \(Z^q\). This loses \(L\) leading denominator powers and does not increase any coordinate degree. It produces at least \(a\) raw \(Z\)'s. The remaining \(q-a\) stay raw.

Use the already proved integer-valued polynomial
\[
 \begin{split}
 F_1&=(Y^3-Z)/3,\qquad G_0=(F_0^3-F_1)/3,\\
 C&=ZG_0-F_1^2=(ZF_0^3-Y^3F_1)/3\\
  &=\bigl(X^9Z-3X^6YZ+3X^3Y^2Z+8Y^3Z-9Y^6\bigr)/81 .
 \end{split}                                             \tag{8}
\]
It has degree box \((9,6,1)\) and leading term \(X^9Z/3^4\). Replace \(F_0^{3a}Z^a\) by \(C^a\). The degree at \(Y\) increases by at most \(3a\), and
\[
          b_Y+t_Y+3a\le13k/32+k/2+3k/32=k.              \tag{9}
\]
All other degrees are unchanged by this replacement and were only decreased by unpacking. Thus the final polynomial remains inside the ORIGINAL raw rectangular box.

Its leading index is still \(b\). Unpacking lost \(L\) powers and the replacement gained \(a\), for exact net gain
\[
              a-L> a/2-M_s/2.                          \tag{10}
\]
For fixed \(s\), the loss of at most \(M_s/2\) is a constant as \(k\to\infty\). For a finite integral lower bound put
\[
              \gamma_{s,k}=\left\lfloor(a-M_s)/2\right\rfloor
\]
and take \(k\) sufficiently large that \(\gamma_{s,k}\ge0\). Such a fixed lower bound on \(k\) is harmless in the ordered finite-parameter construction. No uncharged reservation of raw \(Z\) remains.

## 5. Simultaneous triples and an actual overmodule

Perform this construction at every good member of a fixed partition into \(m=\lfloor s/3\rfloor\) disjoint triples. There is no double removal of a factor. Literal \(F_0\)'s consumed at a triple have its first site's origin; atoms unpacked there have its third site's origin. These origin sets are disjoint across triples. An atom assigned to one origin may involve later variables, but its occurrence in the old multiplicative decomposition is still unique. Unpacking it weakly decreases every later degree. New \(C\)'s spend additional degree only at the distinct middle sites, where (9) already charged the entire old degree bound.

Equivalently, divide the original written product by the union of the specified literal atom occurrences, and multiply by the new raw powers and \(C\)-powers. This defines a polynomial with no rational-function division ambiguity. Its leading monomial is unchanged. Its leading denominator is \(3^{-e'(b)}\), where
\[
              e'(b)\ge e(b)+\gamma_{s,k}g(b),            \tag{11}
\]
and \(g(b)\) is the number of good triples. That same power clears all coefficients.

The new columns form a triangular integral-valued basis \(\widetilde M\). Neither their leading improvement nor (11) is used to infer containment of the old module. Instead acquire by HNF the actual sum
\[
                       M_+=M_{\rm old}+\widetilde M.
\]
Both bases contain the raw monomial module by triangular induction. At all places over \(3\),
\[
 [M_+:M_{\rm old}]
          \ge3^{\,n\gamma_{s,k}\sum_b g(b)}.             \tag{12}
\]
Keep the old coefficient ideals at all other primes. Actual semilocal normalization and finite-quotient gluing are unchanged.

## 6. Explicit density and the exact ghost module

For \(288\mid k\), the proportion of good leading-index patterns in one triple is exactly
\[
 p_k=\frac{(k/3+1)(13k/32+1)(k/24+1)}{(k+1)^3}
          \longrightarrow \frac{13}{2304}.              \tag{13}
\]
Thus \(\sum_b g(b)=m\nu p_k\). For fixed \(s\),
\(\gamma_{s,k}/k\to1/64\). Letting \(k\) and then \(s\) grow in that order yields an additional normalized denominator density
\[
              \Delta_{\rm unpack}
                 =\frac1{64}\frac13\frac{13}{2304}
                 =\frac{13}{442368}.                    \tag{14}
\]
This is exactly \(3120\) times the earlier protected-five-site lower bound. It is a proved lower bound, not an estimate based on sampled schedules.

Under the guard \(k(3^s-1)/2<3^{n/4}\), the norm-one jet-tree theorem identifies the complete coefficient module with the inverse image of an explicit integer ghost-substitution matrix. Let \(E_{s,k}\) be the sum of its \(3\)-adic Smith exponents. The exact module contains \(M_+\). Combining (12)--(14) with the old skipped-step estimate therefore proves
\[
 \liminf_{s\to\infty}\liminf_{\substack{k\to\infty\\288\mid k}}
    \frac{E_{s,k}}{(k+1)^s sk}
       \ge \frac{731}{3456}+\frac{13}{442368}.            \tag{15}
\]
Here \(E_{s,k}\) is independent of the sufficiently large field degree. One first fixes the structural parameters and then uses the norm-one theorem in its permitted field degrees. This is a rectangular-box lower bound: no total-degree relaxation has replaced the raw source space. No Smith calculation is executed to obtain it.

## 7. Original readout and costs

Let \(M=(N_KD_0)^{1/(2n)}\le\sqrt c\) be the original cofactor quantity after removing support above \(2,3\), as in the operative quotient construction. The unchanged coefficient/evaluation ratio is at most
\[
 \nu\,3^{-2(E_k+\gamma_{s,k}m\nu p_k)/\nu}
                 (M/2)^{sk}M^{sk/(k+1)}.               \tag{16}
\]
Hence the original prescribed-norm quotient algorithm works at every fixed real cofactor cutoff
\[
                      c<4\,3^{731/864+13/110592}.        \tag{17}
\]
Choose a sufficiently large fixed \(s\), followed by a sufficiently large fixed multiple \(k\) of \(288\), satisfying the finite unpacking bound and making (16) strict at \(M=\sqrt c\). All columns and choices are explicit. Finite exhaustive structural parameter selection and rational power comparisons are allowable constant preprocessing for a fixed strict cutoff; none have been run here.

Native coefficient rank \(\nu\), all formal degrees and the consecutive \(\sigma_3\) stencil remain fixed. The HNF sum, original ideal normalization, nonzero canonical relation, single-prime quotient reader, actual source intersections, half-field recursion, polynomial original-height reset and bounded-error completeness budgets are exactly those already paid by the grade-ten construction. Enlarging the bounded terminal degree handles any small field excluded by the ghost guard. The original bit exponent remains fixed. All false branches are charged.

The exponent in (17) is still below \(41/48\), since
\(41/48-731/864=896/110592>13/110592\). Thus (17) remains below eleven and does not upgrade the integer grade guarantee. It is a larger explicit unconditional real cutoff, and an analytic lower bound on the universal exact local module, with no claim that complete saturation has now been exhausted.

## 8. Pinned predecessors and review scope

The old chosen basis and original-word theorem are in [A_SKIPPED_FROBENIUS_STEP_AND_THE_COMPLETE_UNARY_BALL_THROUGH_TEN.md](../dyadic-single-row/A_SKIPPED_FROBENIUS_STEP_AND_THE_COMPLETE_UNARY_BALL_THROUGH_TEN.md), SHA256 c724a7584efa3760b027c2f7bba9a0097e38735fdbff51e834eb680b9a281a6d. Its chronological allocation is used literally, including the formulas for each final \(F\) and \(D\) atom.

The shared-landing identity and actual sum-module method are fully proved in [SHARED_LANDING_FROBENIUS_DIVISIONS_AND_A_POSITIVE_DENSITY_COEFFICIENT_GAIN.md](SHARED_LANDING_FROBENIUS_DIVISIONS_AND_A_POSITIVE_DENSITY_COEFFICIENT_GAIN.md), frozen analytical source SHA256 92fd91330f57c9cecd31a499c51dd8b30cccb2453c3ef68b1ea59a47b3137cbd. Its independent full review is 1ccd5a45e967d23d2025170abaacd6cae841ed96d51181f0162f7c9a8d8dc955.

The complete norm-one coefficient module is [NORM_ONE_FROBENIUS_JET_TREES_AND_EXACT_COEFFICIENT_ACQUISITION.md](NORM_ONE_FROBENIUS_JET_TREES_AND_EXACT_COEFFICIENT_ACQUISITION.md), frozen analytical source SHA256 cae537334bac1b37e2ddae1a5e15015f1aa082f0fe6f0e5b90611d0f9c586c64, independently full-reviewed at 99f78fa35ab6a8d54cf76cfdcf12ef0728c41647704546214132dbb193a9821c. Its equality concerns unrestricted source quotients; its use on a finite prescribed-norm target is source-valid arithmetic, not acquisition of that target's complete value module.

No mathematical program, numerical experiment, test/build or repository/Git mutation was used. This addendum does not alter either frozen predecessor.

## 9. Adaptive use of every triple: a stronger closed density bound

This added section preserves all preceding statements and improves their density lower bound. In each disjoint triple, use the ORIGINAL old product and counts before any modification. Let \(N_b\) be the number of surviving literal \(F_0=(X^3-Y)/3\) factors, and put \(d_Y=b_Y+t_Y\le k\). Choose the integer
\[
 a_b=\min\left\{\left\lfloor N_b/3\right\rfloor,
              \left\lfloor(k-d_Y)/3\right\rfloor,b_Z\right\}.
                                                               \tag{18}
\]
If \(a_b=0\), leave this triple unchanged. Otherwise unpack whole origin-\(Z\) atoms until their total mass \(q_b\) reaches \(a_b\), and denote their denominator sum by \(L_b\). Equations (1)--(2) give
\[
 a_b\le q_b<a_b+M_s,\qquad L_b\le q_b/2.
\]
If \(a_b-L_b<0\), keep the old factors. Otherwise perform the unpacking and the replacement \(F_0^{3a_b}Z^{a_b}\mapsto C^{a_b}\). Its exact gain is
\[
       g_b=\max(0,a_b-L_b)\ge a_b/2-M_s/2.                \tag{19}
\]
For \(a_b=0\) define \(g_b=0\), which also satisfies (19).

All budgets are now explicit: (18) supplies the literal factors, bounds the additional \(Y\)-degree by its original spare, and guarantees enough origin-\(Z\) mass. Unpacking weakly decreases all coordinate degrees; replacing the selected factors raises only the \(Y\)-degree by at most \(3a_b\). The disjoint-origin argument of Section 5 still applies simultaneously. The decision to discard a negative-gain modification is source-only integer arithmetic, not a test on a sought word.

Write \(x=b_X/k,\ y=b_Y/k,\ z=b_Z/k\), and define
\[
 A(x,y,z)=
 \max\left(0,\min\left(\frac{x}{9}+z-1,\
                 \frac{5/6-x/3-y}{3}\right)\right).       \tag{20}
\]
For every old column, uniformly in all outside coordinates,
\[
                         a_b\ge kA(x,y,z)-2.              \tag{21}
\]
When \(A=0\), this is immediate. When \(A>0\), one has
\(y<5/6-x/3\), so the \(Y\)-headroom exceeds
\(k/6+b_X/3\). Bound (4) ensures that all fresh first carries are accepted. At \(Z\), at most \(k-b_Z\) continuations consume three of them each. Consequently
\[
 \left\lfloor N_b/3\right\rfloor
       \ge b_X/9-(k-b_Z)-4/3.
\]
Also \(t_Y\le k/6+b_X/3\), giving
\[
 \left\lfloor(k-d_Y)/3\right\rfloor
       \ge k(5/6-x/3-y)/3-1.
\]
Finally \(A>0\) implies \(z>1-x/9\ge8/9\), while \(A\le x/9\le1/9\). Thus the third bound \(b_Z\) in (18) is at least \(kA\). Taking the minimum proves (21), including all floor losses.

The integral of (20) is elementary and exact. Fix \(x\in[0,1]\), set
\[
                          r=x/9,\qquad u=5/6-x/3.
\]
The positive domain has \(1-r<z\le1\), \(0\le y<u\), and \(u\ge3r\). Put \(v=r+z-1\), so \(0<v\le r\). For this \(v\),
\[
 \int_0^u\min(v,(u-y)/3)\,dy=uv-\tfrac32v^2.
\]
Therefore
\[
 \begin{split}
 \int_{[0,1]^3}A
 &=\int_0^1\left(\frac{u r^2}{2}-\frac{r^3}{2}\right)\,dx\\
 &=\int_0^1\left(\frac{5x^2}{972}-\frac{2x^3}{729}\right)\,dx\\
 &=\frac1{972}.                                         \tag{22}
 \end{split}
\]
No numerical integration or Smith computation is used.

There is also an explicit finite-grid error bound. The function \(A\) is \(10/9\)-Lipschitz in the sup norm and \(0\le A\le1/9\). Comparing it first to the left-endpoint \(k^3\)-cell Riemann sum costs at most \(10/(9k)\). Replacing that distribution by the uniform \((k+1)^3\) endpoint grid changes expectation by at most \(1/(3k)\), since the common mass is \((k/(k+1))^3\). Thus, with the exact rational sum
\[
 \overline A_k=(k+1)^{-3}
       \sum_{i,j,l=0}^k A(i/k,j/k,l/k),
 \qquad
                  |\overline A_k-1/972|\le2/k.            \tag{23}
\]

Let \(G_{s,k}\) be the sum of all actual gains \(g_b\), over all columns and all \(m=\lfloor s/3\rfloor\) disjoint triples. Combining (19), (21), and (23) gives the fully finite bound
\[
 \frac{G_{s,k}}{\nu sk}
 \ge\frac ms\left(\frac{\overline A_k}{2}
                         -\frac{1+M_s/2}{k}\right)
 \ge\frac ms\left(\frac1{1944}
                         -\frac{2+M_s/2}{k}\right).       \tag{24}
\]
The potentially large \(M_s=3^{s-1}\) is charged before the limit: \(s\) is fixed first and \(k\) then grows. It is not silently replaced by a dimension-free constant.

As before, the new basis has exactly its original leading indices and denominator sum \(E_k+G_{s,k}\). Form the ACTUAL sum of this basis with \(M_{\rm old}\), retaining the outside-\(3\) ideals. Its index gain is at least \(3^{nG_{s,k}}\). It lies in the complete ghost coefficient module. Consequently the stronger analytic lower bound is
\[
 \liminf_{s\to\infty}\liminf_{k\to\infty}
       \frac{E_{s,k}}{(k+1)^s sk}
       \ge\frac{731}{3456}+\frac1{5832}
       =\frac{19753}{93312}.                             \tag{25}
\]
One may restrict \(k\) to even integers, or to multiples of \(288\), for the original prescribed-norm construction; the same finite bound and limit hold.

Replacing (17) by the sharper conclusion, the original algorithm is therefore paid for every fixed
\[
                         c<4\,3^{19753/23328}
                           =4\,3^{731/864+1/1458}.        \tag{26}
\]
This still lies below \(4\,3^{41/48}<11\), because
\(19753<19926=41\cdot486\). All original-word, height, false-branch, and completeness budgets in Section 7 are unchanged: the operation still produces a single source-built coefficient module on the same fixed stencil and raw rectangle. No claim of grade eleven or full saturation optimality follows.

This adaptive section was derived entirely symbolically after freezing the original 628a79b0 source. It does not alter that file or either earlier predecessor.


