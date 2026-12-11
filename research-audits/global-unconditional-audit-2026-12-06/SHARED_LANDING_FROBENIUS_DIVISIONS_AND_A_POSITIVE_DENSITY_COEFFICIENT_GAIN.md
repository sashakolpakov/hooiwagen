# Shared-landing Frobenius divisions and a positive-density coefficient gain

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. This improves the actual coefficient module in the skipped-step grade-ten construction. It proves a positive asymptotic denominator gain and a slightly larger real cofactor cutoff, without establishing the next integer grade. No mathematical program, test or experiment was run.

## 1. The operative basis

Let \(K=\mathbb Q(\zeta_{2n})\), with dyadic \(n\), and \(\sigma(\zeta)=\zeta^3\). Work in a finite consecutive window
\[
 X_i=\sigma^i u,\quad 0\le i<s,\qquad
 0\le b_i\le k,\qquad \nu=(k+1)^s.                         \tag{1}
\]
Actual evaluations are integral at every prime above \(3\). In the prescribed-norm application \(u=x/\tau x\), with the original source and its local ideal normalization exactly as in the cited grade-ten construction. No new global integrality assertion about this quotient is needed.

Write \(B_b\) for that construction's chronological carry column with leading monomial \(X^b\). Its leading coefficient is \(3^{-e(b)}\); multiplying by \(3^{e(b)}\) gives an integral polynomial with leading coefficient one. The products are supported in the original coordinate box. Put \(E_k=\sum_b e(b)\).

We use its actual allocation rules. At site \(i\), first offer continuations of factors formed at \(i-1\), one per three factors, and skipped conversions of unused raw \(X_{i-2}\), one per nine factors. Then use remaining headroom for ordinary first carries from raw \(X_{i-1}\), three raw factors per carry. Unaccepted higher factors stay where they are. Raw factors have only these ordinary and skipped outgoing opportunities.

If \(t_i\) counts factors newly formed at \(i\), and \(p_i\) counts first-priority offers there, the following crude bounds are exact:
\[
 t_i\le k,\qquad p_i\le t_{i-1}/3+k/9\le4k/9.              \tag{2}
\]
Floors only decrease the right side. Every conversion adds at most one degree at its new terminal coordinate and preserves preceding degree bounds. The final degree at site \(i\) is therefore at most \(b_i+t_i\). No continuous approximation is used in (2).

## 2. An integer-valued division sharing a terminal

For three successive variables \(X,Y,Z\), put
\[
 F_0=(X^3-Y)/3,\quad F_1=(Y^3-Z)/3,\quad
 G_0=(F_0^3-F_1)/3.                                      \tag{3}
\]
These are integral at every prime above \(3\) on an actual tuple: \(\sigma F_0=F_1\), so Frobenius on the integral value \(F_0\) proves integrality of \(G_0\). Define
\[
 \begin{split}
 C&=(ZF_0^3-Y^3F_1)/3=ZG_0-F_1^2\\
  &=\bigl(X^9Z-3X^6YZ+3X^3Y^2Z+8Y^3Z-9Y^6\bigr)/81 .
 \end{split}                                             \tag{4}
\]
The second expression proves integrality directly. Its degree box is \((9,6,1)\), with lexicographic leading term \(X^9Z/3^4\). The old product \(F_0^3Z\) has the same leading monomial, denominator \(3^3\), and degree box \((9,3,1)\).

Replacing \(F_0^3Z\) by \(C\) gains one denominator power, uses at most three additional degrees at \(Y\), and no extra degree at \(X\) or \(Z\). Its terminal \(Z\) factor is already present. This is not a conversion charged against new terminal headroom.

For example, in the three-variable box with \(k\ge9\), the actual old columns at \((9,0,k)\) and \((0,6,k-1)\) are \(F_0^3Z^k\) and \(Y^3F_1Z^{k-1}\). Their difference divided by three is \(CZ^{k-1}\). It remains in the box and strictly enlarges the old local module. The following argument gives a density estimate instead of only this boundary example.

## 3. Protected five-site blocks

Take \(96\mid k\), \(k>0\), and \(a=k/32\). Partition the first \(5m\) sites into disjoint consecutive blocks of five, \(m=\lfloor s/5\rfloor\). A block \((X,Y,Z,A,B)\) is good for a leading index when
\[
 b_X\ge3k/4,\quad b_Y\le k/12,\quad
 b_Z,b_A,b_B\ge23k/24.                                   \tag{5}
\]
The following bounds hold regardless of all outside coordinates or the old fixed ordering among factor types.

At \(Y\), first-priority offers are at most \(4k/9\). Fresh offers from raw \(X\) are at most \(k/3\), while headroom is at least \(11k/12\). All fresh offers are accepted, at least \(k/4\) literal \(F_0\) factors are formed, and
\[
                         t_Y\le7k/9.                    \tag{6}
\]
At \(Z\), headroom is at most \(k/24\), so at most \(k/24\) continuations can consume these particular factors. Each consumes three. At least \(k/8\) literal \(F_0\) factors remain, and the chronological rule gives them no later continuation opportunity. This exceeds \(3a=3k/32\).

The raw \(Z\) factors have two outgoing opportunities. At \(A\), at most \(k/24\) ordinary conversions consume at most \(3k/24\). At \(B\), at most \(k/24\) skipped conversions consume at most \(9k/24\). Thus at least
\[
                 b_Z-3k/24-9k/24\ge11k/24
\]
literal raw \(Z\)'s remain in the final old product, more than \(a\). Later continuations of already formed factors consume no additional raw \(Z\). This charges the possible outgoing loss explicitly.

Remove \(F_0^{3a}Z^a\) from the old product and replace it by \(C^a\). Only the degree bound at \(Y\) increases, and
\[
 b_Y+t_Y+3a\le k/12+7k/9+3k/32
                 =275k/288<k.                           \tag{7}
\]
Every other coordinate bound is unchanged. The leading index is unchanged and its denominator gains \(a\).

Perform this replacement in every good disjoint block. Removed factors are disjoint, and extra degree is spent at different \(Y\) sites. If \(g(b)\) counts good blocks, the new column \(\widetilde B_b\) is integral at all primes above \(3\), is supported in the same box, and has leading coefficient
\[
                         3^{-(e(b)+a g(b))}.             \tag{8}
\]
That denominator clears all coefficients. This is an explicit finite symbolic construction of every column.

## 4. The actual overmodule and its density

In the operative semilocal chart let \(M_{\rm old}\) be the old module and \(\widetilde M\) the span of the new columns. Triangularity gives the ordinary covolume ratio over all places above \(3\):
\[
 \operatorname{covol}(\widetilde M)/
 \operatorname{covol}(M_{\rm old})
                 =3^{-n a\sum_b g(b)}.                   \tag{9}
\]
Both bases contain the raw monomial module: recursively solve for each monomial after multiplying its column by the leading denominator.

Improved leading denominators alone do not assert containment. Form instead the actual sum
\[
 M_+=M_{\rm old}+\widetilde M,\qquad
 [M_+:M_{\rm old}]\ge3^{n a\sum_b g(b)}.                  \tag{10}
\]
It contains both modules, so the index bound follows from (9). Every evaluation is integral on the same actual source.

HNF acquires this sum inside the finite \(3\)-power quotient containing both bases. Away from \(3\) retain the old module. Coherent local ideal charts and gluing are exactly those already used by the prescribed-norm construction. There is no new global principal generator or primitive-word hypothesis. The other evaluation ideals and archimedean metric do not change.

The exact number of good leading patterns at one block is
\[
 (k/4+1)(k/12+1)(k/24+1)^3(k+1)^{s-5}.
\]
Writing
\[
 p_k=\frac{(k/4+1)(k/12+1)(k/24+1)^3}{(k+1)^5}
\]
gives \(\sum_b g(b)=m\nu p_k\). Hence added denominator mass divided by \(\nu sk\) is at least
\[
 \frac{a m p_k}{sk}\longrightarrow
 \frac{m}{32s}\frac1{4\cdot12\cdot24^3}
 \quad(k\to\infty,\ 96\mid k).                            \tag{11}
\]
Letting \(s\) then grow gives
\[
                         \Delta=\frac1{106168320}>0.      \tag{12}
\]
No independence of carry counts is assumed. The good-index boxes are counted exactly, and the estimates above hold for every outside pattern.

## 5. Original-word consequence and full clock

The old proved estimate is
\[
 \liminf_{s\to\infty}\lim_{k\to\infty}
             E_k/(\nu sk)\ge731/3456.                    \tag{13}
\]
Its floor and Riemann-sum proof also holds along multiples of \(96\). Therefore (10)--(13) give a lower bound \(731/3456+\Delta\) for the enlarged module's denominator mass in the same ordered limit.

In the original prescribed-norm problem the unchanged coefficient/evaluation ratio is at most
\[
 \nu\,3^{-2(E_k+a m\nu p_k)/\nu}
       (M/2)^{sk}M^{sk/(k+1)}.                           \tag{14}
\]
For every fixed real cofactor cutoff
\[
                  c<4\,3^{731/864+1/26542080},            \tag{15}
\]
choose a sufficiently large fixed \(s\), then a sufficiently large fixed multiple \(k\) of \(96\), so (14) is strictly below one at \(M=\sqrt c\). This is the old finite-parameter argument with the added exact index bound. Explicit parameters can be selected by exhaustive finite schedules and rational power comparisons; that cost depends on the fixed strict cutoff, not on the original input height. No such numerical enumeration has been executed here.

The canonical first term then supplies a nonzero polynomial vanishing at every sought original quotient, with exactly the old evaluation-ideal normalization. Its formal variables remain the same \(s\) consecutive \(\sigma_3\) slots, each of degree at most \(k\). The proved single-prime reader, degree-one quotient recovery, saturated original intersection, halving recursion and complete prescribed-generator bottom case apply unchanged. The extra HNF sum is classical polynomial work in the written module, field and coefficient heights. At fixed \(s,k\), quantum native rank and reader degrees remain fixed; the total original-height exponent stays fixed. All false branches and amplified canonical-call completeness budgets are inherited. No recognition of a captured first is assumed.

Thus (15) is an unconditional improvement of the real cofactor constant in that original-word algorithm. It remains below eleven, since
\[
 731/864+1/26542080<41/48,\qquad 4\,3^{41/48}<11.           \tag{16}
\]
The complete integer-grade guarantee remains ten. The full coefficient module may yield more; (12) is only the lower bound proved here.

## 6. Predecessors and the mixed-prime distinction

The operative old basis is [A_SKIPPED_FROBENIUS_STEP_AND_THE_COMPLETE_UNARY_BALL_THROUGH_TEN.md](../dyadic-single-row/A_SKIPPED_FROBENIUS_STEP_AND_THE_COMPLETE_UNARY_BALL_THROUGH_TEN.md), SHA256 c724a7584efa3760b027c2f7bba9a0097e38735fdbff51e834eb680b9a281a6d, in research-audits/dyadic-single-row. [LIMIT_OF_ONE_UNIT_FROBENIUS_CARRIES_IN_A_RECTANGULAR_BOX.md](../dyadic-single-row/LIMIT_OF_ONE_UNIT_FROBENIUS_CARRIES_IN_A_RECTANGULAR_BOX.md), SHA256 4f1c57ac5458d078b7a26238e6b175fbfba325f69b3883219bcab22930527bf9, bounds schedules whose additional denominators consume fresh terminal headroom with source masses \(3^{i-j}\). Replacement (4) falls outside those hypotheses, although (16) does not exceed their numerical ceiling.

The published [SECOND_FROBENIUS_CARRY_INTERPOLATION.md](SECOND_FROBENIUS_CARRY_INTERPOLATION.md), SHA256 17d5d96357c3f463c0b4ffdc229a7a59254eba8d4f6ad8f5d7fc34704772d830, already constructs \(G_0\) and its denominator four. The published [TERNARY_FROBENIUS_MINOR_FIXED_PRIME_GAIN.md](TERNARY_FROBENIUS_MINOR_FIXED_PRIME_GAIN.md), SHA256 b4337e6596ba21011a894186c576456e0cf8e5af5dd5af9e2cbdffb073cbfdb1, already treats simultaneous multi-column division, actual saturation and the factorial upper envelope. The increment here is \(ZG_0-F_1^2\), its use of an already present terminal factor, and its positive-density comparison with the particular skipped-step basis.

This construction stays in a fixed consecutive Frobenius window. [MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md](../dyadic-single-row/MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md), SHA256 5131195792071ef008b6d86997e0c1d09ba1644f33b24cab2c3300106bd9c346, proves a growing common-generator window bound for two fixed independent primes. Later fixed-window readers do not automatically price an arbitrary mixed \(3/5\) row: few formal variables need not have short consecutive-window width. The complex single-defect inverse reads an acquired value, while a general mixed relation need not supply either defect value.

There is a concrete separately readable mixed-row subclass. For supplied nonzero \(a,b\in R\),
\[
 (D_3(x)-a)(D_5(x)-b)=0,\qquad
 D_p(x)=(x^p-\sigma_p x)/p,                               \tag{17}
\]
is the union of two completely priced integral fibers. The reviewed complex-defect inverse returns at most three cubic and two quintic words, hence at most five before exact original-source and energy filtering. Zero supplied values use the explicit zero-plus-root fibers. This is a genuine mixed relation of physical degree eight, but its factorization is supplied; an arbitrary acquired row need not possess it. The published [complex Fermat-defect inverse](../dyadic-single-row/ONE_COMPLEX_FERMAT_DEFECT_HAS_A_DETERMINISTIC_POLYNOMIAL_INVERSE.md) is separate from the fixed-window improvement (15).

