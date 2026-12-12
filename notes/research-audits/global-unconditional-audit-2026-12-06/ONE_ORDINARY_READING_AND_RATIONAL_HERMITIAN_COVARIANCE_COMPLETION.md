# One ordinary reading and rational Hermitian covariance completion

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. This extends the priced full-span native Hermitian second-moment replacement by preserving one entire ordinary covariance row. It does not assert simultaneous completion for several unrelated readings or consecutive nontrivial Galois lags.

## 1. Input and claim

Use \(K=\mathbb Q(\zeta_{2N})\), \(N\ge2\) dyadic, \(F=K^+\), \(R=\mathbb Z[\zeta_{2N}]\), and an actual full-span affine source
\[
 x=a_0+B y\in K^r,\qquad y\in\mathbb Z^{Nr},
 \tag{1}
\]
with an invertible ordinary rational basis matrix \(B\). Supply rational normalized degree-two moments with mean \(m=\ell(y)\), covariance \(\Sigma\succeq0\), and native field covariance
\[
 m_x=a_0+Bm,\qquad H=\ell((x-m_x)(x-m_x)^*).
 \tag{2}
\]
The full-span hypothesis permits nonfree integral modules; it excludes a proper ordinary subspace of \(K^r\).

Let \(T(y)=t_0+fy\) be one written rational affine reading. An algorithm returns a rational PSD covariance \(\Sigma'\), with the same mean and
\[
 H'=H,\qquad \Sigma'f^{\mathsf T}=\Sigma f^{\mathsf T},
 \tag{3}
\]
whose ordinary rank is at most \(2r+3\). If the variance of \(T\) is zero, the bound is \(2r+2\). The construction is classical Las Vegas polynomial time in \(N,r\) and all source/moment/reading bit lengths. Output heights are polynomial. A bounded recognized-failure clock costs the same polynomial times \(\log(1/\varepsilon)\).

In particular it preserves the covariance with \(T\) of EVERY rational ordinary linear reading, as well as all native Hermitian quadratic statistics. No integrality assumption on \(T\) is needed for the construction; integrality is used when applying adjacent-integer inequalities.

## 2. The exact trace row

Nondegeneracy of the field trace pairing and invertibility of \(B\) give a unique row \(a\in K^{1\times r}\) such that
\[
              f(y-m)=\operatorname{Tr}_{K/\mathbb Q}
                                  (a(x-m_x)).
 \tag{4}
\]
Acquire it by rational linear algebra on the actual basis. This equation uses the ABSOLUTE, unnormalized trace. With \(\operatorname{av}=\operatorname{Tr}/N\), the identical reading is \(\operatorname{av}((Na)(x-m_x))\); one must rescale the row rather than silently identify the two trace conventions.

If \(f=0\), the reading is constant and the existing rank-\(2r\) replacement already proves (3). Assume henceforth \(f\ne0\), so \(a\ne0\).

For every \(b\in F\),
\[
                         \operatorname{Tr}_{K/\mathbb Q}(ib)=0,
 \tag{5}
\]
because conjugate embeddings cancel. This is the trace-kernel mechanism; no chosen place or independent local factor is used.

## 3. A trace-zero realization of an arbitrary native covariance

First let \(H_0\in\operatorname{Herm}_r(K)\) be PSD at every embedding. We construct rational ordinary factors of \(H_0\), every one in the trace hyperplane (4).

Set \(\alpha=aH_0a^*\in F\). It is nonnegative at all places. If nonzero, it is totally positive. Put
\[
 v=H_0a^*/\alpha,\qquad av=1,\qquad
 H_\perp=H_0-\alpha vv^*.
 \tag{6}
\]
The Hermitian Schur complement shows that \(H_\perp\) is PSD at all embeddings, \(aH_\perp=0\), and \(\operatorname{rank}_K H_\perp\le r-1\).

The priced real-dyadic four-square compiler gives
\[
                          \alpha=\sum_{j=1}^4 b_j^2,\qquad b_j\in F.
 \tag{7}
\]
The four field vectors \(z_j=ib_jv\) satisfy
\[
 \sum_jz_jz_j^*=\alpha vv^*,\qquad
                   \operatorname{Tr}(az_j)=\operatorname{Tr}(ib_j)=0.
 \tag{8}
\]
The existing native Hermitian factorization supplies at most \(2(r-1)\) further field vectors \(z_j\) with \(\sum z_jz_j^*=H_\perp\). Each is annihilated by \(a\): the equality \(aH_\perp a^*=0\) is a sum of their nonnegative squared absolute values at every embedding. Equivalently use LDL columns in the range of \(H_\perp\).

Thus at most \(2r+2\) field vectors represent \(H_0\), and all have absolute trace reading zero. Pull them through the actual ordinary inverse basis \(B^{-1}\). The resulting rational PSD covariance has native covariance \(H_0\) and is annihilated by \(f\).

If \(\alpha=0\), positive semidefiniteness gives \(H_0a^*=0\). Its rank is at most \(r-1\), and the native factorization alone gives at most \(2(r-1)\) factors, all annihilated by \(a\). No division by zero is made. The zero matrix is included.

For \(r=1\), (6) has \(v=1/a\), and the construction is exactly
\[
               z_j=ib_j/a,\qquad
               \sum_j b_j^2=H_0a\bar a.
 \tag{9}
\]
These are four trace-zero CM vectors. Pairing the \(b_j\) into two arbitrary complex numbers would generally lose the trace-zero condition, so the four factors in this step have a distinct purpose.

## 4. Preserve a nonzero anchored reading variance

Return to the supplied ordinary covariance, and set
\[
       \nu=f\Sigma f^{\mathsf T}\in\mathbb Q_{\ge0},
       \qquad k=\Sigma f^{\mathsf T}\in\mathbb Q^{Nr}.
 \tag{10}
\]
If \(\nu=0\), PSD implies \(k=0\). Apply Section 3 to \(H\), proving (3) with rank at most \(2r+2\).

If \(\nu>0\), the exact rational Schur peel is
\[
        \Sigma_0=\Sigma-\frac{kk^{\mathsf T}}{\nu}\succeq0,
        \qquad \Sigma_0 f^{\mathsf T}=0.
 \tag{11}
\]
Let \(u=\operatorname{field}(Bk)\in K^r\). Its native covariance is
\[
                         H_0=H-\frac{uu^*}{\nu}.
 \tag{12}
\]
This is PSD at every embedding because it is the image of \(\Sigma_0\). Apply Section 3 to \(H_0\), obtaining a rational \(\Sigma_0'\succeq0\) of rank at most \(2r+2\), with native covariance \(H_0\) and \(\Sigma_0'f^{\mathsf T}=0\). Define
\[
                       \Sigma'=\frac{kk^{\mathsf T}}{\nu}+\Sigma_0'.
 \tag{13}
\]
Its rank is at most \(2r+3\), and \(fk=\nu\) gives exactly (3). The rank-one term has rational positive weight \(1/\nu\); no square root of \(\nu\) is assumed rational. If an unweighted rational column factorization is desired, the rational four-square compiler writes \(1/\nu\) as four rational squares, producing four collinear columns and the same rank bound.

The mean remains unchanged, and adjoining it as in the standard block moment matrix gives exact normalized PSD degree-two moments.

## 5. Preserved polynomials and original-word scope

The expectation of every polynomial in the following real linear space is preserved:
\[
 c+L(y)+\operatorname{av}(x^*A x)+T(y)L_1(y),
 \tag{14}
\]
where \(c\in\mathbb Q\), \(L,L_1\) are rational affine linear functions and \(A\in\operatorname{Herm}_r(K)\). The first three terms use the unchanged mean and native Hermitian covariance. The last uses the unchanged mean and complete covariance row (3).

If \(T\) is integral on the actual source, all expectations
\[
                        \ell((T-j)(T-j-1)),\qquad j\in\mathbb Z,
 \tag{15}
\]
are therefore unchanged simultaneously. This is the entire unweighted gap family for ONE reading, without an enumeration over \(j\). It is not preservation of higher-degree square-multiplied gaps or the gap family of every unrelated reading.

The original marked Hermitian objective is preserved, so an energy bound \(\ell(q)\le U+\delta/4\) transfers to the replacement. The exact rational-kernel original-fiber terminal then has dimension at most \(2r+3\) and cost \(2^{O(r)}\) times polynomial written bits. It returns actual original competitors or a source-valid cut negative at the replacement, with the usual shifted-objective and forbidden-zero checks. Additional original admissibility constraints require a separately paid constrained fiber solver.

Without a further statistic-preservation statement, that cut need not be negative at the old functional. At SOS order one, if every support polynomial of a natural-dual class lies in (14), the ENTIRE support function is preserved and the replacement itself is an equally good dual witness. That special corollary is stated separately; adding a new arbitrary kernel cut can leave the preserved space.

## 6. Acquisition costs and antecedents

All zero tests, trace-row acquisition, ordinary and Hermitian Schur complements, basis inversions, and final checks are exact rational or field operations with polynomial heights. Very small nonzero \(\nu\) or \(\alpha\) affects binary lengths, not a numerical loop. The only randomized operation is the already-priced four-square compiler, used polynomially many times with bounded recognized-failure amplification. Full-span source membership of the factor DIRECTIONS means rational membership in its vector space, not integral source-word membership.

The operative factorization is the published [priced native Hermitian completion](PRICED_RATIONAL_COMPLETION_OF_NATIVE_HERMITIAN_MOMENTS.md), frozen analytical source SHA256 9aeba7e1a66f01d0e1c4cc76377b0291fcecce199c681a65266c7daf98a00ec3, using the fully read public real-dyadic four-square compiler SHA a10ee54e9c132b233d7fc681ebc9fb91bcb5d6e423fa0994441db8999084efb8. The present Schur extension and trace-zero factors were independently derived and checked.

No universal original recovery, arbitrary proper-subspace completion, or simultaneous preservation of a prescribed larger family is asserted. No mathematical programs, tests/builds or repository/Git changes were used.
