# Unary SVP and CVP approximation from a complete growing-radius list

Alexander Kolpakov — Advent 2026

Corollary amendment, 11 December 2026. This note uses the complete growing-radius proof reviewed at SHA256 f6f4333d526a518687b06fa324d5a8cf8819061fd7e9c63408d7309ec3e6cd7e without changing its mathematics. It combines that list with the original independent-vector and approximate closest-vector algorithms. The approximation conclusion applies to every unary input; exact recovery is asserted only on the appropriate nonempty cutoff branch.

## 1. Input, normalization and primary constants

Use the same dyadic field, fractional ideal and positive original metric as the growing-radius proof:
\[
 K=\mathbb Q(\zeta_{2n}),\quad R=\mathbb Z[\zeta_{2n}],\quad
 q(x)=\operatorname{av}_K(\alpha x\overline x),\quad
 g=(NI)^{2/n}\operatorname{GM}_K(\alpha)>0.
 \tag{1}
\]
Here \(n\ge2\), \(I\ne0\), \(\alpha\in K^+\) is totally positive, and the target \(v\in K\) has arbitrary written rational height. Write
\[
 \lambda_1=\min_{0\ne x\in I}\sqrt{q(x)},\qquad
 d(v,I)=\min_{x\in I}\sqrt{q(x-v)},
\]
\[
 \Phi_n=\frac{(\sqrt n+7)^2}{2\pi},\qquad
 \Psi_n=\sqrt{\frac14+\Phi_n^2}.
 \tag{2}
\]

The marked unary lattice is canonically semistable. Indeed multiplication by \(\zeta_{2n}\) is an isometry, so uniqueness of the canonical filtration makes every term invariant under it. The rational span of a nonzero term is then a nonzero \(K\)-subspace of the one-dimensional space \(KI=K\), and is therefore all of \(K\). A proper nonzero filtration term cannot exist. Consequently every successive normalized determinant in the primary theorem equals \(\sqrt g\). This uses the original metric, not a newly balanced surrogate.

The pinned primary statement B(b) returns \(n\) independent original vectors, each with length at most its successive normalized determinant times \(\Phi_n\). In particular it supplies a nonzero \(y_{\rm S}\in I\) with
\[
                        \sqrt{q(y_{\rm S})}\le\Phi_n\sqrt g.
 \tag{3}
\]
B(c), at any rational target \(v\), supplies \(y_{\rm C}\in I\) with
\[
                        \sqrt{q(y_{\rm C}-v)}\le\Psi_n\sqrt g.
 \tag{4}
\]
These are length bounds. Both primary routines have zero-error correct-or-reported-failure contracts and fixed native rank two in their clock. Their time is \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\), with an absolute original-height exponent. We use (4), not the larger multiplicative factor also present in B(c).

The operative primary sources are [PartTwo, definitions approximationFactor, MeetsTheoremBb, Theorem_Bb and Theorem_Bc](https://raw.githubusercontent.com/anthropics/formal-math/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean), and the [steps and SolvesWithZeroError definitions in Notions](https://raw.githubusercontent.com/anthropics/formal-math/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/Notions.lean), at revision 487d55985d80f85f6b749248c513ec43eae38336. The exact constants and both displayed guarantees were checked directly in those primary statements.

## 2. Complete cutoff lists give two unconditional approximation algorithms

Let \(R=R_\varepsilon(n)\ge1\) be the deterministic rational cutoff of the preserved growing-radius theorem, for a fixed rational \(\varepsilon>0\). Its complete list at target \(v\) is
\[
                      \mathcal L_v=\{x\in I:q(x-v)\le Rg\}.
 \tag{5}
\]
The possibly irrational endpoint is implemented exactly as in that theorem: choose a denominator \(D_0\) for every original affine energy and use the rational bound \(\lfloor D_0Rg\rfloor/D_0\). Thus (5) includes every boundary point and no numerical scan of grades is required.

For SVP, compute \(\mathcal L_0\) and discard zero. If any word remains, return one of least original energy, or all minimum ties. Every globally shortest nonzero word is in the list whenever any nonzero word is in it, so this branch is exact. If the complete list contains only zero, then
\[
                              \lambda_1>\sqrt{Rg}.
 \tag{6}
\]
Return \(y_{\rm S}\) from (3). Combining the two branches yields an actual nonzero original word satisfying
\[
       \sqrt{q(y)}\le
       \max\!\left(1,\frac{\Phi_n}{\sqrt R}\right)\lambda_1.
 \tag{7}
\]
If the displayed quotient is below one, the empty nonzero-list branch is impossible on the joint success event, by (3). The maximum simply covers all finite degrees uniformly.

For CVP, first test \(v\in I\) exactly. If so, return \(v\); this handles distance zero without forming a ratio. Otherwise compute \(\mathcal L_v\). If it is nonempty, return an element of least original distance, or all minimum ties. It is globally closest because every better point would also be in (5). If the complete list is empty, then
\[
                              d(v,I)>\sqrt{Rg}.
 \tag{8}
\]
Return \(y_{\rm C}\) from (4). In both branches,
\[
       \sqrt{q(y-v)}\le
       \max\!\left(1,\frac{\Psi_n}{\sqrt R}\right)d(v,I).
 \tag{9}
\]
Zero is an allowed CVP answer when it is a closest lattice point; only the SVP list discards it. The arbitrary target does not need an orbit symmetry.

The exact claims on nonempty lists and the lower bounds (6), (8) require completeness. Filtering returned words for original membership and energy does not certify that an apparently empty list has no omitted point.

## 3. Confidence and bounded clocks

Fix \(0<\eta<1\). Charge at most \(\eta/2\) to the complete cutoff-list computation, including its equation acquisition and every final residue-coset list. Its known finite tree bound permits a union allocation to all calls, as in the preserved proof. Charge at most \(\eta/2\) to the fallback B(b) or B(c) routine, using a bounded number of repetitions and its reported-failure contract. If that budget is exhausted, report failure; do not infer an empty original ball. The fallback can be run only on the apparent empty-list branch.

On the joint success event, of probability at least \(1-\eta\), all steps above are correct. On every branch, exact checks can ensure that a returned point belongs to the original ideal and, for SVP, is nonzero; the sharper approximation or exact-optimality assertion nevertheless has the stated completeness confidence. No unrecognized omission is converted into a deterministic NO certificate.

For fixed \(\eta\), both approximation algorithms have the same bound as the growing-radius list,
\[
                 2^{O_\varepsilon((\log(2n))^{2+\varepsilon})}
                          \operatorname{poly}(\beta).
 \tag{10}
\]
Allowing written \(\eta\) adds the charged amplification dependence, polynomial in \(\log(1/\eta)\), and does not change the original-height exponent. The extra native-rank-two routine and exact grade endpoint computation are smaller than (10). No successive improvements, unknown stopping test, or unbounded retry loop is used.

## 4. Quantitative factor and attribution

The preserved cutoff satisfies
\[
 R_\varepsilon(n)
   =\Theta_\varepsilon\!\left(
      \sqrt{\log\log n}\,(\log\log\log n)^2\right).
\]
As \(\Phi_n=\Theta(n)\) and \(\Psi_n=\Theta(n)\), both LENGTH factors (7), (9) are
\[
 O_\varepsilon\!\left(
       \frac{n}{(\log\log n)^{1/4}\log\log\log n}\right)=o(n)
 \quad(n\longrightarrow\infty).
 \tag{11}
\]
Their squared-energy factors are the squares of (7), (9), not the expressions in (11). The maximum with one is the exact all-degree statement; the asymptotic formula is only used for sufficiently large \(n\).

This is a uniform approximation guarantee on every unary original input. It does not turn the empty-list branch into exact SVP or exact CVP. It does not extend by itself to arbitrary ordinary lattices or higher native rank.

The complete growing-radius supplier is [Weighted odd-Witt banks and complete growing-radius affine balls](WEIGHTED_ODD_WITT_BANKS_AND_COMPLETE_GROWING_RADIUS_AFFINE_BALLS.md), frozen SHA256 f6f4333d526a518687b06fa324d5a8cf8819061fd7e9c63408d7309ec3e6cd7e. The peer's [uniform growing affine radius note](../dyadic-single-row/A_UNIFORM_GROWING_AFFINE_IDEAL_RADIUS_IN_QUASIPOLYNOMIAL_TIME.md), reviewed version SHA256 709a45181e588fee6bf57e04a4a4f248fe4c589976d3447cbf3cce3506166038 (published continuation 07727e53c109727127cd3d77177e9a02338d8f0c78db3f35b8a24b983e40c651), already records the SVP combination with B(b) for its own computable unbounded cutoff. This amendment applies that elementary combination to the explicit weighted cutoff and records the parallel arbitrary-target B(c) consequence with its exact constant. The algorithms B(b), B(c) and their constants are imported primary results.

The analytical derivation used no mathematical execution, numerical experiment, test/build, repository edit or Git mutation. Publication integration is recorded separately. Its peer dependencies were released in checkpoint 900c3b70aa597632df5cab188ac0f6dce3f8f5db; this publication version changes only source links and status from the reviewed analytical source 085870cceee1efac4101046c2e3d4ad9b8f1e6d59bd3387794d02f9f2fb6db64.
