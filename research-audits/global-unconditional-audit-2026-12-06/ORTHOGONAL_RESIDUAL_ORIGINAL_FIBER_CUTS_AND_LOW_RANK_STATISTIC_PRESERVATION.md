# Orthogonal-residual original-fiber cuts and low-rank statistic preservation

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. This note develops an orthogonal-residual construction. It gives a valid original-word cut and an exact preservation interface for later covariance compression. It supplies no general compression or bounded-refinement theorem.

## 1. A saturated original fiber and a paid NO

Work in actual source coordinates \(y\in\mathbb Z^d\), with globally nonnegative original rational positive-definite affine objective \(q(y)\). At most one known original zero may be forbidden. Let \(\delta>0\) clear the original grade lattice and the queried grade:
\[
 q(\mathbb Z^d)\subseteq\delta\mathbb Z,\qquad
 U\in\delta\mathbb Z,\quad U\ge0,\qquad A=U+\delta>0.
 \tag{1}
\]
Supply an attained SATURATED affine section
\[
 C=(y_0+\operatorname{im}_{\mathbb R}W)\cap\mathbb Z^d,
 \qquad y_0\in\mathbb Z^d,\quad W\in\mathbb Q^{d\times k},
 \quad\operatorname{rank}W=k.
 \tag{2}
\]
This is the section obtained from actual integer linear equations by rational elimination and HNF. A proper finite-index sublattice of the same real span is not enough: an orthogonal residual vanishes on the whole affine real span and cannot detect its missing congruence classes.

Use the exact original rank-\(k\) CVP/minimum algorithm, with the forbidden-point and shifted-objective rules, to decide whether an allowed point of \(C\) has grade through \(U\). If YES, return its verified original minimizers. In the NO case,
\[
                  q(y)\ge A\qquad(y\in C\text{ allowed}).
 \tag{3}
\]
An empty allowed rank-zero fiber satisfies (3) vacuously. A merely failed probabilistic search is not this complete NO. The existing exact physical-fiber solver has cost \(2^{O(k)}\) times polynomial written arithmetic, including its complete ties and nonzero-coset cases.

## 2. The exact rational orthogonal residual

Choose any written rational positive-definite metric \(G_0\) in these original coordinates. Define
\[
 P_W=G_0W(W^{\mathsf T}G_0W)^{-1}W^{\mathsf T}G_0,
 \qquad R_W=G_0-P_W.
 \tag{4}
\]
For \(k=0\), put \(P_W=0\), \(R_W=G_0\). The middle inverse is an exact rational inverse for \(k>0\). Conjugating by \(G_0^{1/2}\) shows
\[
 P_W\succeq0,\quad\operatorname{rank}P_W=k,
 \quad R_W\succeq0,\quad\ker R_W=\operatorname{im}W.
 \tag{5}
\]
Thus \((y-y_0)^{\mathsf T}R_W(y-y_0)\) is the squared \(G_0\)-distance to the affine real span, with no irrational chart required in the implementation.

Take a positive integer \(D\) clearing all entries of \(R_W\). Exact denominator LCM, or the product of written denominators, suffices. For every original integer point outside \(C\),
\[
 D(y-y_0)^{\mathsf T}R_W(y-y_0)\in\mathbb Z_{>0},
 \qquad (y-y_0)^{\mathsf T}R_W(y-y_0)\ge D^{-1}.
 \tag{6}
\]
For \(R_W=0\), take \(D=1\); there are then no integer points outside \(C\). The bit length of \(D\), all inverse minors and all coefficient matrices is polynomial in the source/fiber/metric written heights and dimensions. Its numerical value is not enumerated.

## 3. A globally valid original predicate

Following the complete NO, define
\[
 h_C(y)=q(y)-A+
          AD(y-y_0)^{\mathsf T}R_W(y-y_0).
 \tag{7}
\]
This polynomial is nonnegative on ALL allowed original integer points. On \(C\), use (3). Outside \(C\), use (6) and \(q\ge0\). It may be negative at the forbidden original zero, which is harmless and explicitly permitted for a first-word predicate.

The predicate is not confined to the auxiliary chamber used to find the fiber. The NO must therefore be an original-source fiber NO, without rejecting words solely for leaving an auxiliary chamber. If the original problem has additional admissibility constraints, a corresponding constrained fiber solver must prove (3) on that original domain before the same implication can be used.

Let \(\ell\) be a rational normalized positive order-one functional, with mean \(m\), covariance \(\Sigma\succeq0\), and \(\ell(q)\le U+\delta/4\). Its exact residual is
\[
 E_R=\ell((y-y_0)^{\mathsf T}R_W(y-y_0))
     =\operatorname{tr}(R_W\Sigma)
       +(m-y_0)^{\mathsf T}R_W(m-y_0)\ge0.
 \tag{8}
\]
The recognized negative-cut gate is
\[
                  \ell(q)+AD E_R<A.
 \tag{9}
\]
In particular \(DE_R<3\delta/[4(U+\delta)]\) is sufficient. The denominator multiplier is part of the condition; a small unscaled real distance alone is not enough.

If the actual covariance is supported in \(\operatorname{im}W\) and the actual mean lies in \(y_0+\operatorname{im}W\), then \(E_R=0\), so
\[
                         \ell(h_C)\le-3\delta/4.
 \tag{10}
\]
This includes a rank-zero fiber containing only the forbidden point. It also applies to a replacement covariance, but then the negative value is at that replacement; no negative value at an earlier functional is inferred.

The original low-rank terminal still supplies the attained integer fiber, or an adjacent-integer cut if its zero-variance mean label is nonintegral. This note changes the form of the complete-NO predicate after attainment, not that acquisition step.

## 4. The special quadratic structure

Assume now that the source has full native span in \(K^r\), that the original objective has native Hermitian quadratic part, and that \(G_0\) is an invariant native Hermitian metric pulled back to the actual ordinary basis. Write \(G_q\) for the ordinary quadratic matrix of \(q\). The quadratic part of (7) is
\[
                  G_q+ADG_0-ADP_W.
 \tag{11}
\]
The first two terms are native Hermitian; the final term is negative semidefinite of ordinary rank exactly \(k\). The remaining terms are a known ordinary linear functional and a constant. This is stronger structure than an arbitrary additional dense quadratic observation.

The validity proof of Sections 1--3 does not require this native invariance. Without it, however, one must separately preserve the original quadratic part when applying the next statement.

For a bank of \(t\) such cuts, denote the fixed data by \(A_i,D_i,y_i,G_{0,i},P_i\), with \(\operatorname{rank}P_i=k_i\). Keep the entire ordinary mean and every native Hermitian second moment fixed. Then preserving each cut expectation is equivalent to preserving just the scalar PSD statistics
\[
             z_i=\ell((y-y_i)^{\mathsf T}P_i(y-y_i)),
                \qquad 1\le i\le t.
 \tag{12}
\]
The mean terms in (12) are already fixed, so only \(\operatorname{tr}(P_i\Sigma)\) matters. There are \(t\) scalar observations, each with a positive form of rank \(k_i\); their written factor dimensions total at most \(\sum_i k_i\). This reduction is exact. It does not itself acquire a covariance realizing those observations at small rank.

More generally, if a replacement lowers these statistics, then
\[
 z_i'\le z_i\quad\Longrightarrow\quad
               \ell'(h_i)\ge\ell(h_i).
 \tag{13}
\]
Thus the useful one-sided condition is to LOWER the PSD projection statistics, not raise them.

## 5. The exact natural-dual implication and its scope

Let the normalized old and new functionals have the same positive mass \(w\) after scaling to \(\Lambda=w\ell\). In the natural dual, each valid predicate appears as
\[
                              -\mu_i\Lambda(h_i),\qquad \mu_i\ge0.
 \tag{14}
\]
If (13) holds, each such term weakly decreases pointwise in the structural variables. Therefore the supremum defining the natural-dual objective cannot increase, PROVIDED every other observable in that support expression is preserved and both functionals belong to its natural PSD domain.

This proviso is substantive. At SOS order one with native-linear features, a native Hermitian original quadratic, and a bank consisting of native Hermitian predicates plus the cuts above, mean and native Hermitian second moments preserve every remaining term. The radial expression is then \(1+q\), so it too is preserved. In this setting (13) gives
\[
                              D_U(\Lambda')\le D_U(\Lambda).
 \tag{15}
\]
Independent upper multiplier budgets are compatible with this pointwise argument; no multiplier is assumed unbounded.

Conjugate-lag features can have additional nonnative quadratic observables, and physical order greater than one has higher radial and predicate moments. Mean and native Hermitian covariance alone do NOT preserve those data or even supply a positive higher moment extension. Their preservation must be separately proved before (15) is asserted. The result is not a general old-dual monotonicity claim for unrestricted covariance replacement.

## 6. Costs and operative contracts

Normal forms acquire the attained section, rational elimination computes (4), and exact denominator clearing computes (6). All arithmetic has polynomial written bit cost. The original NO or competitor costs \(2^{O(k)}\) polynomial bits, with its established complete tie and forbidden-zero cases. Testing (9), forming the quadratic predicate and its coefficient Gram, and calculating every statistic (12) are deterministic polynomial written operations. No numerical denominator range or point enumeration in the ambient source occurs.

A returned negative predicate may be normalized and given an independent multiplier budget as in the published bounded/natural-dual processors. Its added coefficient height, baseline slack and finite optimization clocks are charged. The physical SOS order need not rise above one for this quadratic predicate. The number of later refinements and the ranks of their accumulated ordinary projection statistics remain explicit parameters.

The original fiber and grade contracts are developed in [low-rank dual moments](LOW_RANK_DUAL_MOMENTS_AND_ORIGINAL_FIBER_CUTS.md). The natural support expression and automatic PSD domain are in [positive dual moments](POSITIVE_DUAL_MOMENTS_FROM_AN_AUTOMATIC_SOS_GRAM_BOUND.md). The same complete original-fiber interpretation is used by the published [conjugate-lag innovation note](CONJUGATE_LAG_INNOVATION_AND_ORIGINAL_FIBER_READOUT.md), with frozen analytical source SHA256 b46928b080e032d1f47508f86007bf4c59ab7523246079ae3017fd38d544e618.

This is an exact positive interface for a future structured covariance-compression algorithm. Neither existence nor acquisition of a low-rank covariance satisfying all statistics (12), or inequalities (13), has been proved here. No mathematical programs, tests/builds, repository writes or Git mutations were used.
