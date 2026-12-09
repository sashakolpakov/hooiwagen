# A compact anchor for an order-two coset

Alexander Kolpakov

Let \(K\) be a rank-\(r\) marked module over \(\mathbb Z[X]/(X^n+1)\), with dyadic \(n\), integer dimension \(D=nr\), and positive rational invariant squared norm \(q\). Let \(C=t+K\) have order two, \(b=\min_C q\), and \(\kappa=\min_{K\setminus0}q\). The input is a basis, its Gram matrix, the mark and the rational target. Clearing a Gram denominator scales every squared bound equally. The following constructions allow nonfree modules.

## Choosing the anchor

Theorem B(c) on \(K\) at target \(-t\) gives \(w\in C\) with \(q(w)\le (1+4\Phi_D^2)b\), where \(\Phi_D=(\sqrt D+7)^2/(2\pi)\). In a written integral basis of \(K\), divide \(2w\) by the gcd of its coordinates to obtain \(a\). The gcd is odd because \(C\) has order two, hence \(a\) is primitive and \(a/2\in C\). This gives
\[
                         q(a)\le4(1+4\Phi_D^2)b .
\]
At fixed \(r\) the zero-error quantum procedure, retried on recognized failure, takes expected \(2^{O_r(\log^2(2n))}\operatorname{poly}(\beta)\) steps for binary input length \(\beta\). It requires neither a cap nor the value of \(b\). [Published Theorem B(c)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L436) · [Rank and precision costs](../original-target-2026-12-05/continuation/BINARY_METRIC_RANK_COMPLEXITY.md#filtration)

There is also a cap test using the canonical filtration. For squared cap \(B>0\), take the saturated prefix \(S\subseteq K\) whose semistable factors have length-normalized covolumes at most \(2\sqrt B\). A nonzero vector in the orthogonal quotient \(K/S\) has length strictly greater than \(2\sqrt B\), by its least normalized subdeterminant. Thus \(2w\in S\) for every \(w\in C\) through \(B\). Normal forms test \(S\cap(2t+2K)\). An empty intersection certifies vacancy. A nonempty one is \(a_0+2S\) by saturation. The prefix is preserved by the mark.

Put \(d=\operatorname{rank}_{\mathbb Z} S\). On this nonempty branch \(d>0\), and Theorem B(b) gives \(d\) independent words \(y_i\in S\) of lengths at most \(2\Phi_d\sqrt B\), since the last successive normalized determinant of the prefix is at most \(2\sqrt B\). Expand \(a_0\) in their rational basis and round its coordinates to the nearest even integers. Subtract the associated combination of the \(y_i\). The residual is in \(a_0+2S\) and has length at most \(2d\Phi_d\sqrt B\). Dividing its odd gcd yields a primitive anchor in the same class. Nonemptiness alone does not certify a word through \(B\). The filtration and short-frame calls have the same fixed-rank expected time bound, including false cap candidates. Compare slopes by powers of rational Gram determinants. The saturated bases, restricted Gram and mark, rational rounding and integer normal forms have polynomial bit costs. [Corollary 9.9 and Theorem B(b)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L388) · [Filtration and bit bounds](HN_DECODING_INDEX.md)

## What dividing the complementary coordinates can save

In any integral basis beginning with \(a\), write a noncollinear \(x\in C\) as \(x=u a+d_x c\), where \(u\in\tfrac12+\mathbb Z\), \(d_x>0\) is the gcd of the complementary coordinates, and \(c\) has primitive complementary coordinates. The saturation \(K\cap\operatorname{span}_{\mathbb Q}(a,x)\) has basis \(a,c\). Its area is \(\|a\|\|\operatorname{proj}_{a^\perp}x\|/d_x\). Its squared minimum is at least \(\kappa\), so the two-dimensional Hermite bound gives
\[
  d_x\le\frac{2\|a\|\|\operatorname{proj}_{a^\perp}x\|}{\sqrt3\,\kappa}
      \le\frac{2\sqrt{q(a)q(x)}}{\sqrt3\,\kappa}.
\]
For a true winner and the approximate-CVP anchor this is at most \(4\sqrt{1+4\Phi_D^2}\,b/(\sqrt3\,\kappa)\), hence \(O(D)\) when \(b<\kappa\). The gcd is intrinsic to the projection in \(K/\mathbb Z a\). A collinear winner is handled by \(a/2\). Thus in this compact-anchor chart, dividing by the gcd can save only a polynomial factor on the winning height.

If the basis through \(a\) is already obtuse, a closest word may be oriented coordinatewise nonnegative by taking absolute values. A bound \(P\) on the lengths of the complementary dual basis vectors then bounds its raw coordinates by \(P\sqrt b\). Bounds on these dual lengths alone do not imply the sign hypotheses. For example take the first track \(\pi R\) in coefficient metric, \(\pi=1-X\), and three orthogonal-to-it tracks with coefficient-site Gram \(I_3+\mathbf1\mathbf1^{\mathsf T}\). The coset of the first-track unit has order two, is mark-invariant, and has \(b=1,\ \kappa=2\). Start its basis with \(a=2e_0\), complete the first track with \(e_j-e_0\) for \(1\le j<n\), and keep the usual last three track bases. The dual lengths are at most \(\max(1,\sqrt n/2)\). The three last-track vectors at any one site have pairwise positive inner products, and no sign changes make all three nonpositive. Even in an obtuse complement, a specific extra direction can have mixed pairings, as for the first coordinate vector with Gram \(\left(\begin{smallmatrix}2&-1\\-1&2\end{smallmatrix}\right)\). Acquisition of a chart satisfying both the width and sign conditions remains a separate step. [Parametric cut search](PARAMETRIC_CUTS_FOR_PRIMITIVE_COSETS.md)
