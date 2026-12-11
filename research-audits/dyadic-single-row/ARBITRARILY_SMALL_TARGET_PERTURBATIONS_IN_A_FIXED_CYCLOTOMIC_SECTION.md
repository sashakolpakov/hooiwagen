# Arbitrarily small target perturbations in a fixed cyclotomic section

Here target perturbations select among tied **affine** lifts. The proof uses the [fixed two-track Max-Cut construction](INTERVAL_FILTERS_AND_FIXED_METRIC_HARDNESS_FOR_UNTIED_BINARY_LIFTS.md) and the [nearest-class criterion at maximal index](MAXIMAL_GLUE_INDEX_AND_HAJOS_DIGITS_FOR_EXACT_AFFINE_LIFTS.md).

**Claim.** There is a polynomially constructed sequence of marked dyadic lattices of native rank two and, in each, a single target with an immediately computed closest word, such that exact CVP remains NP-hard on targets within physical distance \(2^{-n}\) of the respective target. Here \(n\) is the field degree. The metric for a given degree is fixed independently of the input graph. The same claim holds for one fixed named class in a cubic coefficient module with fixed track scales. At a different target, all classes of that module simultaneously have a nearest representative. No hardness of homogeneous SVP follows.

Use the family of the linked reduction: for a graph padded to \(r\) vertices with \(r\ge2\) dyadic, let \(n=r^3\) and take its public dense tap \(a\), a unit modulo two. The squared metric is
\[
          \|x+ay/2\|^2+2\|y\|^2 .
\]
Use orthogonal target coordinates \((c,t)\). For \(0\le c_i\le1/2\), \(0\le t_i\le1\), the penalty differences for lower and upper parity one versus zero are exactly
\[
             V_i(1)-V_i(0)=1/4-c_i,\qquad
             U_i(1)-U_i(0)=2(1-2t_i).
\]
This follows by rounding in each parity class, including box endpoints. For every input mask \(b\), the lower parity is \(ab\bmod2\). Its minimized physical energy is the sum of a mask-independent constant, the lower differences weighted by these lower bits, and the upper differences weighted by its upper bits.

Take \(c_i^0=1/4\), \(t_i^0=1/2\) on every site. All \(2^n\) upper masks tie there and the zero word is one closest word. For any graph target from the reduction and any rational \(0<\epsilon\le1\), replace it by \((c^0,t^0)+\epsilon((c,t)-(c^0,t^0))\). This stays in the box, multiplies every pairwise mask energy difference by exactly \(\epsilon\), and leaves the complete set of minimizing masks unchanged. Consequently **every** returned closest word at the new target gives a maximum cut by taking the same active parity bits. Physical distances between the targets are at most \(\epsilon\sqrt{n(1/16+1/2)}\). Taking \(\epsilon=2^{-2n}\) yields the claim with polynomial input bit length. More generally any written smaller positive rational precision costs its bit length. The chart target in the original basis is \((c-at/2,t)\), calculated exactly. This is a polynomial-time reduction for computing one witness. It makes no unconditional super-quasipolynomial time lower-bound claim.

For the named-class formulation give \(Y=R^2\) the squared norm \(\|z_1\|^2/4+\|z_2\|^2/2\), and put \(H=\{(2x+ay,2y):x,y\in R\}\). In class zero the target \((2c,2t)\) gives precisely the objective just considered, including the physical distance between targets. The quotient \(Y/H\) is \(R/4R\): the map \((z_1,z_2)\mapsto2z_1-a z_2\bmod4\) kills \(H\), is onto since \(a\) is a unit modulo four, and the two ordinary indices are both \(4^n\). At the distinct target with every coordinate of \(Y\) equal to \(1/2\), all corners with both tracks in \(\{0,1\}^n\) are nearest. No two lie in the same class: their second-coordinate difference would have to be even, hence zero, whereupon the first-coordinate difference would also have to be even and zero. They exhaust the \(4^n\) classes. This coverage at a specified target and proximity to the universal parity tie are two different statements.

## Varying only the marked Gram

The instance information can instead be confined to an arbitrarily small relative change of the metric. Add one native track \(z\), let \(L=2n+2\), and fix the target in original coordinates to \((c^0-at^0/2,t^0,1/4)\). The last entry is the rational scalar in the field, supported on the constant coefficient. For an input graph put \(d_1=4\epsilon(c-c^0)\), \(d_2=4\epsilon(t-t^0)\), interpreted as power-basis field elements, and use the metric
\[
   q_d(x,y,z)=\|x+ay/2+d_1z\|^2+2\|y+d_2z\|^2+L\|z\|^2 .
\]
It is a positive rational marked Gram. The reference \(q_{0,0}\) and the target depend only on the padded size. At \(z=0\), subtracting the target gives precisely the homothetically perturbed target above in the first two tracks, with a constant last contribution \(L/16\). Rounding first \(y\) and then \(x\) gives an additional cost at most \(3n/4\). For every nonzero integral \(z\), the last contribution alone is at least \(9L/16\). Since \(L/2>3n/4\), every closest word has \(z=0\). Thus even with the target fixed every closest word decodes the same hard graph problem. For the reference metric one closest word is the zero word.

In reference orthonormal coordinates the change is a shear \(I+E\) with operator norm of its error bounded by \(e=(\|d_1\|_1+\sqrt 2\|d_2\|_1)/\sqrt L<4n\epsilon\). Here multiplication by a field element is a linear combination of signed shifts, each an ordinary isometry. Consequently
\[
             |q_d(w)-q_{0,0}(w)|\le (2e+e^2)q_{0,0}(w)
\]
for every real word. Taking \(\epsilon=2^{-4n}\) makes the relative distortion less than \(2^{-n}\). The varying Gram still has polynomial binary length. This is a fixed-target affine example in which even metric approximation to that precision can leave the entire combinatorial choice among old ties to be solved.

At the origin the homogeneous squared minimum in all these examples is one, attained by lower signed axes: a nonzero upper word with \(z=0\) costs at least two, and \(z\ne0\) costs at least \(L\). Thus the affine obstruction applies to methods that require an unrestricted closest lift in a section. A shortest-word algorithm can avoid this obstruction if its own subproblems guarantee another way to select a minimum. The [lower-cost gap test](EXACT_AFFINE_LIFTS_FROM_THE_GAP_BETWEEN_LOWER_PARITY_COSTS.md) exhibits open neighborhoods where such a selection is computable for the actual affine objective as well.
