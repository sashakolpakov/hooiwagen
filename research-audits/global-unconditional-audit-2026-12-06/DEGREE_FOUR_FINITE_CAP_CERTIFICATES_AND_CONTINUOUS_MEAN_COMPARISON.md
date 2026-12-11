# Degree-four finite-cap certificates and a strict continuous-mean comparison

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

Integer-valued readings can justify inequalities on actual source words that are false at nonintegral physical points. The following constant-degree example separates this finite-cap certificate class from the entire compatible degree-one continuous-mean class on the same cap. It also gives a strictly feasible witness inside explicit written budgets. The example is deliberately easy: direct coordinate rounding already finds its unique word.

## 1. The exact integer-gap identity

Let a written affine reading \(t\) be integral on every actual source word, and suppose the branch imposes \(|t|\le\delta\), with rational \(0<\delta<1\). Then
\[
 h(t)=t^2(t^2-1)\ge0
\]
on the source, while
\[
 k(t)=t^2(\delta^2-t^2)\ge0
\]
on the continuous interval. Their sum is the exact identity
\[
 h(t)+k(t)=-(1-\delta^2)t^2.
 \tag{1}
\]
Thus the two inequalities force \(t=0\) on actual branch words. Equivalently,
\[
 -t^2=\frac{h(t)+k(t)}{1-\delta^2}.
 \tag{2}
\]
This is degree four. All coefficients and the reciprocal of \(1-\delta^2\) have polynomial binary height in the written interval data.

The first polynomial is the product of the two adjacent-integer gap generators \(t(t-1)\) and \(t(t+1)\). The second is the square multiplier \(t^2\) times the product of the actual two endpoint clauses. The construction is an elementary finite preordering identity, not a new arithmetic-integrality principle.

## 2. A canonical dyadic calibration with actual source and cap

Let \(n\ge2\) be a power of two,
\[
 K=\mathbb Q(\zeta_{2n}),\qquad R=\mathbb Z[\zeta_{2n}],
 \qquad q_0(x)=\frac1n\operatorname{Tr}(x\bar x).
\]
Use the actual source \(R\) and its orthonormal power basis. Write
\[
 x=1+\sum_{i=0}^{n-1}t_i\zeta^i.
\]
Every \(t_i\) is an integer on \(R\). Take the written box
\[
 P=\{x:|t_i|\le3/4\text{ for all }i\}.
 \tag{3}
\]
Its sole integral source word is \(x=1\), and zero is outside the box. Its real original-energy minimum is \(1/16\), attained at \(x=1/4\), so the first word of original grade one is not a tangent point.

Choose the actual incumbent
\[
 b=2+\sum_{i=1}^{n-2}\zeta^i,\qquad q_0(b)=n+2,
 \tag{4}
\]
with the sum empty for \(n=2\). The maximum original energy on the entire box is
\[
 \max_Pq_0(x)=\frac{49+9(n-1)}{16}
                     =\frac{9n+40}{16}<n+2.
 \tag{5}
\]
Thus at the written incumbent grade \(U_{\max}=n+2\), the actual continuous cap \(P\cap\{q_0\le U_{\max}\}\) is exactly the box.

For the scalar feature \(Z=x\), coefficient degree \(T=1\), and center \(z=1\), the full unbounded integer-valued coefficient module is \(R^2\) in the basis \((1,X-1)\). Its raw ordinary coefficient determinant is one. No finite-shell module has been supplied or substituted.

## 3. A passing finite-cap compatible metric

Set
\[
 Q=\operatorname{diag}(1/2,4),\qquad
 H=Q^{-1}=\operatorname{diag}(2,1/4).
 \tag{6}
\]
The compatible squared evaluation mean is
\[
 \Psi_Q(x)=\frac12+4q_0(x-1)
                     =\frac12+4\sum_i t_i^2.
\]
For each coordinate put
\[
 h_i=t_i^2(t_i^2-1),\qquad
 k_i=t_i^2(9/16-t_i^2).
\]
Both are nonnegative on every actual source word in the box. Using (1),
\[
 1-\Psi_Q-\frac{64}{7}\sum_i(h_i+k_i)=\frac12.
 \tag{7}
\]
The right side is an SOS of degree zero; the full certificate has degree four. It is valid on actual cap words, not on all real points of \(P\).

The actual ordinary coefficient determinant is
\[
 \mathcal D=\operatorname{Norm}_{K/\mathbb Q}(\det H)
                                      =2^{-n}<1.
 \tag{8}
\]
At every actual word in the cap, the mean bound gives the product-height evaluation condition. The complete strict coefficient prefix therefore vanishes on the word. In this example it can be read directly: the two orthogonal coefficient summands have squared scales \(2\) and \(1/4\), so the strict prefix is \(R(X-1)\). Its root is the original word \(1\).

The feature degree and native coefficient rank are one and two. Degree four is the positivity-certificate degree, with monomials through degree two in the \(n\) real coordinates. Its SOS Gram size is \(\binom{n+2}{2}\), polynomial in \(n\).

## 4. A strict witness with fixed budgets and nested energies

The constant SOS remainder in (7) lies on the boundary of the full degree-two Gram cone. A positive radial addition supplies strict interior without changing \(Q\), the original module or its passing determinant.

Let \(v_2(t)\) be all monomials of degree at most two. The polynomial \((1+q_0(x))^2\) has an explicitly acquired rational positive definite Gram \(C\) on this full basis:
\[
 (1+q_0(x))^2=v_2(t)^tCv_2(t),\qquad C>0.
 \tag{9}
\]
For completeness, in coordinates \(u=t+(1,0,\ldots,0)\) it equals
\(1+2\sum_i u_i^2+\sum_i u_i^4+2\sum_{i<j}u_i^2u_j^2\).
This is a positive diagonal Gram on all monomials of degree at most two; the rational affine translation back to \(t\) is invertible.

Choose a rational \(L_C\ge\|C\|_{\rm op}\) and
\[
 \lambda=\min\left\{
  \frac1{4(1+U_{\max})^2},\frac1{4(1+L_C)}\right\}>0.
\]
Put
\[
 T_{\max}=\lambda C+
       \left(\frac12-\lambda(1+U_{\max})^2\right)e_0e_0^t.
 \tag{10}
\]
Then \(T_{\max}>0\) and \(\|T_{\max}\|_{\rm op}<1\). For every \(0\le U\le U_{\max}\),
\[
 \begin{split}
 1-\Psi_Q+\lambda\bigl((1+q_0)^2-(1+U)^2\bigr)
       -\frac{64}{7}\sum_i(h_i+k_i)
 &=v_2(t)^tS_Uv_2(t),\\
 S_U&=T_{\max}+
       \lambda\bigl((1+U_{\max})^2-(1+U)^2\bigr)e_0e_0^t
       \succeq T_{\max}>0.
 \end{split}
 \tag{11}
\]
This is precisely a fixed-\(U_{\max}\) identity with a nested PSD condition.

For example, written budgets
\[
 \tfrac14I\preceq Q_D\preceq8I,\qquad
 0\le\lambda\le1,\qquad
 0\le\mu_i,\nu_i\le16,\qquad
 |(T_{\max})_{ij}|\le2
 \tag{12}
\]
have strict room around the displayed certificate, relative to the coefficient-equality space. Indeed \(Q_D\) has eigenvalues \(1/2,4\), each clause multiplier is \(64/7<16\), and (10) is positive definite with norm below one. All parameters and map norms have polynomial bit height. This supplies a robust finite-cap witness for a bounded rational optimizer, not merely the existence of an unbounded determinant infimum.

## 5. Every continuous-mean degree-one metric fails on this same cap

Now impose \(\Psi_Q(x)\le1\) at every real point of the same box (3), allowing every positive compatible degree-one matrix, with arbitrary field entries and off-diagonal terms.

Average \(Q\) with its conjugation by \(\operatorname{diag}(1,-1)\). The transformation \(x-1\mapsto-(x-1)\) preserves the box, so feasibility is preserved. Log-determinant concavity cannot decrease the ordinary inverse-metric determinant. The average is diagonal:
\[
 Q_{\rm diag}=\operatorname{diag}(A,d),\qquad A,d\in K^+,\quad A,d>0.
\]
Let \(a=\operatorname{av}(A)\), \(b=\operatorname{av}(d)\). Average its point constraint over the \(2^n\) signed corners \(t_i=\pm\delta\), \(\delta=3/4\). This is a proof calculation, not an algorithmic enumeration. Cross terms cancel, and \(q_d(\zeta^i)=\operatorname{av}(d)=b\), giving
\[
 a+n\delta^2b\le1.
 \tag{13}
\]
AM–GM at the embeddings and then the two-variable scalar optimization imply
\[
 \det Q_D=\operatorname{Norm}(A)\operatorname{Norm}(d)
       \le(ab)^n
       \le(4n\delta^2)^{-n}.
\]
The original, unaveraged determinant is no larger. Therefore every such compatible coefficient metric has
\[
 \boxed{\mathcal D_{\rm continuous}\ge
                  (4n\delta^2)^n=(9n/4)^n>1.}
 \tag{14}
\]
Equality is attained by constant entries \(A=1/2\),
\(d=1/(2n\delta^2)\); the bound describes the entire class, not merely a selected diagonal subfamily. Off-diagonal entries already allow arbitrary acquired affine centers, so fixing the coordinate basis at \(z=1\) does not restrict that comparison.

The affine-radius comparison has a direct proof. Consider any totally positive weight \(d\) and any center \(w\in K\otimes_{\mathbb Q}\mathbb R\). If the weighted affine ball \(q_d(t-w)\le R\) covers the whole box in its \(t=x-1\) coordinates, averaging over its signed corners gives
\[
 R\ge n\delta^2\operatorname{av}(d)+q_d(w)
      \ge n\delta^2\operatorname{GM}(d).
\]
The actual difference ideal is \(R\), whose squared normalized scale in this weight is \(g_d(R)=\operatorname{GM}(d)\). Hence every such ball has \(R/g_d(R)\ge n\delta^2\). The constant weight \(d=1\), center \(w=0\), and radius \(R=n\delta^2\) attain equality. This proves the comparison for every weighted center, without an optimizer or a separate Schur-reduction result.

For dyadic \(n\ge4\), (14) is strictly greater than \(8^n\), and the least normalized affine radius is exactly \(n\delta^2=9n/16>2\). The published [complete unary affine-\(2g\) reader](../dyadic-single-row/AFFINE_AND_PROJECTIVE_BALLS_FROM_SKIPPED_FROBENIUS_STEPS.md), source SHA256 d76be55f4f8cdea8191195db254f25ff481e0cd9e274bef0ae8d4fb2e70fdd55, includes the closed boundary \(R\le2g\). Thus neither the coefficient-prefix gate nor that complete affine gate passes for any continuous-mean degree-one metric at this same cap. The finite-cap certificate (8) does pass.

This comparison is at \(U_{\max}\), where the continuous cap is the whole box. It does not claim failure of every continuous metric at other energy grades, or of larger feature spaces.

## 6. A limited generalization with the original inverse charged

The algebraic identity (2) applies to any actual lattice or affine lattice with written integral affine readings \(t_i(x)\). Integrality is checked from their values at an attained source point and a basis of the difference lattice. If these readings are jointly injective on the physical affine span and the written branch has \(|t_i|\le\delta_i<1\), every original branch word satisfies \(t_i=0\) for all \(i\). Exact rational elimination gives the unique possible physical point; actual source membership, original energy, all boundary clauses and original nonzero status are then checked. If the readings are not jointly injective, only an affine section is obtained; no unpriced fiber optimizer is inferred.

There is also an explicit compatible finite-cap metric in the injective square-reading case. Use an injective scalar packing into a dyadic field of degree \(N\ge2\). In the coordinates \(t\), write it as
\[
 Y(x)=z+Lt,\qquad q_0(Lt)=t^tKt,\quad K\succeq0.
\]
The center \(z\) is computed from the rational solution \(t=0\), even if that point fails actual source membership. Let \(B>0\) be a rational upper bound for \(\|K\|_{\rm op}\), and let \(K_\Lambda\) be the actual raw degree-one coefficient determinant. Choose
\[
 d_0=4\max\{1,K_\Lambda\},\qquad
 Q=\operatorname{diag}(1/2,d_0),\qquad
 \mu_i=\frac{d_0B}{1-\delta_i^2}.
\]
Then
\[
 1-\Psi_Q-\sum_i\mu_i(h_i+k_i)
       =\frac12+d_0t^t(BI-K)t\ge0,
 \qquad
 \mathcal D=K_\Lambda(2/d_0)^N\le2^{-N}<1.
 \tag{15}
\]
All ideal factors and coordinate denominators are retained in \(K_\Lambda\). A positive radial addition as in (11) supplies strict full SOS slack under sufficiently large written budgets. Their numerical values may be large, but their binary lengths and the matrix construction remain polynomial in the given source and readings.

This is a complete easy-window operation, not a supplier of those windows for arbitrary unknown firsts. Its direct rational inverse already settles the instance. It explains exactly which arithmetic and word-recovery data make the finite-cap identity constructive.

## 7. Prior boundary and scope

The public [ALL_LEVEL_GRID_SOS_BOUNDARY.md](ALL_LEVEL_GRID_SOS_BOUNDARY.md), SHA256 83523de4925c564a2f20e3d383dd1ffb85ab985652905d1790e15ac68ea107cf, already treats all adjacent scalar arithmetic gaps and their full preordering. Its Gaussian localizers prove degree lower bounds for its specified ball-plus-grid and class-floor systems on separate high-minimum NO families. The present identities use additional written thin-box clauses, and the calibration is a known easy YES family. It does not evade or contradict those lower bounds.

[INTEGER_INTERVAL_SPARSE_TENSOR_CERTIFICATES.md](INTEGER_INTERVAL_SPARSE_TENSOR_CERTIFICATES.md) already gives integer-valued interval polynomials, simultaneous sums of squares and the warning that finite rigidity alone does not price affine-fiber readout. Here the interval contains a single integer and the full written reading inverse is explicit, so that last step is elementary. No novelty of gap inequalities, preordering multiplication, SOS certificates or rounding is claimed.

The quantitative content is the exact degree-four finite-cap identity, a robust bounded compatible witness, and the optimal continuous-mean degree-one comparison on the same actual source and cap. No high-minimum nonprincipal coverage, unknown occupied-window selection, or unrestricted SOS degree theorem follows.
