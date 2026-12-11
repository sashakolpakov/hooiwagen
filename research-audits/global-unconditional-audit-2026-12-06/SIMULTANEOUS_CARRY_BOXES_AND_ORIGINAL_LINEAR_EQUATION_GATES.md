# Simultaneous carry boxes and original linear-equation gates

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. This note tests the acquired singleton carry bank using the joint mean certificate, with the actual source module and determinant. It gives a quantitative sufficient original invariant, not a probability that the bank passes it.

## 1. Actual framed source and the linear coefficient module

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), with dyadic \(n\ge2\). Work on an acquired original frame
\[
 R^r\subset V\subset K^r,\qquad q=[V:R^r],\qquad
 Q=q^{1/(rn)}.
 \tag{1}
\]
Native rank \(r\) is fixed. The original objective, including its exact transport, is
\[
 q_H(x)=\operatorname{av}(x^*Hx),\qquad H\in\operatorname{Herm}_r(K),\quad H>0.
 \tag{2}
\]
Here \(\operatorname{av}=n^{-1}\operatorname{Tr}_{K/\mathbb Q}\) on real values. Write \(q_0(x)=\operatorname{av}(x^*x)\).

For affine-linear polynomials on the actual source, the full integral-valued coefficient module is
\[
 \Lambda_1=R\oplus V^\vee,
 \qquad V^\vee=\{c\in K^r:c^tx\in R\text{ for every }x\in V\}.
 \tag{3}
\]
The normalized power-basis trace pairing is unimodular on \(R\). Because \(V\) is \(R\)-stable, (3) is the conjugate of its ordinary coefficient dual. Consequently \(\operatorname{covol}(V^\vee)=q\), and the raw ordinary Gram determinant of \(\Lambda_1\) is exactly
\[
 K_{\Lambda_1}=q^2=Q^{2rn}.
 \tag{4}
\]
A field translation of the polynomial variables has triangular coefficient determinant one and leaves this factor unchanged. In particular a large frame multiplier cannot be discarded from (4).

## 2. An exact simultaneous box–energy certificate

Suppose the written closed carry box is
\[
 |x_{j,i}-(z_0)_{j,i}|\le\delta_{j,i},\qquad
 R_{\rm box}=\sum_{j,i}\delta_{j,i}^2,
 \tag{5}
\]
where \(x_{j,i}\) are the \(rn\) ordinary coefficients, \(z_0\in K^r\), and all endpoints are rational. Assume every \(\delta_{j,i}>0\), as in the actual singleton boxes below. The optimizer is applied at positive-volume grades; empty or tangent bodies are handled directly. Use the original cap \(q_H(x)\le U\), with \(U>0\). Strict or half-open final membership checks are retained; the closed box is only a containing body for a valid certificate.

For any written rational \(s\ge0\), define
\[
 B_s=H+sI_r,\qquad z_s=s B_s^{-1}z_0,
\]
\[
 C_s=sq_0(z_0)-s^2\operatorname{av}(z_0^*B_s^{-1}z_0),
 \qquad R_s=U+sR_{\rm box}-C_s.
 \tag{6}
\]
All of these are exact rational field data; no eigenvalue roots or joint embedding compositum are needed. Completing the square gives the identity
\[
 q_{B_s}(x-z_s)
   =q_H(x)+s q_0(x-z_0)-C_s\le R_s.
 \tag{7}
\]
This uses the original energy and every coordinate interval at once. It is a member of the quadratic-product certificate class, not merely an upper estimate on a separately maximized embedding. In fact
\[
 R_s-q_{B_s}(x-z_s)
  =(U-q_H(x))+s\sum_{j,i}
   \bigl(\delta_{j,i}^2-(x_{j,i}-(z_0)_{j,i})^2\bigr),
 \tag{8}
\]
and every summand on the right is the product of the two actual nonnegative affine endpoint clauses. If \(R_s<0\), the physical body is empty. If \(R_s=0\), its points equal the computed center \(z_s\), so direct exact membership suffices. Assume henceforth \(R_s>0\).

Use coefficient coordinates for \((1,x_1-(z_s)_1,\ldots,x_r-(z_s)_r)\) and the inverse metric
\[
 \mathcal Q_s=\operatorname{diag}
  \left(\frac1{r+1},\frac{r}{(r+1)R_s}\overline{B_s}\right).
 \tag{9}
\]
The conjugated block is required by the evaluation convention \(v^t\mathcal Q_s\bar v\): it equals the standard physical quadratic \((x-z_s)^*B_s(x-z_s)\). The squared evaluation mean is at most one by (7). Thus the geometric mean of the squared local evaluation norms is at most one. Its exact ordinary coefficient determinant is
\[
 \mathcal D_s(U)=
 \frac{q^2}{\operatorname{Norm}_{K/\mathbb Q}(\det B_s)}
 \left(\frac{(r+1)^{r+1}R_s^r}{r^r}\right)^n.
 \tag{10}
\]
All quantities used in this strict test are rational; the algebraic notation \(Q\) in (1) need never be computed. Formula (10), not a normalized numerical replacement, is the actual canonical-filtration gate.

The balancing in (9) is optimal within the scalar rescalings of this one centered quadratic bound: if the constant budget is \(a\), then the remaining block scales as \((1-a)B_s/R_s\), and \(a(1-a)^r\) is maximized at \(a=1/(r+1)\).

## 3. What passing produces, and how the metric is acquired

If \(\mathcal D_s(U)<1\), the product-evaluation contraction kills the entire first nonzero canonical term of \(\Lambda_1\) at every original word in the body. A nonzero polynomial in that term gives a genuine affine equation
\[
 c_0+c^tx=0
 \tag{11}
\]
on original coordinates. If the body contains an actual word, \(c\ne0\); a nonzero constant could not vanish there. The image \(c^tV\) is an acquired fractional ideal. HNF tests \(-c_0\in c^tV\), gives an attained particular solution when one exists, and computes the kernel \(V\cap\ker(c^t)\). Therefore the output is an actual affine original-source section of native rank \(r-1\), with the exact induced original objective and all protected words retained. No hidden representative or physical-word postselection is used.

When \(r=1\), equation (11) gives at most one word, which is recovered and checked completely. For \(r>1\), this is proper original affine progress; completing an iteration would require passing certificates on its subsequent sources. No such universal recursion guarantee is asserted here.

One need not guess a favorable parameter \(s\). The polynomial-time joint mean/S-lemma supplier with quadratic clause products optimizes a class containing every certificate (8)–(9). Its proof extends from native two to native \(r+1\) without a new algorithmic assumption: compatible ordinary Grams obey the same rational rotation-invariance equations; \(r+1\) field-affinely-independent feature vectors from a physical interior ball replace the two nodes; all their rotations give the full ordinary conditioning matrix. The strict scalar identity-metric baseline and multiplier bounds are unchanged in form, with the corresponding \(r+1\)-component feature map. The equality-coordinate dimensions remain polynomial at fixed \(r\).

Consequently any written rational \(s\) satisfying (10) with a declared relative determinant margin is a sufficient condition for the acquired near-optimal metric to pass. This is a sufficient original invariant for the bank member. The uniform-margin original-grade bisection applies without knowing \(\mu\): the exact optimum of the fixed certificate class is monotone, all grade and incumbent denominators are cleared, and only the final accepted metric needs the canonical call. This supplier is classical polynomial time; the final native-rank-\(r+1\) canonical call has the already developed strict quasipolynomial quantum cost. The integer \(q\), potentially enormous numerically, is used only at its binary cost.

## 4. Exact substitution for the singleton bank

The reviewed fixed-rank singleton construction acquires a frame and a polynomial bank of positive half-integers \(c\), with a prescribed polynomial integer \(M\). Its first-track closed containing box is
\[
 a=\frac1{2(c+1)}\le x_{1,0}\le\frac1{2c}=b,
 \qquad |x_{1,i}|\le a\quad(1\le i<n).
 \tag{12}
\]
All other track coefficients are restricted to \([-1/M,1/M]\). Thus the data to insert in (6) are exactly
\[
 z_0=\frac{2c+1}{4c(c+1)}e_1,
 \qquad
 R_{\rm box}=\frac1{16c^2(c+1)^2}
            +\frac{n-1}{4(c+1)^2}
            +\frac{(r-1)n}{M^2}.
 \tag{13}
\]
The \(e_1\) term means the constant coefficient of the first field track. The actual half-open carry checks are those of the source theorem. Formula (13) uses all their closed widths simultaneously and pays every remaining track. The bank theorem guarantees that one member contains exactly one complete first; it does not give (10) for that member. The new result is a source-computable coupled certificate for each member and a precise sufficient condition under which it gives original progress.

There is also a simple original-dual-energy test using just the lower endpoint in (12). Let \(e=e_1\) be the constant coefficient direction and
\[
 \kappa=\operatorname{av}((H^{-1})_{11})>0,
 \qquad p_a=\frac a\kappa H^{-1}e.
 \tag{14}
\]
For \(\ell(x)=x_{1,0}\), completion of the square gives
\[
 q_H(x-p_a)=q_H(x)-\frac{2a}{\kappa}\ell(x)+\frac{a^2}{\kappa}
       \le U-\frac{a^2}{\kappa}=:R_{\rm end}.
 \tag{15}
\]
This is an exact energy-plus-one-linear-clause certificate. If \(R_{\rm end}<0\), the physical body is empty; if \(R_{\rm end}=0\), test the sole possible vector \(p_a\) in the actual source and all original filters. In the following balanced-metric calculation assume \(R_{\rm end}>0\). With
\[
 g(L)=\frac{\operatorname{Norm}_{K/\mathbb Q}(\det H)^{1/(rn)}}{Q^2},
 \tag{16}
\]
the balanced native-rank-\(r+1\) gate becomes
\[
 R_{\rm end}<\frac{r}{(r+1)^{(r+1)/r}}\,g(L).
 \tag{17}
\]
For unary input the right side is \(g(L)/4\). Exact implementation uses the rational powered version (10), not an unpriced real comparison of radicals. The full product-multiplier optimum includes both (7) and (15); failure of either displayed sufficient family does not decide the full mean class.

For the particular first-bearing bank member constructed in the source proof, let \(t\) denote its maximal first-track coefficient. The half-integer endpoint convention gives
\[
 \frac{t}{1+2t}\le a\le t.
 \tag{18}
\]
Indeed the selected half-integer lies in \([1/(2t)-1,1/(2t))\), using the full previous step at exact ties. Thus a sufficient but unreported-first formulation of (17) is
\[
 \mu-\frac{t^2}{\kappa(1+2t)^2}
   <\frac{r}{(r+1)^{(r+1)/r}}\,g(L).
 \tag{19}
\]
This expresses the needed concentration quantitatively. The implemented criterion is (10) or (17), with the written bank endpoint \(a\) and tested grade; no value of \(t\) is supplied to the algorithm.

## 5. Scale accounting and scope

Under a scalar frame enlargement \(F\mapsto kF\), the coordinates, box center and widths scale by \(k^{-1}\), the source index changes by \(q\mapsto k^{rn}q\), and the original weight becomes \(H\mapsto k^2H\). Taking \(s\mapsto k^2s\) in (6) leaves \(R_s\) and \(C_s\) unchanged, while \(\det B_s\) gains \(k^{2r}\). These factors cancel exactly in (10). Likewise \(a^2/\kappa\) and \(g(L)\) in (17) are invariant. The actual singleton perturbation is a field-matrix change rather than a pure scalar enlargement; its exact index and original weight must be used, as done above. No passing gate is inferred from the numerical smallness of its coefficient coordinates.

The operative source is [Singleton carry chambers at every fixed native rank](SINGLETON_CARRY_CHAMBERS_AT_EVERY_FIXED_NATIVE_RANK.md). The compatible mean optimizer and all product-multiplier conditioning are in [Joint trace metrics on original affine caps](JOINT_TRACE_METRICS_ON_ORIGINAL_AFFINE_CAPS.md). Its reviewed source draft has SHA256 54f3f15033875df453b087732a4df3fb4353ae28dccd3fb6852d1c96a49591ca. Its elementary nontangent control demonstrates an actual strict gain over every separated-place metric; the present calculation applies that acquired class to the singleton bank without upgrading singleton occupancy to a determinant guarantee.

This note establishes the exact simultaneous certificate, actual source-module gate and original affine output. It supplies no lower bound for the probability that the bank satisfies the gate on high-minimum nonprincipal inputs. That remaining question is not answered by a coarse radius estimate or by the cancellation calculation alone.
