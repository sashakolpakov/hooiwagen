# Stacked scalar Fourier outputs on one original word

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

This note proves an exact joint-lattice construction and a scoped neutral-section theorem. Stacking improves a sufficient determinant gate when several outputs are treated together. It does not turn several captured neutral unary graphs into a proper original ideal. The latter statement concerns the same protected word and actual saturated linear sections; it is not an impossibility theorem for all joint measurements or nonlinear cap predicates.

## 1. Source, phases and the actual joint law

Let \(K=\mathbf Q(\zeta_{2n})\), where \(n\ge2\) is a power of two, and let \(R=\mathbf Z[\zeta_{2n}]\). Put
\[
q_0(u)=\operatorname{av}(u\bar u).
\]
The power basis is orthonormal for this rational coefficient metric. Let \(\mathfrak A\) be any nonzero integral ideal and put
\[
V=\mathfrak A^{-1},\qquad q=[V:R]=N\mathfrak A,\qquad Q=q^{1/n}.
\tag{1}
\]
No cyclic, odd-order, principal or conjugate-coprime assumption is imposed.

A written original metric on \(V\) is
\[
q_\alpha(u)=\operatorname{av}(\alpha u\bar u),\qquad
\alpha\in K^+,\quad \alpha\gg0.
\]
Its squared normalized determinant is
\[
g_0=\operatorname{GM}(\alpha)(NV)^{2/n}
=\operatorname{GM}(\alpha)Q^{-2}.
\tag{2}
\]
A known scalar transport to the original ideal preserves exact word membership and its pulled-back metric.

Write \(H=V/R\), with centered representative \(z(h)\). For a supplied rational field element \(\gamma\), prepare the unit-modulus phase
\[
f_\gamma(h)=\exp(-2\pi i\langle\gamma,z(h)\rangle)
\]
on the uniform state on \(H\), then apply the positive-sign Fourier transform. Its output is a character represented by \(d\in R/\bar{\mathfrak A}\). Define
\[
a=\overline{d-\gamma}.
\tag{3}
\]
For a protected actual word \(x\in V\), the observable controlled by the translation identity is the centered scalar
\[
y=[ax]_R.
\tag{4}
\]
A different lift of \(d\) changes \(a\) by \(\mathfrak A\), so the congruence defining (4) and the lattice below are unchanged.

Take \(m\) actual Fourier copies with phase labels \(\gamma_1,\ldots,\gamma_m\). The labels may be equal, drawn from any source-computed joint distribution, or chosen from an explicitly retained orthogonal phase register. Conditional on classical labels the usual implementation uses independent copies. None of the tail bounds below requires independence of the outputs. They also apply to an adaptive sequence when each conditional sampling contract holds after the preceding history. They do not assert anything about a later interference operation on unmeasured phase labels.

Fix \(x\ne0\) satisfying
\[
q_0(x)\le U_0<\tfrac14,\qquad q_\alpha(x)\le U_\alpha.
\tag{5}
\]
The strict coefficient cap ensures that \(x\) and all its signed rotations are their own centered representatives. The arbitrary-rational-phase characteristic estimate is pointwise in every supplied phase:
\[
\Pr\bigl(|r_{ji}|>t\bigr)\le
\min\{1,4\epsilon_x/t\},
\quad
\epsilon_x=\|x\|_1\le\sqrt{nU_0},
\quad 0<t\le\tfrac12,
\tag{6}
\]
where \(r_{ji}\) is coefficient \(i\) of \(y_j=[a_jx]_R\). This is the one-output weak tail; no nonzero-output event is needed here.

## 2. A direct joint norm quantile

For any \(B>0\),
\[
\mathbf 1_{\{\sum_{j,i}r_{ji}^2>B\}}
\le B^{-1}\sum_{j,i}\min(r_{ji}^2,B).
\tag{7}
\]
Indeed, if no summand exceeds \(B\), the right side is the untruncated sum divided by \(B\); if a summand exceeds \(B\), its truncated contribution already equals \(B\).

Extend (6) by the zero tail for \(t>1/2\). Layer-cake integration gives
\[
\mathbb E\min(r_{ji}^2,B)
=\int_0^{\sqrt B}2t\,\Pr(|r_{ji}|>t)\,dt
\le8\epsilon_x\sqrt B.
\]
Consequently
\[
\Pr\left(\sum_{j=1}^m q_0(y_j)>B\right)
\le\frac{8mn\epsilon_x}{\sqrt B}.
\tag{8}
\]
For \(0<\beta<1\), the rational choice
\[
B_{\rm tot}=\frac{64m^2n^3U_0}{\beta^2}
\tag{9}
\]
therefore preserves the joint tag of this fixed \(x\) with probability at least \(1-\beta\). A total variation implementation error \(\eta\) changes this lower bound by at most \(\eta\). A separately recognized canonical-preparation failure can be included in the same final omission budget.

This is a statement for each fixed protected word. It is not a simultaneous guarantee for every word of a possibly enormous first shell. It holds for a common phase without replacing that law by a physical-dual mixture.

## 3. The actual stacked lattice and its determinant

For the measured row \(\boldsymbol a=(a_1,\ldots,a_m)\), form
\[
\Gamma_{\boldsymbol a}
=\{(u,v_1,\ldots,v_m):
u\in V,\ v_j-a_ju\in R\}.
\tag{10}
\]
It is the image of \(V\oplus R^m\) under an explicit determinant-one field-linear shear. It has native rank \(m+1\) and ordinary covolume \(q^{-1}\). HNF applied to a true written basis computes this actual lattice; no coefficient chart is silently substituted for it.

For positive rational weights \(\omega_j\), use
\[
\mathcal Q(u,\boldsymbol v)
=q_\alpha(u)+\sum_{j=1}^m\omega_jq_0(v_j).
\tag{11}
\]
The metric is invariant under simultaneous multiplication by \(\zeta\), and
\[
g(\Gamma_{\boldsymbol a},\mathcal Q)
=\left(g_0\prod_{j=1}^m\omega_j\right)^{1/(m+1)}.
\tag{12}
\]
Thus the determinant is independent of the sampled shear. This does not mean that its canonical filtration or its exact Gram content is independent of the shear.

More generally, for a written positive Hermitian output matrix \(H_\sigma\) at the embeddings, replace the product of weights in (12) by
\(\operatorname{GM}_\sigma\det H_\sigma\). Exact arithmetic requires a rational marked Gram, or an explicitly certified rational approximation with its Loewner margins charged.

Let \(\delta\) be the positive rational content of the actual rational Gram of (11) in a true integral basis. It is computed by clearing denominators and taking the gcd of all Gram entries. Since the Gram divided by \(\delta\) is a nonsingular positive integral matrix,
\[
\delta\le g(\Gamma_{\boldsymbol a},\mathcal Q).
\tag{13}
\]
A determinant inequality with \(g\) is therefore not an integral-unit decoding assertion at scale \(\delta\). Unimodular changes of the output coordinates preserve both the determinant and the actual content when the metric is transported.

In particular, for a common phase, the map
\[
(v_1,\ldots,v_m)\longmapsto
(v_1,v_2-v_1,\ldots,v_m-v_1)
\tag{14}
\]
is such a change. The phase cancels in \(a_j-a_1\in R\), but there is no determinant or content improvement merely from writing these difference coordinates. Re-centering each difference introduces actual integer corrections already present in (10).

## 4. Balanced metrics and proper tag sections

Use a common output weight \(\rho>0\). On the event of (9), the tag has cost at most
\[
E=U_\alpha+\rho B_{\rm tot}.
\]
The squared normalized determinant is
\((g_0\rho^m)^{1/(m+1)}\).
Minimizing \(E^{m+1}/\rho^m\) gives
\[
\rho=\frac{mU_\alpha}{B_{\rm tot}},\qquad
E=(m+1)U_\alpha.
\tag{15}
\]
The exact sufficient gate is
\[
\frac{(m+1)^{m+1}}{m^m}\,
U_\alpha B_{\rm tot}^{\,m}<g_0.
\tag{16}
\]
For rational data this is checked without numerical comparison of logarithms: raise both sides to \(n\) and use
\(g_0^n=N(\alpha)q^{-2}\).

Under (16), the canonical prefix through squared slope \(E\) has native rank at most \(m\) and contains every vector of cost at most \(E\). The first assertion follows because a full prefix through \(E\) would force the geometric mean of all canonical squared slopes to be at most \(E\), contradicting (12). The second follows from the canonical short-vector retention theorem, using the root orbit of the vector. The resulting saturated tag section contains the actual joint tag of the fixed protected \(x\) with probability at least \(1-\beta-\eta\).

If instead separate events \(q_0(y_j)\le B_j\) are available, the optimal diagonal weights are
\[
\omega_j=U_\alpha/B_j.
\]
Their sufficient gate is
\[
(m+1)^{m+1}U_\alpha\prod_jB_j<g_0.
\tag{17}
\]
To check the optimization directly, write \(t_j=\omega_jB_j/U_\alpha\); the stationary minimum of
\((1+\sum_jt_j)^{m+1}/\prod_jt_j\)
has every \(t_j=1\), and divergence at the boundary makes it the global minimum. The joint truncation estimate (9) avoids the extra loss from assigning omission probability \(\beta/m\) separately to each output.

For the coefficient metric, suppose a frame supplies
\[
U_0=U_\alpha=c\,n/Q^2
\]
with known \(c>0\). Substitution in (16) gives the sufficient scale
\[
Q>
\frac{8}{\beta}\,
c^{(m+1)/(2m)}
(m+1)^{(m+1)/(2m)}m^{1/2}
n^{\,2+1/(2m)}.
\tag{18}
\]
At \(m=1\) this is \(Q>16c\,n^{5/2}/\beta\). The exponent of \(n\) approaches \(2\) as \(m\) grows. Equation (18) only improves a sufficient tag-section gate. It supplies no probability of a proper original ideal.

## 5. Native rank and the complete clock

Let \(B_{\rm in}\) denote the total written source, phase and metric bit length, including \(\log(1/\beta)\) and the finite accuracy parameters. The exact HNF, shear, determinant comparisons and projection calculations have cost polynomial in their actual dimensions and \(B_{\rm in}\). Each of the \(m\) Fourier copies uses the developed finite-group preparation and finite-QFT contract, with its individual errors budgeted so the joint law has total error at most \(\eta\).

The canonical algorithm must now be called at native rank \(k=m+1\). Chapter 31 supplies
\[
M_*=(2n)^{O(k^2)}2^{O(k^4)},\qquad
2^{O(\log^2(2M_*))}B_{\rm in}^{\,C}
\tag{19}
\]
steps and qubits for one bounded, recognized-failure attempt. Repetition adds the stated logarithmic failure-confidence factor. The exponent \(C\) on the original written height is absolute.

For fixed \(m\), (19) is strict
\(2^{O_m(\log^2(2n))}\operatorname{poly}(B_{\rm in})\).
For \(m=O(\log n)\), it is at most
\(2^{O(\log^8(2n))}\operatorname{poly}(B_{\rm in})\).
The latter is general quasipolynomial time, not the fixed-rank strict bound. One cannot keep the fixed-rank exponent after stacking logarithmically many tracks.

## 6. Exact shared-word neutral-stack theorem

Here the source is unary. For each measured \(a_j\), suppose an individual proper native section of its rank-two graph is
\[
W_j=K(1,T_j)
\]
and its original projected ideal is all of \(V\). By definition this is equivalent to
\[
(T_j-a_j)V\subseteq R,
\qquad\text{or equivalently}\qquad T_j-a_j\in\mathfrak A.
\tag{20}
\]
Call this an individual neutral section. It may have \(T_j=0\).

**Theorem.** Suppose all these individual neutral sections capture the same nonzero protected word:
\[
(x,y_j)\in W_j,\qquad j=1,\ldots,m.
\tag{21}
\]
Then every field-linear joint section \(W\subset K^{m+1}\) containing the joint tag
\((x,y_1,\ldots,y_m)\) has
\[
\operatorname{pr}_0(W\cap\Gamma_{\boldsymbol a})=V.
\tag{22}
\]

**Proof.** From (21), \(y_j=T_jx\). Since \(x\ne0\), its joint tag spans the field line
\[
K(1,T_1,\ldots,T_m).
\]
By (20), the full lattice
\[
N_{\boldsymbol T}
=\{(u,T_1u,\ldots,T_mu):u\in V\}
\tag{23}
\]
lies in \(\Gamma_{\boldsymbol a}\). Every \(W\) containing the tag contains this whole field line, hence contains (23). Its projected lattice therefore contains \(V\); the reverse containment follows from (10). This proves (22). No property of the joint metric or the rank of \(W\) was used.

The theorem is stronger than a determinant comparison but narrower than a universal obstruction. It assumes actual capture of the same word by all the individual neutral readers. It does not apply when the improved joint gate passes at a scale where those individual readers are unavailable.

Suppose each individual reader, for the fixed \(x\), has omission probability at most \(\beta_j\), including its implementation and recognized-failure errors. Then
\[
\Pr(\text{joint captures }x,\;
\text{joint projection proper},\
\text{all individual projections }V)
\le\sum_j\beta_j.
\tag{24}
\]
Indeed the event on the left forces at least one individual omission by the theorem. No independence or conditioning on a hidden good branch is used. This unconditional upper bound is not a bound on a conditional probability given a rare neutral event.

For a higher-rank original source, one protected \(x\) spans only one field line in its first projection. Therefore the conclusion “all of \(V\)” is specifically unary; it is not asserted in higher rank.

## 7. The metric left on a neutral copy

Restricting (11) to (23) gives the scalar ideal metric
\[
q_\tau(u),\qquad
\tau=\alpha+\sum_j\omega_jT_j\bar T_j.
\tag{25}
\]
With a coupled positive output matrix it becomes
\(\tau=\alpha+\boldsymbol T^*H\boldsymbol T\).
It is still a metric on the same ideal \(V\).

For every nonzero \(x\in V\), AM–GM gives
\[
\frac{q_\tau(x)}
{\operatorname{GM}(\tau)(NV)^{2/n}}
\ge
\left(\frac{|N_{K/\mathbf Q}x|}{NV}\right)^{2/n}
=N\bigl((x)V^{-1}\bigr)^{2/n}.
\tag{26}
\]
The integral cofactor ideal \((x)V^{-1}\) is unchanged by a scalar transport of both the original lattice and its word. Thus a new scalar metric alone does not remove this cofactor lower bound. A measured passing cap-to-determinant ratio can still be useful and should be tested; no uniform passing ratio is inferred here.

Similarly, if an original ideal \(C\subseteq V\) contains \(x\), then \((x)\subseteq C\) and
\[
[V:C]\le[V:(x)]=N((x)V^{-1}).
\tag{27}
\]
This is an upper bound on an affordable retained index, not a lower bound on a useful index gained by sampling.

## 8. One scoped homogeneous nonlinear test

On the raw neutral graph (23), a homogeneous polynomial feature map \(\Phi\) of total degree \(h>0\) satisfies
\[
\Phi(u,T_1u,\ldots,T_mu)
=u^h\Phi(1,T_1,\ldots,T_m).
\tag{28}
\]
If its actual unbounded value module is used, every such value is admissible. Any field-linear value section containing the value at one nonzero \(x\), when the constant feature vector is nonzero, contains the entire line in (28). If that vector is zero, all these values are zero already. Thus this particular operation gives no new original restriction on the neutral graph. For example, adjoining the same-degree coordinates \(u^2\) and \(v_1v_2\) only records the fixed ratio \(T_1T_2\).

The same statement holds for a common bidegree in \(u,\bar u\). It does not address mixed degrees, genuinely cap-only value lattices, additional norm predicates, centered tags away from the protected cap, or a new finite-window nonlinear phase. Those are different acquisition mechanisms.

## 9. Precisely what remains

The joint determinant gate is genuinely different from running each marginal gate separately. A potentially useful range is one in which (16) passes but an individual canonical reader does not satisfy its own cap gate. Nothing here supplies a proper original projection in that range.

After captured individual neutrality, linear stacking cannot create such a projection. A useful escape must change an actual hypothesis: exploit a different sampled law or nonlinear cap relation, obtain a measured scalar-metric improvement consistent with (26), or work at a scale not covered by the individual readers. A subsequent nonlinear Fourier proposal must retain the integer corrections introduced by centering; a short centered polynomial residual is not automatically a short raw polynomial value.

## Sources and dependency scope

The arbitrary-phase tail, scalar graph and original-reader conventions are those of the [arbitrary-phase proof](ARBITRARY_RATIONAL_PHASES_AND_ONE_OUTPUT_CARRY_GRAPHS.md) and the [fixed-rank companion](DETERMINISTIC_FIXED_RANK_FRAMES_AND_SCALAR_FOURIER_EQUATIONS.md).

The actual native-rank clock (19) is [Chapter 31](../../manuscript/advent-2026-working/EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md), equations (21), (26) and its following rank-dependence paragraph. No new sampler, canonical-filtration algorithm or general original shortest-word decoder is assumed or proved here.
