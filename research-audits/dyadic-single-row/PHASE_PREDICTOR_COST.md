# The cost of predicting complex phases at the determinant scale

Suppose a proposal for a shortest word can choose its magnitude separately at every complex embedding, but starts with independent uniform directions. Even giving it the true magnitudes and allowing it to reweight the metric after the draw leaves a small probability of reaching the guaranteed radius of the shifted lattice decoder. The estimate applies to all choices of magnitudes on the sampled rays simultaneously.

## A bound uniform over magnitudes and metrics

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge2\), let \(I\) be a fractional ideal, and index one embedding in each conjugate pair by \(1\le j\le d=n/2\). For \(v\in K\otimes\mathbb R\) put \(\mathcal G(v)=(\prod_j|v_j|)^{1/d}\). For a field element this is \(|N_{K/\mathbb Q}(v)|^{1/n}\). Write \(NI\) for absolute ideal norm, including for fractional ideals. Under normalized trace the power basis is orthonormal at unit weight. Each positive invariant metric on the unary chart has
\[
 q_h(v)=d^{-1}\sum_j h_j|v_j|^2,\qquad
 g_h(I)=\operatorname{covol}_h(I)^{2/n}
       =(NI)^{2/n}\left(\prod_jh_j\right)^{1/d}.
\]
Consequently
\[
        \inf_{h>0}\frac{q_h(v)}{g_h(I)}
          =\frac{\mathcal G(v)^2}{(NI)^{2/n}}.                         \tag{1}
\]
The lower bound is AM–GM. Equality takes \(h_j=|v_j|^{-2}\) when all coordinates are nonzero. For nonzero \(v\in K\) this is a totally positive real-subfield weight. For a completion vector with a zero coordinate the infimum is zero by a limit. A unary ideal is semistable in every invariant metric since its first canonical filtration subspace is invariant under the irreducible marked rotation. Hence the guaranteed shifted-decoding radius is \(\sqrt{g_h(I)}/\gamma\) for fixed \(\gamma>1\). Reaching that radius in any such metric requires \(\mathcal G(v)\le (NI)^{1/n}/\gamma\). A particular decoder can also return points outside its guaranteed window. [Theorem B(a)](../../research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean)

Fix \(w\in I\) and an anchor \(a\in K\) different from \(w\). Set \(u=w-a\), so all \(u_j\) are nonzero. From the anchor draw one ray per embedding, with independent Haar angles. Let \(\theta_j\) be the signed angle from \(u_j\). The proposed displacement may have any nonnegative radius on each ray, including radii chosen jointly after inspecting all angles. The Euclidean distance from \(u_j\) to its ray is \(|u_j|d(\theta_j)\), where
\[
 d(\theta)=\begin{cases}|\sin\theta|,&\cos\theta\ge0,\\1,&\cos\theta<0.\end{cases}
\]
Thus each point \(z\) on the sampled rays satisfies
\(\mathcal G(z-w)/\mathcal G(w-a)\ge(\prod_jd(\theta_j))^{1/d}\).
For \(0<s<1\),
\[
 \mathbb E\,d(\theta)^{-s}
 =\tfrac12+\pi^{-1}\int_0^{\pi/2}(\sin t)^{-s}\,dt
 \le\tfrac12+\frac{1}{2(1-s)}
\]
by \(\sin t\ge2t/\pi\). Independence and Markov's inequality bound the probability that **some** choice has \(\mathcal G(z-w)\le\eta\mathcal G(w-a)\) by
\[
 F_d(\eta)=\min\left\{1,\inf_{0<s<1}
       \left[\eta^s\left(\tfrac12+\tfrac{1}{2(1-s)}\right)\right]^d\right\}.
 \tag{2}
\]
For \(0<\eta<e^{-1}\) choose \(s=1-1/\log(1/\eta)\) to obtain
\[
 F_d(\eta)\le
       \left[\tfrac e2\,\eta\bigl(1+\log(1/\eta)\bigr)\right]^d.         \tag{3}
\]
The exponent counts conjugate pairs. For (1) substitute \(\eta=(NI)^{1/n}/(\gamma\mathcal G(w-a))\).

## Dependence, adaptivity and rational queries

The anchor may depend on the full marked input and on the previous history of the procedure. Fix the anchor before drawing the new directions. If their conditional law has density at most \(D_0\) relative to Haar measure on the \(d\)-torus, the per-target bound is \(\min(1,D_0 F_d(\eta))\). This allows dependencies and bias between phases. Equivalently, a conditional total-variation error \(\varepsilon\) from Haar gives the bound \(F_d(\eta)+\varepsilon\). For a finite target shell sum the per-target bounds; for adaptive trials sum the conditional bounds. A lattice anchor that already is a shortest word is itself a successful acquisition before sampling. Choosing the anchor or a new angular pattern after seeing fresh angles requires its own probability bound.

A rational query does not have a continuous phase law. Suppose a rational implementation moves each ideal proposal by at most \(\epsilon |u_j|\) in complex coordinate \(j\), or perturbs each ray's angle by at most \(\epsilon\) radians with arbitrary final radii. For \(\epsilon<v<1\), outside \(\{\min_j d(\theta_j)<v\}\) the distance lower bounds retain a factor \(1-\epsilon/v\), by the triangle inequality or the Lipschitz property of \(d\). A Haar angle has \(\Pr[d(\theta)<v]=\arcsin(v)/\pi\le v/2\). The rounded bound is therefore
\[
 \min\{1,\ D_0[dv/2+F_d(\eta/(1-\epsilon/v))]\}.                     \tag{4}
\]
Taking \(v=\sqrt\epsilon\) and \(\epsilon=\exp(-C n\log n)\) preserves an \(\exp(-\Omega(n\log n))\) bound when \(C\) is sufficiently large, \(\eta\le n^{-c}\) for fixed \(c>0\), and \(\log D_0=o(n\log n)\). An absolute rounding tolerance can be obtained from written height bounds: if \(b u\) is integral for a positive integer \(b\) and \(\max_j|u_j|\le T\), then \(\min_j|u_j|\ge b^{-n}T^{-(n-1)}\) by the nonzero integral norm. On polynomial-bit charts and anchors, a coefficient bound for a shortest word follows from a basis-length incumbent and the inverse Gram matrix. These give polynomial bit bounds for \(b,T\) and the required tolerance. Equation (4) is a perturbation estimate; it makes no continuity assumption about the actual distribution of rational outputs.

## Zero anchors on an explicit small shell

On the good members of the canonical overideal family \(I=A^{-1}\) with squared metric \(\lambda q_0\), the \(2n\) shortest words are signed powers of \(\zeta_{2n}\). For every fixed \(0<c<2/3\), the construction attains \(\mu/g\ge n^c\) with the stated high probability over the ideal orientations. At \(a=0\), every target in this shell has \(\mathcal G(w)=1\) and
\[
              \frac{\mathcal G(w)}{(NI)^{1/n}}
                      =(NA)^{1/n}=\sqrt{\mu/g}.
\]
Thus even with all true magnitudes supplied, the chance of reaching the guaranteed radius in any reweighted metric is at most \(2n F_{n/2}(n^{-c/2}/\gamma)=\exp(-\Omega_c(n\log n))\) per independent-phase trial. These same inputs have a quasipolynomial arithmetic solver based on their norm and ideal structure. [Hidden tower orientation theorem](../../HIDDEN_TOWER_ORIENTATION_SVP.md)

## Moving lattice anchors and denominator ideals

For a stronger statement uniform over anchors, count ordinary ideal classes, or count just the subgroup \(\mathcal H\) of classes of \(J/\bar J\). The denominators are measured relative to \(I\). Fix nonnegative \(\delta\) and positive \(\beta\) with \(\beta+2\delta<1/4\). Outside a fraction at most
\[
             n^{-(1/4-\beta-2\delta-o(1))n}
\]
of either population, the following holds for every representative \(I\), every \(w\in I\), and every anchor \(a\ne w\) with \(a\in\mathfrak d^{-1}I\) for an integral ideal \(N\mathfrak d\le n^{\delta n}\):
\[
             \frac{\mathcal G(w-a)}{(NI)^{1/n}}>n^\beta.                \tag{5}
\]
For principal denominator ideals replace \(2\delta\) by \(\delta\) throughout. This includes ordinary integer denominators and powers of the principal dyadic prime. Taking \(\mathfrak d=R\) allows every lattice anchor.

Indeed \(C=\mathfrak d(w-a)I^{-1}\) is an integral ideal and \([I]=[\mathfrak d]/[C]\). Failure of (5) bounds \(NC\le n^{(\delta+\beta)n}\). For each fixed \(b\ge0\) the number of integral ideals of norm at most \(n^{bn}\) is at most \(n^{(b+o(1))n}\). To see this, use the Rankin bound \(X^s\zeta_K(s)\) at \(s=1+1/\log n\) and \(\zeta_K(s)\le\zeta(s)^n\), which follows prime by prime. Count the possible pairs of ideals \((\mathfrak d,C)\); for principal denominators only the class of \(C\) is needed. Divide by \(|\mathcal H|\ge n^{n/4}\exp(-O(n))\), which also lower bounds the full class number. This counts all admissible anchors at once and handles adaptively selected denominators. Each class in \(\mathcal H\) has polynomial-height canonical unimodular representatives \(I=J/\bar J\), and on all but an exponentially small fraction their squared minimum is linear in \(n\). [Class-number estimate and canonical representatives](../../IDEAL_CLASS_MINIMUM.md#relative-class-number-to-exponential-precision)

At any anchor allowed by (5) that has not already found a minimum, use \(\eta< n^{-\beta}/\gamma\) in (2). There are at most \(3^n\) shortest vectors for any positive definite source metric, by placing disjoint open balls of radius half the shortest length at those vectors. Union over them costs \(\exp(O(n))\). Conditional phase density \(D_0=\exp(o(n\log n))\) and quasipolynomially many trials still give probability \(\exp(-\Omega_\beta(n\log n))\) of entering any of the guaranteed windows. Equivalently, on this model inverse-quasipolynomial success requires at least one of the phase-density bound, the trial bound, or the denominator bound to give way, unless an anchor itself is a minimum. The estimate does not bound algorithms that exploit stronger arithmetic correlations or a different correction rule.

Trace independently checked the phase estimate, metric optimization and anchor class count. The two applications use different families; the moving-anchor conclusion does not require an assumption about the number of minima on the unitary ideal-class family.
