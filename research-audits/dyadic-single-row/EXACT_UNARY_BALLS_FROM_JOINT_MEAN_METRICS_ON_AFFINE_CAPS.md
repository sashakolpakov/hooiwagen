# Exact unary ball search from a joint mean bound

Let \(K=\mathbb Q(\zeta_{2n})\), with \(n\) dyadic, and \(R=\mathbb Z[\zeta_{2n}]\). Write \(q_d(y)=\operatorname{av}_{\sigma}\sigma(d)|\sigma(y)|^2\) for a totally positive \(d\in K^+\), and \(g_d(J)=(NJ)^{2/n}\operatorname{GM}(d)\) for the squared normalized determinant of a nonzero fractional ideal \(J\). Both averages run over the \(n\) embeddings. A supplied or acquired joint mean bound for the degree-one tag \((1,x)\) gives an ordinary, centered ball in one copy of \(K\). The [arbitrary-center unary decoder through squared radius \(2g\)](AFFINE_AND_PROJECTIVE_BALLS_FROM_SKIPPED_FROBENIUS_STEPS.md) on this ball can recover all cap points in cases where the full coefficient determinant is eight times as restrictive in squared radius.

The data are a nonempty affine additive source \(a+A\subset K\), specified by an actual point \(a\) and an ordinary integral basis of its difference lattice \(A\), together with further original constraints and cap tests. Put \(J=RA\), computed by taking the integer span of all marked rotations of a basis. A zero \(A\) requires only the test at \(a\). Hereafter \(J\ne0\). It is permissible that \(A\) has smaller ordinary rank than \(n\), or that many points of \(a+J\) fail the original tests. The affine-coefficient lattice of field-valued degree-one forms which take integral values on the entire affine source is
\[
             M=\{(u,v):u+av\in R,\quad v\in J^{-1}\}.
\]
When using a scalar reading of a higher-rank source, this procedure gives field values. Recovering the original word then needs the reading's actual inverse or a separately priced fiber solver.

## Completing the square on the common word

Put \(v(x)=(1,x)^{\mathsf T}\). Suppose \(Q\) is a positive definite \(2\)-by-\(2\) Hermitian matrix over \(K\) with, on every protected physical \(x\),
\[
        \operatorname{av}_{\sigma}v(\sigma x)^* Q_\sigma v(\sigma x)
             \ \le\ 1 .
\]
The bound may have been certified on a convex cap with extra linear clauses, or on some other set. It evaluates all embeddings of the same \(x\). Set \(d=Q_{22}\), \(c=-Q_{21}/d\), \(s=\det Q/d\), \(s_0=\operatorname{av}(s)\). The common bound is exactly \(q_d(x-c)\le 1-s_0\). Thus \(s_0>1\) excludes all protected points; equality leaves only \(x=c\). Otherwise, if
\[
                           1-s_0 \ \le\ 2g_d(J),                 \tag{1}
\]
run the unary decoder on \(J\) at target \(c-a\), and add \(a\). Check the actual affine membership, the original inequalities and the original objective on every returned candidate. This yields the entire eligible set when the bound covers that set, and retains all protected points under the weaker protection promise. The computation costs bounded-error quantum \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\) using the written heights of the cap, metric and source. The ideal, center, scalar weight, determinant comparison (by positive integer powers), inverses and tests have polynomial bit cost. Relevant formation costs for \(Q\) and the original membership or fiber tests must also be charged.

Use coefficient vectors \((u,v)\) for the bilinear evaluation \(u+vx\). The corresponding coefficient metric at each embedding is the conjugate inverse of \(Q\), so evaluation has squared dual norm \(v(x)^*Qv(x)\). Write \(g(M)\) and \(s_1(M)\) for its squared normalized determinant and least squared canonical scale. The unitriangular presentation of \(M\) gives
\[
                  g(M)=\frac{1}{\sqrt{g_d(J)\operatorname{GM}(s)}}.
\]
In particular \(g(M)<1\) implies \(g_d(J)s_0>1\). On a nonempty protected set this implies
\[
                    \frac{1-s_0}{g_d(J)}<s_0(1-s_0)\le\tfrac14
\]
when \(s_0<1\); the zero-radius case follows directly. Conversely for any ellipsoid \(q_d(x-c)\le R_0^2\) with \(R_0^2>0\) rational and \(R_0^2<g_d(J)/4\), take a mean form with squared evaluation \(\tfrac12+q_d(x-c)/(2R_0^2)\). Its full determinant passes. Thus \(1/4\) is the exact full-determinant threshold when one can freely rescale a given covering ellipsoid. The direct decoder uses the non-strict threshold \(2\).

The direct decoder also subsumes every occupied case of the potentially stronger test \(s_1(M)<1\) under this mean bound. Fix a protected \(x\in a+A\). By the arithmetic-to-geometric mean inequality the product evaluation bound holds. On the first canonical term a nonzero evaluation would be a nonzero integral ideal, of quotient squared scale at least \(1\): the ambient minimal-norm lift of a value \(y\) at each embedding has squared norm \(|y|^2/(v(x)^*Qv(x))\). Restricting the lift to the term only increases this cost. On the other hand every quotient of this semistable term has squared scale at most \(s_1(M)\), by factoring covolumes over its saturated kernel. Hence the term must lie in the kernel line \(K(-x,1)\). Its saturation there is \(J^{-1}(-x,1)\) since \(x\in a+A\). The coefficient norm of any \((u,v)\) is at least \(|v|^2/d\) at each embedding, by the dual bound on its second coordinate. The squared scale of this kernel lattice is therefore at least \(1/g_d(J)\). It follows that \(g_d(J)>1\), and (1) holds with room even at radius \(1-s_0\). This conclusion is specific to a common **mean** upper bound. A product bound over embeddings alone need not put the word in the stated ellipsoid.

## What short scalar equalities can gain on the full affine ellipsoid

Here consider an entire real affine ellipsoid in the original weighted unary lattice \((I,q_\alpha)\). Suppose the exact affine equalities give a nonempty lattice \(a+A\), \(A=I\cap U\) for a rational subspace of codimension \(k<n\). Its real ellipsoid is \(c_0+\{y\in U:q_\alpha(y)\le R_0^2\}\), with \(R_0^2>0\). The physical center \(c_0\) need not belong to the affine lattice. Suppose the common mean upper bound holds on the entire ellipsoid. Evaluating it at \(c_0\pm y\) and averaging cancels the linear terms. Since the mean evaluation at \(c_0\) is positive, we have \(q_{R_0^2d}\le q_\alpha\) on \(U\).

For every positive marked metric \(q'\) satisfying \(q'\le q_\alpha\) on \(U\), the unary lattice \((J,q')\) is semistable. Indeed its first canonical term is invariant under the irreducible mark, hence equals the whole lattice. In particular the ordinary sublattice \(A\subseteq J\), even when it has smaller rank, satisfies
\[
          g_{q'}(J)\le g_{q'}(A)\le g_\alpha(A)=:D_0.             \tag{2}
\]
Here \(g_\alpha(A)=\operatorname{covol}_{q_\alpha}(A)^{2/t}\) and \(t=n-k\). This jointly controls the actual ideal index gain from \(I\) to \(RA\) and every allowable reweighting. Whenever \(s_1(M)<1\) and a protected point exists, \(g_d(J)>1\), so applying (2) to \(q'=q_{R_0^2 d}\) forces \(R_0^2<D_0\).

In particular, on any occupied full ellipsoid with \(D_0\le2g_\alpha(J)\), running the original-metric decoder centered at \(c_0-a\) for \(R_0^2\le 2g_\alpha(J)\) already covers every occupied success of the degree-one coefficient test \(s_1(M)<1\), including those driven by its first term alone. If \(R_0^2>2g_\alpha(J)\), there can be no such occupied success under the displayed \(D_0\) condition. Rational Gram data for rational affine equalities give rational \(c_0\) and \(R_0^2\) by orthogonal projection. For a single real equality each complex embedding plane has a real direction in \(U\). Hence \(q'\le q_\alpha\) on \(U\) already bounds its scalar weight at *each* embedding by that of \(q_\alpha\), since arbitrary marked unary metrics act by a scalar on each complex plane. In this case \(g_{q'}(J)\le g_\alpha(J)\) exactly.

For a useful input-only range suppose \(k\) independent dual vectors \(v_i\in I^\#\) define the equalities and \(g_\alpha(I)\|v_i\|_\#^2\le H\) in the physical dual pairing. For the primitive normal lattice \(S=I^\#\cap U^\perp\), projection and duality give \(\operatorname{covol}(A)=\operatorname{covol}(I)\operatorname{covol}(S)\). Its covolume is at most the product of the \(k\) dual lengths. Thus
\[
  D_0/g_\alpha(J)\le D_0/g_\alpha(I)\le H^{k/(n-k)} .
\]
For \(H\le n^C\), \(C\) fixed, this upper bound tends to one when \(k=o(n/\log n)\). It is at most two even for \(k\le c_C n/\log n\) for a sufficiently small positive fixed \(c_C\) and sufficiently large \(n\). In that range covering the successes of the coefficient test requires no optimization over the embedding weights. The volume conclusion does not extend to a clipped cap without an appropriate symmetric ellipsoid inside it. The direct ball conversion (1) holds for clipped caps as written.

For the broader direct test (1) itself, symmetrization at the real center gives the stronger pointwise inequality \(q_d(y)\le 1-s_0-q_d(c_0-c)\le 1-s_0\) on the centered slice through radius \(R_0\). When \(s_0<1\), apply (2) to \(q'=q_{R_0^2d/(1-s_0)}\). If (1) passes, this proves \(R_0^2\le2D_0\). With just one real row the sitewise bound above improves this to \(R_0^2\le2g_\alpha(J)\), including equality. With \(k=o(n/\log n)\) short rows as above, every weighted direct success with \((1-s_0)/g_d(J)\le 2-\delta\), for fixed \(\delta>0\), likewise gives \(R_0^2\le2g_\alpha(J)\) for sufficiently large \(n\). At the exact direct threshold and larger codimension the extra room can matter.

As a check where changing the metric improves direct readout, use \(K=\mathbb Q(\zeta_8)\), \(I=R\), and the standard coefficient metric \(q_0\) (weight one). Let \(y=1-\zeta_8\), \(U=\mathbb Q y\) with its real span for the cap, and \(A=\mathbb Zy\). Then \(J=yR\), \(q_0(y)=2\), and \(g_0(J)=\sqrt2\) since \(|N y|=2\). For the original cap \(q_0(x)\le3\) on this line, direct original-metric enumeration at the stated \(2g\) threshold is insufficient since \(3>2\sqrt2\). The positive weight \(d_0=2/(y\bar y)\) gives \(q_{d_0}=q_0\) along the line and \(g_{d_0}(J)=2\). Use mean form \(1/2+q_{d_0}(x)/6\). Test (1) succeeds, and filtering its decoded values gives \(0,\pm y\). No nonzero linear form can vanish at all three, so an occupied first-slope vanishing certificate cannot account for this result. The example serves to distinguish the readout criteria. Its one-dimensional physical slice also admits elementary enumeration.

For arbitrary high-minimum inputs a remaining requirement is to form an affordable family of caps and covering ellipsoids satisfying (1) on at least one original minimum, or supply a different terminal on that word.
