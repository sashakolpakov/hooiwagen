# Signed low-rank objectives on native covariances, with priced compression

Alexander Kolpakov — Advent 2026  
Analytical proof note, 11 December 2026.

A supplied symmetric ordinary objective can be minimized or maximized over the scalar native covariance class in deterministic polynomial bit time to a written additive error. The feasible class has an explicit rational positive-definite center. Applying the existing covariance-column compression to the acquired optimizer then preserves its objective exactly, with ordinary rank at most \(a+8\max(a,1)\), where \(a\) is the objective rank. This gives a priced signed-objective and PSD-minimization extension; it does not inherit the sharper rank \(\max(2,a)\) of the separate PSD-maximization construction.

## 1. Inputs and theorem

Let \(K=\mathbb Q(\zeta_{2n})\), \(n\ge2\) dyadic, \(F=K^+\), and use the standard rational power coordinates of \(K\). Supply a rational mean \(\mu\in K\), a totally positive \(c\in F\), a rational symmetric \(n\)-by-\(n\) matrix \(A\) of rank \(a\), and a rational \(\epsilon>0\). Let \({\cal N}_c\) be the class of real PSD ordinary matrices with native moment \(c\):
\[
 {\cal N}_c=\{\Sigma\succeq0:\ {\cal T}(\Sigma)=c\},\qquad
 {\cal T}(\Sigma)=
       \sum_{i,j=0}^{n-1}\Sigma_{ij}\zeta^i\bar\zeta^{\,j}.
 \tag{1}
\]
For real matrices, the last equality means the coefficient equality in
\(F\otimes_{\mathbb Q}\mathbb R\). On rational symmetric matrices,
\({\cal T}\) is an explicitly written rational linear map to \(F\).

For either chosen sign, there is a rational output \(\widehat\Sigma\in{\cal N}_c\) with the same mean and
\[
 \begin{array}{ll}
 \max_{\Sigma\in{\cal N}_c}\operatorname{tr}(A\Sigma)-\epsilon
       \le\operatorname{tr}(A\widehat\Sigma)
       \le\max_{\Sigma\in{\cal N}_c}\operatorname{tr}(A\Sigma),
       &\text{for maximization},\\[2mm]
 \min_{\Sigma\in{\cal N}_c}\operatorname{tr}(A\Sigma)
       \le\operatorname{tr}(A\widehat\Sigma)
       \le\min_{\Sigma\in{\cal N}_c}\operatorname{tr}(A\Sigma)+\epsilon,
       &\text{for minimization}.
 \end{array}
 \tag{2}
\]
When \(a>0\), its rank is at most
\[
             a+8\max(a,1)=9a.
 \tag{3}
\]
For \(A=0\), the already priced two-complex-norm completion gives rank at most two and no optimization is necessary. All formation costs are classical Las Vegas expected polynomial in \(n\), all written input heights and \(\log(2+1/\epsilon)\), with a fixed height exponent. The optimization before compression is deterministic.

The theorem concerns the full ambient ordinary space of a scalar \(K\)-coordinate. An arbitrary invertible rational source chart can be pulled back exactly. It does not claim preservation of a proper ordinary source subspace, unrelated higher moments, or an unchanged physical/tag cross block. Source-plane readout and OLD-query validation remain separate.

## 2. An exact rational center and compactness

For \(c\in F\), let \(M_c\) be the ordinary matrix of multiplication by \(c\). The power basis is orthonormal for
\[
 q_0(x)=\operatorname{av}(x\bar x).
 \tag{4}
\]
Since \(c=\bar c\), \(M_c\) is rational symmetric. At the complex embeddings its eigenvalues are the positive conjugates of \(c\), each repeated twice in the real representation. Hence
\[
                      \Sigma_0=M_c/n\succ0.
 \tag{5}
\]
This has the required native moment exactly:
\[
 {\cal T}(\Sigma_0)
   ={1\over n}\sum_j(c\zeta^j)\bar\zeta^{\,j}=c.
 \tag{6}
\]
In particular \(c\mapsto M_c/n\) is a rational linear right inverse of the native equality map, even when the argument \(c\) is not positive. Thus \({\cal T}\) has rank \(n/2\), and its full equality space is acquired by rational elimination without an unknown affine-hull oracle.

Taking the normalized trace in (1) gives, for every feasible matrix,
\[
 \operatorname{tr}\Sigma=\operatorname{av}(c)=C>0.
 \tag{7}
\]
For PSD matrices this implies \(\|\Sigma\|_F\le C\) and
\(\|\Sigma\|_{\rm op}\le C\). Thus the feasible class is compact.
The positive rational
\[
 \ell_0={1\over 1+n\max_{i,j}|(\Sigma_0^{-1})_{ij}|}
 \tag{8}
\]
is a valid lower bound for \(\lambda_{\min}(\Sigma_0)\).
Its bit length is polynomial by exact rational inversion. No numerical reciprocal search is used.

If a native datum is supplied through a PSD rational OLD covariance, it is either zero or totally positive: exact rational LDL writes it as a sum of positive rational multiples of field norms. In the zero case (7) forces the covariance to be zero; handle that singleton directly. The positive case is precisely the one above.

For a full rational affine source chart \(x=b+B y\), with \(B\) invertible, perform the calculation in the field coordinates \(x\). An objective \(A_y\) on \(y\) becomes
\(A_x=B^{-\mathsf T}A_yB^{-1}\), and pull the output covariance back by \(B^{-1}\). Its rank is unchanged. Both \(B\) and its inverse are charged at their actual rational heights. This is a covariance change of coordinates, not an enlargement of the original integer source.

## 3. A finite-bit optimizer on the full native class

Acquire a rational basis \(L_1,\ldots,L_d\) of the kernel of \({\cal T}\) on symmetric matrices, so that
\[
 \Sigma(x)=\Sigma_0+\sum_{\ell=1}^d x_\ell L_\ell,
 \qquad d={n(n+1)\over2}-{n\over2}.
 \tag{9}
\]
Write \(L\) for this injective coordinate map. Rational minor bounds give polynomial written heights for the basis and for a left inverse. Choose rational \(J\ge1\) with
\(\|Lx\|_{\rm op}\le J\|x\|_2\), and a rational \(K_0\ge1\) bounding the left-inverse norm from Frobenius coordinates. The radius
\[
                         R=1+2CK_0
 \tag{10}
\]
contains every feasible \(x\), with an extra unit margin.
All these quantities are computed from written matrices.

For maximization set \(f(\Sigma)=\operatorname{tr}(A\Sigma)\), and choose rational
\[
 B_0\ge 1+C\|A\|_{\rm op},\qquad
 L_0\ge1+\sum_{\ell=1}^d|\operatorname{tr}(A L_\ell)|.
 \tag{11}
\]
Entrywise norm bounds suffice, so no algebraic eigenvalue is required here. In particular every feasible \(|f|\) is less than \(B_0\).

Let \(\epsilon_0=\min(\epsilon,1)\) and
\[
 \tau={\epsilon_0\over8B_0},\qquad
 h=\min\left\{1,\frac{\tau\ell_0}{4J},
                         \frac{\epsilon_0}{8L_0}\right\}.
 \tag{12}
\]
If \(\Sigma_*\) is a maximizing real matrix, its mixture
\[
              \Sigma_\tau=(1-\tau)\Sigma_*+\tau\Sigma_0
 \tag{13}
\]
has smallest eigenvalue at least \(\tau\ell_0\), and objective at least
\(f(\Sigma_*)-2B_0\tau=f(\Sigma_*)-\epsilon_0/4\).
Every coordinate perturbation of norm at most \(h\) keeps it PSD and changes the objective by at most \(\epsilon_0/8\).
Consequently every threshold
\[
                       t\le\max f-\epsilon_0/2
 \tag{14}
\]
has a feasible relative coordinate ball of radius \(h\).
The radius and its logarithm are explicitly bounded in polynomial input size, even if the optimizer itself is singular or has a tiny nonzero eigenvalue. The ball center need not be supplied to the algorithm.

At a rational query \(x\), the native equality is automatic. If \(\Sigma(x)\) is not PSD, rational symmetric elimination gives a rational vector \(u\) with \(u^{\mathsf T}\Sigma(x)u<0\). The condition
\[
             u^{\mathsf T}\Sigma(y)u\ge0
 \tag{15}
\]
is a valid rational separating half-space. If the threshold objective fails, it gives another rational half-space. Otherwise return the exactly feasible rational query. Central weakening of either cut retains the whole target. This oracle uses rational arithmetic only.

The rounded central-cut ellipsoid primitive, with outer radius (10) and possible inner radius (12), has a polynomial iteration and bit clock. It returns an exact rational feasible point or reports that the threshold body contains no radius-\(h\) ball. The standard outward rounding preserves containment and decreases volume; the resulting query precision is fixed polynomially in \(d,\log R,\log(1/h)\), rather than grown recursively from earlier denominators. This is the conditioned primitive developed in the source cited in Section 6.

Initialize threshold bisection with the stored exact baseline objective \(f(\Sigma_0)\) and upper sentinel \(B_0\). A YES stores a genuine feasible objective. By (14), every FAIL threshold exceeds \(\max f-\epsilon_0/2\). When the interval width is at most \(\epsilon_0/2\), the stored rational feasible matrix \(\widetilde\Sigma\) satisfies
\[
             \max f-\epsilon
                   \le f(\widetilde\Sigma)\le\max f.
 \tag{16}
\]
There are \(O(\log(2B_0/\epsilon_0))\) threshold calls. No monotonic behavior of the bounded feasibility routine is assumed inside its gray zone.
For minimization run exactly this construction with \(-A\).
This is additive approximation, not a decision whether a minimum is exactly zero.

## 4. Compressing the acquired optimizer without changing its objective

Let \(F_A\in\mathbb Q^{a\times n}\) be a full row basis for the row space of the symmetric matrix \(A\). It is acquired by rational elimination. There is an exactly computed symmetric matrix
\[
 S=(F_AF_A^{\mathsf T})^{-1}F_A A F_A^{\mathsf T}
                         (F_AF_A^{\mathsf T})^{-1}
 \quad\text{with}\quad A=F_A^{\mathsf T}S F_A.
 \tag{17}
\]
Indeed the ordinary orthogonal projection to this row space fixes \(A\) on both sides. The signs of \(S\) are immaterial.

Apply the public trace-constrained rational covariance theorem to the actual rational matrix \(\widetilde\Sigma\), native rank one, and the \(a\) written readings \(F_A\). It returns a rational PSD \(\widehat\Sigma\) with the same native moment and mean, and
\[
 \widehat\Sigma F_A^{\mathsf T}
       =\widetilde\Sigma F_A^{\mathsf T},\qquad
 \operatorname{rank}\widehat\Sigma
 \le\operatorname{rank}(F_A\widetilde\Sigma F_A^{\mathsf T})
                       +8\max(a,1).
 \tag{18}
\]
Therefore
\[
 \operatorname{tr}(A\widehat\Sigma)
  =\operatorname{tr}(S F_A\widehat\Sigma F_A^{\mathsf T})
  =\operatorname{tr}(A\widetilde\Sigma)
 \tag{19}
\]
exactly. Combining (16)–(19) proves (2)–(3).
The compression theorem preserves full covariance columns, a stronger property than the single objective value needed here. Its arithmetic handles singular reading variance by an exact Schur peel, so no nonsingularity of \(F_A\widetilde\Sigma F_A^{\mathsf T}\) is assumed.

Keeping the mean also preserves the corresponding uncentered quadratic objective and any supplied affine term. Other OLD statistics are not retained merely because the optimization used the OLD native datum. The column equalities in (18) refer to the acquired optimizer \(\widetilde\Sigma\), not necessarily to the original OLD query.

## 5. Cost, confidence, and original-word scope

The feasible-space construction and optimizer cost polynomial bit time in \(n\), all written data and \(\log(2+1/\epsilon)\); their matrix dimension is \(O(n^2)\). This is not the smaller \(O(a^2+n)\)-variable variational formulation available for PSD maximization. The subsequent compression has the public theorem's classical Las Vegas expected polynomial bound with a fixed exponent on original height. Every returned native identity, covariance-column equality and rational PSD property can be checked exactly.

Known expected bounds permit capped repeats with recognized failure and a prescribed confidence budget. The optimization itself is deterministic. A small arithmetic margin is charged by its bit length and does not cause enumeration up to its reciprocal.

When the output is used as a scalar tag covariance, a complete inverse for its affine range has a separately charged cost. On the homogeneous quartic tag source the existing bound is \((NQ)^{O(b+1)}\operatorname{poly}(\beta)\), \(b=\operatorname{rank}\widehat\Sigma\). Hence \(a=O(\log N)\) gives \(b=O(\log N)\) and the same strict quasipolynomial plane-readout regime. For a full ordinary linear source the existing fiber algorithm costs \(2^{O(b)}\) times polynomial written arithmetic. Source membership, original cap, forbidden point and branch restrictions remain in those readers.

After complete plane NO, any distance-grid cut is evaluated on the unchanged OLD query. Equation (19) preserves the chosen signed objective at its acquired optimizer; it does not establish that the next kernel-projector cut is negative at OLD. Neither the signed extension nor PSD minimization supplies a uniform original hit or an amortized bound on refinements.

## 6. Attribution and operative sources

The covariance compression is exactly the already public
[trace-constrained rational covariance theorem](../dyadic-single-row/TRACE_CONSTRAINED_RATIONAL_COVARIANCE_COMPRESSION_ALONG_THE_DYADIC_TOWER.md),
SHA256 705a0582d49a55b77fb61b923875ae11e7d9b232a13ea0117b69d6a523ad0996,
in the dyadic-single-row collection. Its complete source was freshly read for this composition, including the Schur peel, real-tower Gram alignment, singular cases and fixed-height transport. Its underlying [real-dyadic four-square compiler](../original-target-2026-12-05/continuation/FOUR_SQUARE_COMPILER_AUDIT.md) has SHA256 a10ee54e9c132b233d7fc681ebc9fb91bcb5d6e423fa0994441db8999084efb8.

The conditioned rational ellipsoid clock is the standard rounded algorithm of Grötschel–Lovász–Schrijver, [The ellipsoid method and its consequences in combinatorial optimization](https://ir.cwi.nl/pub/10046/10046D.pdf), Lemmas 2.1–2.3 and Theorem 3.1's bit argument. The exact-member/central-cut implementation used here is also developed in the [polynomial-degree edge-separation proof](POLYNOMIAL_DEGREE_RECTANGLE_METRICS_BY_EXACT_EDGE_SEPARATION.md), whose frozen analytical source is 6bbc499cab47d8c0118f5ef69738d81f4960a4134c19073410b3d64247fae242. Here the oracle is simpler because every matrix constraint is rational.

The compression's objective-preservation consequence was already implicit in its covariance-column theorem. The additional written acquisition in this note is the explicit native-class center and equality space, its compact and threshold-ball bounds, and a complete finite-bit optimizer before applying that theorem. No new generic semidefinite optimization or rank-compression principle is claimed. The sharp [PSD-maximization result](QUERY_SPECIFIC_NATIVE_REFACTORIZATIONS_AND_PROJECTION_OPTIMIZATION.md), with reviewed analytical source ba3f0850262cf4c824c6908cc18527559cfaa5891b8b9310e2298d7ec14b3c11, remains a separate stronger rank bound for its stated sign.

All arguments here are analytical. No mathematical program, numerical experiment, test/build, repository edit or Git mutation was performed. Publication provenance: the independently reviewed analytical source is SHA256 f4f071b0bd33324d7debe32dcd8a677da49e3d1757b7f862adbdc397b9972309. Only status, provenance and repository links were changed for this copy.
