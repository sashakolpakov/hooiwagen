# Query-specific native refactorizations and low-rank projection optimization

Alexander Kolpakov — Advent 2026  
Analytical proof note, 11 December 2026.

This note supplies an input-built optimization over scalar native covariance completions. For a written positive-semidefinite ordinary objective of rank \(a\), its optimum can be approached, with a paid polynomial bit clock, by an exact rational native completion of rank at most \(\max(2,a)\). The operation changes the real-square representation of the native moment; it is not restricted to scalar phase rotations of one previously chosen range. A separate rank-one calculation bounds an OLD residual when an explicitly computed objective deficit is small. Neither calculation asserts that every resulting plane has an original point or gives a negative OLD cut.

## 1. Inputs, normalization, and precise output

Let \(K=\mathbb Q(\zeta_{2n})\), \(n\ge2\) dyadic, \(F=K^+\), and \(m=[F:\mathbb Q]=n/2\). Fix representatives of the complex embeddings that send \(i\) to \(i\). Write
\[
 {\cal E}:K\otimes_{\mathbb Q}\mathbb R\longrightarrow
       \bigoplus_{j=1}^{m}\mathbb R^2
 \tag{1}
\]
for the real embedding map, in the written rational field basis. Its matrix and inverse have entries in one explicitly represented real dyadic field. No square root of a matrix is part of this field representation.

The inputs are a rational mean \(v\in K\), a totally positive \(c\in F\), a rational PSD ordinary matrix \(A\), and a positive rational error \(\epsilon\). All their written heights are charged. The optional OLD covariance \(\Sigma\succeq0\) is rational and has native moment \(c\). In embedding coordinates this native condition says exactly
\[
 X={\cal E}\Sigma{\cal E}^{\mathsf T}\succeq0,\qquad
 \operatorname{tr}X_{jj}=c_j=\sigma_j(c),
 \tag{2}
\]
where \(X_{jj}\) is the \(2\)-by-\(2\) diagonal block. Conversely, (2) describes the real relaxation of the native completion problem.

Define
\[
 {\cal O}=\max\{\operatorname{tr}(A\Sigma'):
          \Sigma'\succeq0\text{ real and satisfying (2)}\}.
 \tag{3}
\]
This set is compact: in embedding coordinates its trace is \(\sum_jc_j\). Our output is an exact rational PSD matrix \(\widehat\Sigma\), with native moment exactly \(c\), such that
\[
 \operatorname{rank}_{\mathbb Q}\widehat\Sigma\le\max(2,a),
 \qquad {\cal O}-\epsilon
       \le\operatorname{tr}(A\widehat\Sigma)\le{\cal O},
 \qquad a=\operatorname{rank}A>0.
 \tag{4}
\]
The mean remains \(v\). In particular all scalar native Hermitian quadratics, including any written \(q_\alpha\), retain their OLD values. No other OLD quadratic is asserted preserved.

If \(A=0\), the two-complex-norm completion suffices. If the native moment arose from a PSD OLD covariance and is zero, that covariance is zero and no positive normalization is used. The covariance operation is in the full ambient ordinary space of \(K\). A full rational source chart can be pulled back exactly. A proper ordinary source subspace, mixed physical/tag moments, and positivity of an unchanged joint cross block are not preserved by this theorem. Separate physical moment blocks may simply be left unchanged.

## 2. The exact low-rank variational identity

Rational PSD elimination gives
\[
 A=C_0DC_0^{\mathsf T},
 \qquad D\in\mathbb Q^{a\times a}\text{ positive diagonal},
 \qquad C={\cal E}^{-\mathsf T}C_0.
 \tag{5}
\]
Let \(C_j\) be the two rows of \(C\) at place \(j\). Every real feasible covariance has a factorization \(X=BB^{\mathsf T}\), with block rows \(B_j\), satisfying
\[
 \|B_j\|_F^2=c_j,\qquad
 \operatorname{tr}(A\Sigma')=\|D^{1/2}C^{\mathsf T}B\|_F^2.
 \tag{6}
\]
The square root in (6) is used only to prove an identity. Frobenius duality, with enough zero columns added, gives
\[
 \begin{split}
 \sqrt{\cal O}
 &=\max_{\operatorname{tr}(Z^{\mathsf T}D^{-1}Z)=1}
       \max_{\|B_j\|_F=\sqrt{c_j}}
                 \operatorname{tr}(Z^{\mathsf T}C^{\mathsf T}B)\\
 &=\max_{\substack{M\succeq0\\\operatorname{tr}(D^{-1}M)=1}}
        f(M),\qquad
 f(M)=\sum_{j=1}^{m}
       \sqrt{c_j\,\operatorname{tr}(C_j^{\mathsf T}C_jM)}.
 \end{split}
 \tag{7}
\]
Indeed the blockwise maximum in the first line is
\(\sum_j\sqrt{c_j}\|C_jZ\|_F\). The substitution \(M=ZZ^{\mathsf T}\) loses no matrices: every feasible \(a\)-by-\(a\) PSD matrix has a factor with at most \(a\) columns.

For any such factor \(Z\), choose
\[
 B_j=\sqrt{c_j}\,{C_jZ\over\|C_jZ\|_F}.
 \tag{8}
\]
When the denominator vanishes, choose any \(2\)-by-\(a\) block of the required Frobenius norm. Its contribution to the dual pairing is zero. The constructed covariance has real rank at most \(a\), and its objective square root is at least \(f(M)\). In particular an optimizing \(M\) produces an optimizer of (3). This is a direct factor construction, not a bound from Carathéodory.

The function \(f\) is concave. Its maximization is a convex optimization problem, represented by
\[
 M\succeq0,\quad \operatorname{tr}(D^{-1}M)=1,\quad
 t_j\ge0,\quad
 t_j^2\le c_j\operatorname{tr}(C_j^{\mathsf T}C_jM),
 \qquad \max\sum_jt_j.
 \tag{9}
\]
No sign-changing objective has been silently replaced by its positive part. The theorem concerns a supplied PSD objective. The complementary distance to a fixed \(q_\alpha\)-subspace is minimized by maximizing its PSD in-subspace energy, since total \(q_\alpha\)-energy is fixed.

## 3. A bounded rational optimization clock

We detail why (9) is a finite-bit operation. The usual exact field algorithms handle one ordered real field throughout; different embedding values are known conjugates in that same field. The numerical factor matrices used in (8) are approximated, not adjoined to a growing compositum.

The affine equality in (9) has rational coefficients and can be eliminated rationally. All feasible \(M\) satisfy
\[
 \|M\|_{\rm op}\le\max_iD_{ii}.
 \tag{10}
\]
Compute rational upper bounds on \(c_j\), \(\|C_j\|\), and all objective coordinates. They give a rational enclosing ball and a rational upper bound \(B\ge1+\sqrt{\cal O}\), with polynomial logarithmic height.

The rational matrix \(M_0=D/a\) is positive definite. For each nonzero \(C_j\), the algebraic number
\[
 r_j=c_j\operatorname{tr}(C_j^{\mathsf T}C_jM_0)
 \tag{11}
\]
is strictly positive. Exact field sign and value isolation supplies rational bounds \(0<l_j\le r_j\le u_j\) with polynomial bit length. Choose rational \(0<t_j^0<\sqrt{l_j}/2\). Any zero \(C_j\) can instead be omitted with \(t_j=0\). Thus \((M_0,t^0)\) has an explicitly bounded relative interior ball in the equality space. Its logarithmic radius is polynomial in the input size. All PSD, nonnegative-coordinate and quadratic slacks, and the gradients on the enclosing ball, are explicitly bounded by these data.

For an objective tolerance \(0<\eta<1\), impose in addition
\[
 M\succeq\tau M_0,\qquad
 \tau={\eta\over64B}.
 \tag{12}
\]
Use weight \(\omega=8\tau=\eta/(8B)\) to mix any optimum with \((M_0,t^0)\). The objective loss is at most \(\eta/8\). The mixed matrix exceeds the floor in (12) by at least \((\omega-\tau)M_0\); each coordinate \(t_j\) is at least \(\omega t_j^0\); and convexity bounds each quadratic inequality by at most \(-\omega s_0\), where the explicit rational \(s_0=\min_j3l_j/4>0\) is valid at the baseline. Let \(\ell_0>0\) be a rational eigenvalue lower bound for \(M_0\), \(t_0=\min_jt_j^0\), \(J\ge1\) an upper bound for the affine coordinate-map norms after eliminating the equality, and \(L\ge1\) a gradient bound for the \(g_j\) on the enclosing ball enlarged by one. These are all computed with polynomial bits. Take the enclosing radius with an extra unit margin. A sufficient relative ball radius is
\[
 h=\min\left\{1,\frac{\omega\ell_0}{8J},
            \frac{\omega t_0}{4J},
            \frac{\omega s_0}{4L},
            \frac{\eta}{8(m+1)J}\right\}>0.
 \tag{13}
\]
Indeed the displayed margins survive every coordinate perturbation of norm at most \(h\), and the objective changes by at most \(\eta/8\). Thus every threshold at least \(\eta/2\) below the best value in (9) contains this ball. Its logarithmic radius is polynomial in the written size, \(a,n,\log(1/\eta)\); its center need not be known. The radius is computed from the baseline data, not from an unknown optimizer.

Here is the separation contract. At a rational query, PSD and coordinate tests give rational cuts by exact LDL elimination. For a violated quadratic inequality
\(g_j(M,t)=t_j^2-c_j\operatorname{tr}(C_j^{\mathsf T}C_jM)>0\),
the gradient half-space is valid for its convex sublevel set. Its coefficients and positive violation lie in the one real field. A reciprocal root bound gives a positive rational lower bound on that violation with polynomial bits in the bounded query height. Approximate the cut coefficients rationally and inflate its right side by the enclosing-radius times the coefficient error. Taking twice this error allowance below the violation retains every feasible point and still excludes the query. The central weakening is therefore a valid rational cut. This is the same finite-bit cut conversion proved in Section 11 of the frozen polynomial-degree edge-separation source cited below.

The rounded rational central-cut ellipsoid algorithm, run for the volume clock determined by the outer radius and (13), either returns an exactly feasible rational point or certifies absence of such a ball. Each accepted rational point is checked against (9) and (12) using exact signs in the same field. The rounded centers and normalized cuts have a fixed polynomial bit bound; the clock does not recursively increase their heights. Initialize binary threshold search with the stored baseline objective as its lower endpoint and \(B\) as upper endpoint. The needed gray-zone invariant is one-sided: YES stores an actual feasible objective; every FAIL threshold is greater than the true optimum minus \(\eta/2\). Stopping at interval width \(\eta/2\) returns a feasible \(M,t\) with
\[
 f(M)\ge\sum_jt_j\ge\sqrt{\cal O}-\eta.
 \tag{14}
\]
There are polynomially many calls in the written size and \(\log(1/\eta)\). One may equally use the standard optimization-from-separation implementation with these same explicit radii.

For (8), (12) bounds every nonzero denominator below by
\(\sqrt{\tau\,\operatorname{tr}(C_j^{\mathsf T}C_jM_0)}\).
A Cholesky factor of the rational positive-definite \(M\), these denominators, and the blocks \(B_j\) can therefore be approximated with certified errors at polynomial precision. All the required precision depends polynomially on \(\log(1/\eta)\), not on \(1/\eta\). Taking \(\eta\le\min\{1/4,\epsilon/(8B)\}\) leaves an objective loss at most \(2B\eta\le\epsilon/4\) at this stage.

## 4. Exact native rationalization with few columns

Set \(r=\max(2,a)\) and pad the real factors of Section 2 to \(r\) columns. At each place, flatten its \(2\)-by-\(r\) block to a vector \(b_j^*\in\mathbb R^{2r}\) satisfying
\[
 \|b_j^*\|^2=c_j.
 \tag{15}
\]
The four-square compiler produces \(b_0\in F^{2r}\) with
\(\sum_\ell b_{0,\ell}^2=c\), padding zeros. Its expected cost and output height are polynomial; its exact identity is verified. The relevant operative theorem is the complete real dyadic four-square compiler, not an unpriced existence theorem for rational points on a quadric.

We prove the needed constructive weak approximation. Given the arrays (15) to certified precision and a positive rational relative tolerance \(\kappa<1/8\), we can compute \(b\in F^{2r}\) such that
\[
 \sum_\ell b_\ell^2=c,\qquad
 \|\sigma_j(b)-b_j^*\|\le\kappa\sqrt{c_j}
 \quad\text{for every }j,
 \tag{16}
\]
with bit cost polynomial in all written data, \(n,r\), and \(\log(1/\kappa)\).

For clarity first consider exact real target arrays. At a site where the target is too close to \(\sigma_j(b_0)\), move it a distance at most \(\kappa\sqrt{c_j}/4\) on its sphere so that its distance from \(\sigma_j(b_0)\) is at least \(\kappa\sqrt{c_j}/16\). This can be done in a two-dimensional great circle through the base point: choose a coordinate direction whose orthogonal projection to the base point has norm at least \(1/\sqrt2\), and use a small positive or negative angle. Such a direction exists in dimension \(2r\ge4\). When the target is already separated, leave it fixed. Certified inequalities with overlapping safe thresholds implement the choice without deciding equality of unspecified real numbers. The perturbed targets can be evaluated to any requested precision using square roots and rational arithmetic.

Let \(w_j=\sigma_j(b_0)-b_j^{**}\) for the perturbed target. Then
\[
 \|w_j\|\ge\kappa\sqrt{c_j}/16,\qquad
 \left(I-{2w_jw_j^{\mathsf T}\over w_j^{\mathsf T}w_j}\right)
             \sigma_j(b_0)=b_j^{**}.
 \tag{17}
\]
Simultaneously approximate the \(2r\) arrays \(w_j\) by the embeddings of a single vector \(w\in F^{2r}\). This is an elementary rational interpolation, not a number-field norm search. In the real dyadic basis
\(1,\zeta^k+\zeta^{-k}\), \(1\le k<m\), the conjugate matrix has Gram
\(\operatorname{diag}(m,2m,\ldots,2m)\).
Approximate that matrix and its inverse, apply them to each array, and round the resulting coefficients rationally. All conjugates of the basis elements have magnitude at most two. Coefficient precision polynomial in the required embedding precision and \(m,r\) suffices. The minimum and maximum of the positive \(c_j\), and the four-square output, have polynomial logarithmic height.

Choose the interpolation error small enough that at every site
\[
 \|\sigma_j(w)-w_j\|
       \le {\kappa^2\sqrt{c_j}\over 2^{14}}.
 \tag{18}
\]
The exact field vector \(w\) is nonzero and \(\sum w_\ell^2\) is totally positive. Return the rational field reflection
\[
 b=\left(I-{2ww^{\mathsf T}\over w^{\mathsf T}w}\right)b_0.
 \tag{19}
\]
It preserves the square sum exactly. For vectors \(u,w\) with
\(\|u-w\|\le\|w\|/2\), their rank-one orthogonal projectors differ by at most \(4\|u-w\|/\|w\|\). Thus (17)–(18), together with the small target perturbation, imply (16), with ample margin in the constants. Dividing by \(w^{\mathsf T}w\) costs only polynomial bits: the displayed per-site lower bound has logarithmic size polynomial in the input and \(\log(1/\kappa)\). This also proves the asserted output-height bound.

Pair the first and second halves of \(b\) to obtain \(z_1,\ldots,z_r\in K=F(i)\). Then
\[
 \sum_{\ell=1}^r z_\ell\bar z_\ell=c,\qquad
 \widehat\Sigma=\sum_{\ell=1}^r
       \operatorname{coef}(z_\ell)\operatorname{coef}(z_\ell)^{\mathsf T}.
 \tag{20}
\]
The matrix in (20) is rational PSD of rank at most \(r\), and its native moment is exact. The same embedding approximation makes its objective arbitrarily close to that of the real target factors. Explicitly, use
\[
 |\operatorname{tr}(A(UU^{\mathsf T}-VV^{\mathsf T}))|
 \le \|A\|_{\rm op}\|U-V\|_F(\|U\|_F+\|V\|_F)
 \tag{21}
\]
after applying \({\cal E}^{-1}\). All norms on the right have written rational upper bounds of polynomial logarithmic height. Choosing \(\kappa\) accordingly leaves at most \(\epsilon/2\) additional loss and proves (4). No precision depends on a numerical scan up to a denominator.

## 5. A useful explicit rank-one OLD deficit

There is a closed formula when the canonical objective is \(u u^{\mathsf T}\), with two-coordinate blocks \(u_j\ne0\). This includes every nonzero rational ordinary rank-one objective: a nonzero rational covector is a nonzero field trace functional, so none of its embedding blocks vanishes. Put
\[
 S=\sum_j\sqrt{c_j}\|u_j\|,\quad
 b_j^*=\sqrt{c_j}{u_j\over\|u_j\|},\quad
 \lambda_j={S\|u_j\|\over\sqrt{c_j}},\quad
 \lambda_{\min}=\min_j\lambda_j>0.
 \tag{22}
\]
The real optimum is \(S^2\), attained by the single factor \(b^*\). Let \(D_0=\operatorname{diag}(\lambda_j I_2)\). Weighted Cauchy–Schwarz gives
\[
 D_0-uu^{\mathsf T}\succeq0,\qquad
 \ker(D_0-uu^{\mathsf T})=\mathbb R b^*.
 \tag{23}
\]
Moreover, for every real \(x\),
\[
 x^{\mathsf T}(D_0-uu^{\mathsf T})x
 =\min_t (x-tD_0^{-1}u)^{\mathsf T}D_0
                      (x-tD_0^{-1}u)
 \ge\lambda_{\min}\operatorname{dist}(x,\mathbb Rb^*)^2.
 \tag{24}
\]
Here \(u^{\mathsf T}D_0^{-1}u=1\), so the equality is exact.

For the OLD covariance \(X\) in (2), the left trace in (24) is the nonnegative, computable deficit
\[
 \Delta=S^2-u^{\mathsf T}Xu.
 \tag{25}
\]
Consequently
\[
 \operatorname{tr}(P_{(\mathbb Rb^*)^\perp}X)
          \le\Delta/\lambda_{\min}.
 \tag{26}
\]
All radicals in (22) can be evaluated with rational interval bounds; they need not be represented in their compositum. If \(\Delta=0\) as a mathematical statement, (23) already forces OLD rank at most one. When a numerical inequality is used, certified positive lower bounds for \(\lambda_{\min}\) and upper bounds for \(\Delta\) suffice; no zero test for a sum of radicals is assumed.

Apply Section 4 to the rank-one target padded by a zero second column. The first resulting rational factor can be made arbitrarily close to \(b^*\). Its rational ordinary factor span \(W_{\mathbb Q}\) has dimension at most two; in the embedding-coordinate formula below, write \(W={\cal E}(W_{\mathbb Q})\). A standard one-dimensional projector perturbation bound then gives, for any written \(\xi>0\),
\[
 \operatorname{tr}(P_{W^\perp}X)
       \le\Delta/\lambda_{\min}+\xi\sum_jc_j,
 \tag{27}
\]
using precision polynomial in \(\log(1/\xi)\). To see this directly, ensure the first factor differs from \(b^*\) by at most
\(\xi\|b^*\|/8\), normalize both, and bound their projector difference by \(\xi\). Projection onto all of \(W\) can only lower the residual. Formula (27) is a measured OLD certificate, not a uniform small-deficit assertion.

## 6. Actual planes, cut verification, and scope of progress

For a supplied \(q_\alpha\)-projector objective, construct the new exact rational range \(W=\operatorname{range}\widehat\Sigma\), its metric projector and its OLD complementary price by rational arithmetic. A complete original inverse for \(v+W\) is still required. On the current homogeneous quartic tag source, the published [plane reader](ONE_HOMOGENEOUS_QUARTIC_TAG_AND_SMALL_RESIDUE_ORIGINAL_FIBERS.md) has cost \((NQ)^{O(b+1)}\operatorname{poly}(\beta)\), \(b=\dim W\); strict quasipolynomial time follows when \(b=O(\log N)\), not merely \(O(\log^2N)\). For an original full unary affine source, the ordinary fiber solver has its existing \(2^{O(b)}\) cost. Each false label, original membership, original cap, forbidden word and branch restriction is tested in that reader.

After a complete plane NO, use the actual tag coset or additive source basis to compute the [exact rational quadratic value grid](ACTUAL_SOURCE_VALUE_GRIDS_AND_INVERSE_COVARIANCE_CAP_TESTS.md) of the squared distance to \(v+W\). Its smallest strictly positive level \(\eta_W\) yields a cap-valid distance-minus-\(\eta_W\) cut. Evaluate that cut on the OLD moments. Its validity inherits only the charged completeness confidence of the original reader; its OLD sign is an exact rational test. A replacement-only negative value does not establish OLD separation. If the actual restricted quadratic has zero content, treat its constant value directly.

The optimization theorem guarantees a new search operation across exact native refactorizations. It does not preserve all previous projector prices, force the OLD deficit (25) to be small, or bound the number of later attempts. In particular maximizing in-range mass for a range that already supports a native completion can be trivial. The stated optimization and the explicit deficit test should be used as computed operations, not as a hidden favorable-range supplier.

## 7. Arithmetic sources and confidence

Reviewed analytical source SHA256: ba3f0850262cf4c824c6908cc18527559cfaa5891b8b9310e2298d7ec14b3c11.

The operative four-square source is [FOUR_SQUARE_COMPILER_AUDIT.md](../original-target-2026-12-05/continuation/FOUR_SQUARE_COMPILER_AUDIT.md), SHA256 a10ee54e9c132b233d7fc681ebc9fb91bcb5d6e423fa0994441db8999084efb8. Its full proof, including normalization, tower height and unconditional rational base, was read for this note. Its base algorithm is Pollack–Treviño, Section 4. The [rank-eight predecessor](A_CONTROLLED_FIRST_PROJECTOR_CUT_AT_RATIONAL_COVARIANCE_RANK_EIGHT.md) has frozen analytical source SHA256 8f2154badeb2afa382229f8703398a936c224b7ac57f1ea9b14aae9aa183aed9; this note changes the completion by a chosen objective and does not alter that predecessor.

The bounded rational central-cut implementation and one-field algebraic-to-rational cuts are developed in [POLYNOMIAL_DEGREE_RECTANGLE_METRICS_BY_EXACT_EDGE_SEPARATION.md](POLYNOMIAL_DEGREE_RECTANGLE_METRICS_BY_EXACT_EDGE_SEPARATION.md), frozen analytical source SHA256 6bbc499cab47d8c0118f5ef69738d81f4960a4134c19073410b3d64247fae242, Sections 6–7 and 11. The primary rounded-ellipsoid reference is Grötschel–Lovász–Schrijver, [The ellipsoid method and its consequences in combinatorial optimization](https://ir.cwi.nl/pub/10046/10046D.pdf), Lemmas 2.1–2.3 and the bit argument following Theorem 3.1; these passages were checked again. The present proof supplies the different feasible set, explicit Slater data, eigenfloor and objective conversion needed here; no generic unconditioned optimizer is assumed. Frobenius duality, rational quadric parametrization and separation–optimization are standard ingredients, not claimed new.

All deterministic stages cost polynomially many bit operations in \(n,a\), the full written input length and \(\log(1/\epsilon)\). This includes the source chart, metric, mean, covariance and supplied objective. The only randomized formation primitive is the verified four-square compiler, giving unconditional Las Vegas expected polynomial time. Known expectation bounds yield capped repeats with recognized failure and a prescribed failure probability. Exact native identities, rational PSD and all accepted old-cut inequalities are verified. Original-plane readout costs and confidence remain separate as stated above.

No mathematical program, numerical experiment, test/build, repository edit or Git mutation was used to derive this proof. The frozen analytical source is preserved separately.
