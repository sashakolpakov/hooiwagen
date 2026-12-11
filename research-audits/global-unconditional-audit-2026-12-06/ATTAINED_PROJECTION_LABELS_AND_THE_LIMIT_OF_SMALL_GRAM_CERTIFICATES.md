# Attained small-projection witnesses below an optimal original incumbent

Alexander Kolpakov — Advent 2026

Analytical research audit, 11 December 2026.

This note proves a limitation of the tensor-minor certificate. Its projection argument and value-grid refinement received independent full reviews. It is a theorem about that relaxation, not about the tensor-space search or a method which pays the integral affine-lift defect. All norms and duals use the original physical metric.

## 1. A projected polynomial cannot avoid every small attained label

Let \(L\) be a full Euclidean lattice of ordinary dimension \(D\), and set
\[
 \delta=\lambda_1(L^\#)>0.
 \tag{1}
\]
Let \(V\) have dimension \(k\ge1\), and require its orthogonal complement \(V^\perp\) to be rational with respect to \(L\). Equivalently, \(V\) is spanned over \(\mathbb R\) by vectors of \(L^\#\). Then \(M=\operatorname{pr}_V L\), with its inherited metric, is a lattice, and
\[
 M^\#=L^\#\cap V,\qquad \lambda_1(M^\#)\ge\delta.
 \tag{2}
\]
Indeed a vector of \(V\) pairs integrally with every projected lattice vector exactly when it pairs integrally with every vector of \(L\). This also identifies the metric without a determinant normalization change.

Euclidean transference gives
\[
 \lambda_k(M)\lambda_1(M^\#)\le k.
 \tag{3}
\]
Thus \(M\) contains \(k\) linearly independent vectors \(z_i\), each of length at most \(k/\delta\). They need not form an integral basis. The import is Banaszczyk, *New bounds in some transference theorems in the geometry of numbers*, Theorem 2.1, [DOI](https://doi.org/10.1007/BF01445125); the same first/last-minimum bound is already operative in [TIGHT_ORBIT_READINGS.md](../../TIGHT_ORBIT_READINGS.md). The original theorem is reproduced in the [article transcription](https://paperzz.com/doc/7332762/new-bounds-in-some-transference-theorems-in-the-geometry-of).

Let \(P\) be a nonzero polynomial on \(V\), over any characteristic-zero coefficient extension, of total degree at most \(d\ge1\). In the coordinates \(z_i\), the integer simplex
\[
 \mathcal A_{k,d}=\{a\in\mathbb Z_{\ge0}^k:\ \sum_i a_i\le d\}
 \tag{4}
\]
is unisolvent for degree-\(d\) polynomials. Use the basis \(\prod_i\binom{X_i}{b_i}\), \(\sum b_i\le d\), and order indices by total degree. Evaluation at \(a\) vanishes unless \(b\le a\) coordinatewise. Inside a fixed total degree that condition forces \(b=a\), with diagonal value one. The square evaluation matrix is triangular with unit diagonal.

Consequently some simplex point gives
\[
 z=\sum_i a_i z_i\in M,\qquad P(z)\ne0,\qquad
 \|z\|^2\le \frac{d^2k^2}{\delta^2}.
 \tag{5}
\]
The total coefficient sum is at most \(d\); a rectangular interpolation grid would lose an unnecessary factor \(k\). This is an attained projected point. It does not bound the norm of an integral original lift.

## 2. The actual joint tensor-minor certificate

Fix \(h\ge1\) verified score charts on the same original source, with a common nonzero incumbent \(0<B\le U\). In each chart select one three-by-three field-valued flattening minor which is a nonzero polynomial on the original rational word space. Stack all its ordinary coefficient rows, together with any integral guard readings, in \(C\). Define
\[
 k=\operatorname{rank}_{\mathbb Q}C,\qquad
 V=\operatorname{span}_{\mathbb R}\{G^{-1}c^t:c\text{ is a row of }C\}.
 \tag{6}
\]
The original rational Gram makes \(V\) rational. The row map identifies \(V\) with the real image of \(C\). If \(z=\operatorname{pr}_V x\), then \(Cz=Cx\), and the minimum real original grade of that label is \(\|z\|^2\).

The standard dyadic coefficient fields lie in one largest such field. The selected minors have a product \(P\) over that field. Each factor is nonzero on the original space and factors through \(V\); since a polynomial ring over a field is an integral domain,
\[
 P\ne0,\qquad \deg P\le3h.
 \tag{7}
\]
No field norm is used, so the degree is not multiplied by the coefficient-field degrees. Formula (5) supplies an attained label \(y\in CL\) with every selected minor nonzero and
\[
 m(y)\le\frac{9h^2k^2}{\delta^2}.
 \tag{8}
\]
Therefore the strict joint certificate must fail whenever
\[
 B\delta^2>9h^2k^2.
 \tag{9}
\]

The certified coordinate box does not discard this witness. Every stacked row \(c\), including every guard, has a checked bound \(U\,cG^{-1}c^t\le Q_c^2\). The minimum real lift satisfies
\[
 |y_c|\le\sqrt{m(y)}\,\|c\|_*\le\sqrt U\,\|c\|_*\le Q_c.
 \tag{10}
\]
Attainment makes the label integral, hence it lies in the enumerated integer box. Its image-membership test also passes. The bad label therefore occurs in the actual finite source enumeration, not just in an independently assembled product of local images.

The conclusion is uniform over source-dependent and Gram-adaptive chart and guard choices. Adding guards can help by increasing \(k\), but (9) uses that enlarged actual rank. A single tuple with this witness is enough to reject the joint test.

## 3. Nonzero minors and padding

The premise that a selected minor is a nonzero original polynomial can be checked by expanding its coefficients. It is also automatic for sufficiently large injective packed charts.

For one chart let \(f\) be its field degree, \(2^t\) its padded tensor length and \(A\) its rational source image, of ordinary dimension \(D\). Then
\[
 \dim_F\langle A\rangle_F\ge D/f.
 \tag{11}
\]
If every flattening minor vanished on the original rational source, it would vanish on this whole field-linear span: parametrize the rational image by a rational basis; a polynomial zero at every rational parameter tuple is identically zero, and hence vanishes at all \(F\)-valued tuples.

The all-minors theorem would put \(\langle A\rangle_F\) in the affine cone of the second Segre secant, whose dimension is at most \(2t+2\). Thus
\[
 D/f>2t+2\quad\Longrightarrow\quad
 \text{some minor is nonzero on the actual source}.
 \tag{12}
\]
The dimension bound follows from the two-endpoint parametrization and taking its closure; no generic unknown original word is selected. This argument includes zero padding. A chart with no minors, or a genuinely small image, is not included unless its nonzero-minor premise holds. For \(f=O(\log D)\) and \(t=O(\log D)\), (12) holds for all sufficiently large \(D\).

## 4. High-minimum self-dual sources

Write \(\mu=\lambda_1(L)^2\). If \(L\) is isometric to its physical dual, then \(\delta^2=\mu\). Every feasible nonzero incumbent has \(B\ge\mu\), so the strict test necessarily fails if
\[
 \mu>3hk.
 \tag{13}
\]
For the public construction,
\[
 k\le9\sum_i f_i+s,
 \tag{14}
\]
where \(s\) counts guards. Hence any source with \(\mu=\Omega(D)\) defeats all such banks with polylogarithmic \(h,k\), for sufficiently large \(D\) and nonzero minors as above. This includes the logarithmic row budgets of the strict-clock certificate.

The statement remains true at \(B=\mu\): an already correct answer can fail the certificate. It does not construct a new high-minimum marked family. More generally the invariant sufficient condition is \(\mu\lambda_1(L^\#)^2>9h^2k^2\). For a lattice isodual up to scaling, this is \(\mu/g(L)>3hk\), since \(\lambda_1(L^\#)^2=\mu/g(L)^2\).

## 5. Exact affine value-grid rounding

Assume further that the bilinear form is integral on \(L\), that \(L=L^\#\), and that \(k<D/2\). For an attained label choose an actual lift \(x_0\), and put \(K=L\cap\ker C\). This primitive lattice has rank \(D-k>D/2\). Define the positive integer content
\[
 g_y=\gcd\{q(x_0+u)-q(x_0):u\in K\}.
 \tag{15}
\]
It is positive because \(K\ne0\) and \(q\) is positive. Second differences imply \(g_y\mid2\langle u,v\rangle\) for all \(u,v\in K\). If an odd prime divided \(g_y\), reduction of \(K\) modulo that prime would be totally isotropic. If \(4\mid g_y\), the same holds modulo two. Primitivity preserves its dimension \(D-k\) on reduction, and unimodularity makes the reduced pairing nondegenerate. A totally isotropic subspace lies in its orthogonal complement and has dimension at most \(D/2\), a contradiction. Therefore \(g_y\) is one or two.

Rounding \(m(y)\) upward to the actual affine quadratic value grid \(q(x_0)+g_y\mathbb Z\) raises it by less than two. The witness in (8) still defeats this strengthened test whenever
\[
 B>\frac{9h^2k^2}{\mu}+2.
 \tag{16}
\]
This is only the exact value-grid relaxation. Its arithmetic progression can contain values not actually attained by the fiber. It does not pay the affine integral closest-vector defect. [The exact lift and grid note](ACTUAL_PROJECTION_FIBERS_VALUE_GRIDS_AND_NATIVE_AGGREGATION.md) gives the exact acquisition interface; the present isotropic-subspace argument establishes the narrow grid-size assertion directly.

## 6. Scope and charges

The public certificate is correct and has useful passing examples. The result here rules out an all-input passage deduction from these small Gram projections alone, even with Gram-adaptive charts and guards. It supplies attained bad labels in the exact counted box, while keeping their real minima distinct from the cost of actual integral lifts.

The proof does not require acquisition of unknown firsts, successive minima or the proof-only vectors \(z_i\). The existing certificate enumerates the witness within its own finite clock. No new efficient algorithm for extracting these transference vectors is asserted. No lower bound is claimed for methods using exact affine lifts, additional arithmetic predicates, or other terminals.

The operative public source is [CERTIFYING_TENSOR_SEARCH_FROM_SMALL_PROJECTIONS_OF_THE_ORIGINAL_GRAM.md](../dyadic-single-row/CERTIFYING_TENSOR_SEARCH_FROM_SMALL_PROJECTIONS_OF_THE_ORIGINAL_GRAM.md), reviewed SHA256 cced1463cab9dc9ad7ee86f9bcb34a04935bf63aa099b27c8f34ed4e2d00d831. Its all-minors and height-search predecessor is b22b00578733ce755c1978e97fb98858a976291267f09df92d19f9e55588a989. The reviewed source snapshots remain unchanged. All derivations are analytical; no mathematical programs, numerical tests or builds were run.

## Review record

The reviewed analytical snapshot has SHA256 `87770e4cf6174a2c8858dc2c619f516fa68b187d24d41150f9db38ebe7e74c9e`. This copy adds publication formatting and local source links without changing the mathematical statements or proofs.
