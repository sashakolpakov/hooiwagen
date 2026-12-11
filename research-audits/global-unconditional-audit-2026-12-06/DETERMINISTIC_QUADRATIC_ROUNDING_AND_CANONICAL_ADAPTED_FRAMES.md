# Deterministic quadratic rounding and canonical-adapted compact frames

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. This note develops conditional-expectation rounding, its canonical-flag adaptation, and the complete construction and joint Fourier consequence.

The new operation is deterministic after the already developed short-vector preprocessing. It gives an all-input coefficient frame at index scale \(Q=O_r(n^2/\varepsilon)\), adapted to the entire canonical flag even when its scales have arbitrary binary-height spread. The objective remains the exact original metric. Coupled with several scalar Fourier outputs, this makes a new joint-only determinant-gate range accessible. No useful original-cut probability or shortest-word optimizer is inferred.

## 1. Deterministic rounding in an acquired short span

Let \(b_1,\ldots,b_N\) be ordinarily independent vectors in a rational positive quadratic space, with
\[
\|b_i\|\le C_0s.
\tag{1}
\]
They need not be a basis of the full lattice. Let a real target \(u\) have coefficient vector \(t\) in this basis. Compute rational, for example dyadic, approximations
\[
|t_i-t_i'|\le\frac1{4N}.
\tag{2}
\]
Write \(t_i'=\lfloor t_i'\rfloor+p_i\), \(0\le p_i<1\).

Consider, only as an analysis device, independent random integers \(X_i\) equal to the floor or ceiling, with mean \(t_i'\). For
\(u'=\sum_i t_i'b_i\), independence and zero mean give
\[
\mathbb E\left\|\sum_iX_ib_i-u'\right\|^2
=\sum_i p_i(1-p_i)\|b_i\|^2
\le\frac{NC_0^2s^2}{4}.
\tag{3}
\]
There is a deterministic algorithm attaining this bound.

Suppose the first \(j-1\) coefficients have been fixed, and let
\(v=\sum_{i<j}(X_i-t_i')b_i\).
The two conditional expected final costs are
\[
\|v-p_jb_j\|^2+\sum_{i>j}p_i(1-p_i)\|b_i\|^2
\]
and
\[
\|v+(1-p_j)b_j\|^2+\sum_{i>j}p_i(1-p_i)\|b_i\|^2.
\tag{4}
\]
Their weighted mean is the current conditional expected cost. Choose the smaller, breaking an exact tie in a fixed order. If \(p_j=0\), there is only one choice. All comparisons in (4) are exact rational comparisons in the original Gram. Inner-product updates require \(O(N^2)\) rational arithmetic operations for the whole target.

For the resulting lattice word \(F=\sum_iX_ib_i\), (2) and the triangle inequality imply
\[
\|u-u'\|\le C_0s/4,
\]
and hence
\[
\|F-u\|\le
\left(\frac12\sqrt N+\frac14\right)C_0s
\le\frac34\sqrt N\,C_0s.
\tag{5}
\]
No random rounding, high-probability branch, integer-factorization algorithm, true lattice basis or closest-vector algorithm is used. The only target approximation is (2), made before the exact rational conditional-expectation choices.

## 2. The proved preprocessing contract

Let \(L\) be a written marked module of native rank \(r\), ring degree \(n\), and ordinary rank \(N_0=rn\). Here \(n\ge2\) is dyadic, \(K=\mathbf Q(\zeta_{2n})\), and \(R=\mathbf Z[\zeta_{2n}]\). The degree-one case is outside the stated scope. The mark is an isometry of the given rational positive Gram.

Use the developed canonical-filtration algorithm to acquire the full chain
\[
0=L_0\subset L_1\subset\cdots\subset L_t=L.
\tag{6}
\]
It is saturated, isometry invariant, and therefore \(R\)-stable. Let
\[
k_j=\operatorname{rk}_R(L_j/L_{j-1}),\qquad
N_j=n\sum_{i\le j}k_i,\qquad
s_j=\operatorname{covol}(L_j/L_{j-1})^{1/(nk_j)}.
\tag{7}
\]
Quotients use the original orthogonal quotient metric. The scales are nondecreasing, and
\[
\prod_{j=1}^t s_j^{nk_j}=\operatorname{covol}(L).
\tag{8}
\]
The powers \(s_j^{2nk_j}\) are positive rationals obtained from exact Gram determinants. Their logarithmic magnitudes have polynomial original bit length; the numbers themselves need not have polynomial numerical size.

Chapter 35, Section 8, applied to each \(L_j\), supplies \(N_j\) ordinarily independent original words
\[
b_{j,1},\ldots,b_{j,N_j}\in L_j,\qquad
\|b_{j,i}\|\le2000N_j s_j.
\tag{9}
\]
The actual stated bound there is at most \(1200N_j s_j\); we keep the established safe constant \(2000\). The largest canonical scale of \(L_j\) is exactly \(s_j\), so this invocation does not pay the ratio \(s_j/s_1\). It uses the last-scale construction, not the successive-minimum inequality as a substitute.

There are at most \(r\) such calls. Membership, norm and independence are verified. Each call has a bounded clock and recognized failure; repeating within a specified finite clock makes their total failure probability at most any supplied \(\eta>0\). Every completed output is sound. At fixed \(r\), the cost is
\[
2^{O_r(\log^2(2n))}
\operatorname{poly}(B_{\rm in},\log(1/\eta)),
\tag{10}
\]
with an absolute polynomial exponent on original written height. This is the only quantum preprocessing used below.

## 3. Physical target blocks without a field compositum

The mark gives a \(K\)-structure on \(L\otimes\mathbf Q\). Its rational invariant Gram corresponds to a positive Hermitian \(K\)-valued form. One reconstructs that form from its traces against the powers of \(\zeta\); this is rational linear algebra in the degree-\(n\) field.

Let \(W_j\) be the Hermitian orthogonal complement of \(K L_{j-1}\) in \(K L_j\). It is a \(K\)-subspace of dimension \(k_j\), computable by field linear algebra. At each complex embedding choose an orthonormal basis of each \(W_j\), using conjugate bases at conjugate embeddings. The collection specifies a physical orthonormal frame with \(r\) columns. Matrix square roots or Cholesky inverses at the embeddings are only numerical tools for defining targets; their entries need not lie in \(K\).

For a positive rational scale \(D\), multiply every column in block \(j\) by \(Ds_j\). Denote these target vectors by \(u_{j,\ell}\). They lie in the real span of \(L_j\), and hence have real coordinates in the independent list (9). Approximate those coordinates to (2), with \(N=N_j\), and apply the deterministic rounding of Section 1. The resulting
\[
F_{j,\ell}\in L_j
\tag{11}
\]
are actual original words.

At a fixed embedding, a vector's local Hermitian norm is at most \(\sqrt n\) times its global normalized-trace norm. Therefore (5) and (9) give
\[
\|(F_{j,\ell}-u_{j,\ell})_\sigma\|
\le1500\sqrt n\,N_j^{3/2}s_j.
\tag{12}
\]
Let \(S\) be the diagonal \(r\times r\) matrix with \(s_j\) repeated \(k_j\) times. In the physical orthonormal target frame write
\[
F_\sigma=(D I+E_\sigma S^{-1})S.
\tag{13}
\]
Combining (12) over all \(r\) columns gives
\[
\|E_\sigma S^{-1}\|_{\rm op}
\le
\left(\sum_j k_j\,1500^2 nN_j^3\right)^{1/2}
\le1500N_0^2.
\tag{14}
\]
The last inequality uses \(N_j\le N_0\) and \(rn=N_0\). Crucially, every column is divided by its own canonical scale. No ratio of distinct \(s_j\)'s occurs.

Choose rational \(0<\varepsilon\le1/4\) and an integer
\[
D\ge\frac{3000N_0^2}{\varepsilon}.
\tag{15}
\]
Then the normalized operator error in (13) is at most \(\varepsilon D/2\). In particular \(F\) is an invertible \(K\)-linear map, \(FR^r\subset L\), and the following looser inequalities hold at every embedding and hence globally:
\[
(1-\varepsilon)D\|Sx\|_0
\le\|Fx\|_L
\le(1+\varepsilon)D\|Sx\|_0.
\tag{16}
\]
This is a canonical-adapted frame, not an assertion that the original metric is nearly a scalar multiple of the unweighted coefficient metric.

## 4. Binary precision and certification

All target computations take place in written original coordinates. A nonzero rational determinant of an independent coordinate matrix, its adjugate, and a denominator-cleared positive Gram bound its inverse and its positive eigenvalues by exponentials of polynomials in the written input. The same bounds apply to the computed canonical subspaces and quotient Grams, whose heights are already paid by Chapter 31.

Consequently certified embedding approximations, positive real roots for \(s_j\), and fixed-size matrix calculations can achieve the absolute coefficient accuracy \(1/(4N_j)\) with polynomially many bits. No exact algebraic compositum or exact field square root is constructed. Integer parts of target coefficients may be numerically large, but their binary lengths are polynomial in the source height and \(\log D\).

For explicit certification one may work with the normalized Gram matrices of \(F_\sigma S^{-1}/D\). The proven singular-value interval is
\([1-\varepsilon/2,1+\varepsilon/2]\), strictly inside the desired interval
\([1-\varepsilon,1+\varepsilon]\).
Use rational interval enclosures with operator error at most \(\varepsilon/16\), then verify the resulting rational Loewner inequalities with the outer interval. The positive margin makes a fixed polynomial precision sufficient. One never refines indefinitely to decide an exact boundary equality.

The target-coordinate enclosures and the original rational comparisons in (4) already prove correctness of the output. The additional Gram enclosure is a checkable certificate, not a rejection step depending on an unknown first word. Conditional on successful preprocessing, this rounding construction is deterministic and succeeds for every input.

The whole classical postprocessing cost is polynomial in
\[
B_{\rm in},\ n,\ r,\ \log D,\ \log(1/\varepsilon).
\tag{17}
\]
It includes all \(r\) rounded columns, exact coordinate changes, HNF and the finite-precision certificates. There is no enumeration to the numerical index below.

## 5. Exact determinant cancellation and the original first shell

Define the actual free-frame overmodule
\[
V=F^{-1}L\supset R^r,\qquad
q=[L:FR^r]=[V:R^r],\qquad Q=q^{1/N_0}.
\tag{18}
\]
An ordinary HNF computes \(V\), the full finite abelian quotient and its index. The physical volume of the ideal target frame is
\[
D^{N_0}\prod_js_j^{nk_j}
=D^{N_0}\operatorname{covol}(L)
\]
by (8). Taking determinants of (13) therefore gives
\[
(1-\varepsilon)D\le Q\le(1+\varepsilon)D.
\tag{19}
\]
The entire spread of the canonical polygon cancels exactly from this index estimate.

The first prefix \(L_1\) has ordinary dimension \(N_1=nk_1\) and covolume \(s_1^{N_1}\). The elementary Hermite bound yields
\[
\mu(L)\le\mu(L_1)\le N_1s_1^2.
\tag{20}
\]
Since \(S\ge s_1 I\), every original shortest word \(w\), with \(x=F^{-1}w\), satisfies
\[
q_0(x)\le
U:=\frac{N_1}{(1-\varepsilon)^2D^2}
\le\frac{N_0}{(1-\varepsilon)^2D^2}.
\tag{21}
\]
This is simultaneous for all original firsts, including ties. At the scale (15), \(U<1/4\); thus every first is centered in the coefficient torus and has a nonzero class modulo \(R^r\).

The exact objective is
\[
q_{\rm orig}(x)=q_L(Fx).
\tag{22}
\]
Membership, comparison and ties use this exact rational Gram. Minimizing \(q_0\) has not been substituted for minimizing (22). No cyclicity, parity, factorization, local unit condition or minimum-bearing quotient label is supplied.

Taking \(D=\lceil3000N_0^2/\varepsilon\rceil\), or a fixed polynomial enlargement as below, for fixed \(r\) and polynomial numerical \(\varepsilon^{-1}\), (19) implies
\[
\log q=O_r(n\log n).
\tag{23}
\]
For arbitrary binary-written accuracy at the minimal scale, add \(O_r(n\log(1/\varepsilon))\). More generally, \(\log q=O(N_0\log(2D))\). This index bound is independent of the original metric's potentially enormous numerical spread.

## 6. Unary specialization and relation to earlier safe scales

For a unary input \(I\), the canonical flag has only its full \(K\)-line. Put
\(s=\operatorname{covol}(I)^{1/n}\).
Chapter 35 supplies \(n\) independent words of length at most \(2000ns\). Formula (5) gives global error at most \(1500n^{3/2}s\), and hence local error at most \(1500n^2s\). Thus
\[
D\ge3000n^2/\varepsilon
\tag{24}
\]
gives a nearly flat scalar \(F\in I\), with
\(Q=N((F)I^{-1})^{1/n}\) in the interval (19).

This replaces the larger deterministic triangle bound by conditional expectation in the original quadratic metric. It makes no claim that the cofactor is cyclic, coprime to its conjugate, or principal in any prescribed chart. Earlier constructions with larger scales remain valid.

A bounded-spread prefix with arbitrary short-list constant \(C_0\) also benefits directly from (5): its local frame error is at most \((3/4)NC_0s\), so \(D\ge(3/2)NC_0/\varepsilon\) suffices. The canonical-adapted construction above is stronger because it uses the last-scale lists on all prefixes and avoids paying a global spread parameter.

## 7. Several scalar outputs: the exact general-rank gate

This section uses only a frame (18)--(21), the actual finite-abelian Fourier law and the already proved arbitrary-rational-phase weak tail. It is a joint tag-section acquisition theorem, not an original optimization theorem.

For a fixed original first \(x\), take \(m\) scalar Fourier outputs with known phase rows, possibly common phases, and write their rows as
\(a_j\in K^r\). The actual tags are
\[
y_j=[a_j\cdot x]_R.
\]
Their joint distribution may be analyzed conditionally on the phase labels; no independence is required for the following norm bound. Since
\(\|x\|_1\le\sqrt{rnU}\), the one-reading weak tail and truncated-square integration give
\[
\Pr\left(\sum_jq_0(y_j)>B\right)\le\beta,
\qquad
B=\frac{64m^2r n^3U}{\beta^2}.
\tag{25}
\]
For differences of two common-phase outputs, the corresponding safe constant is \(256\).

Form the actual lattice
\[
\Gamma_{\boldsymbol a}
=\{(u,v_1,\ldots,v_m):
u\in V,\ v_j-a_j\cdot u\in R\}.
\tag{26}
\]
It is a determinant-one shear of \(V\oplus R^m\). Give it the invariant metric
\[
q_0(u)+\rho\sum_jq_0(v_j).
\]
Its squared normalized determinant is exactly
\[
g(\Gamma)=
\left(\rho^mQ^{-2r}\right)^{1/(r+m)}.
\tag{27}
\]
On (25), its actual tag has cost at most \(U+\rho B\). The optimal common weight is
\[
\rho=\frac{mU}{rB},\qquad E=\frac{r+m}{r}U.
\]
Thus a sufficient strict gate for a proper native canonical prefix retaining the tag is
\[
A_{r,m}U^rB^m<Q^{-2r},
\qquad
A_{r,m}=\frac{(r+m)^{r+m}}{r^r m^m}.
\tag{28}
\]
The gate is exactly checked after raising to the \(n\)-th power. It gives rank at most \(r+m-1\), not automatically at most \(r\), and does not imply a proper original projection.

The actual finite sampler error and the recognized canonical-preparation failure are added to \(\beta\). All these allowances may be fixed small constants. The event concerns each fixed original first; no simultaneous capture of every first is asserted.

For externally supplied phases, the polynomial factors in (31)--(32) include the written phase-row lengths and all supplied retention and finite-accuracy lengths in addition to \(B_{\rm in}\). The all-input application may use \(\gamma_j=0\), or the already acquired polynomial-height phase bank, so these lengths are polynomial in the original input and the chosen accuracy parameters. An arbitrary-height supplied phase is not charged solely by the original Gram height.

## 8. An all-input joint-only scale in strict quasipolynomial time

From (19)--(21),
\[
U\le c\,n/Q^2,\qquad
c=r\left(\frac{1+\varepsilon}{1-\varepsilon}\right)^2.
\tag{29}
\]
Substituting (25) into (28), a sufficient condition is
\[
Q>
\frac{8m\sqrt r}{\beta}\,
A_{r,m}^{1/(2m)}
c^{(r+m)/(2m)}
n^{\,2+r/(2m)}.
\tag{30}
\]
All constants are written and the equivalent integer-power inequality is used for construction and verification.

With fixed positive \(\varepsilon,\beta\), for any fixed native rank \(r\) and any fixed \(\delta>0\), choose a fixed integer
\(m\ge r/(2\delta)\).
Increase the deterministic scale \(D\) in (15) to a sufficiently large explicit constant times \(n^{2+\delta}\). Equations (19) and (30) then pass for every original input. No numerical real power is needed: choose \(D\) by the integer-power inequality underlying (30), whose exponent \(2+r/(2m)\) is at most \(2+\delta\).

The output is a proper native tag section of the actual joint lattice, with probability at least \(1-\beta\) minus the stated implementation allowances for each fixed original first. The native rank \(r+m\) remains fixed. The total cost is therefore
\[
2^{O_{r,m}(\log^2(2n))}
\operatorname{poly}(B_{\rm in},\log(1/\eta)),
\tag{31}
\]
with fixed original-height exponent. This is a new accessible parameter range for the already proved forward construction, not a new useful-rate theorem.

Taking \(m=\lceil\log(2n)\rceil\), the explicit factors in (30) give \(Q=n^2\operatorname{polylog}(n)\) for fixed \(r,\beta,\varepsilon\). The exact canonical algorithm then has its growing native-rank cost
\[
2^{O(\log^8(2n))}\operatorname{poly}(B_{\rm in}),
\tag{32}
\]
rather than the strict fixed-rank bound.

A field-linear tag section may project to the entire original source. In the unary case, if all individual neutral sections capture the same word, any captured joint linear section does exactly that. The shared-word neutral-stack theorem remains in force. The present construction instead reaches a regime where a joint determinant gate can pass without a passing individual gate. No lower bound for useful original progress is currently proved in that regime.

## 9. Dependencies and precise remaining task

The operative preprocessing is [Chapter 31](../../manuscript/advent-2026-working/EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) and [Chapter 35](../../manuscript/advent-2026-working/MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md), especially its Section 8 last-scale construction. Both are fully developed algorithms with original-height clocks, not additional oracles.

The finite-abelian scalar Fourier construction is the [fixed-rank scalar Fourier proof](DETERMINISTIC_FIXED_RANK_FRAMES_AND_SCALAR_FOURIER_EQUATIONS.md). Its larger safe frame can be replaced by Sections 1--5 because the exact finite quotient, original cap and objective contracts are all preserved.

The direct joint quantile and scoped neutral theorem are proved in the [stacked-output companion](STACKED_SCALAR_FOURIER_OUTPUTS_AND_SHARED_WORD_NEUTRALITY.md).

What remains is an input-dependent operation that converts the retained joint tag section into useful original progress with a paid probability or deterministic certificate. Neither conditional-expectation rounding nor the improved determinant gate supplies that operation.
