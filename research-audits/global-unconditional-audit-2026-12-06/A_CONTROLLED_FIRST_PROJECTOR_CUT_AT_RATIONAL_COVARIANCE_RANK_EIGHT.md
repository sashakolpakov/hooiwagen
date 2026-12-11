# A controlled first projector cut at rational covariance rank eight

Alexander Kolpakov — Advent 2026  
Analytical research note, 11 December 2026.

This copy preserves the independently reviewed analytical source, SHA256 8f2154badeb2afa382229f8703398a936c224b7ac57f1ea9b14aae9aa183aed9, with only publication-status, provenance and repository-relative-link changes.

For a unary native moment, a deliberately chosen first completion has ordinary rank at most four. Its imaginary rotation supplies a second completion that brackets the OLD value of its full orthogonal kernel-projector quadratic. An exact rational mixture retains this scalar cut value at rank at most eight, with a paid polynomial bit clock. The next range may already be invariant under multiplication by \(i\); no iterative supplier is asserted.

## 1. Scalar tag data and the actual source

Let \(K=\mathbb Q(\zeta_{2n})\), \(n\ge2\) dyadic, \(F=K^+\), and \(i=\zeta_{2n}^{n/2}\). A scalar tag \(Y\) has OLD rational mean \(v\in K\) and full rational ordinary covariance \(\Sigma\succeq0\) in the power basis. It need not be the original word or a linear function of it. Its field-valued centered native moment is
\[
 c=\ell((Y-v)\overline{(Y-v)})\in F.
 \tag{1}
\]
Choose any written totally positive \(\alpha\in F\), and set
\[
 q_\alpha(z)=\operatorname{av}(\alpha z\bar z),
 \qquad E=\operatorname{av}(\alpha c).
 \tag{2}
\]
The supplied mean may be nonzero or nonintegral. The replacement below keeps it exactly.

The covariance operation is on the full ambient ordinary space of \(K\). It does not claim that its factors lie in the actual tag image. If physical original moments are carried in a separate block, leave that entire block unchanged. Here these are separate moment blocks: preservation of mixed physical/tag moments, or positivity of a joint covariance with an unchanged cross block, is not asserted. In the special original unary application \(Y=a_0+Bx\), with a full rational source chart \(B:\mathbb Q^n\to K\), pull every covariance back by \(B^{-1}\); this is an exact rational change of coordinates, not an enlargement of the original integer lattice.

For any subsequent word-or-cut use, specify the actual original cap and a complete inverse for the affine tag plane that will be constructed. Original membership, objective, forbidden-word and branch restrictions remain part of that inverse. Formation of the covariance alone does not supply this reader.

Rational PSD factorization writes \(c\) as a sum of positive rational multiples of field norms. Thus either \(c=0\) and \(\Sigma=0\), or \(c\) is totally positive and \(E>0\). In the zero case the mean is the only covariance-support tag point: no division by \(E\) is made, and any original readout uses the separately paid point inverse.

## 2. Two paid native completions

The primary operative arithmetic source is [Constructing four squares in the real dyadic tower](../original-target-2026-12-05/continuation/FOUR_SQUARE_COMPILER_AUDIT.md), SHA256 a10ee54e9c132b233d7fc681ebc9fb91bcb5d6e423fa0994441db8999084efb8. Its compiler theorem gives, for every written totally positive \(c\in F\),
\[
 c=b_1^2+b_2^2+b_3^2+b_4^2,\qquad b_j\in F,
 \tag{3}
\]
in unconditional classical Las Vegas polynomial bit time, charging the field degree and original height. It gives polynomial output height, exact verification and known expected bounds. Its base over \(\mathbb Q\) is the unconditional four-square algorithm of Pollack--Treviño, Section 4, with tower normalization and denominator costs proved in the cited compiler. The entire compiler source was freshly read for this use; no execution of its historical examples is required.

Let \(u_j\in\mathbb Q^n\) be the power-coordinate column of \(b_j\), and acquire a basis of
\[
 V=\operatorname{span}_{\mathbb Q}\{b_1,\ldots,b_4\}\subset F,
 \qquad \Sigma_R=\sum_j u_ju_j^{\mathsf T}.
 \tag{4}
\]
Then \(\Sigma_R\) has rank \(t=\dim V\le4\) and native covariance exactly \(c\). The same mean \(v\) is used. In particular every scalar native Hermitian quadratic has the same OLD expectation, since both its centered contribution and the mean contribution agree.

Multiplication by \(i\) has a rational matrix \(J_i\). Put
\[
 \Sigma_I=J_i\Sigma_RJ_i^{\mathsf T}.
 \tag{5}
\]
It has the same rank, mean and native covariance. For \(z,w\in F\),
\[
 \langle z,iw\rangle_\alpha=0,
 \tag{6}
\]
because conjugation fixes \(\alpha,z,w\), negates \(i\), and the trace of this purely imaginary product is zero. Hence \(V\perp iV\) in the metric \(q_\alpha\).

## 3. The OLD projector value is exactly bracketed

Let \(G_\alpha\) be the rational power-coordinate Gram of \(q_\alpha\), and let \(C\) be any full column basis of \(V\). Compute the actual metric projector and its complementary quadratic:
\[
 P=C(C^{\mathsf T}G_\alpha C)^{-1}C^{\mathsf T}G_\alpha,\qquad
 Q=(I-P)^{\mathsf T}G_\alpha(I-P).
 \tag{7}
\]
The inverse has size at most four. The matrix \(Q\) is rational PSD and \(0\le Q\le G_\alpha\). Define
\[
 \psi(Y)=(Y-v)^{\mathsf T}Q(Y-v),\qquad
 \tau=\ell_{\rm OLD}(\psi)=\operatorname{tr}(Q\Sigma).
 \tag{8}
\]
Since \(\operatorname{tr}(G_\alpha\Sigma)=E\), one has \(0\le\tau\le E\). At the real completion the expectation of \(\psi\) is zero. At the imaginary completion it is \(E\), because its whole centered range \(iV\) is perpendicular to \(V\).

The exact rational coefficient \(\theta=\tau/E\) therefore lies in \([0,1]\). Return
\[
 \widehat\Sigma=(1-\theta)\Sigma_R+\theta\Sigma_I.
 \tag{9}
\]
This is rational PSD, has rank at most \(2t\le8\), and has the original mean, the same native covariance \(c\), and
\[
 \ell_{\widehat\Sigma}(\psi)=\tau
       =\ell_{\rm OLD}(\psi).
 \tag{10}
\]
Thus every affine combination of affine tag readings, native Hermitian tag quadratics and this projector quadratic has its OLD value preserved. In an original unary marked metric, this includes the original energy; for a nonlinear tag with a split physical block, that block is kept literally unchanged. No arbitrary additional tag quadratic is claimed preserved.

This bracketing is constructive and requires no optimization over native completions. It uses the projector for \(q_\alpha\), not an arbitrary Euclidean projector in a distorted source chart. In higher native rank the same argument works for any separately acquired completion with \(V\perp iV\), but no all-input higher-rank supplier of such a range is asserted here.

## 4. A genuine first cut, with its arithmetic gap

The first replacement has affine tag support
\[
 \mathcal P=v+V.
 \tag{11}
\]
Suppose the actual tags lie in a written coset \(a+J\), where \(J\) is a nonzero fractional ideal, or in an explicitly written additive sublattice of that coset. A complete original inverse must still enforce the actual source, not merely ideal membership. Assume it has returned NO through the declared original cap for the exact plane (11).

In an actual ordinary basis \(B_J\) of the containing ideal, the polynomial
\[
 f(z)=\psi(a+B_Jz),\qquad z\in\mathbb Z^n,
 \tag{12}
\]
is rational quadratic and nonnegative. A positive integer denominator \(D\) of all its coefficients gives the safe cut \(D\psi-1\): every actual tag outside the plane has \(D\psi\ge1\). Its first-replacement value is \(-1\), and its OLD value is \(D\tau-1\).

One can instead use the exact grid. Write \(f(z)=b+\lambda^{\mathsf T}z+z^{\mathsf T}Hz\), and compute
\[
 h=\gcd_{\mathbb Q}\bigl(\{f(e_j)-b\}_j,\{2H_{jj}\}_j,
                      \{2H_{jk}:j<k\}\bigr).
 \tag{13}
\]
The binomial expansion and its first/second finite differences show that every value lies in \(b+h\mathbb Z\), with this exact additive difference content. Here \(h>0\): \(V\subset F\) is a proper subspace of \(K\), and \(B_J\) has full ordinary rank, so the quadratic in (12) is nonconstant. The smallest STRICTLY positive value of this grid is
\[
 \eta=b+h\left(\left\lfloor\frac{-b}{h}\right\rfloor+1\right)>0.
 \tag{14}
\]
If zero belongs to the grid, this gives \(\eta=h\). Complete plane NO implies \(\psi\ge\eta\) for every original cap word, so
\[
 \psi-\eta\ge0,\qquad
 \ell_R(\psi-\eta)=-\eta,\qquad
 \ell_{\rm OLD}(\psi-\eta)=\tau-\eta.
 \tag{15}
\]
The grid need not have every level attained. It is obtained by rational gcd and one floor, without a numerical label scan. If a smaller-rank actual additive image is used instead of the containing ideal, a zero-content constant restriction is handled directly rather than divided by zero.

If the OLD value in (15) is negative, the cut already separates the original query. Otherwise (9) retains its OLD value at rank at most eight. The cut is cap-valid; a branch-only inverse yields a branch-valid cut. Its validity is deterministic when the complete plane inverse is deterministic, and otherwise carries that reader's charged completeness confidence.

For an original full unary affine source, exact source intersection with (11) has ordinary dimension at most four, so normal forms and the existing complete original rational fiber solver price this inverse, including false and forbidden-point cases. For nonlinear tags this readout is a separately supplied interface. No general nonlinear fiber bound is inferred.

## 5. Height, confidence and the next step

Every field operation, actual chart pullback, Gram inverse, projector, grid coefficient and mixture weight has polynomial written height in the field degree and all written input data, including the OLD data, alpha, any supplied source chart and the containing tag coset with its basis. A binary-small \(E\), grid spacing or OLD margin costs its bit length; none is searched up to its reciprocal. Apart from the declared complete original reader, the whole formation has classical Las Vegas expected polynomial bit cost. Exact identities, PSD and rank can be checked on every output. Known compiler expectation bounds permit repeated capped schedules with recognized failure and a prescribed failure probability.

For \(0<\theta<1\), the two orthogonal supports in (9) give range \(V+iV\), which is invariant under multiplication by \(i\). Its next complementary projector is therefore unchanged by this rotation. At \(\theta=0\) or \(1\) the rank may be smaller, but no uniform later-step supplier follows in any case. The theorem retains one deliberately constructed first projector statistic, not all future cuts or arbitrary previous covariance columns.

The established [native Hermitian completion](PRICED_RATIONAL_COMPLETION_OF_NATIVE_HERMITIAN_MOMENTS.md) has SHA256 bc7e909c42e6a8376ccaeb69d3d832980fc507bc61737a88e491162f23066323. Its two-complex-norm factorization is useful for rank alone; retaining four real factors in (3) supplies the additional orthogonality used here. The exact finite-difference grid is the elementary same-source arithmetic refinement of the already committed [actual-source value-grid theorem](ACTUAL_SOURCE_VALUE_GRIDS_AND_INVERSE_COVARIANCE_CAP_TESTS.md), SHA256 b2e14c0698c246d286adcd72125efcc0aaab8eb95faafe9ed4d92122375628cf. No private peer covariance-compression or nonlinear inverse is an operative premise.

This proof is analytical; no mathematical programs, numerical experiments, tests or builds were used.
