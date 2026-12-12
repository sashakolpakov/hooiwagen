# Schur reduction of joint mean metrics to original affine readout

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. The Schur-complement observation is developed in the peer’s [Exact unary ball search from a joint mean bound](../dyadic-single-row/EXACT_UNARY_BALLS_FROM_JOINT_MEAN_METRICS_ON_AFFINE_CAPS.md), published at [checkpoint 6273ab4](https://github.com/sashakolpakov/hooiwagen/blob/6273ab4c96bc449ccd5730020d169291c3734e7c/research-audits/dyadic-single-row/EXACT_UNARY_BALLS_FROM_JOINT_MEAN_METRICS_ON_AFFINE_CAPS.md), with SHA256 4779c509ebbbb2ba370df2cd3b3952d7570cd51f2982746d32cc22449dd84563. This note gives its exact module normalization, the stronger determinant threshold, and the complete original-word terminal using the existing arbitrary-target unary theorem.

## 1. Acquired mean metric and actual affine ideal hull

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), with dyadic \(n\ge2\), normalized trace \(\operatorname{av}=n^{-1}\operatorname{Tr}\), and coefficient-orthonormal power basis. A written injective rational affine packing \(Y\) sends an actual ordinary affine source \(L\) into \(K\). Fix an attained source point \(x_0\), let \(w_0=Y(x_0)\), and acquire the fractional ideal
\[
 J=R\langle Y(x)-w_0:x\in L\rangle.
 \tag{1}
\]
For an additive affine source this is computed from its actual difference basis. Assume \(J\ne0\); if \(J=0\), the sole scalar image is the already known \(w_0\), and the direct inverse and filters settle the branch. Every original scalar image lies in the exact containing coset \(w_0+J\); equality with the whole coset is not assumed. The original inverse map and exact source, chamber, energy and nonzero tests are retained.

For coefficient basis \((1,X-z)\), \(z\in K\), the actual full-source integral-valued degree-one module is
\[
 \Lambda=\{a_0+a_1(X-z):a_1\in J^{-1},\quad
                     a_0+a_1(w_0-z)\in R\}.
 \tag{2}
\]
Its raw ordinary Gram determinant is \(K_\Lambda=\operatorname{Norm}(J)^{-2}\). The triangular translation by \(w_0-z\) has determinant one. Here \(\operatorname{Norm}(J)\) means its positive normalized coefficient covolume, also for a fractional ideal.

Suppose an acquired positive compatible inverse coefficient metric is
\[
 Q=\begin{pmatrix}A&b\\\bar b&d\end{pmatrix},\qquad
 A,d\in K^+,\quad Q>0,
 \tag{3}
\]
and satisfies on the actual physical cap \(C_U\)
\[
 \Psi_Q(x)=\operatorname{av}\left(
    (1,Y(x)-z)^t Q\overline{(1,Y(x)-z)}\right)\le1.
 \tag{4}
\]
This is the convention in the joint trace metric supplier. The ordinary coefficient metric is \(H=Q^{-1}\), with exact determinant \(\mathcal D=\det G_{\Lambda,H}\). No assumption that \(\mathcal D<1\) is made.

## 2. Exact Schur completion

Put
\[
 \delta=A-b\bar b/d>0,\qquad
 s_0=\operatorname{av}(\delta)>0,\qquad
 c=z-b/d.
 \tag{5}
\]
Because (4) uses \(v^tQ\bar v\), its center is \(z-Q_{12}/Q_{22}\). With the alternative convention \(v^*Qv\), the same formula uses \(z-Q_{21}/Q_{22}\). These conventions must not be mixed. Direct expansion gives
\[
 \Psi_Q(x)=s_0+q_d(Y(x)-c),\qquad
 q_d(u)=\operatorname{av}(d\,u\bar u).
 \tag{6}
\]
Thus every protected word has scalar image in the actual containing coset and ball
\[
 Y(x)\in w_0+J,\qquad q_d(Y(x)-c)\le R_0:=1-s_0.
 \tag{7}
\]
All data in (5)–(7) are exact rational field elements or rational numbers of polynomial bit length in the written metric.

If \(R_0<0\), (7) proves there are no protected words. If \(R_0=0\), the sole scalar candidate is \(c\); test \(c-w_0\in J\), invert the packing, and apply every original filter. These cases do not invoke a positive-radius decoder. Positive-volume injectively packed physical caps cannot satisfy (4) with \(R_0\le0\), but the direct rules also cover lower-dimensional or empty branches.

## 3. Actual determinant and the factor-eight relaxation

The intrinsic squared ideal scale in the acquired metric is
\[
 g_d(J)=\operatorname{Norm}(J)^{2/n}\operatorname{GM}(d).
 \tag{8}
\]
Since \(\det Q=\delta d\), the actual ordinary coefficient determinant is
\[
 \mathcal D=\frac{\operatorname{Norm}(J)^{-2}}
                    {\operatorname{Norm}_{K/\mathbb Q}(\delta d)},
 \qquad
 g_d(J)\operatorname{GM}(\delta)=\mathcal D^{-1/n}.
 \tag{9}
\]
For \(0<s_0<1\), AM–GM and the scalar inequality \(s_0(1-s_0)\le1/4\) yield
\[
 \frac{R_0}{g_d(J)}
  =(1-s_0)\operatorname{GM}(\delta)\mathcal D^{1/n}
  \le s_0(1-s_0)\mathcal D^{1/n}
  \le\frac{\mathcal D^{1/n}}4.
 \tag{10}
\]
Consequently the original coefficient-prefix gate \(\mathcal D<1\) implies the much smaller target radius \(R_0<g_d(J)/4\). More usefully, the complete arbitrary-target unary radius \(2g_d(J)\) is already guaranteed by
\[
 \boxed{\mathcal D\le8^n.}
 \tag{11}
\]
The test is rational and has polynomial binary length. It is only a sufficient test for the sharper directly measured affine-ball gate
\[
 R_0^n\le2^n\operatorname{Norm}(J)^2
                      \operatorname{Norm}_{K/\mathbb Q}(d).
 \tag{12}
\]
A metric failing (11) can still pass (12). Neither failure rejects the original lattice instance.

## 4. Complete original readout and its cost

The operative public theorem is [Affine and projective balls from skipped Frobenius steps](https://github.com/sashakolpakov/hooiwagen/blob/3c7aec3fed31d48eb388c8ee031699bc9e204f41/research-audits/dyadic-single-row/AFFINE_AND_PROJECTIVE_BALLS_FROM_SKIPPED_FROBENIUS_STEPS.md), SHA256 d76be55f4f8cdea8191195db254f25ff481e0cd9e274bef0ae8d4fb2e70fdd55. Its opening theorem and first item under “The three radii” give the complete unary affine ball at every rational target through squared radius \(2g\), for arbitrary rational invariant metrics and fractional ideals. The interpolation, local module and complete original-word lift in that theorem are operative imports here, not new subroutines assumed without a price.

Apply it to \((J,q_d)\) at rational target \(c-w_0\) and written rational squared radius \(R_0\), which (12) certifies is within the theorem's \(2g_d(J)\) guarantee. Translate by \(w_0\), invert \(Y\), and test original source membership, all actual half-open/closed clauses, original quadratic cap and nonzero status. The containing ideal coset may yield extra words; every one is charged and filtered. Every protected nonzero original word is returned on the complete-list event. An inverse-fiber failure is a paid false candidate.

The imported reader has bounded-error quantum cost
\[
 2^{O(\log^2(2n))}\operatorname{poly}(\beta,\log(1/\varepsilon)),
 \tag{13}
\]
for completeness error at most \(\varepsilon\), using its existing amplification and bounded clocks. The written input length \(\beta\) includes the actual ideal/coset, metric, center, cap, original inverse and filters. The theorem's time includes writing its complete list, so no additional unpriced output enumeration is assumed. A bank of \(B\) processed branches is charged in full, including empty cosets and failed gates; allocate completeness error \(\varepsilon/B\) per final list call. No iteration over the numerical ideal norm or an unknown original minimum grade occurs.

Thus the final coefficient-prefix call is unnecessary on these unary degree-one branches. It is replaced by one call to the already established complete affine-ball algorithm. This statement concerns an algorithmic call, not a claim that its internal quantum development has only one invocation or a new primitive.

## 5. Robust original-energy search with the relaxed gate

Suppose the acquired mean-metric supplier has an exact monotone optimum determinant \(\mathcal D_*(U)\) and certified output
\[
 \mathcal D_*(U)\le\widehat{\mathcal D}(U)
        \le\mathcal D_*(U)/(1-2\eta),\qquad0<\eta\le1/4.
 \tag{14}
\]
This includes the affine-ellipsoid S-lemma class and its quadratic-product multiplier extension. Their physical conditioning, actual coefficient module and coordinate system are fixed before searching grades.

Declare a positive-volume grade YES when \(\widehat{\mathcal D}(U)\le8^n\), storing the exact metric. Empty/tangent branches use the preceding direct conventions. Clear source and incumbent grade denominators before selecting the first positive-volume grade. Use the same finite integer bisection, with initial YES at zero and a NO sentinel one above the incumbent.

If a first-bearing branch satisfies the strict margin
\[
 \mathcal D_*(\mu)<(1-2\eta)8^n,
 \tag{15}
\]
all actual queries through \(\mu\) are YES. Hence every encountered NO is above \(\mu\), and the final lower YES lies at or above \(\mu\). Its stored metric satisfies (11), so the single final affine-list call contains the protected first. Approximate answers above \(\mu\) need not be monotone. The list is finally compared in the unchanged original metric. This is the same robust original-grade argument with threshold \(8^n\), not an exact decision of an unknown optimum or a numerical grade scan.

For the explicit simultaneous unary box family with weight \(d=B_s\) and residual cap \(R_s\), this reduces exactly to \(R_s\le2g_{B_s}(V)\). For the single-endpoint original-dual certificate it reads \(\mu-a^2/\kappa\le2g(L)\), replacing the coefficient-prefix sufficient bound \(g(L)/4\). The actual source scale remains present; coordinate shrinkage under a larger frame does not by itself improve this test.

## 6. Supplied holomorphic scalar readings

The terminal only uses an acquired containing coset for the scalar values and a complete original inverse. It therefore also applies when the scalar is \(Z=g(Y(x))\), for a written nonconstant \(g\in K[X]\), provided the actual degree-one output-integral module in \(Z\), its ideal hull and coset have already been acquired. List all scalar \(Z\) by Sections 2–4, then factor \(g(X)-Z\) over the specified field, invert \(Y\) on each root, and apply every original filter. Costs include the written degree and all listed roots; each scalar gives at most \(\deg g\) roots. This does not acquire a passing higher-degree mean metric or the nonlinear full-source module for free.

The Schur observation does not establish that an occupied singleton chamber satisfies (11) or (12). Its positive content is a simpler complete original terminal and a substantially weaker measured gate once a compatible joint mean metric has been acquired.

## 7. The optimizer acquires the affine center as well as the metric

There is an exact interpretation of the determinant objective. Fix the actual scalar-value module and a positivity-certificate family closed under multiplication by positive rational constants. This includes the affine S-lemma certificates, the linear and quadratic-product multiplier classes, and the higher-degree SOS mean certificates when the coefficient feature is degree one in a supplied scalar \(Z=g(Y)\).

For a feasible mean metric with \(0<s_0<1\), retain its completed-square center \(c\) and let \(R_0=1-s_0\). Replace its Schur complement by the constant \(1/2\) and its completed-square weight by \(d_{\rm bal}=d/(2R_0)\). This uniquely gives a positive compatible matrix in the same coefficient basis. The new evaluation mean satisfies the exact identity
\[
 \Psi_{\rm bal}=\frac12+\frac{q_d(Z-c)}{2R_0},
 \qquad
 1-\Psi_{\rm bal}=\frac{1-\Psi_Q}{2R_0}.
 \tag{16}
\]
Therefore every multiplier and every auxiliary SOS Gram can be multiplied by the same positive factor \(1/(2R_0)\). The complete finite certificate remains valid on the same original cap. This is rational field arithmetic on written data, not a new positivity assertion.

Write \(\rho=R_0/g_d(J)\). The actual determinant of the balanced metric is
\[
 \mathcal D_{\rm bal}=(4\rho)^n\le\mathcal D.
 \tag{17}
\]
The equality follows from its Schur complement \(1/2\), lower entry \(d/(2R_0)\) and the unchanged ideal factor in (9); the inequality is (10).

Conversely, any certified affine ball \(q_d(Z-c)\le R\), \(R>0\), in this same positivity family gives the mean metric with constant Schur complement \(1/2\) and lower entry \(d/(2R)\). Its finite certificate is divided by \(2R\), and its determinant is \((4R/g_d(J))^n\). Thus, whenever the target body is nonempty and its scalar image contains at least two points, define \(\rho_*\) as the infimum certified normalized affine covering radius, optimizing over both \(c\) and \(d>0\). Then
\[
 \inf\mathcal D=(4\rho_*)^n.
 \tag{18}
\]
The nontrivial-image hypothesis ensures \(s_0<1\) for every feasible positive mean metric. Empty images, constant images and the \(R_0\le0\) cases have the direct handling already stated; they are not inserted into the balancing division.

In particular, from a determinant approximation (14), the completed-square ball obeys
\[
 \rho_*\le\rho_{\rm out}
          \le(1-2\eta)^{-1/n}\rho_*.
 \tag{19}
\]
The left inequality holds because the output ball has a valid finite certificate, and the right follows from (10), (14) and (18). Thus the paid mean optimizer supplies a near-optimal center and invariant metric in its specified certificate family. It does not require a named occupied center. On the S-lemma class this is the exact certified affine-ellipsoid problem; on clipped caps or higher-degree scalar features it retains the stated sufficient multiplier/SOS class. No completeness of those larger certificate families is inferred.
