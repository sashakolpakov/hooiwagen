# Actual four-tag sections and finite Hermitian-circle readout

Alexander Kolpakov — Advent 2026

Research audit, 10 December 2026. This gives an exact finite reader for an acquired section of the actual quadratic coefficient lattice. It includes non-self-adjoint rank-one sections, reciprocal-conjugate closure for an involution, all repeated-circle cases, and a one-place tube-to-equation gate. Acquisition of a section passing the stated finite gate remains separate. The proof received full static readback and independent analytical review; no mathematical program, experiment, test or build was used.

## 1. The actual four tags and a polynomial-size value module

Let K=Q(zeta_(2n)) have dyadic degree n>=8, R=O_K, F=K^+, and i in K. Let sigma be a written automorphism different from identity and complex conjugation. The original unary source is a fractional ideal I with positive weight alpha and norm q(x)=av(alpha x bar(x)). A branch is a written full-rank ordinary affine lattice S=x_0+L_0 contained in I. The homogeneous source is the special case x_0=0,L_0=I. A bank of such branches has its own first-word coverage obligation.

Use exactly four formal coordinates, in the order

    V(x)=(sigma(x) overline{sigma(x)}, sigma(x) bar(x),
          x overline{sigma(x)}, x bar(x)).                 (1)

For a=(a_0,a_1,a_2,a_3) in K^4 write f_a(x)=a dot V(x). For nonzero x set z=sigma(x)/x; then

    f_a(x)=x bar(x) [a_0 z bar(z)+a_1 z+a_2 bar(z)+a_3].   (2)

The actual value lattice Lambda=span_R{V(x):x in S} is acquired without listing its words. In an ordinary Z-basis b_1,...,b_n of L_0, its R-generators are V(x_0), the first differences

    V(x_0+b_j)-V(x_0),

the second differences

    V(x_0+2b_j)-2V(x_0+b_j)+V(x_0),

and the mixed differences at x_0,x_0+b_j,x_0+b_k,x_0+b_j+b_k. There are O(n^2) generators. The ordinary quadratic Newton expansion in z_j and binom(z_j,2) proves both inclusions for every integer tuple, including negative coordinates. HNF acquires the exact R-span. All coefficient heights are polynomial in the written branch data.

Lambda spans K^4. Indeed, a K-linear relation on it vanishes on a full affine integer grid, so its real quadratic polynomial vanishes identically. At one complex place, x and sigma(x) use two distinct, nonconjugate embedding coordinates and can be varied independently in K tensor R. The four coefficients in (1) must vanish. Thus there is no hidden formal linear relation to count as an extra equation. If a larger or differently encoded bank is used, its exact formal dependencies must first be quotiented or its candidate forms reduced to these four coordinates.

For any written nonzero fractional ideal J, acquire

    M_J={a in K^4:f_a(x) in J for every x in S}
       =Hom_R(Lambda,J).                                 (3)

This is the actual integral coefficient lattice of native rank four. Field arithmetic and HNF compute it in polynomial bit time from the finite generators. Neither an ideal-product superset of Lambda nor an abstract ideal class is substituted. A nonzero value in J has absolute field norm at least NJ, or squared normalized scale at least g(J)=(NJ)^(2/n).

## 2. A fully checkable coefficient-prefix interface

Supply or acquire a positive K-Hermitian coefficient metric H on M_J, an original cap B>0, and a rational kappa>0 satisfying at every complex place and every local pair u=sigma(x),v=x,

    overline{V_nu(x)}* H_nu^(-1) overline{V_nu(x)}
       <=kappa [(sigma alpha)_nu |u|^2+alpha_nu |v|^2]^2. (4)

The conjugations in (4) reflect the convention f_a=a^t V with coefficient norm a*H a: its squared dual norm is V^t H^(-1) bar(V). Such a bound is always computable, although it need not give a useful prefix. For example, the largest eigenvalue of H_nu^(-1), divided by min(alpha_nu,(sigma alpha)_nu)^2, is a sufficient local kappa. Certified interval bounds over all places give a rational upper bound with polynomial bit length. The identity ||bar(V_nu)||_2^2=(|u|^2+|v|^2)^2 proves this claim.

For q(x)<=B the raw pair has mean squared energy 2q(x)<=2B. Taking geometric means in (4) bounds its squared evaluation operator by 4kappa B^2. Consequently the entire canonical coefficient prefix of squared slopes strictly below

    Gamma_0=g(J)/(4kappa B^2)                             (5)

vanishes on every branch word through B. One may use any computable rational cutoff strictly below Gamma_0; no equality decision at an algebraic endpoint is needed. This is the complete-prefix quotient-contraction argument: a nonzero rank-one evaluation image has arithmetic scale at least g(J), and after evaluation contraction its quotient scale is at least Gamma_0. It cannot be a quotient of a prefix all of whose canonical slopes are strictly below Gamma_0. The proof does not require that one individual short coefficient generate the prefix.

The fixed-native-rank filtration call is strict quantum quasipolynomial, with polynomial original-height factor and the certified recognized-failure contract of primary Definition 9.8/Corollary 9.9, now developed in [the exact canonical-filtration chapter](../../manuscript/advent-2026-working/EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md). All O(n^2) value generators, HNF operations, operator bounds, empty branch calls and exact tests are charged. If the branch portfolio is known to retain a first and B is a proved original upper bound, the resulting relations retain that first. Neither that branch coverage nor a positive prefix-rank assertion follows from (5).

The same downstream reader also accepts any exactly acquired coefficient section W whose forms are certified to vanish on one original first. It does not require this particular sufficient metric gate.

## 3. Conjugate-transpose closure costs no additional metric call

Define the conjugate-semilinear involution

    a^*=(bar(a_0),bar(a_2),bar(a_1),bar(a_3)).             (6)

It satisfies f_(a^*)(x)=overline{f_a(x)} on every actual word. Thus W+W^* vanishes on every word retained by W. When J is not conjugation-stable, the conjugated coefficients need not lie in M_J; this causes no difficulty because they are used as exact equations, not as input to a new metric call.

The fixed part of W+W^* has F-dimension dim_K(W+W^*). It is acquired by F-linear algebra, for example from a+a^* and i(a-a^*) for a K-basis of W. Every vector in that fixed part has the form

    a=(A,B,bar(B),C),  A,C in F, B in K.                 (7)

If W has K-rank at least two, its fixed part has dimension at least two. Already a rank-one W suffices whenever W^* is a different K-line. No second filtration, approximation, or new vanishing certificate is needed for this conjugation step.

Discard formally zero vectors before computing ranks. Identify B=b+id with b,d in F and z=u+iv with u,v in F. The equation in (2) then becomes the real circle or line

    A(u^2+v^2)+2bu-2dv+C=0.                              (8)

The coefficient map from (7) to the four displayed real coefficients is injective over F. Two independent fixed vectors therefore give two genuinely nonproportional equations (8).

## 4. Two nonproportional circles have at most two actual ratios

Here F is totally real; this prevents isotropic affine line directions from producing a hidden common component.

If both quadratic coefficients A are zero, the equations are affine lines. Exact linear algebra gives their unique common point, or no point. The parallel distinct case is rejected. They cannot be the same line because their full coefficient vectors are independent.

Otherwise eliminate the common u^2+v^2 term. The result is a nonzero affine linear polynomial ell(u,v). If ell is a nonzero constant, there is no common point. Otherwise choose an F-point on its line and a nonzero direction (d_1,d_2) in F^2. Substitute that parameterization into one equation with A nonzero. Its quadratic coefficient is

    A(d_1^2+d_2^2),

which is nonzero because F is totally real. The resulting polynomial has exact degree two. Its F-roots give at most two pairs (u,v), hence at most two z=u+iv in K. This also proves that no positive-dimensional common curve has been omitted. Tangency and repeated roots are included by exact factoring; non-F roots are discarded. Test each surviving z against every acquired relation and require z nonzero.

All this is polynomial-time exact field linear algebra and quadratic factoring. General polynomial-time number-field factoring is an available stronger primitive, but only degree two is required here. Coefficient heights grow polynomially under elimination, factoring and verification.

For each surviving z solve

    sigma(x)=z x                                         (9)

by rational linear algebra over the original field. A nonzero solution x_1 has full solution space x_1 Fix(sigma). Intersect it with the original I and optimize the original norm. For sigma(zeta)=zeta^5, Fix(sigma)=Q(i), so this is an ordinary two-dimensional lattice SVP and is entirely classical polynomial time. All false roots are either rejected or return verified original words. If a retained first supplied the relations, the least returned word is an original first. The quantum call in Section 2 is for acquiring the coefficient section, not for solving its exact equations.

For another sigma the section has ordinary dimension [Fix(sigma):Q], and that exact section cost must be charged. In particular the half-step involution alone leads to a half-field section; its reader is not claimed polynomial in the growing half-field degree.

## 5. One Hermitian relation and reciprocal closure

If the Hermitian fixed section has dimension one, classify its sole nonzero equation before claiming finiteness. If A is zero and B is nonzero it is a genuine affine line. If A=B=0,C nonzero it has no roots. If A nonzero, completing the square gives

    |z+bar(B)/A|^2=(B bar(B)-AC)/A^2.                   (10)

An embedding with negative right-hand side excludes K-solutions. If B bar(B)-AC is zero in F, the equation has exactly the one candidate z=-bar(B)/A. Otherwise a totally positive right-hand side is a genuine circle at every place. It is a positive-dimensional equation and cannot be treated as a list of points.

Now let sigma=tau be an involution. Every actual ratio z=tau(x)/x satisfies tau(z)=1/z. Applying tau to (8) and multiplying by z bar(z) gives the automatic reciprocal-conjugate equation with coefficients

    R_tau(A,B,bar(B),C)
       =(tau C,tau bar(B),tau B,tau A).                  (11)

It is again Hermitian. In the homogeneous four-tag coordinates its evaluation is exactly tau(f_a(x)), so it is an exact attained relation, not a new independently assumed circle. Enlarge the fixed section by (11) and recompute its F-dimension. If it reaches two, Section 4 applies. If it remains one, the repeated circle or line is explicitly reported and no finite readout is inferred, except the point/empty cases already classified in (10).

For a general sigma of larger order, (11) is unavailable: sigma(z) is not generally 1/z. Two independent Hermitian equations, or another proved finite relation, are then needed. The norm-one identity along the full sigma-cycle does not silently supply a second one-place circle.

## 6. A product bound can replace a fine point mesh by one circle tube

Let a be an acquired Hermitian coefficient vector with f_a(x) in a written ideal J on the actual branch. At every place acquire a positive rational bound C_nu for the operator norm of this Hermitian form relative to the raw weighted pair metric diag(sigma alpha,alpha). Put

    P=product_(complex nu) C_nu^2.                       (12)

This is a positive rational number of polynomial binary length. For an original word through B, write e_nu for its raw pair energy. Always |nu(f_a(x))|<=C_nu e_nu.

Suppose at any selected places its weighted projective direction is within sine distance t_nu<=1/2 of the local zero circle of the actual form. The nuclear norm of the difference of two unit rank-one projectors is twice their projective sine distance. Therefore at those places

    |nu(f_a(x))|<=2t_nu C_nu e_nu.

No condition beyond the ordinary operator bound is needed elsewhere. AM-GM for the e_nu gives the exact rational sufficient gate

    (2B)^n P product_(selected nu)(2t_nu)^2 < NJ.         (13)

Then |Norm(f_a(x))|<NJ and the actual ideal membership forces f_a(x)=0. One single complex place suffices if its tube is sufficiently narrow. Taking a dyadic radius whose logarithm exceeds the right-hand logarithmic budget in (13) costs only polynomial binary precision in the original data and n. No sampling along the circle and no fine mesh of its points is needed.

The coefficient vector a must actually be acquired and lie in the stated branch coefficient lattice. A circle drawn independently at one embedding does not acquire such a field-valued form for free. Likewise the assertion that a tube contains a first is a coverage premise unless certified from the input. Under that premise, (13), closure, and the finite tests above give a complete original-word reader whenever the resulting fixed section is finite. The number of required place constraints can therefore fall to one, but a repeated reciprocal circle is still not made finite by the norm argument alone.

## 7. The full-cap scalar-rotation check

There is a specific scope restriction for sigma=5. If an equation holds on an entire nonzero root-closed cap, apply it to zeta^j x. Its ratio is zeta^(4j)z, and the multiplier has order n/2>=4. Multiplying the circle expression by that multiplier gives a polynomial of degree at most two vanishing on at least three distinct roots of unity. Hence its two linear coefficients vanish and its diagonal coefficients satisfy

    a_1=a_2=0,  a_0 z bar(z)+a_3=0.

All such four-tag relations lie in a single diagonal K-line (or in zero if different retained words have different |z|^2). Its star closure still has rank at most one. Thus the rank-two finite gate of Sections 3-4 cannot pass on this unconditioned root-closed cap. An actual affine branch or another cap-valid breaking of the root orbit is needed for this particular sigma5 bank. This observation does not obstruct other banks or source-conditioned finite equations.

For the half-step tau the scalar root orbit gives only the two phases plus/minus z. The preceding three-root argument does not apply. The separately reviewed input-Gram packet family in the unpublished source note `HERMITIAN_CIRCLES_FROM_POSITIVE_HALF_FIELD_PACKET_FORMS.md` (frozen SHA256 `e8329a494e9404e6cc61bfd081e631b772710f496d08500d8bc451eef7d625b0`) uses precisely this case: a noncentral acquired circle and its nonproportional reciprocal isolate those two phases. That example is not a dependency of the reader proved here. The present note does not duplicate that family or remove its remaining lower-field section cost.

## 8. Sources and limits

The complete-prefix contraction is the same mechanism proved in [Complete canonical prefixes and finite polynomial readout](https://github.com/sashakolpakov/hooiwagen/blob/23779b6b3788f06086f0c3310414fcfb2aed0d8f/research-audits/global-unconditional-audit-2026-12-06/COMPLETE_CANONICAL_PREFIXES_AND_FINITE_POLYNOMIAL_READOUT.md). The original sigma5 section reader is also explicit in [Relative ratio centers and exact minimum readout](RELATIVE_RATIO_CENTERS_AND_EXACT_MINIMUM_READOUT.md). [Primary Definition 9.8/Corollary 9.9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf) is pinned at formal-math commit `487d55985d80f85f6b749248c513ec43eae38336`; its complete construction is developed in manuscript Chapters 19–31. The ordinary field-factorization alternative is [A. K. Lenstra, Factoring polynomials over algebraic number fields](https://ir.cwi.nl/pub/2541/2541D.pdf), especially Section 4; it is not a quantum assumption.

The new finite interface uses the Hermitian geometry of the actual four-tag section instead of requiring a finite complex Zariski quotient of a larger formal bank. A rank-one non-self-adjoint acquired section can already suffice. The new one-place product gate forces an actual circle equation without a point mesh. Neither assertion supplies an all-input first-bearing coefficient section, an arbitrary narrow tube, or an affordable growing-degree half-field reader.
