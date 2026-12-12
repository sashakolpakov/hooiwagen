# Isotropic covariance and termwise integral semilinear comparison banks

Analytical note, 2026-12-09. Root proposed the isotropic-query test and the fixed-rank extension; proof auditor checked the trace decomposition and its precise limits. All four FULL private saved-copy reviews through (3), Sections 1–4: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.

## 1. The isotropic query and an injective integral map

Let n>=4 be dyadic, K=Q(zeta_(2n)), R=O_K, and let L be a written projective R-lattice of rank r with positive invariant rational metric q(x)=x^t Gx. Put D=nr. In original ordinary lattice coordinates, for any rational B>0 set

    U_B=(B/D)G^(-1),  C(U_B)=tr(GU_B)=B.
    tr(T^t G T U_B)=(B/D)||T||_HS^2,                      (1)

where the Hilbert--Schmidt norm uses q on both source and target. These equalities are unchanged by a change of ordinary lattice basis or K-chart. If T:L->L is integral and injective, its ordinary determinant is a nonzero integer. The product of its D positive squared singular values is det(T)^2>=1, so arithmetic--geometric mean gives ||T||_HS^2>=D. Thus U_B satisfies every comparison tr(T^tGTU)>=tr(GU) from an injective integral T, even an input-dependent one.

This statement concerns these map comparisons only. It does not assert that U_B satisfies every translation, proper-sector, reading or other source constraint.

## 2. A singular comparison in a termwise integral semilinear family

Fix a nonidentity sigma in Gal(K/Q). Let A=D0 sigma be an integral injective map on L, with D0 in GL_r(K), and let C be an integral K-linear map on L. The invariant metric decomposes over the field embeddings. After complexifying the underlying real space, a K-linear C has diagonal embedding blocks, while A has blocks in the nonidentity permutation induced by sigma. No embedding is fixed by this permutation. Consequently their Hilbert--Schmidt inner product is zero and

    ||A+C||_HS^2=||A||_HS^2+||C||_HS^2>=D+||C||_HS^2.     (2)

This also covers conjugation: complexification separates conjugate embeddings, or equivalently complex-linear and antilinear blocks are orthogonal for the real Hilbert--Schmidt inner product. It does not require sigma to be a physical isometry.

If T=A+C is singular, then C is nonzero because A is injective. Its cost at U_B is therefore STRICTLY greater than B. More generally no member of this family is strictly cheaper at U_B; equality can occur only when C=0 and A is an isometry. The conclusion holds for every positive invariant metric and every ring rank, without an assumption on the ideal class.

In particular it applies simultaneously to all offsets T_a=D0 sigma+C0+M S_a whenever D0 sigma is integral injective and C0,S_a are integral K-linear maps. No enumeration of a is involved. The hypothesis is termwise integrality of these two displayed blocks. An integral SUM for which D0 sigma is not itself integral is outside this elementary statement; cancellation between fractional Galois coefficients requires a separate analysis.

## 3. Unary stencils and the parameter determinant gate

For a unary ideal I and q_alpha(x)=av_K(alpha x bar(x)), write T=sum_gamma b_gamma gamma with distinct actual taps. The same block orthogonality gives

    ||T||_HS^2/n=sum_gamma q_gamma(b_gamma),
    q_gamma(b)=av_K((alpha/(gamma alpha)) b bar(b)).        (3)

If EACH tap is integral, b_gamma is in J_gamma=I/(gamma I). This ideal has norm one. For nonzero b_gamma, the integral ideal (b_gamma)/J_gamma has norm at least one, hence |N_K/Q b_gamma|>=1. Since the geometric mean of alpha/(gamma alpha) is one, AM--GM gives q_gamma(b_gamma)>=1. Thus a nonzero termwise integral unary stencil with h taps costs at least h B at U_B, for arbitrary invariant alpha. In particular for canonical unitary I this is the simple floor q_0(b_gamma)>=1. A nonzero singular unary stencil has at least two taps and costs at least 2B.

For the ordinary unary multiplier parameter lattice A=R, S_a(x)=a x, its query metric is exactly H_(U_B)[a]=B q_0(a), independently of I and alpha. The cyclotomic power basis is orthonormal for q_0, so every ordinary sublattice has squared normalized determinant at least one. Hence s_1(A,H_(U_B))=B. The parameter-scale test in the complete-offset oracle therefore passes whenever its supplied lower scale s0 satisfies B>=s0. This confirms both comparisons and that particular determinant gate at the same query. No corresponding universal assertion is made for a higher-rank multiplier order or an arbitrary parameter representation: its determinant gate must still be checked.

## 4. Prior scope and constructive boundary

The displayed parameter metric, full affine comparison oracle and paid small-fixed-field kernel solves are already in the unpublished, unbundled `research-audits/dyadic-single-row/SEPARATING_FULL_MARKED_FAMILIES_OF_ENDOMORPHISMS.md` (SHA256 `1cc68754de2ffcadc6bb7eb52cc64e5e1143ef7bedabd53112d9c28014a7e8cc`). The unpublished, unbundled `research-audits/dyadic-single-row/TENSOR_TUBE_CERTIFICATES_FROM_THE_ORIGINAL_GRAM.md` (SHA256 `c8aa1e482555a1be5912a31b16abbcaf23934c96ced571befd11f57963802b0b`) supplies the surrounding covariance/sector interface. Both are historical attribution only: the elementary query and determinant conclusions in Sections 1–3 are proved above, without invoking either oracle. This note isolates one exact surviving query for the termwise integral semilinear family; it neither invalidates those conditional procedures nor gives a general failure theorem for proper sectors.

The unpublished, unbundled `research-audits/dyadic-single-row/SPARSE_GALOIS_ENDOMORPHISMS_AND_RANK_ONE_READOUT.md` (SHA256 `9deb5bcef62bf853f18a0e9ad3b5ec1b1b89000eba39c1937eee14a518ea442e`) was read in full. As separate prior scope, its equations (1)--(3) already give the trace orthogonality above and address JOINTLY integral sparse maps: for actual support S of size h, the coefficient projection is D_gamma^(-1)J_gamma with D_gamma=product_(rho in S, rho!=gamma)(gamma zeta-rho zeta), and v_pi(D_gamma)<=n log_2 h. Combined with the established unitary-class counts, its bounded-total-coefficient-energy theorem excludes every nonscalar map of support at most n^(1/2-epsilon) on almost all canonical unitary classes, even for input-selected support. Isotropic cheapness is exactly a total coefficient energy less than one, so that existing result applies there. Fractional taps are an escape from the elementary termwise argument, not from this separate generic sparse theorem. This paragraph attributes that external theorem; it is not a theorem proved or imported by this note, and none of Sections 1–3 uses its class-count inputs.

Possible remaining routes include dense jointly integral maps, different parameter families, and actual proper-sector constraints that change the queried covariance. The note neither guarantees one succeeds nor rules out a supplied or input-acquired sector containing a shortest word. All identities above are exact rational/field statements with polynomial written arithmetic cost; they require no covariance scan or numerical experiment.

All four FULL private saved-copy reviews through (3), Sections 1–4: PASS. All four FULL final repository-copy and exact README reviews: PASS.
