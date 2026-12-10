# Free-source indices and complete character-lattice volume

Analytical repository reduction, 9 December 2026. Proof auditor observed the exact local diagonal identification; root independently checked it and requested this saved statement. This is a determinant reduction, not a coefficient-coverage theorem. No mathematical program or experiment is used. All-four FULL current private saved-copy analytical reviews PASS. All-four FULL final repository-copy and exact README analytical reviews PASS.

## 1. The relative R-index is independent of the ideal

Let K=Q(zeta_(2n)), R=Z[zeta], n dyadic, and let I be a nonzero fractional R-ideal. Fix P DISTINCT nonnegative exponent vectors E_j on Gal(K/Q), with degrees d_j and maximum T. Put chi_j(x)=product_gamma gamma(x)^(E_(j,gamma)), I_j=product_gamma gamma(I)^(E_(j,gamma)), and

    C_I=direct_sum_j I_j,
    V_I=span_R{(chi_j(x))_j:x in I}, J_I=[C_I:V_I].           (1)

Use0^0=1. These are ring-valued modules: V_I is an R-span, not the possibly smaller ordinary Z-span of the same rows. The index is the cardinality of the finite underlying ordinary quotient. Distinct characters are independent after the invertible embedding-coordinate change, so V_I has full K-rank P. The existing complete character theorem gives D C_I subset V_I subset C_I, with D=T! n^T for T>=1; a constant-only bank is immediate.

For each rational prime p choose a simultaneous generator c of I tensor Z_p at ALL places over p. This is an existence proof in the finite product K tensor Q_p; it does not require a global principalization. Every gamma(c) is invertible in that product. Multiplicativity gives the exact local diagonal identities

    C_(I,p)=diag(chi_j(c)) R_p^P,
    V_(I,p)=diag(chi_j(c)) V_(R,p),
    C_(I,p)/V_(I,p) is isomorphic to R_p^P/V_(R,p).           (2)

To justify the second line, ordinary density identifies the localized value span with the span of values on the full local source I_p=cR_p. A finite family of polynomial values has a finitely generated local lattice span, hence a closed one, so passing to dense global points changes no module. Every local word is c times one in R_p; its value vector is exactly the stated diagonal multiple. The map is valid even when c is a nonunit in the ambient order, since it is applied inside the actual fractional column ideals.

Taking ordinary p-primary quotient lengths in (2) proves

    J_I=J_R=:J(E_1,...,E_P),                                (3)

for every fractional I. This includes all odd and dyadic saturation simultaneously. Only the RAW written exponent bank is fixed. The identity does not assert equality of the global lattices V_I and V_R, a global diagonal isomorphism, or equality of their short vectors.

## 2. Normalization and the exact coefficient covolume

Use the canonical positive form q0(a)=Tr(a bar(a))/n on K tensor R. The cyclotomic power basis1,zeta,...,zeta^(n-1) is orthonormal, so the ordinary covolume of R is exactly1. For a fractional ideal A, its covolume in this normalization is its positive absolute ideal norm N(A). Therefore covol(C_I)=N(I)^(sum_j d_j), and (1)--(3) give covol(V_I)=J N(I)^(sum_j d_j).

Define the complete R-integrality coefficient lattice Gamma_I={a in K^P:sum_j a_j v_j in R for every v in V_I}. In the normalized trace pairing Tr(ab)/n, R is self-dual: its power-basis pairing matrix is a signed permutation matrix. Since V_I is R-stable, testing trace integrality on V_I is equivalent to testing R-integrality: multiply every v by all r in R and use self-duality. Conjugation converts this bilinear pairing to the q0 inner product and preserves volume. Consequently

    covol(Gamma_I)=J^(-1) N(I)^(-sum_j d_j).
    If I bar(I)=R, covol(Gamma_I)=J^(-1).                  (4)

In the last case N(I)=1, every raw ideal column I_j has norm1, and the natural coefficient lattice direct_sum I_j^(-1) has covolume1. Its ordinary index in Gamma_I is exactly J. This normalization is essential: inserting an unnormalized Minkowski embedding or a discriminant factor would change the displayed determinant incorrectly.

Let H be any FIXED positive real coefficient metric on K^P, with ordinary Gram G0 on the power basis of R^P, and put r0=nP. A basis of Gamma_I then has Gram determinant det(G0)/J^2 for every canonical unitary I. Thus the full determinant, and the squared normalized determinant (det(G0))^(1/r0) J^(-2/r0), are class-independent for this fixed bank and metric. Canonical full-sphere moment metrics are an example only when positive definite on the fixed declared bank; a sphere-identity quotient is not inserted without a separate volume analysis. Successive minima, canonical slopes, useful coefficient rows and input-dependent geometric cuts need not be class-independent. A metric selected from such a cut is not held fixed in this assertion.

## 3. The precise large-bank volume target

Suppose H has an acquired rational ordinary Gram and a priced squared evaluation bound q0(F_a(x))<=kappa ||a||_H^2 on the stated reference. For an R-integral value, q0(F_a(x))<1 forces zero by the field norm inequality. The standard3/4-LLL squared-length determinant guarantee, with delta0=(det G0)^(1/r0), therefore suffices when

    2^((r0-1)/2) kappa delta0 J^(-2/r0)<1,
    log J>(r0/2)log(kappa delta0)
                         +(r0(r0-1)/4)log2.               (5)

For the stated LLL constant, write g_i for the squared Gram--Schmidt lengths of a size-reduced3/4-LLL basis. The Lovasz condition gives g_(i+1)>=g_i/2, so det G=product_i g_i>=g_1^r0 2^(-r0(r0-1)/2), yielding g_1<=2^((r0-1)/2)(det G)^(1/r0). This proves the squared convention used in(5). The test is sufficient, not necessary for existence of a useful row. It retains every ordinary coefficient dimension r0=nP. Computing J from the acquired free-source C_R,V_R is finite HNF/determinant work; the deterministic character theorem costs polynomially in n,P,T and original written height. The conductor only supplies the UPPER bound log J<=r0 log(T! n^T). It does not supply the LOWER bound in (5).

In the unresolved regime T comparable to nP, that upper bound is of order r0^2 log(nT); it is compatible with enough saturation to overcome the LLL loss alone, and also compatible with failure. The separate acquired factor kappa delta0 remains in(5). Accordingly the earlier low-degree exclusion r0 much larger than T log(nT) says nothing here. A positive volume argument must establish an adequate lower bound for this definite free-source index, or use another genuinely priced reduction mechanism. Mere availability of the complete module cannot be substituted for that bound. LLL is polynomial in the actual written dimension and height, but a free exact shortest-vector search in dimension r0 is not assumed.

The statement does not extend by assertion to source-conditioned mixed q/character banks, to their exact-grade coefficient images, or to ordinary scalar-integrality duals in a smaller rational span. Those have their own source, dependence and descent conditions. Input-adaptive exponent banks may themselves retain class information. This reduction neither supplies a passing relation nor rules out a different metric, fresh image quotient, sparse search, arithmetic disjunction or global shortest-word algorithm.

The operative complete raw-character interface is [DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES.md) at immutable revision b38bf819e05c667348b3c0bf98699c979a5eb679, SHA256 b28d085f83fcb669c3e14dc1079b8e57b46e989be55c978aaa9821c874746c1b. Its entire text has been read; it supplies (1)'s full-rank conductor and the numerical-degree acquisition cost, not the missing lower bound. Equations(2)--(5) are proved here. The LLL inequality is the ordinary classical determinant guarantee, with squared-norm convention explicit.

Author FULL saved-copy analytical readback covers every line through(5), Sections1--3. No mathematical execution. All-four FULL current private saved-copy analytical reviews PASS. All-four FULL final repository-copy and exact README analytical reviews PASS.
