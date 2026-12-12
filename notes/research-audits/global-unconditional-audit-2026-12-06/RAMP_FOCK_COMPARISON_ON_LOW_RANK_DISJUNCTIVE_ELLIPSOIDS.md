# Ramp coefficients on low-rank disjunctive ellipsoids

Analytical note, 10 December 2026. Socratic peer derives the Fock comparison below; root supplies the uniform bound for all nonnegative weights on orthogonal reading planes, and the proof auditor independently checks the Gaussian-chaos and occupation arguments. The note concerns the explicit disjunctive-reference scheme, not arbitrary references or all nonradial banks.

## 1. Fixed source arithmetic and the reference being tested

Let n>=8 be dyadic, m=n/2, K=Q(zeta_(2n)), R=Z[zeta], tau(zeta)=zeta^5, and I bar(I)=R. Put q0(x)=Tr(x bar(x))/n. Retain the ramp tag Y=chi_A for A=sum_(r=0)^(m-1)(r+1)tau^r, and the homogeneous binary columns f_j=Y^(h-j)(tau Y)^j, 0<=j<=h. Write

    ell=m(m+1)/2, T=h ell,
    e_(j,0)=h+j(m-1), e_(j,r)=h(r+1)-j for 1<=r<m.          (1)

Every exponent is at most hm. All columns have degree T. Fix integers B>=1 and h>=1 with h<(3^m-1)/(8m).

The coefficient lattice Gamma_B is exactly the actual image in the radial companion: a finite radial lift on the unbounded source specified by finitely many energy congruences containing B, optionally its two5-unit restriction, followed by specialization q0=B. It is not the full integer-valued lattice on a finite global shell and is not silently saturated. The whole-source binary lattice, the proved pure selected5 lattice, or any sublattice of Gamma_B may also be used. Its acquired ordinary basis remains part of the paid input when acquisition is not already supplied by the cited contracts. Let

    C_h=h! product_(r=1)^(m-1)(hr)!, s_B=(mB)^T/(m)_T,
    nu'=h(log_2 m+2)+v_2(h!)+ceil(2h/n)+ceil(T/n),
    D'=2^(nu') ((2h)!)^2.

The retained actual-content theorem gives, for every nonzero c in Gamma_B,

    H_Id,B(F_c)>=s_B C_h/(D')^2, F_c=sum_j c_j f_j,           (2)

where H_Id,B is the uniform q0=B sphere mean of q0(F_c). This follows from the positive integral form H_Id,B/a0 and a0>=s_B C_h/(D')^2. The stronger mean companion gives the explicit logarithmic lower bound E(m,h,B) displayed in Section 4 below.

Use rational physical power-basis coordinates, in which q0 is the ordinary Euclidean norm squared. Let A0>0 be a rational reference matrix with rank(A0-Id)<=r and largest eigenvalue at most L>=1. Define H_A0,B using uniform sphere measure transported by sqrt(B) A0^(-1/2). This is the WHOLE ellipsoid reference, not the intersection of that ellipsoid with q0=B or with all its defining branch inequalities. For an actual specialized coefficient, its homogeneous representative F_c is evaluated on this whole ellipsoid. Integrality is needed only at the original source points to which a certificate is applied; no integrality on the real ellipsoid is presumed.

We prove the comparison for every coefficient vector, before using any arithmetic:

    H_A0,B(F_c) >= L^(-rhm) H_Id,B(F_c).                     (3)

This does not assume that the ellipsoid contains the flat phase torus.

## 2. A Gaussian-chaos and Fock proof of (3)

Choose the m embeddings in H=<tau> as representatives of the conjugate pairs. For a physical real Gaussian X of covariance Id, put z_i=sigma_i(X). The cyclotomic Fourier identity gives E[z_i bar(z_j)]=n delta_ij and E[z_i z_j]=0. For X of covariance A0^(-1), write K_A=E[z z*] and C=K_A/n. Then C is a positive Hermitian m-by-m matrix with

    C >= L^(-1) Id, rank(C-Id)<=r.

Indeed K_A is obtained by applying the same complex linear embedding matrix to the real covariance, whose difference from Id has real rank at most r. Its baseline Hermitian covariance is n Id. The number of eigenvalues of C below one is therefore at most min(r,m). The m-dimensional Hermitian rank here is not being identified with the n-dimensional real rank; only this upper bound is used.

For a homogeneous holomorphic polynomial P(z) of degree T, the degree-T REAL Hermite-chaos component of P(z(X)) has squared norm equal to the proper-complex Gaussian Fock norm with Hermitian covariance K_A. The remaining real chaos components have degrees T-2,T-4,... and are orthogonal, so they can only increase the full squared norm. A direct proof uses formal variables t and the Wick exponential

    W(t,z)=exp(t^t z-(1/2)t^t E[zz^t]t),
    E[W(t,z) conjugate(W(u,z))]=exp(t^t K_A bar(u)).

Coefficients of total degree T give the top Hermite component. The displayed generating identity gives exactly its cross-contraction norm; the same-side, possibly nonzero covariance E[zz^t] affects lower chaoses. Thus no Gaussian product inequality for real correlated coordinates is being assumed.

Normalize the baseline proper-complex Fock norm to
||P||_F^2=sum_alpha alpha! |p_alpha|^2, so its orthogonal occupation basis is z^alpha/sqrt(alpha!). The factor n^T relating it to the physical baseline cancels in norm ratios. Diagonalize C, with eigenvalues lambda_i>0. In that eigenbasis, let omega_alpha be the normalized squared occupation coefficients of nonzero P, so sum_alpha omega_alpha=1. Then

    ||P||_(F,C)^2 / ||P||_F^2
       =sum_alpha omega_alpha product_i lambda_i^(alpha_i)
       >=exp(sum_i gamma'_(ii) log lambda_i).                (4)

The inequality is ordinary scalar Jensen, and gamma'_(ii)=sum_alpha omega_alpha alpha_i. Equivalently gamma is the positive one-particle density of P, with trace T; it transforms by unitary conjugation when the embedding coordinates are changed. The zero polynomial satisfies (3) directly.

For P=sum_j a_j z^(e_j), the original-coordinate one-particle density is diagonal. An off-diagonal derivative inner product would require e_j-e_l=e_a-e_b for two coordinate unit vectors. But for j!=l,

    e_j-e_l=(j-l)(m-1,-1,...,-1),

which cannot be such a difference when m>=4. Same-column derivatives also have different occupations. The diagonal entries are weighted averages of the exponents e_(j,i), so 0<=gamma<=hm Id. This estimate holds for every complex coefficient vector, including vectors with cancellations between columns.

Discarding the nonnegative logarithms in (4), and using at most r contracting eigenvalues, each at least L^(-1), gives
sum_i gamma'_(ii) log lambda_i >=-rhm log L. The real Gaussian norm is at least this top-chaos Fock norm. At covariance Id the polynomial is holomorphic for a proper-complex Gaussian, so its norm is exactly the baseline Fock norm.

For each output embedding of F_c, the H outputs permute the ramp occupations, and the conjugate outputs give their complex conjugates. The same inequality consequently holds for every output, with the same bound hm, and hence for their normalized sum q0(F_c). Finally the conversion from a homogeneous Gaussian moment of degree 2T to the transported sphere mean multiplies BOTH sides by B^T/product_(j=0)^(T-1)(n+2j). This proves (3).

The comparison proof more generally applies to a homogeneous holomorphic exponent bank whose pairwise exponent differences never equal a nonzero coordinate-unit difference, and whose exponents are all at most E: its factor is L^(-rE). Taking conjugate outputs separately is harmless. A bank mixing holomorphic and antiholomorphic factors inside one output is not covered by this statement; its baseline full Gaussian norm need not equal its top-chaos norm.

## 3. All admissible weights for the explicit orthogonal-pair disjunctions

Take k pairs of globally dual-orthogonal rational readings, with each reading's dual length s_i in [1,2). The pairs occupy mutually orthogonal real two-planes. For a positive integer M, a branch a=j/M with |a|<=1, and either order of a pair, put epsilon=M^(-2) and use exactly

    Q=(ell_2-a ell_1)^2-epsilon(ell_1^2+ell_2^2),
    A0=Id+sum_i lambda_i Q_i, lambda_i>=0, A0>0.             (5)

On one reading plane write B0=diag(s_1,s_2), v=(-a,1), so Q=B0(vv^t-epsilon Id)B0. For w=B0^(-1)(1,a), the positive rank-one term is zero and
w^t Q w/||w||^2=-epsilon ||B0 w||^2/||w||^2<=-epsilon. Positivity of Id+lambda Q therefore forces lambda<M^2. On the other hand lambda_max(Q)<=||B0 v||^2<=8. Orthogonality of the different planes now gives, UNIFORMLY OVER ALL admissible nonnegative weights,

    rank(A0-Id)<=2k, lambda_max(A0)<=1+8M^2.                 (6)

There is no lower eigenvalue bound needed for the Fock comparison beyond A0>0; approaching a singular reference does not evade (3). This all-weight bound includes the explicitly positive choice lambda_i=M^2/8 from the reference note. It does not cover overlapping reading planes, additional universal comparison cuts, negative weights, or a different branch construction whose negative directions cancel.

## 4. An exact finite failure test for this scheme

Combining (2), (3), and (6) proves for every nonzero c in Gamma_B and every branch/reference of (5),

    H_A0,B(F_c) >= s_B C_h /
                    [(D')^2 (1+8M^2)^(2khm)].              (7)

If the right-hand side is at least one, no such coefficient has strict q0(F)<1 throughout the full ellipsoid. If it is greater than one, the supremum is greater than one. This rules out a passing continuous field-zero certificate on that reference for EVERY coefficient vector, not merely failure of a common kappa estimate or failure to find a primitive unit. It does not assert that the new bilinear content is monotone under a Loewner comparison; that would not follow from (3). The new metric's exact content may change, but every actual nonzero vector still obeys (7).

There is also a normalized-determinant consequence, separate from bilinear content. For any ordinary rank-j sublattice Q of Gamma_B, the Gram matrix of H_Id,B/a0 on an integer basis of Q is positive integral, so its determinant is at least one. The Loewner inequality (3) therefore gives det Gram_H_A0,B(Q)>=(a0/L^(rhm))^j. In particular the square of the smallest ordinary normalized determinant, defined as the infimum of det Gram(Q)^(1/j) over nonzero sublattices, is at least a0/L^(rhm), and hence at least the right-hand side of (7). The same conclusion holds when only saturated sublattices or R-submodules are tested. Any valid full-reference evaluation constant for the mean H_A0,B satisfies kappa>=1, by averaging its inequality. Consequently the strict semistable zero-prefix test kappa*nd_min^2<1 is also unavailable when (7)'s lower bound is at least one. This is a statement about that measured slope test, not about arbitrary equation generation or canonical-filtration costs.

An entirely explicit sufficient logarithmic test is

    E(m,h,B)-2khm log(1+8M^2)>0,
    E=T(log(2B)-1/2)-2hm log(hm)-m log(T+m)-1-2log D'.        (8)

The inherited finite factorial proof gives H_Id,B>=exp(E). The exact rational comparison in (7) avoids any transcendental decision oracle.

If log h=o(m) and k log(1+8M^2)=o(m), the left side of (8), divided by T, tends to log(2B)-1/2, uniformly for integers B>=1; the finite degree guard is eventually automatic. In particular k=O(log n), polynomial numerical M, and polynomial or quasipolynomial numerical h satisfy the condition for all sufficiently large n. Thus the explicit disjunction portfolio, even with all its nonnegative weights optimized, cannot produce the specified ramp continuous certificate in that regime. This includes all the branches containing actual minima, without identifying which they are.

The conclusion applies to whole-source or proved pure selected5 arithmetic directly. For arbitrary radial specialization, its existing exact-image acquisition remains a priced premise, and applying its integrality to a minimum requires that B be its exact grade. None of these statements claim failure on the finite original shell, a useful equation of a different form, a smaller reference obtained by retaining the full intersection of cuts, or another nonradial exponent family. Nearly flat dense exponents already give a contrasting mean calculation in the earlier companion.

## 5. Cost and source scope

The disjunction portfolio has at most [2(2M+1)]^k branches; all empty branches are charged. The actual real-reference Gram is acquired by the low-rank formal Wick procedure with r<=2k and S=binom(2T+r,r), including every coefficient and output embedding. Hence polynomial h,M and k=O(log n) have the stated strict quasipolynomial dimension cost, while quasipolynomial h has general quasipolynomial cost. Original chart, coefficient basis, B, reading and weight heights retain the earlier fixed-power accounting. The inequality is uniform in the weights, including weights of large written height; no optimization procedure or favorable weight is assumed. No small module-rank B(b) call is being used to process a growing coefficient bank.

Operative reference: [disjunctive original reading cuts and low rank dense moments](DISJUNCTIVE_ORIGINAL_READING_CUTS_AND_LOW_RANK_DENSE_MOMENTS.md), reviewed private-precursor SHA256 44e0fd3a9307c48e9b684877260c2f7ee146a451fea357f5a019090df8c16ce6, freshly FULL reviewed. Actual arithmetic and source scope: [exact energy radial images of the dense binary bank](EXACT_ENERGY_RADIAL_IMAGES_OF_THE_DENSE_BINARY_BANK.md), reviewed private-precursor SHA256 857c03dd0d837c10ff2c691e03034306ef18cc06949a79d2fe4a600d4d80fce2, retained FULL proof plus sole B-height clarification, with Section 1 refreshed here. Finite mean estimate and larger-degree corollary: [ramp binary mean content and nearly flat norm control](RAMP_BINARY_MEAN_CONTENT_AND_NEARLY_FLAT_NORM_CONTROL.md), reviewed private-precursor SHA256 cf2c4e9a2c96b755d24a3540ab7657c18f68e4c9b4db12c8f53199d761391c2e, full current text refreshed here. The Gaussian-chaos/Fock comparison and uniform all-weight bound are proved in full above rather than imported as an additional theorem.

Reviewed private precursor of this note: SHA256 `e4ec16d65a011bc08e77977eee064ad69a81b569f6589ac3edd7bc46b54853f9`. Precursor hashes identify the frozen analytical versions; linked repository copies may have only the declared portable-citation and provenance changes.
