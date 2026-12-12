# Equivariant fixed-rank balanced towers by short Reynolds Hom maps

Analytical companion, 10 December 2026. Averaged short primal--dual maps replace unary Hom determinant estimates and strengthen the section structure of the filtration-reset theorem; that predecessor is unchanged. This is basis preprocessing, not a minimum-selection or affine-CVP algorithm. No mathematical execution was performed.

## 1. An actual integral Hom sublattice with short spanning vectors

Let F=Q(zeta_(2m)) have dyadic degree m, and let A,P be actual projective O_F-lattices of positive ranks a,b, equipped with rational positive invariant metrics and integral marks J_A,J_P. Thus J_A^m=J_P^m=-Id. Put sigma=s_max(A)/s_min(P), in length-scale notation. No free module bases, ideal generators or semistability of a Hom lattice are assumed.

Primary B(b) supplies am independent vectors x_i of A and bm independent vectors ell_j of P# with

    ||x_i|| <= Phi_(am) s_max(A),
    ||ell_j|| <= Phi_(bm)/s_min(P),   Phi_t<16t.

Use ell_j as an integer-valued covector on the ORIGINAL P. For every pair form the actual integer map

    Y_ij = sum_(t=0)^(m-1) J_A^t x_i tensor (ell_j composed with J_P^(-t)).       (1)

Conjugation Ad(Y)=J_A Y J_P^(-1) has period m, because both m-th powers are minus identity. Hence (1) intertwines the marks. The ordinary rank-one maps x_i tensor ell_j span Hom_Q(QP,QA), so their unnormalized averages span Hom_F(QP,QA): m^(-1)sum Ad^t is exactly its rational projector. This space has rational dimension h=abm. Rational elimination therefore selects h independent maps from (1). Their integer span H_0 is a valid, possibly proper-index sublattice of Hom_(O_F)(P,A). Surjectivity onto the full integer Hom lattice is neither claimed nor needed.

All powers are isometries. The physical Hilbert--Schmidt norm of a rank-one map is the product of its vector and covector norms. The triangle inequality gives

    ||Y_ij||_HS <= K := m Phi_(am) Phi_(bm) sigma.                              (2)

There are only abm^2 candidates, each with m summands. Every integer map, rank test and physical Gram entry is acquired with polynomial written cost. In ordinary child charts the exact Hom metric is Tr(G_P^(-1) Y^t G_A Z); no irrational square root is computed.

## 2. Acquire the equivariant section first, then round in H_0

Suppose A is a saturated O_F-submodule of an actual projective lattice L and P is its orthogonal quotient. In an adapted ordinary integer basis the mark is [[J_A,E],[0,J_P]]. Orthogonal invariance identifies the initial lift's rational coefficient matrix C by E=J_A C-C J_P. Since P is projective over the maximal order, the module sequence splits. Thus the integer Sylvester system

    J_A X-X J_P=-E                                                         (3)

has a solution, acquired by integer normal forms. The resulting C_eq=C+X is a rational intertwiner. Projectivity is used only to establish solvability of this written integer system; no supplied projective splitting is an algorithmic input.

Express C_eq in the rational span of the selected Hom maps. Exact rational nearest-plane rounding in their integer lattice H_0 produces Y in H_0 and residual C'=C_eq-Y satisfying

    ||C'||_HS <= (1/2) sqrt(sum_(i=1)^h ||Y_i^*||_HS^2)
              <= (sqrt(h)/2) K.                                           (4)

Here Y_i^* are Gram--Schmidt vectors in the physical Hom metric. Each is no longer than Y_i, so (2) proves the last inequality. All rounding and Gram--Schmidt calculations use rational data. Subtracting Y is a legal integer change of section, even if H_0 has large index in the full Hom lattice. The new section remains O_F-linear. The physical operator norm of its off-diagonal map R is at most its Hilbert--Schmidt norm, hence satisfies (4).

In orthogonal physical coordinates a lifted basis factors as

    B_L = [[Id,R],[0,Id]] diag(B_A,B_P).

The shear and its inverse have norm at most 1+||R||. Thus this procedure multiplies the larger CHILD basis bound by one polynomial shear factor; it does not square the child basis factor by converting between poorly scaled coordinate norms. It supplies an actual complete ordinary basis of L.

## 3. Apply the lemma at every filtration and field join

Use the exact filtration-reset construction of the frozen [fixed-rank proof](FIXED_RANK_BALANCED_DYADIC_BASES_BY_CANONICAL_FILTRATION_RESET.md), whose reviewed working precursor has SHA256 a9c12c3f3a15c90e83f72de3f1abd479d5ca912235aa6f6a0bfc8530f8cd3fe4. At an HN join, A is the earlier canonical prefix and P the next semistable quotient. Its increasing length scales give sigma<=1. At a semistable degree-d half-field join, both children have lower-field rank k<=r, with scales A in [s,Phi_N s] and P in [s/Phi_N^k,s], so sigma<=Phi_N^(r+1), where N=kd and Phi_N<16N. Those inequalities are properties of the actual child lattices; they do not depend on any already chosen child bases.

For a safe uniform bound put Q=rd. In any join occurring at degree d, m<=d, sqrt(abm)<=Q and Phi_(am),Phi_(bm)<=16Q. Formula (4) gives ||R||<=128 Q^4 sigma. Therefore each HN shear costs at most 2^8 Q^4. A half-field shear costs at most 2^(4r+12) Q^(r+5). There are at most r-1 HN joins at one reset, and the child scale comparison costs a further Phi_N^r<16^r Q^r. A conservative recurrence is consequently

    Fhat_(r,1)=2^(4r^2),
    Fhat_(r,d)=2^(16r+8) (rd)^(6r+2) Fhat_(r,d/2).                           (5)

Indeed multiplying the preceding factors gives the smaller 2^(16r+4)Q^(6r+1). The slack in (5) covers trivial joins. Degree-one marks are minus identity, so the fixed-dimensional classical LLL base and its ordinary HN gluing are automatically equivariant.

For fixed r, log Fhat_(r,d)=O_r(log^2(2d)). The resulting complete ordinary basis satisfies ||B||<=Fhat s_max and ||B^(-1)||<=Fhat/s_min. Every HN section is equivariant for its current field, and every half-field section is equivariant for the LOWER field preserving that split. The top-field mark need not preserve each half-field child, so a full top-field block decomposition is not asserted. Integral unimodular inputs inherit the exact O_r(N^2 log^2(2d))-bit Gram/inverse/mark corollary with Fhat in place of F.

## 4. Heights, probabilities and prior scope

The new short lists use the existing B(b) interface on A and P#, at ring ranks at most r and auxiliary ranks at most r+1. The exact rational dual chart and its mark have dimension-polynomial times linear node height. Norm bounds control the returned vector/covector coordinates by the same form, using the smallest Gram eigenvalue. The m powers, integer Sylvester system, rational span elimination, Hom Gram, and nearest-plane arithmetic are a fixed collection of dimension-polynomial linear-algebra operations. Determinant and adjugate bounds give D^{O(1)}(h_node+1) bits, not a repeated power of h_node. The potentially large index of H_0 is never enumerated.

Acquire and round each section in its original saturated child charts; then transport recursively acquired child bases through it. The physical bound (4) and the final simultaneous basis bound also bound the intrinsic written height of the returned columns and their unimodular inverse. As in the frozen reset proof, normalize canonical subspaces before recursion and do not pass auxiliary filtration certificates into child inputs. There are O_r(N log(2d)) calls, a conservative bound sufficient here. Amplify each recognized-failure call by O(log(N+2)+log(r+1)) independent retries and abort honestly if it never succeeds. The adaptive union bound gives total failure at most one half; whole-algorithm restart has expected at most two attempts. All failed lists, rank tests and integer systems are charged. The total remains exp(O_r(log^2(2d))) times a FIXED polynomial in the original beta.

The integral cyclic averaging and projective-lift antecedents are explicitly credited to [Full cyclotomic average parity](FULL_CYCLOTOMIC_AVERAGE_PARITY.md), whose full body was reread. That note concerns a symmetric tensor image and its primitive residue; it does not assert that the image equals the full integral invariant lattice. This proof needs no such equality. The short rank-one spanning frame and valid-sublattice rounding give a bounded Hom representative AFTER an actual integral equivariant section has been acquired. The [unary Hom-rounding companion](EQUIVARIANT_BALANCED_DYADIC_TOWER_BASES_VIA_HOM_ROUNDING.md), with reviewed working-precursor SHA256 0e15f5155cdedb1166f9ad003c4112fe8257a87bf6e1a68eae07c31de4161375, instead uses a unary Hom determinant identity. The present proof needs neither that identity nor tensor-product semistability.

Existing polynomial-alphabet unimodular readings remain prior; the addition is simultaneous bounds with equivariant sections. No short section implies cheap simultaneous minimization over its affine fibres, and no new exact SVP, theta evaluation or uniformly affordable boundary table is claimed. The predecessor proofs are unchanged.
