# Equivariant balanced dyadic towers by rounding in the actual Hom lattice

Analytical companion, 10 December 2026. The construction reduces the field-linear gluing multiplier in its weighted Hom lattice using an acquired integer-matrix presentation. This strengthens all-input unary preprocessing. It does not assert exact SVP or automatic minimization of a field-scalar response. No mathematical program, test, or numerical experiment was run.

## 1. Statement and inherited balanced split

Use the input and quantum-operation conventions of [the balanced tower theorem](https://github.com/sashakolpakov/hooiwagen/blob/b1b756a86278a73959e765aebf731f5687941457/research-audits/global-unconditional-audit-2026-12-06/BALANCED_DYADIC_TOWER_BASES_WITH_SHORT_PRIMAL_AND_DUAL.md): an actual ordinary integer lattice of degree n with rational positive Gram and integral isometry J of minimal polynomial X^n+1. The dyadic ring is maximal, and no ideal generator is supplied. Put delta(M)=covol(M)^(1/d) at degree d. The inherited primary quantum Theorem B(b), with its sampler and recognized-failure contracts, gives d independent vectors of lengths at most 16d delta(M). The unary semistability argument is unchanged.

There is an algorithm returning an actual integer basis and its complete dyadic tower with the following two properties. Every split is an integral module splitting over the LOWER maximal dyadic order; in the returned node coordinates, the action of the square of the node mark is exactly block diagonal. Both physical basis operators satisfy

    ||B|| <= F'_n delta(L),   ||B^(-1)|| <= F'_n/delta(L),
    F'_1=1,  F'_d=2^14 d^5 F'_(d/2),
    F'_n <= n^((5/2)log_2 n+17).                         (1)

The total cost is exp(O(log^2(2n))) times a fixed polynomial in the original written height beta. A bounded-time version returns a correct basis or recognized failure, with success at least one half for the entire adaptive tree; whole-tree restart gives the same expected-time bound. On a canonical integral unimodular input the returned Gram, inverse Gram and mark have O(n^2 log^2(2n)) total bits. This changes the gluing construction, not the field degree or original lattice.

At a node d=2m, acquire the same short x and saturated A=M intersect F x, where F=Q[J^2], and the actual orthogonal projection P. The prior proof supplies unary lower-field structures, exact integer bases and lifts, and

    delta(M)<=delta(A)<=16d delta(M),
    delta(P)=delta(M)^2/delta(A),
    delta(A)/delta(P)<=(16d)^2.                          (2)

Recursively acquire the child bases first. In their orthogonal physical decomposition an arbitrary integral lifted basis has form [[B_A,B_A C],[0,B_P]], with C rational. The child Grams are G_A and G_P and their integral lower marks are J_A,J_P. Its lower mark is [[J_A,E],[0,J_P]], where E=J_A C-C J_P is integral. Entrywise centering is not needed in this companion.

## 2. Acquiring an equivariant integral section

The sequence 0 to A to M to P to 0 is exact as a sequence of O_F-modules. The projected module P is finitely generated and torsion-free over the maximal order O_F, hence projective. Therefore it has an O_F-linear section into M. In the actual integer child bases such a section is [X;Id] with an INTEGER matrix X. Equivariance is precisely

    J_A X-X J_P=-E,   C_eq=C+X,
    J_A C_eq=C_eq J_P.                                  (3)

Acquire X by solving this integer linear system with normal forms. There are m^2 integer unknowns and polynomially many written coefficients. Projectivity proves existence; the computed equations and integrality certify the result. No class-group search, factorization or supplied pseudobasis generator is required. The column operation [Id X;0 Id] is unimodular and leaves the actual projected basis unchanged. The potentially large size of this first section is a bit-height issue, not a claim of a short section.

Acquire the saturated integer kernel

    H={Y in Mat_m(Z): J_A Y=Y J_P},
    q_H(Y)=Tr(G_P^(-1)Y^t G_A Y)/m.                     (4)

Normal forms give an ACTUAL ordinary basis of H, not a proper-index surrogate. Rationally the intertwiner space has dimension m: both children are one-dimensional over F. The action Y -> J_A Y preserves H and q_H and has irreducible degree-m minimal polynomial. Thus (H,q_H) is another unary lower-field marked lattice, with rational positive Gram. The target C_eq belongs to its rational span.

The exact determinant scale is delta(H)=delta(A)/delta(P). For the proof only, choose F-linear identifications of the two child spaces with F. Their modules are fractional ideals I_A,I_P, with metrics q_u(a)=Tr_F(u a bar(a))/m and q_v(b)=Tr_F(v b bar(b))/m for totally positive u,v in F^+. Then H identifies with I_A I_P^(-1), and (4) identifies with q_(u/v). The normalized coefficient Gram of O_F is the identity in this dyadic field. The ideal covolume and archimedean weight factors therefore divide, proving the stated identity. These ideal identifications are not additional inputs to the matrix algorithm.

## 3. Short independent Hom vectors suffice for rounding

Apply primary B(b) to the acquired H, clearing a rational metric denominator if required. It returns m independent Y_i in H with ||Y_i||_H<=16m delta(H). At m=1 a generator and ordinary rounding suffice. Independence and the weakened shortness bounds can be checked exactly using rational determinant powers. The Y_i need not generate H: their integer span H_0 is a valid sublattice, and subtracting any member of H_0 is permitted.

Run rational nearest-plane rounding of C_eq in the basis Y_1,...,Y_m with the metric (4). Its Gram--Schmidt vectors have squared lengths at most the corresponding ||Y_i||_H^2. The residual C' is still an intertwiner, differs from C_eq by an integer Hom matrix, and satisfies

    q_H(C') <= (1/4) sum_i ||Y_i||_H^2
             <=64m^3(delta(A)/delta(P))^2.
    ||B_A C' B_P^(-1)||_op
             <=sqrt(m q_H(C'))<=8m^2 delta(A)/delta(P).   (5)

The first bound is the sum of squared residual Gram--Schmidt coefficients, each at most one quarter. The second uses the ordinary Hilbert--Schmidt norm: its square is exactly m q_H(C'). All computations use rational Grams and coordinates, not irrational physical basis matrices. Subtract the rounded integer Hom matrix from the lifted columns. The result is an actual basis of M with gluing C', and (3) still makes its lower mark block diagonal.

For the basis bound write the physical parent matrix as S diag(B_A,B_P), where S has identity diagonal and off-diagonal block B_A C' B_P^(-1). Both S and S^(-1) have norm at most one plus the bound in (5). By (2) and m=d/2 this is at most 1+512d^4. Each child's primal norm is at most 16d F'_m delta(M), and each inverse norm at most 16d F'_m/delta(M). Consequently their product bound is at most (1+512d^4)16d F'_m, which is less than 2^14 d^5 F'_m for d>=2. This proves (1). Multiplying those factors for d=n,n/2,...,2 gives n^((5/2)log_2 n+33/2), below the displayed simpler bound.

## 4. Original-height, acquisition and failure prices

Use the predecessor's node height h: the maximum rational Gram/integer mark coefficient height, including dimension. Its short-vector coordinate bound, saturation and Schur-complement construction give child data of height d^{O(1)}(h+1), linear in h. The stronger basis factors in (1) have logarithm O(log^2 d). A returned child basis column consequently has coordinate height d^{O(1)}(h+1), by comparing its physical norm with the smallest eigenvalue of the written child Gram; its unimodular inverse has the same type of bound by minors. This bounds the child metrics and marks used in (3)--(4) without iterating a polynomial exponent on h.

The Sylvester system and Hom kernel have at most d^{O(1)} rows and columns and coefficients of this height. Determinant-bounded normal forms give X and a basis of H with height d^{O(1)}(h+1). Rational inversion and the trace in (4) obey the same bound. Short Hom outputs have coordinate height of the same type by their norm bound and the smallest eigenvalue of the actual Hom Gram. Rational Gram--Schmidt and nearest-plane rounding of the written target C_eq also have this linear-height bound by minors and exact integer rounding. Every alleged section, kernel basis, intertwiner and final lattice change has direct exact integer/rational checks. No finite quotient is enumerated in this preprocessing.

There are n-1 split nodes and at most n-1 additional Hom calls; some bottom Hom calls are classical. Each quantum call has ring rank one and the inherited auxiliary rank two, including H. Repeating a recognized-failure call at most ceil(log_2(4n)) times makes its conditional failure probability at most 1/(4n). A union bound over fewer than 2n adaptive calls gives whole-tree success at least one half. All failed attempts and an honest abort are charged. The same bound applies conditionally after each previous success; no unamplified all-calls success is assumed. Restarting the complete algorithm has expected at most two attempts. The depth is log_2 n and the node height multipliers are polynomial in d, so total height and runtime are exp(O(log^2(2n))) times a fixed power of beta+1.

For canonical integral unimodular inputs delta(L)=1. Equation (1) bounds every Gram and inverse-Gram entry by (F'_n)^2. The mark is a physical isometry, so its matrix norm in this basis is at most ||B^(-1)|| ||B||<=(F'_n)^2. These matrices are integral. Their O(n^2) entries therefore have O(log^2(2n)) bits. The complete original unimodular transport is retained and has its separately charged input-height dependence.

## 5. What the single field channel does and does not price

An equivariant rational chart expresses C' as multiplication by one scalar kappa in F. Its exact affine response is still min_(a in I_A) q_u(a+kappa b-z_A), and the projected term is q_v(b-z_P). The actual period lattice on b is K=I_P intersect kappa^(-1) I_A, with K=mathfrak a I_P for mathfrak a=O_F intersect kappa^(-1) I_A I_P^(-1), when kappa is nonzero. The finite quotient I_P/K has cardinality N(mathfrak a). For zero kappa the response is independent of b. Normal forms acquire this quotient and all target encodings in polynomial written bits; they do not enumerate its numerical size for free. Literal class processing still costs (N(mathfrak a)+1)2^{O(m)} times a fixed polynomial in the actual target and node bits, including both homogeneous zero arms and every failed affine branch.

Multiplication by nonzero kappa has full ordinary rank m, even though its displacement against the cyclic field mark is zero. Restricting to a subfield of degree e gives rank m/e over that subfield. This is a compact arithmetic representation, not a bound on all realized labels or a closed quadratic formula for the integer minimum. The [joint-boundary theorem](https://github.com/sashakolpakov/hooiwagen/blob/dab52a8db32b0b4cbda3a3b2c6c1f378ca7855ca/research-audits/global-unconditional-audit-2026-12-06/BALANCED_TOWER_JOINT_BOUNDARIES_AND_FIRST_WORD_PROCESSING.md) already has examples with a scalar gluing matrix and many low classes, and explicitly retains affordable implicit processing. This companion proves a bounded equivariant representation on EVERY unary input; it does not infer a universal simultaneous min/sum processor from it.

Prior scope: [SCALAR_SCHUR](../../SCALAR_SCHUR.md) supplies the free scalar block identities and the exact discrete response; [SYMBOLIC_RESPONSES](../../SYMBOLIC_RESPONSES.md) and [SCHUR_CLASS_PREPARATION](../../SCHUR_CLASS_PREPARATION.md) price their respective named processors. The ordinary low-rank and width comparisons were reread in MIXED_COMPONENT_SCHUR_DECODING, NEARBY_BLOCK_FLOORS_AND_CUT_SIGNALS, CANONICAL_UNITARY_LOW_RANK_GRAM, GRAM_LAYER_TREE_ACQUISITION and INVARIANT_METRIC_AND_ACCEPTANCE_WIDTH. No new lower bound against coherent arithmetic is asserted here.
