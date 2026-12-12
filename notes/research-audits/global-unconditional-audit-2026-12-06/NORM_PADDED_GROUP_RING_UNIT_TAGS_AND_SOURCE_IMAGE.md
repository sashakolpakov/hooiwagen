# Norm-padded group-ring unit tags: scoped analytical audit

Analytical audit, 9 December 2026. Root proposed the tag; results auditor checked the identities, costs and targeted priors. All-four FULL private saved-copy analytical reviews: PASS. All-four FULL final repository-copy and exact README reviews: PASS. No mathematical execution. The inherited-source review scope is stated below.

## Exact inverse and capped implementation

Let K=Q(zeta_(2n)), n>=2 dyadic, Gamma=Gal(K/Q), N=sum Gamma, C in Z[Gamma]^times of augmentation1. Choose integer M>=0 with A=C+MN nonnegative, D=1+Mn. Then

    Y=chi_A(x), Norm(Y)=Norm(x)^D,
    chi_(C^-1)(Y)=x Norm(x)^M.                            (1)

Here C^-1 N=N. Nonzero CM norms are positive rational, so Norm(x) is uniquely the positive rational D-th root. Zero is separate. The tag is injective on K. Forward evaluation charges numerical D; naive inverse Laurent evaluation may have huge intermediate heights.

For a bounded original source, choose integers d,H>=1 with dx integral and all its power-basis coefficients bounded by H. Original rational Gram/ideal data give polynomial-bit such bounds. On nonzero Y reject unless Norm(Y)=r^D, r=u/v positive rational. Choose b with bY integral and A0=|Norm(bY)|. Set

    T=2dbA0uv, Q=1+(2H+1)T,
    Z=d r^(-M) chi_(C^-1)(Y) mod QR.                     (2)

Q>2H and is coprime to dbA0uv. Thus Y,r,d are units modulo Q. Modular adjugates and signed binary powers evaluate Z without factoring Q. The coefficients of C^-1 have polynomial BIT length by adjugates of the regular-action matrix, even if their numerical sizes are huge. Center Z, reject coefficients beyond H, divide by d, and check original membership/cap plus the forward tag. Every genuine preimage is reconstructed exactly; all false branches have the same bounded cost. This gives deterministic classical poly(n,D,written data,original height), with fixed original-height exponent. Unbounded explicit-output inversion needs an output-height premise.

## Prior coverage

[BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md), “Recover the ideal and the positive Hermitian value,” already covers capped chi_E(x)=b whenever E acts invertibly on the rational regular representation, including binary exponents, in expected quantum polynomial time. A qualifies: its trivial eigenvalue is D and its other summands carry C. The simpler deterministic modular specialization (2) was not found in the targeted prior search.

That file is published at external immutable b38bf819e05c667348b3c0bf98699c979a5eb679, path research-audits/dyadic-single-row/BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md, SHA256 2f3aeddf32d88309397012e830d38a27fca463eac0fa418a22cd95d9df1d9eda. Local bytes independently matched; it is not tracked in our publication checkout.

Tracked [NONNEGATIVE_MULTIPLICATIVE_CHARACTER_VALUE_ACQUISITION.md](NONNEGATIVE_MULTIPLICATIVE_CHARACTER_VALUE_ACQUISITION.md) supplies complete actual modules in expected quantum poly(n,P,D,beta), with no n^D expansion. External [DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES.md](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES.md) supplies deterministic classical poly(n,P,D,beta). Its local bytes match the same b38 commit at research-audits/dyadic-single-row/DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES.md, SHA256 b28d085f83fcb669c3e14dc1079b8e57b46e989be55c978aaa9821c874746c1b. Its opening theorem through the first bit bound was reread, not its later alternate implementations.

Tracked [AFFINE_COSET_MONOMIAL_EIGENWORD_COFACTOR.md](AFFINE_COSET_MONOMIAL_EIGENWORD_COFACTOR.md), Sections1–4, gives full-coset character value ideals and the monomial eigenword cofactor/odd capped-divisibility limitation. Unit exponents do not escape that theorem's same-source eigenword architecture. This is a bounded source audit, not exhaustive novelty certification.

## Exact whole-source ordinary module and local scope

The ring homomorphism Z[Gamma] to Z/(2n) taking gamma to j_gamma, where gamma(zeta)=zeta^j_gamma, sends C to a unit e(C). Norm(zeta)=1, so chi_A(zeta x)=zeta^e(C) chi_A(x). Every root rotation of each value is attained on the original ideal. Consequently its ordinary Z-span is an R-module. The exact full-ideal character value theorem gives

    span_Z{chi_A(x):x in I}=chi_A(I).                    (3)

This holds for every dyadic n>=2. For a root-stable cap the ordinary span is still an ideal, but its capped ideal can be smaller than the full-source ideal; no capped equality is claimed.

On Gamma-stable absolute norm-one local unit groups, chi_A=chi_C is an automorphism, as on relative phase units u bar(u)=1. This holds at every compatible precision. On the full local unit group the only extra channel is r maps to r^D on the scalar absolute norm. At odd p its complete-unit image index is gcd(D,p-1) p^v_p(D), since the norm from the unramified product is onto Z_p^times. At2 the units form a pro-2 group and D is odd, so the entire unit map is an automorphism, including normalized annuli. These are whole local-group statements, not cap-subset or joint-feature statements.

On ideal classes chi_A=chi_C because chi_N(I)=Norm(I)R is principal, and chi_C is invertible. On the augmentation-zero real log-profile space C preserves the integer augmentation lattice, with determinant of absolute value1; it cannot strictly contract every Euclidean direction. Selected input-dependent directions and mixed/capped arithmetic remain open.

## Natural-target shortest-word exclusion

Assume alpha I bar(I)=R with alpha totally positive. For J=chi_A(I), beta=chi_A(alpha), use q_beta(y)=Tr_K/Q(beta y bar(y))/n. The natural target also satisfies beta J bar(J)=R and has ordinary squared Gram determinant1. For Delta=(x)/I integral, norms and AM–GM give

    q_beta(chi_A(x)) >= Norm(Delta)^(2D/n).               (4)

If I is nonprincipal, Delta has an odd prime factor: the unique dyadic prime is principal. Every odd prime ideal norm is p^f congruent to1 modulo2n, so Norm(Delta)>=2n+1. If C is not a single group element, augmentation1 forces a negative coefficient, hence M>=1 and D>=n+1. Every genuine tag then has energy>(2n+1)^2>n, whereas Minkowski gives a nonzero target-lattice word of energy at most n. Thus NO target global shortest word is genuine. Proof auditor independently checked this argument analytically. It only excludes natural-target SVP followed by inversion, not a different metric, actual-image optimization, joint relations or cap-conditioned values.

## A concrete finite unit bank

For g of dyadic order l>=8, put k=1+l/2, h=(k^2-1)/l, S=1+g+...+g^(k-1), N_l=sum_(j<l)g^j, and C_g=S^2-hN_l. It has augmentation1. Put S'=1+g^k+...+g^(k(k-1)). Since k^2=1+hl,

    SS'=1+hN_l,
    (S^2-hN_l)((S')^2-hN_l)=1.                         (5)

The second identity follows using N_l S^2=N_l(S')^2=k^2N_l and N_l^2=lN_l. Thus its inverse is the same formula at g^k; both coefficient 1-norms are O(l^2). This is the shape of a Bass-type unit, but (5) proves the needed identity without a generation theorem. Such g exist for dyadic n>=16; no nontrivial small-degree example is asserted.

Products of t=O(log n) such units and their inverses give at most n^O(t) written candidates with coefficient 1-norms n^O(t). Pad each with the FULL Gamma norm using M=max(0,-min coefficient). Both the resulting degree and bank size are quasipolynomial. Group-ring arithmetic, complete whole-source value acquisition and capped inversion retain quasipolynomial cost times a fixed polynomial in original height.

This is an acquired dictionary, not a minimum-bearing bank. A useful next supplier statement must certify, using the original Gram/cap, a nonzero mixed relation or small attained tag set for some candidate while retaining original energy. Cheap inversion, whole-source acquisition and group-ring unithood alone do not establish that statement. All-four FULL private saved-copy analytical reviews: PASS; all-four FULL final repository-copy and exact README reviews: PASS.
