# Singleton carry chambers at every fixed native rank

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. A perturbation of one frame row extends the reviewed unary construction to every fixed native rank. The output is a polynomial bank containing a chamber with exactly one original shortest word. The algorithm does not recognize that chamber, compute its word, or determine the original minimum grade.

## 1. Compact input and short integral dual rows

Let n>=2 be dyadic, K=Q(zeta_(2n)), R=Z[zeta], and let L have fixed native rank r and its original positive rational invariant metric. A first-retaining canonical prefix can be used with its exact inclusion into the original input. Chapter 42 supplies an actual free frame F0:R^r -> L with

    V0=F0^(-1)L containing R^r,
    Q0=[V0:R^r]^(1/(rn)) polynomial in n,
    q0(F0^(-1)x)<=1/4 for every original first x.       (1)

Here q0 is the sum of the ordinary coefficient squares on K^r. The original objective is retained exactly. Put D=rn and choose an integer P0 with Q0<=P0<=2Q0.

The coefficient dual V0* is an R-module contained in R^r, of ordinary covolume Q0^D. Every actual sublattice of V0* has integral positive Gram, hence determinant at least one. Its first canonical length scale is at least one, so every canonical scale is at least one. Their product, counted with ordinary rank multiplicities, is Q0^D. Every nonzero constituent has ordinary rank at least n. Thus its largest canonical length scale obeys

    eta_det(V0*)<=Q0^r<=P0^r.                         (2)

Use Chapter 35, Section 8, at the explicit rational parameter lambda=P0^r. Its bounded, verified algorithm supplies r K-independent vectors v_1,...,v_r in V0*, or recognized failure. Retry with the declared confidence budget. The bound 600D lambda is below

    ||v_j||_0<=H=2000D P0^r.                          (3)

This is the last-scale algorithm, not an assumption about an ordinary short basis. Its developed quantum queries have native rank at most r+1. Define D actual integer readings

    ell_(j,i)(z)=<z,zeta^i v_j>_0
      =coeff_0(sum_l z_l bar(v_(j,l)) zeta^(-i)),
    1<=j<=r, 0<=i<n.                                 (4)

They are injective together: the n rotations of the K-independent vectors form an ordinary basis. On the unknown first set S=F0^(-1)First(L), they satisfy |ell_(j,i)|<=B=ceil(H/2). The finite, nonempty set S is invariant under signed cyclotomic roots.

## 2. Biased isolation and one bounded row

The proved arbitrary-bias isolation lemma in the unary note states: for any fixed real bias b(z) and independent uniform integers a_(j,i) in [-R0,R0], the maximum of

    b(z)-sum_(j,i) a_(j,i) ell_(j,i)(z)

fails to have a unique gap at least Delta with probability at most

    2DB(floor(2Delta)+1)/(2R0+1).                     (5)

Its short proof conditions on all but one weight. Group words by that reading; the upper envelope has at most 2B breakpoints, since its distinct integer slopes lie in [-B,B]. A competing group within Delta of the winner forces the chosen weight within Delta of a breakpoint, including a group never maximal. Each neighborhood has at most floor(2Delta)+1 integers. Distinct words differ in some reading, so union over D coordinates proves (5).

Set Delta=32, R0=2^16 D B. Exact binary rejection with at most ceil(log2(512D)) attempts per weight has total clock-failure probability at most 1/512. Conditional on clock success the weights remain independent uniform integers, and (5) is less than 1/512.

Form the integral row g=(g_1,...,g_r) by

    g_l=sum_(j,i) a_(j,i) bar(v_(j,l)) zeta^(-i).       (6)

Write ||g||_1 for the sum of the absolute values of all rn coefficients. Each coefficient has variance at most r R0^2 H^2. Hence E||g||_1<=rn R0 sqrt(r) H. Choose before the draws

    L0=256 r^2 n R0 H,                               (7)

and reject unless ||g||_1<=L0. Rejection has probability at most 1/256. Independence from isolation is not assumed. Failed rows still have polynomial numerical coefficient bounds from the bounded weights.

## 3. Rank-one matrix perturbation

Let M be the least power of two at least 16L0^2, fixed before the weights. With e_1 the first standard column, set

    B_g=e_1 g,  A=M I_r+B_g,  F=F0 A,  V=A^(-1)V0.   (8)

Convolution by a coefficient polynomial has Euclidean operator norm at most its coefficient one-norm. Thus ||B_g||op<=||g||_1; the same bound holds at each embedding. On accepted rows, A is invertible, with singular values between M-L0 and M+L0, and

    R^r subset V,
    (M-L0)Q0<=[V:R^r]^(1/D)<=(M+L0)Q0,
    ||A^(-1)z||_0<=||z||_0/(M-L0).                   (9)

The inclusion follows from A R^r subset R^r subset V0. The determinant bound follows from the local singular values. All frame columns are actual source words. Compute their exact index, inverse transport, and original objective q_L(Fu) by field arithmetic and HNF.

The exact matrix identity

    M^2 A^(-1)=M I_r-B_g+B_g^2 A^(-1)                (10)

does not require B_g self-adjoint. For z in S the remainder in its first constant coefficient has absolute value at most

    L0^2/[2(M-L0)]<=L0^2/M<=1/16.                    (11)

Use the fixed bias b(z)=M coeff_0(z_1) in (5). By (4) and (6), the first constant coefficient of (M I_r-B_g)z is exactly its isolation score. Thus on the joint isolation and norm event, the first-track constant coefficient of u=A^(-1)z has a unique maximizing original word u_* with gap greater than 31/M^2.

All firsts have ||u||_0<=1/[2(M-L0)]<=1/M. Their set remains root invariant because A is K-linear. Its maximal first-track constant coefficient is therefore the largest absolute coefficient anywhere in that track among all firsts. Call it t. It is positive: otherwise sign invariance prevents a unique maximum. Comparison with the distinct word -u_* gives

    31/(2M^2)<t<=1/M,       31/M^2>8t^2.              (12)

This lower bound works even when the first-coordinate projection has a source kernel. Injectivity came from the full dual reading vector, not that projection.

## 4. One scalar carry isolates a complete word

For a positive half-integer c define

    C_(F,c)={u in V: c u_1 in [-1/2,1/2)^n,
       (c+1)u_1-[(c+1)u_1]_R=1}.                    (13)

Other tracks need no carry constraints. Restricting their coefficients to [-1/M,1/M] retains all firsts. The closed reference box on the first track is

    1/[2(c+1)]<=(u_1)_0<=1/(2c),
    |(u_1)_i|<=1/[2(c+1)] for 1<=i<n.               (14)

Final checks use the half-open convention in (13). Choose the half-integer immediately preceding 1/(2t), taking one full step earlier when 1/(2t) is itself a half-integer. Then u_* is centered at c and has carry exactly 1 at c+1. The strict gap in (12) keeps every competing signed coefficient below its next boundary. Another original word in (13) would have a positive constant coefficient reaching that same first boundary, contradicting the gap. This is exactly the adjacent-boundary calculation of the unary proof on the selected track; it does not constrain the remaining tracks beyond their known cap.

Hence this chamber contains exactly one complete original first, not just one coordinate or one projected direction. Zero is excluded. At the true original minimum grade its physical cap has exactly that word; that grade is neither supplied nor computed here. By (12), 1/(2t)<M^2/31, so the bank c=j-1/2 for 1<=j<=ceil(M^2) contains the required member. No quotient, image-lattice or first-word value enumeration is used.

## 5. Confidence and cost

Conditional on the verified frame and dual outputs, clock, isolation, and row-norm failure probabilities sum to at most 1/128. Use a union bound, not useful-event postselection. Independent banks amplify confidence; quantum frame and dual-vector failures have separate bounded clocks and budgets. The estimates are uniform on their actual returned data.

At fixed r and fixed frame parameters, all P0,H,B,R0,L0,M and the chamber count are polynomial numerical quantities. Exact arithmetic has fixed polynomial dependence on original bit length. The crucial last-scale bound (2) avoids an exponential ordinary-dimension factor. Quantum preparation costs strict quasipolynomial time at fixed native rank; the full additional perturbation and bank are classical polynomial work.

The output does not identify a successful member. A compatible continuous-cap metric and a complete original-word reader can subsequently be formed, but singleton occupancy does not prove a passing coefficient prefix. No numerical scan over binary-high unknown minimum grades is justified or used.

## Sources

[Chapter 42](../../manuscript/advent-2026-working/COMPACT_CANONICAL_FRAMES_AND_JOINT_FOURIER_EQUATIONS.md), at public commit 3c7aec3fed31d48eb388c8ee031699bc9e204f41, supplies the original compact frame; [Chapter 35, Sections 8--9](../../manuscript/advent-2026-working/MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md#8-independent-vectors-at-the-last-canonical-scale), supplies the paid last-scale dual algorithm. The isolation lemma, symmetric sampling, inverse-frame remainder and adjacent-carry calculation are from the [biased integral-isolation proof](BIASED_INTEGRAL_ISOLATION_AND_SINGLETON_FIRST_SHELL_CHAMBERS.md), reviewed source-draft SHA256 6021dfb71c5d7d0ca8a9acd68aa59d573eae7035b3496459625a1065cefc3048. The extension here uses acquired independent dual rows, a rank-one matrix perturbation, and the sign-pair gap in place of a unary ideal norm bound.

All work is analytical. No mathematical program, experiment, test, build, repository edit, or Git mutation was performed.
