# Sparse Hom support search through semilinear pencils

Analytical corollary, 9 December 2026. This note composes the explicitly pinned published pencil processor with support enumeration in the actual integral Hom basis; it does not reproduce that processor. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.

## 1. Operative dependency and input

The operative external dependency is the published [NONSCALAR_SEMILINEAR_PENCILS_FROM_SHORT_READING_PREFIXES.md](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/NONSCALAR_SEMILINEAR_PENCILS_FROM_SHORT_READING_PREFIXES.md), pinned to immutable commit `b38bf819e05c667348b3c0bf98699c979a5eb679`, 80 lines, SHA256 `a34382bccf6ae51af0e3b78cb9c7e4e0c9bdba0b9d605b30339851fd5ea5a68a`. Its polynomial-semilinear extension and growing-parameter paragraph supply the unknown-prime prefix search, exceptional-prime treatment, all-height residue completion and bounded-error quantum complexity used below. They are an operative published external dependency, not attribution alone. Its two-track growing family is not needed for this corollary.

Let K=Q(zeta_(2n)) have dyadic degree n, R=O_K, and let L be an actual marked projective R-lattice of fixed rank r, with its original invariant positive rational Gram q. Fix sigma of order f, put E=K^sigma, e=[E:Q], and D=nr. All ordinary source coordinates and the mark are written. Let s be the first squared normalized determinant scale, fix gamma>1, and use an input cap s<=B<=2Ds as in the pinned processor. Write beta for the total ORIGINAL input bit length. No minimum word, prime, local coefficient tuple or successful support is supplied.

Choose a K-linear realization of the source only for notation. The ordinary lattice of integral sigma-semilinear maps on L is

    H_sigma = {A in End_Z(L): A(a x)=sigma(a) A(x) for a in R}.

It is the same object as Hom_R(sigma L,L), followed by the coordinatewise sigma map. In an actual ordinary Z-basis of L, if J represents zeta and sigma(zeta)=zeta^t, it is the integer solution module of A J=J^t A. Integer-kernel normal forms therefore acquire a Z-basis A_1,...,A_d, with d=n r^2, and polynomial bit height and polynomial cost in D,beta. This uses no R-free basis and no global principal generator. Rationally the semilinear Hom space has K-dimension r^2, which proves the rank. We use this acquired ordinary basis; sparsity is relative to it and is not asserted to be basis independent.

## 2. Exact common-support coverage hypothesis

Fix 1<=k<=d. Suppose there are a nonzero x in L with q(x)<=B, ONE support S contained in {1,...,d} of size at most k, and finitely many odd prime ideals P stable under sigma, with positive precisions v_P, having the following property. At EACH place P, there is a tuple

    (lambda_(P,i): i in S) in (O_E / p_P^(v_P))^S,

where p_P=P intersect O_E, such that

    A_S(lambda_P) x = x mod P^(v_P)L,
    A_S(T) = sum_(i in S) T_i A_i,
    A_S(lambda_P) is invertible on L/PL.                         (1)

The places satisfy the same eligibility and fixed-ring interface as the pinned theorem. The coefficient tuples may differ independently at different places and depths; the support S is common to the whole witnessed product. A union of place-dependent supports works only when that union has size at most k. Require

    (N product_P P^(v_P))^(1/n) > gamma sqrt(B/s).                (2)

Under this hypothesis an input-only algorithm finds a nonzero original word y with q(y)<=q(x). In particular a single minimum satisfying (1)--(2) suffices to return an original minimum after retaining the least verified output. There is no assertion that (1)--(2) holds on every input. A returned word need not carry recovered fixed-field parameters or itself satisfy the same model: the pinned processor's honest output is a genuine original word no longer than the covered witness.

## 3. Search, locality and original-height price

Enumerate all supports of size at most k. On each S use the pinned polynomial-semilinear processor with semilinear side A_S(T), constant K-linear side Id, and the inverse-determinant gate for A_S(T). It searches all admissible local fixed-ring tuples without a numerical scan of their representatives. In the characteristic-zero and finite-field Cramer charts this gate is the additional equation u det_E(A_S(T))=1. The inverse variable supplies invertible cyclic blocks at every geometric point used by the prefix argument. On small prime products one tests invertibility on each first layer. A support with identically zero determinant simply has no gated chart; all its failed work is charged.

The parameter polynomial has degree one in the source matrices, though its determinant has degree at most rf. Every A_i is an actual integral source map. Multiplication by an element of O_E preserves L, so integral parameter lifts preserve integrality. Only reductions of such parameters are used locally; the local fixed-ring quotient makes them exactly the parameters in (1). There is no bounded global parameter-height assumption and no need to acquire a single global tuple that works at every place.

For clarity in rank one, realize L=I as a fractional ideal. Write A_i(x)=d_i sigma(x), with d_i in I/(sigma I). At a named stable P choose any ACTUAL local generator b of I_P and write x=b xi. Then the local coefficient of A_i is c_i=d_i sigma(b)/b. Equation (1) is

    (sum_(i in S) lambda_(P,i) c_i) sigma(xi)=xi mod P^(v_P).     (3)

When xi is a local unit, (3) says that xi/sigma(xi) is represented on this support; equivalently the unnormalized multiplier is x/sigma(x). These two ratios differ by sigma(b)/b as displayed. For nonunit xi retain (3), rather than canceling a factor and silently losing precision. Neither the local generator nor a global generator of I is an input to the support search; local frames are acquired inside its named-prime stages. For higher rank the same statement uses actual local bases and matrices, with no scalar-ratio reduction.

There are at most (d+1)^(k+1) supports. Put N=k+r+2. The pinned uniform processor has cost D^{O_r(N^2+eN)} poly(beta), apart from its already charged marked setup and amplification. Multiplication by the support count gives

    (d+1)^(k+1) D^{O_r(N^2+eN)} poly(beta).                      (4)

The original-height exponent is absolute and does not grow with k: the Hom basis comes from one polynomial-size integer kernel; subsequent minors, Macaulay systems and certificates use the pinned determinant bounds against that original input. Every empty prefix, exceptional prime, small-product tuple and final false source candidate is included. Amplifying over all supports costs only polynomial factors in their log count and the requested log inverse failure probability. At fixed r,e,gamma and k=O(sqrt(log(2n))), (4) and the marked calls are strict quasipolynomial, 2^{O(log^2(2n))} poly(beta). More generally the pinned conditions N^2=O(log(2n)) and eN=O(log(2n)) suffice.

## 4. Scope and relation to the supplier question

This is an actual search over input-generated sparse Hom supports and all their unknown local fixed-field coefficients. It can use a single large place or a sufficient product of small places and depths. It is not sampling a supplied winning index, not enumerating binary-large coefficient ranges, and not imposing a small Archimedean operator norm on A_S(lambda). The preserved original metric is used for the cap, short readings and final completion, with actual source membership checked on every output.

The pinned pencil theorem already supplies the essential algebraic prefix mechanism. The additional observation here is that a complete ordinary integral Hom basis makes every sparse support an acquired, uniformly priced polynomial-semilinear family, including nonfree source modules. No completeness statement for sparse representations is proved. In particular there is no claim that an arbitrary minimizing word's local ratio or vector relation admits k=O(sqrt(log n)) common support with invertible coefficient matrix and adequate product (2). Sparse tensor indices, cap-only nonlinear maps, arbitrary affine sections and general semilinear coverage are outside this corollary.

Full analytical coverage through (4), Sections 1–4. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.
