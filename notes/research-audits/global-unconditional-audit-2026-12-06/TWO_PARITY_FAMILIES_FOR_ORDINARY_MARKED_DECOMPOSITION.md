# Two parity families give complete ordinary marked decomposition

Analytical companion, 9 December 2026. No mathematical execution was used for this analytical audit. This composes the existing fixed-ring-rank isometry algorithm with two complete kinds of integral orthogonal split. It gives no new general decomposition asymptotic and no bound on terminal indecomposable dimension. Working-copy reviews: all four FULL saved-copy analytical reviews PASS. Final repository-copy and exact README reviews: all four FULL analytical reviews PASS.

## 1. Source and operative algorithm

The source is L=Z^D with a rational positive Gram G and an integral isometry J satisfying J^n=-Id, where n is a power of two and D=rn. The native rank r is fixed. Clear a common positive denominator of G for isometry calls, while retaining the original rational Gram for all reported energies. Let beta include every original matrix entry and the requested error parameter.

We use [Theorem 31.5 and its one-sided output definition](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartFive.lean#L291). On two integral marked lattices of dimension d=sm, m dyadic, it returns actual intertwining isometries and generators of an actual scalar-linear isometry subgroup. With probability at least 1-epsilon their cosets exhaust all intertwining isometries. Its explicit bound is a sum of

    d^(2 log_2 d) beta^C
    and 2^(s(s+1)/2) s^(3 log_2 d) d^((5/2)log_2 d) beta^C.     (1)

Here C is a fixed original-bit exponent. We use only s<=r. The primary definitions and this exact statement were reopened directly; no formal proof was executed. The source degree-one case m=1 is allowed by its parameter a=0. There the mark is -Id and only the commuting family below is used.

Prior credit: [INDECOMPOSABLE_REDUCTION.md](../../INDECOMPOSABLE_REDUCTION.md) already applies the general quantum decomposition theorem to the same exact objective. [HIDDEN_QUATERNARY_DECODING.md](../../HIDDEN_QUATERNARY_DECODING.md) uses the two intertwining problems (G,J) to (G,+/-J) for a different hidden-coordinate descent. [BLIND_SMALL_GLUE_FRAMES.md](../../BLIND_SMALL_GLUE_FRAMES.md) gives the explicit group enumeration argument reproduced next. Their reviewed SHA256 identities are respectively dab3746c862a03a13f17209c5ec66e4570e6c0cec3f61569399163c51a88ba8d, a1875e9a79af93ddfeb7fb7b9d8d6a153d44a80f39da93e8c5ea51635697deb2, and 71028160d538bd994d231650f4f10b501a34babe4b53f7a8176462fac8263428. The new point here is completeness of these two MODULO-TWO parity families for ordinary integral decomposition, rather than a hidden-code promise.

## 2. The two fully enumerable families

At a node with source M, original restricted metric, mark A of degree m and native rank s, enumerate all integral isometries satisfying either SA=AS, or, when m>=2, SA=-AS. Expand the coset/group representation from Theorem 31.5. Recheck exact integrality, bijectivity, the Gram and intertwining equations. Retain only maps satisfying

    S^2=Id,  S!=Id,-Id,  and  (Id-S)M subseteq 2M.             (2)

Then P_+=(Id+S)/2 and P_-=(Id-S)/2 are complementary integral orthogonal projectors. Their image lattices are their actual saturated eigensections, and M is their integral orthogonal direct sum. These tests make every accepted split sound even if a completeness call misses other maps.

For completeness, the full list has polynomial length at fixed s. The scalar-linear isometry group embeds faithfully in GL_s(C) through one field embedding. It is finite and can be made unitary. Every eigenvalue is a root of unity of order h with phi(h)<=d, since the underlying ordinary matrix is rational of dimension d. The elementary bound h<=2 phi(h)^2 implies that all such eigenvalues lie in a set Omega of size <=4d^4+1. The complex span of the group is an adjoint-closed algebra of dimension at most s^2; its trace pairing is nondegenerate. Select a basis g_i from the group. The tuple tr(g g_i) separates its elements, and each entry has at most |Omega|^s possible values. Therefore

    |Aut_(Q[A])(M)| <= (4d^4+1)^(s^3).                       (3)

Any nonempty anticommuting list is one torsor under this group. Exact group traversal and coset expansion therefore cost polynomial time in d and the written matrices for fixed s. Deduplicate matrices and bound all work, including incomplete outputs, by these verified group sizes and the primary call budget. The named-residue isometry routine in [AFFINE_SEMILINEAR_MAPS_IN_DENSE_TOWERS.md](https://github.com/sashakolpakov/hooiwagen/blob/df181a81d4b4a8c57b41499d9b58014b8df476f2/research-audits/dyadic-single-row/AFFINE_SEMILINEAR_MAPS_IN_DENSE_TOWERS.md), SHA256 c19b3918e998d8c4bc05f2c2f740f5c3ef93212f381576b6bef77b764f092e91, gives an alternative supplier in ranks two and three, but is not operative for the all-fixed-rank statement here.

## 3. Why a decomposable node always passes one family

The finest ordinary integral orthogonal decomposition is unique up to order. One elementary description uses vectors that admit no decomposition into two nonzero orthogonal lattice vectors. They span the lattice by repeated energy descent. Their nonorthogonality graph has mutually orthogonal connected spans; these are exactly the indecomposable factors, so every isometry permutes them. This argument concerns existence and uniqueness only; it is not an enumeration step.

The mark A permutes these factors. Since A^m=-Id and -Id preserves each factor, each orbit length divides m. If there are at least two orbits, take S to be +Id on the sum of one orbit and -Id on all others. It commutes with A and satisfies (2). If there is exactly one orbit of length h>1, h is even. Number its factors M_j=A^j M_0 and set S=(-1)^j on M_j. Then SA=-AS, S^2=Id, and both parity projectors are integral. It again satisfies (2). Thus, on complete isometry lists, failure of both tests is equivalent to ordinary indecomposability.

For a commuting split, both children remain marked by A. Irreducibility of X^m+1 implies their positive native ranks s_+,s_- satisfy s_++s_-=s. Recurse on BOTH children: their minima need not agree. For an anticommuting split, A exchanges the two eigensections isometrically; recurse only on the plus child with mark A^2 and native rank s, then transport every returned factor to the minus child by A. Its field degree is m/2 and its ordinary dimension is d/2.

These choices need no search over splitting paths. Any accepted split is an actual orthogonal direct sum; completeness applies anew to each child. At m=1 the second case is absent, but every nontrivial ordinary decomposition supplies the first case because A=-Id.

## 4. Original-coordinate heights, calls and failures

Keep every retained node as an actual orthogonal summand of the original L, with its cumulative projector P in the original integer coordinates. A product along the nested chain is again the original-metric orthogonal projector onto that child and is integral on L. If e_i is an original basis vector, then

    q(P e_i)<=G_ii,   ||P e_i||_2^2<=G_ii Tr(G^-1).           (4)

The right side is a rational number with polynomial bit height in the original data. The columns P e_i generate the entire child lattice. Compute its HNF basis from those columns and refresh its Gram and mark from the original matrices. Integer-minor/HNF bounds give polynomial original heights. The current mark is a restriction of an original power J^j with j<=n; its original-coordinate columns obey the same isometry/eigenvalue bound. The restricted integral matrix is recovered by exact linear algebra in the refreshed basis. This resets heights at every node rather than iterating an input-bit exponent through the depth. Each original-coordinate isometry used during finite group traversal also has this uniform physical bound.

A commuting split increases the number of retained native-rank branches and preserves their total native rank. An anticommuting split keeps one isometric child, preserves native rank and halves degree. Charging the potential s(1+log_2 m) bounds anticommuting nodes by r log_2 n; at most r-1 commuting splits occur. Including leaves gives O(r(1+log n)) nodes and at most two primary calls per node. Expanding the transported copies to output the full decomposition has at most D factors and polynomial output size.

Give each primary call completeness error at most epsilon/[4r(1+log_2 n)]. The union bound applies to adaptive nodes because the contract holds on every current written input. Every returned split and the final orthogonal direct sum are verified exactly. With probability at least 1-epsilon all reported terminal factors are indecomposable; an incomplete call can cause an early stop, so indecomposability of a reported leaf is not a deterministic certificate. All primary calls have bounded work, and all candidates, discarded maps and group traversals are charged. For fixed r the total is

    2^O_r(log^2(2D)) poly(beta),                              (5)

with a fixed exponent on the ORIGINAL written height. This is a bounded-error quantum result. No claim that the same acquisition is classical follows from these inputs.

## 5. Exact minimum scope and provenance

An original shortest word lies in a single ordinary orthogonal indecomposable factor. The procedure retains at most r representative branches, and every omitted anticommuting child is an explicitly known isometric copy. Thus exact SVP in the terminal representatives, followed by comparison in the original Gram and transport, solves the original minimum. If their ordinary dimensions are b_i, the additional exact cost is sum_i 2^O(b_i) poly(beta). For all ties, after finding the minimum, solve CVP in each class modulo three times the factor: two distinct minimum words cannot belong to one class, since their distance is at most twice the minimum length whereas a nonzero difference in that class has at least three times that length. These dimensions can be large. The construction supplies neither an automatic small-dimensional section nor a new all-input SVP algorithm.

This is the complete two-family repair to the literal higher-rank no-parity-lift stopping test. The [explicit rank-two companion](RANK_TWO_LIMIT_OF_UNARY_PARITY_LIFT_DECOMPOSITION.md), whose reviewed private predecessor has SHA256 16af5578367f079ba91775ff49cf08d9a4a49e211edd25d4a1da014b29482ad8, is split by its K-linear family, although its tau-family is empty. The [unary external prescribed-generator decomposition](https://github.com/sashakolpakov/hooiwagen/blob/df181a81d4b4a8c57b41499d9b58014b8df476f2/research-audits/dyadic-single-row/DYADIC_SYMMETRIES_AND_ORTHOGONAL_IDEAL_DESCENT.md) is a stronger classical result in native rank one; it is not used as a higher-rank isometry oracle.

The operative general input is the published isometry theorem, not an unverified supplier or numerical fixture. General quasipolynomial ordinary decomposition was already available from Theorem 31.1 and [INDECOMPOSABLE_REDUCTION.md](../../INDECOMPOSABLE_REDUCTION.md). The purpose here is to make the two complete parity choices, their original-metric preservation and their fixed original-height cost explicit.

Full analytical coverage through (5), Sections 1--5. Working-copy reviews: all four FULL saved-copy analytical reviews PASS. Final repository-copy and exact README reviews: all four FULL analytical reviews PASS.
