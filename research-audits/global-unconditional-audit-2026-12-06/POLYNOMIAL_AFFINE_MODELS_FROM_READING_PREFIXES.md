# Polynomial affine models from bounded reading prefixes

Analytical companion, 9 December 2026. This note replaces the global semilinear rank bound by local minor charts and allows polynomial affine offsets in the original ordinary lattice. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.

## 1. Input, witness and output contract

Let L be a written projective lattice of fixed rank r over a dyadic cyclotomic ring, with positive invariant rational source Gram, ordinary dimension D=nr, and first squared canonical scale s. Supply s<=B<=2Ds and a fixed gamma>1. Use the ORIGINAL ordinary integral basis to identify L with Z^D. Give explicitly written integer polynomial entries of a D-by-D matrix M(T) and vector b(T), in k variables T. Their numerical degrees are at most D^c for a fixed c; every coefficient and monomial is charged to the original input length beta. This is not a succinct arithmetic-circuit input convention.

Fix an integer a0>=0 independent of D, and put G0=gamma sqrt(B/s). Suppose some nonzero x in L with q(x)<=B admits, for distinct rational primes p and depths v_p>=1, parameter tuples t_p in (Z/p^(v_p)Z)^k such that

    M(t_p)x=b(t_p) mod p^(v_p)L,
    rank_Fp M(t_p mod p)>=D-a0,
    product_p p^(v_p)>G0.                                  (1)

All rational primes, including two, are allowed. The matrix need not be invertible, semilinear, or compatible with the mark. There is no rank condition away from the witnessed local tuples. Its high-nullity parameter loci may be discarded entirely.

There is a search which, under (1), returns a nonzero ORIGINAL lattice word of grade at most q(x), with the marked routines' amplified success probability. It may also find a source word without this promise. Every returned word is checked for source membership, nonzero value and cap. It does NOT promise to recover any t_p, or that its returned word belongs to the modular model. Failure to return a word is not a universal minimum or model-emptiness certificate.

For N=k+a0+1, the bounded-error expected quantum cost is

    2^{O_r(log^2(2D))} (2+D)^{O_(a0,c,gamma)(N^2)}
           (beta+1)^C,                                    (2)

where C is fixed independently of k,D,beta. Thus k^2=O(log(2D)) gives strict quasipolynomial cost at fixed r,a0,c,gamma. All rejected branches and finite trials are included. The statement is a paid model reader, not an assertion that every input has a minimum satisfying (1).

## 2. Operative short-reading and completion contracts

The marked independent-vector/transference interface gives D independent integral dual forms of norm at most Phi_D D/sqrt(s), Phi_D=O_r(D). Saturate them to a full ordinary basis ell_1,...,ell_D of L^#. One elementary construction uses their coordinates: the actual dual is a rational superlattice of Z^D, whose successive coordinate-prefix quotients have a positive rational generator at most one. Choose triangular lifts and subtract earlier INTEGER unit vectors to put their earlier coordinates in [-1/2,1/2]. These lifts form a full basis and increase the maximum physical norm by at most D. HNF supplies them with polynomial original-data height. Consequently every through-B word has all integer readings ell_i(x) in a common interval [-R,R], with R=D^{O_r(1)}. Outward rounding from the measured norms supplies an actual finite alphabet S of this size. The full reading matrix is unimodular in the original lattice basis, so it is injective over Q and invertible modulo EVERY rational prime.

The height assertion is independent of the time spent acquiring the frame. For the original rational Gram G put eta=1/Tr(G^{-1}); every integral sublattice has normalized squared determinant at least eta, so s>=eta. The displayed physical bounds and G bound the integer coordinates of the dual rows by numbers of polynomial bit length in D,beta. The rational superlattice and its normal forms therefore have the same height property.

For any positive integer u>G0, the source uL has squared first scale u^2 s. The marked arbitrary-target list through radius u sqrt(s)/gamma covers B in every attained coset y+uL. Its fixed-rank quasipolynomial cost is polynomial in the written input height, including log u and the coset. Detectable failures and the completeness probability are handled by the inherited marked contract and amplification over all calls; every returned vector is verified in the original Gram. This is the only completion interface needed below. It does not enumerate u or its residue group unless that enumeration is explicitly charged.

These are operative, not merely historical, dependencies. The prefix framework is the published [NONSCALAR_SEMILINEAR_PENCILS_FROM_SHORT_READING_PREFIXES.md](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/NONSCALAR_SEMILINEAR_PENCILS_FROM_SHORT_READING_PREFIXES.md), pinned to immutable commit `b38bf819e05c667348b3c0bf98699c979a5eb679`, 80 lines, SHA256 `a34382bccf6ae51af0e3b78cb9c7e4e0c9bdba0b9d605b30339851fd5ea5a68a`. Its marked preparation and completion use [PRIMITIVE_PAIRED_FRAMES.md](../../PRIMITIVE_PAIRED_FRAMES.md) (SHA bdfef74bd9d8ceacde9ec3312337deaab55cbdb30361bee7bba4329f5a609f1d), [SMALL_ADDITIVE_RESIDUE_FAMILIES_IN_ANY_MARKED_LATTICE.md](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/SMALL_ADDITIVE_RESIDUE_FAMILIES_IN_ANY_MARKED_LATTICE.md) (SHA ec7dd7c610d6ffa23e478c91f805f44b75d49a0e3393d65752bedcd8b2cc1a3d), and [HN_DECODING_INDEX.md](../dyadic-single-row/HN_DECODING_INDEX.md) (SHA c501663870d9d6ffd23a772945ac16dac7018543ccda59388e3d194ea770f9cd). The pencil and small-additive proofs are published external dependencies at the pinned commit; their files are not copied into this checkpoint.

## 3. Charts, image size and feasibility certificates

For each 0<=a<=min(a0,D), choose D-a rows and columns and let delta(T) be the corresponding minor. There are D^{O(a0)} charts. Use variables T, the a omitted word coordinates z, and w with w delta(T)=1. If the chosen rows are I and columns J, Cramer's rule writes the other coordinates as

    x_J=w adj(M_(I,J)(T)) [b_I(T)-M_(I,J^c)(T)z],
    x_(J^c)=z.                                             (3)

Impose the remaining a equations of M(T)x=b(T). The empty minor has determinant one. The number of variables is at most N; the degrees are d=D^{O_c(1)}, enlarged to at least three. The inverse is determined by T, so each chart domain has dimension at most k+a, and each constructible source image, or linear projection of it, has closure of dimension at most k+a0 and total component degree at most d^{O(N)}. Indeed affine Bezout bounds the parameter variety; pull back general image hyperplanes and slice generic positive-dimensional fibers in the parameter space to bound image degree by domain degree times d to the parameter dimension. This estimate charges no factor per added reading and holds over every algebraically closed field.

For a variety of total component degree Delta and dimension at most t, its intersection with an arbitrary product of alphabets of size at most H has at most Delta H^t points. On each positive-dimensional irreducible component choose a nonconstant coordinate and slice at each alphabet value; each slice lowers dimension and has total degree at most the original component degree. Induction proves the claim. Thus every reading PREFIX has at most d^{O(N)} |S|^{k+a0} distinct attainable tuples in any one chart, over Q or any finite characteristic.

Test prefix feasibility over the ALGEBRAIC CLOSURE of the current field. The chart and reading equations have at most N variables, O(D+a0+1) equations and degree at most d. Omit zero equations and handle nonzero constants directly. Replace every equation F of degree two by X_1 F and (X_1-1)F; their difference is F, so the ideal is unchanged in every characteristic and both replacements have degree three. Repeat this degree check after finite reduction. [Kollar, Theorem 1.5 and Corollary 1.9](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Kollar/kollarnullstellen.pdf#page=4) then bounds the product degrees of a unit identity by (2d)^(N+1). A coefficient linear system at that degree decides whether 1 lies in the ideal, including positive-dimensional cases.

The Macaulay system has D^{O(N^2)} rows and columns. Integer chart coefficients, original reading coefficients and digit values have polynomial original-height bounds; determinant construction in N variables has D^{O(N)} cost. Rational elimination and determinant bounds therefore give D^{O(N^2)} (beta+1)^C1 output bits for a fixed C1. If the test over Q fails, clear its rational unit-identity coefficients to obtain

    0!=c in Z,       c=sum_j U_j F_j in Z[T,z,w].            (4)

Its bit length has the same bound. Factor every nonzero c quantumly, verifying factors and products. These operations depend polynomially on bit length, not numerical |c|. The finite-field test has the same matrix size and polynomial cost in log p. No root tuple, irreducible component or algebraic point needs to be enumerated.

## 4. Discovering and processing a large prime

In each characteristic-zero chart start with the empty prefix, test initial feasibility, and then try EVERY digit in S after every surviving reading prefix. Record (4) at every failed test. At a full surviving tuple the complete readings reconstruct a unique original rational vector; test membership, nonzero value and the cap, retaining every valid candidate. In fact the unimodular reading basis makes every integer tuple an integral source vector; the explicit check also fixes the intended output convention.

Suppose a witnessed prime p>G0 occurs in (1). Its first-layer rank condition makes at least one indexed chart valid at the true parameter tuple. Follow the digits of the ORIGINAL x through that chart. If all prefixes survive over Q-bar, the exact vector x is reconstructed. Otherwise its first failed prefix has an integral certificate (4). The true residue x, parameters and inverse minor solve all its equations modulo p, so p divides c. The prime is therefore discovered. This uses no lifting of a residue parameter tuple to characteristic zero. Since the matrix, offsets and readings are written integrally in the actual ordinary source basis, there is no additional omitted chart-index prime.

For each discovered p>G0 run the same chart-prefix procedure over Fp-bar with the alphabets S reduced and deduplicated modulo p. Full tuples determine actual residues y in L/pL by the unimodular reading matrix. Price each y+pL with the original marked shifted list through B. In particular the true residue of x is included and its coset call returns a word of grade at most q(x) on successful completion. Empty and extraneous residues are charged. The zero residue contains no nonzero through-B word because p^2 s>B.

There is a deliberate output distinction. The prefix equations may have parameter solutions only over the algebraic closure, not over Fp itself. No algorithm for extracting base-field parameters is invoked. Decoding the resulting ACTUAL source residue is still sound, since the required result is an original nonzero competitor, not a word certified to satisfy the polynomial model. The same distinction applies to characteristic-zero prefixes. A stronger returned-model or parameter-recovery contract needs separate work.

Each chart and field has at most O(D d^{O(N)} |S|^{k+a0+1}) tests, including failed children. Certificate prime counts and their total written bit length are bounded by the certificate heights. The finite second pass therefore multiplies only a fixed number of bounds of the type in (2); it does not introduce beta in an exponent depending on k. Large prime values are never scanned numerically.

## 5. Products of small rational prime powers

If every prime in a witnessed product has p<=G0, retain factors, allowing repetitions, until the rational product u first exceeds G0. Then G0<u<=G0^2<=2gamma^2D. Truncate the original local tuples to the retained depths; the affine congruences and first-layer rank gates survive. Enumerate all positive integers u in this numerical range and all k-tuples t modulo u. This costs D^{O_gamma(k+1)} trials, including factorization of these bounded integers. For every p dividing u test rank M(t mod p)>=D-a0; discard tuples failing any gate.

At each retained tuple solve M(t)x=b(t) modulo u by ordinary normal forms. The answer is empty or an attained affine coset of a kernel. At p the first kernel layer has dimension at most a0. At every further depth two lifts differ by a multiple of a power of p; dividing that difference by the power injects its choices into the first-layer kernel. Hence

    |ker(M(t):L/uL -> L/uL)|<=u^{a0}.                     (5)

CRT proves the product bound even for a singular matrix. Enumerate these at most D^{O_gamma(a0)} attained residues and complete their actual uL-cosets through B. The true retained tuple and residue are present. The margin u>G0 is exactly the shifted-list margin in Section2, so a successful call returns a competitor of grade at most q(x). This step covers p=2 and all retained depths; no semilinear fixed-ring calculation is needed.

## 6. Cost, failures and coverage boundary

The chart number, image/grid bound, Macaulay matrices, certificate prime factors and bounded-product trials give (2), in addition to the fixed-rank marked setup and shifted-list calls already displayed there. Coefficient construction, rational elimination and integer normal forms involve a fixed number of determinant-bounded operations on D^{O(N^2)}-sized data. Thus C is absolute with respect to k and D; it is not an iterated beta exponent. The logarithm of the call count is O_r(log^2(2D)+N^2 log(2D)+log(beta+1)), which prices amplification of every marked call and verified factorization. All false charts, failed digits, irrelevant primes, inconsistent congruences, empty cosets and nonminimum outputs are counted. Compare all verified nonzero through-cap outputs in the original Gram.

This companion extends the pinned pencil proof to arbitrary polynomial affine INTEGER models on rational prime-power quotients, with a rank gate only where a witness is used. It does not assume a global low-nullity theorem, and its charts intentionally miss the high-nullity loci. It does not acquire a model guaranteed to capture an original minimum, does not prove universal coverage, and does not recover unprovided local parameters. The existing mark is used for short readings and source-coset completion, not for a commutation property of M(T).

Full analytical coverage through (5), Sections 1–6. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.
