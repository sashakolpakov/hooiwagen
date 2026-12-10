# Balanced dyadic towers produce an actual short primal and dual basis

Analytical note, 10 December 2026. Reviewed private precursor SHA256 c24fc5c772808b362dfa31882606fbdccca077a64933ae177ebdbc3a1a2dc513. Complete-content analytical reviews PASS: full private proof and exhaustive publication deltas reviewed by all four agents. Root asked whether the available quantum module algorithms could acquire the low Gram--Schmidt spread needed by a generic Seysen argument. The proof auditor proposed the balanced half-field split; root and the Socratic peer independently checked its determinant inequalities and the block-centering construction. The latter makes a separate Seysen algorithm unnecessary. This note concerns unary marked lattices only. It does not claim exact SVP, a new bounded-reading representation, or novelty of recursive number-field reduction. The proof was developed analytically without mathematical programs or numerical experiments.

## 1. Exact statement and the imported quantum operation

Let n be a power of two. The input is L=Z^n with a positive rational Gram matrix G and an integral isometry J whose minimal polynomial is X^n+1. Thus L is a unary module lattice over R=Z[zeta_(2n)], with zeta acting by J; no free ideal generator is supplied or needed. Write delta(L)=covol(L)^(1/n)=(det G)^(1/(2n)). A basis matrix below maps ordinary coefficient vectors to the physical Euclidean space; statements about its operator norm are intrinsic and require no computed irrational square root of G.

There is an algorithm using the primary quantum Theorem B(b), and otherwise deterministic rational and integer linear algebra, that returns U in GL_n(Z). If B is the resulting physical basis, it satisfies

    ||B||_op <= F_n delta(L),   ||B^(-1)||_op <= F_n/delta(L),
    F_1=1,   F_d=16d^2 F_(d/2),   F_n=n^(log_2 n+5).          (1)

In particular every primal basis vector has length at most F_n delta(L), every dual basis vector has length at most F_n/delta(L), and the physical basis condition number is at most F_n^2. Since log F_n=O(log^2(2n)), these are quasipolynomial factors. The Gram of the returned basis lies between delta(L)^2 F_n^(-2) Id and delta(L)^2 F_n^2 Id. The total cost is exp(O(log^2(2n))) times a fixed polynomial in the ORIGINAL written bit length beta. In the bounded-time version the algorithm returns either a correct basis or recognized failure, with whole-tree success probability at least one half; repeating on failure gives the same bound in Las Vegas expected time. Intermediate descriptions can have quasipolynomial dimension factors in their bit heights; the exponent on beta does not grow with the depth.

The one quantum operation used at a node M of degree d is a nonzero x in M with ||x||<=Phi_d delta(M), where Phi_d=(sqrt(d)+7)^2/(2pi)<16d. Primary Theorem B(b) actually returns d independent vectors satisfying its successive-slope bounds. A unary module lattice is ordinarily semistable: its canonical filtration terms are scalar-invariant, while its rational scalar representation is irreducible. All of its canonical normalized determinants therefore equal delta(M), and the first returned vector suffices. The theorem uses ring rank one and auxiliary rank k*=2 at EVERY node, including projected nodes. Its sampler hypothesis is supplied by primary Corollary 1.5. We inherit the primary algorithm and its stated error/cost convention, rather than claiming a new sampler or a classical implementation. The weaker bound needed in this proof can also be checked by the exact rational inequality q_M(x)^d<=(16d)^(2d) det G_M; no numerical computation of delta(M) is required.

## 2. One balanced split

At a node of degree d>=2 put m=d/2 and K0=Q[J^2], a field of degree m. Choose the nonzero vector x just described and let

    V=K0 x,    A=M intersect V,    P=orthogonal_projection_(V^perp)(M).

Compute A by rational elimination and integer saturation. It is primitive of ordinary rank m, so P is a rank-m lattice and the exact sequence of ordinary integer groups splits. Both A and P carry the induced isometric action of J^2 and are unary over the lower dyadic ring. Indeed V and V^perp are J^2-stable; the induced rational representations have the irreducible degree-m polynomial X^m+1. All metrics and induced marked actions in written integer bases are rational and explicitly computable. An integral splitting over the number ring is NOT asserted.

The m independent vectors x,J^2x,...,J^(2m-2)x lie in A and have equal norm. Hadamard's inequality gives delta(A)<=||x||<=Phi_d delta(M). Conversely V and JV are complementary rational half-fields, so A+JA is a full-rank sublattice of M. The isometry J gives equal volumes to its two summands, and the Gram determinant inequality gives

    covol(M) <= covol(A+JA) <= covol(A)^2.

Since the ordinary dimensions are d and m, this implies delta(A)>=delta(M). Exact covolume multiplication for the primitive sublattice and its orthogonal quotient gives covol(M)=covol(A)covol(P). Consequently

    delta(M) <= delta(A) <= Phi_d delta(M),
    delta(M)/Phi_d <= delta(P)=delta(M)^2/delta(A) <= delta(M).   (2)

The lower bound uses the actual marked symmetry, not integrality or unimodularity of the metric. It is valid for every weighted unary node produced by recursion. The determinant inequality itself already appears in WEIGHTED_DIVISOR_DESCENT, equation (7), for an arbitrary half-field line. The present use selects that line by the short-vector call and keeps BOTH the intersection and the orthogonal quotient.

## 3. Exact block centering controls the inverse as well

Recursively construct actual ordinary bases B_A of A and B_P of P. Lift the columns of B_P arbitrarily to M using the exact primitive quotient. Together with B_A they form an ordinary basis of M. In the orthogonal physical decomposition V direct-sum V^perp, these columns initially have block form [[B_A,B_A C0],[0,B_P]]. The entries of C0 are rational: if the lift matrix is Z, they are computed from the exact matrix (B_A^t G B_A)^(-1) B_A^t G Z in the written parent chart.

Round each entry of C0 to an integer and subtract the corresponding A-basis combination from the associated lift. The rounded matrix C has every entry in [-1/2,1/2]. This is an integral unimodular column operation on the full parent basis, and it leaves the projected basis unchanged. Thus

    B = diag(B_A,B_P) T,    T=[[Id,C],[0,Id]],
    T^(-1)=[[Id,-C],[0,Id]],    ||T||_op,||T^(-1)||_op <=1+m/2.  (3)

The last inequality uses ||C||_op<=||C||_F<=m/2 and the triangle inequality for Id plus its off-diagonal block. It is independent of the conditioning of either child basis. In particular it does not confuse the maximum squared column norm with the operator norm of a whole child block.

For d=1 the generator of the rank-one integer group is its basis, with physical length delta(M) and inverse length 1/delta(M). Suppose (1) holds in degree m. By (2), both child primal operator norms are at most Phi_d F_m delta(M); both child inverse operator norms are at most Phi_d F_m/delta(M). Applying (3), and then Phi_d<16d and 1+m/2=1+d/4<=d for d>=2, proves (1) in degree d. If n=2^h, the product of 16d^2 over d=n,n/2,...,2 is 2^(h^2+5h), proving the explicit expression for F_n. There are n leaves and n-1 internal nodes. No sequential n-step accumulation of poorly controlled upper-triangular coefficients occurs; the number of block levels is log_2 n.

For completeness, if the recursively ordered basis is used without the final block centering, its Gram--Schmidt lengths still concatenate those of A and P. Each leaf length therefore lies between delta(L)/product_level Phi_d and delta(L)product_level Phi_d. Thus the construction also acquires a quasipolynomial Gram--Schmidt spread. Formula (3) gives the stronger simultaneous operator bounds directly, without importing a generic algorithm for Seysen reduction.

## 4. Fixed original-height exponent

Here are explicit reasons that the logarithmic recursion does not replace beta by beta^(C^log n). At a node use h>=1 as the maximum numerator/denominator bit height of its rational Gram and integer action matrix, including its dimension encoding. Matrix sizes are at most d. Clearing all Gram denominators costs only d^{O(1)}h bits. A positive rational determinant is at least the reciprocal of its denominator, while the largest eigenvalue is at most d times the largest entry. Therefore

    |log_2 delta(M)| + log_2^+(1/lambda_min(G_M))
        <= d^{O(1)}(h+1).                                  (4)

If x is returned by B(b), its INTEGER coordinates satisfy ||x||_2<=||x||_physical/sqrt(lambda_min(G_M)). Its shortness and (4) bound each coordinate's bit height by d^{O(1)}(h+1). We use this actual output bound, not an arbitrary polynomial upper bound on the running time of the oracle as an iterated height estimate. Computing the at most d powers of J needed for the orbit also has height d^{O(1)}(h+1).

Integer kernels, saturation, and completion of a primitive subgroup to an ordinary unimodular basis can be performed with determinant-bounded normal forms. In these bounds the logarithm of every relevant minor is at most d times the largest entry bit height plus O(d log d); the HNF/SNF basis and completion transformations have bit heights bounded by a fixed polynomial in d times that entry height. This is the usual exact normal-form size bound, not enumeration of a quotient index. Applied to the orbit span, it supplies an adapted parent basis [V_A,V_P] of that height. The A Gram is V_A^t G_M V_A; the P Gram is the rational Schur complement in the adapted Gram. The induced actions are the diagonal blocks of the conjugated J^2. Rational inversion uses adjugates and determinants, so these child data obey a single bound

    h_child <= (d+1)^C (h+1)                               (5)

with an absolute C. This is also the size analysis of primary Appendix A.1 and Lemma C.1 with the entry-height dependence made explicit through their minor/eigenvalue proofs. No number-field principal-ideal algorithm or factorization is needed for these operations.

Iterating (5) down one path of length log_2 n gives h_node<=exp(O(log^2(2n)))(beta+1). Consequently every B(b) input has this bound times a polynomial dimension factor. Its fixed bit exponent, and each fixed exponent of rational/HNF processing, still give exp(O(log^2(2n))) beta^{O(1)} over all at most 2n-1 nodes.

Primary Definition 9.8 permits recognized failure with probability at most one half per bounded-time B(b) invocation, and never an incorrect nonfailure answer. For n>=2 allow ceil(log_2(2(n-1))) independent attempts at each of the n-1 internal nodes, stopping at its first success. Conditional on any successful earlier history, exhaustion at that node has probability at most 1/(2(n-1)); a union bound gives whole-tree success at least one half. If a node exhausts its attempts, return recognized failure instead of a partial basis. This O(log n) overhead is absorbed in the displayed bound and charges every failed attempt. For n=1 there is no quantum call. Independent whole-tree restarts have expected count at most two and return a correct basis with probability one.

The upward lifting and rounding also keep this height bound. One can bound the returned child basis coordinates from (1) and its input Gram's least eigenvalue, linearly in the child input height with a polynomial dimension factor. Its unimodular inverse has minor bounds of the same form. Computing C0 and subtracting its rounded integer entries therefore requires only the corresponding determinant-bounded rational operations. At the root, (1) and (4) even give polynomial(n)(beta+1) bits for the final integer U and its inverse, since log F_n=O(log^2 n). The quasipolynomial intermediate factor is not iterated as a power of original beta. Every computation takes place in an exact rational chart; physical orthonormal coordinates are used only to prove the inequalities.

## 5. What this does and does not add

For a canonical unitary source G is integral unimodular and delta(L)=1. Put G'=U^t G U and J'=U^(-1) J U. The matrices G', G'^(-1) and J' are integral, and every entry has absolute value at most F_n^2=n^(2log_2 n+10). For the first two this follows from (1) and unimodularity. For the third, the marked action is physically orthogonal, so ||J'||_op<=||B^(-1)||_op||B||_op<=F_n^2. Hence the exactly isometric marked presentation (G',J') has O(n^2 log^2(2n)) total bits, independent of the ORIGINAL numerical height; U still transports original words exactly and has polynomial original-bit height. This is not merely an order-preserving compression of the objective.

For these canonical unitary inputs, a word with q(x)<=B has ordinary basis-coordinate norm at most F_n sqrt(B). In particular every minimum has coordinate norm at most F_n sqrt(n), using lambda_1(L)<=sqrt(n)delta(L). For a general unary input the coordinate bound is F_n sqrt(B)/delta(L). This is an acquired, genuine integer-coordinate representation with no residual finite-index membership condition. Enumerating its full coordinate box is nevertheless generally exponential in n; no minimum-retaining small support, tensor-filter margin, or bounded-state contraction follows from (1).

The earlier TIGHT_ORBIT_READINGS already supplies a square integral dual frame A with (9/16)sigma^2 G <= A^t A <= (25/16)sigma^2 G and sigma sqrt(U)<8d^2 Phi_d^2. PRIMITIVE_PAIRED_FRAMES adds a second bounded frame, jointly generating the full dual, and an exact relation Delta z=P y with polynomial numerical coefficients at fixed module rank. Those proofs already solve the well-conditioned bounded-reading representation, including original membership; the remaining processing of the bounded coupled image is not solved by rediscovering a frame. The present unary basis theorem is a distinct preprocessing statement. Its coordinate bounds are quasipolynomial, and do not improve the prior polynomial paired-digit bounds automatically.

A short basis by itself would not have justified (1). In Z^N, take b_i=e_i+2e_(i+1) for i<N and b_N=e_N+b_1, with N>=3. It is unimodular; the column lengths are sqrt(5),...,sqrt(5),sqrt(6). The leading r-column Gram determinant for r<N is (4^(r+1)-1)/3, by the tridiagonal determinant recurrence. The last Gram--Schmidt squared length is 3/(4^N-1). When N is a dyadic degree, conjugating the usual signed rotation by this basis gives the marked canonical free example. Thus even such a short sorted basis can have exponential Gram--Schmidt spread. This is only a counterexample to that inference, not to finding another basis. The balanced subfield splits above supply the missing structure.

## 6. Source and review scope

The imported primary is the pinned formal-math paper at commit 487d55985d80f85f6b749248c513ec43eae38336, [Theorem B(b), Section 11.2](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), together with its unary semistability statement, Appendix A.1 and Lemma C.1. These exact statements and the displayed elementary size arguments were reopened for this note. Reviewed extracted-text SHA256 bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729; PDF SHA256 7b71950d47bea41760b3e32908c7f90f470074d2d8e289c5daec01c139559b22. No new proof of the primary quantum algorithms is claimed.

The full local [WEIGHTED_DIVISOR_DESCENT.md](../../WEIGHTED_DIVISOR_DESCENT.md) was read, SHA256 93be2645dd214fa0f9bf53eb427ab2deeab72d26a243f23e955db25144d934e4; its equation (7) is the operative determinant antecedent. [TIGHT_ORBIT_READINGS.md](../../TIGHT_ORBIT_READINGS.md), SHA256 d6a2f91eefa64e3f326c75debed663360b49ee00fe717aa0ff652dd3c4688d31, and [PRIMITIVE_PAIRED_FRAMES.md](../../PRIMITIVE_PAIRED_FRAMES.md), SHA256 bdfef74bd9d8ceacde9ec3312337deaab55cbdb30361bee7bba4329f5a609f1d, were read for the exact comparison above. Their experimental paragraphs are historical source reports, not computations performed or independently reproduced here. A search of local tower/basis sources found the determinant antecedent and several distinct search/preparation towers; no exhaustive novelty assessment is claimed. General recursive number-field reduction and generic Seysen bounds are context, not additional hypotheses or imported algorithms in this proof.

The private proof has complete-content analytical reviews through (5), Sections 1–6, including the explicit coordinate-scale and whole-tree success clarifications. Complete-content analytical reviews PASS: full private proof and exhaustive publication deltas reviewed by all four agents. The imported primary algorithms are not reproved or formally verified here.
