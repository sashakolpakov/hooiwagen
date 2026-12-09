# Logarithmic-degree unknown-prime recurrences with a fixed input-height exponent

Analytical companion, 9 December 2026. The proof auditor derives a uniform root-field height bound for the growing-k extension instead of iterating a fixed-depth polynomial-time claim. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.

## 1. Input and extension of the pinned conditional theorem

Use the exact hypotheses of the published [unknown-prime recurrence theorem](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/DISCOVERING_UNKNOWN_EIGENVALUE_PRIMES_FROM_SHORT_READINGS.md) at immutable commit `b38bf819e05c667348b3c0bf98699c979a5eb679`, 50 lines, SHA256 `99389276a80622c59dec55d6981647011c62435484e5624f6b502ab23923084b`. Its mathematical core is the reviewed 44-line version, SHA256 `848851d5256ea25444a9005888a1d03d2a226103f07c2332ef33d2dfc448f8ff`; the publication clarifies the output contract and appends a replay, which is not used here. Thus L is a marked projective rank-r lattice in dyadic degree n, A is an integral invertible sigma-semilinear map, E=K^sigma has degree e, D=nr, and the supplied unshifted squared cap satisfies s_1(L)<=B<=2D s_1(L). Fix gamma>1. At each eligible odd prime P, sigma preserves P and A is invertible on L/PL.

Here r and e are FIXED, while 1<=k<=c log(2n) for a fixed constant c. Suppose some nonzero x through B satisfies monic recurrences of degree at most k over the fixed local rings on a finite product of eligible prime powers, whose normalized norm exceeds gamma sqrt(B/s_1(L)). Then the pinned algorithm, implemented with the height control below, returns a nonzero original word of grade at most q(x) in

    2^{O_(r,e,c,gamma)(log^2(2n))} (beta+1)^C,             (1)

bounded-error expected quantum time. The exponent C depends on the fixed released rank interfaces and absolute arithmetic algorithms, not on k,n or beta. All failed branches are included. The map and a capturing recurrence product remain a hypothesis; this is not a supplier or an unconditional minimum algorithm. A shortest x satisfying the hypothesis yields an original minimum. Truncate k at m=[L tensor Q:E]=rn/e if necessary.

## 2. One global height bound for every root field

Obtain the original E-chart, characteristic polynomial chi_A over E, short dual forms and trace-system data as in the pinned proof. Their degrees and coordinate heights are polynomial in n and beta with a fixed beta exponent. For the short dual outputs this follows from the original Gram, not merely the running time: in original ordinary coordinates put eta=1/Tr(G^{-1}). Every integral sublattice has normalized squared determinant at least eta, hence s_1(L)>=eta. The dual vector norm bound is therefore polynomial in D times eta^{-1/2}; writing the integral dual reading as an integer row a gives aG^{-1}a^t bounded by that squared norm. The original rational G then bounds log max(1,|a_i|) polynomially in n,beta. Write H>=1 for one polynomial bound on all logarithmic houses and rational denominator bit lengths. A fixed-degree integral primitive element theta_E of E can be constructed from integral relative traces; choose one of polynomial house and include it in H.

Every selected root lambda is an algebraic integer root of the ORIGINAL ordinary integer characteristic polynomial of A. In an ordinary integral lattice basis, the matrix of A is integral. Each eigenvalue, and every conjugate of it, is bounded by its maximum absolute row sum. Consequently log max(1,house(lambda))<=poly(n,beta), with fixed beta exponent, uniformly over all later nodes. No root bound from a converted field representation is needed.

At depth j<=k a root field F_j=E(lambda_1,...,lambda_j) has degree

    N_j<=[E:Q] m^j<=N_*:=e max(2,m)^k.                    (2)

It admits an integral primitive element theta_j=theta_(j-1)+c_j lambda_j with 0<=c_j<=N_j^2. Indeed for each distinct pair of embeddings of F_j there is at most one scalar c making their values on theta_(j-1)+c lambda_j equal: equality of both generator values would make the embeddings equal. There are fewer than N_j^2 bad scalars. Testing the Q-rank of 1,theta,...,theta^(N_j-1) in the written relative field finds a valid c in polynomially many N_j-sized linear-algebra trials. A degree-one extension allows c=0.

The coefficients are added, not recursively multiplied: theta_j=theta_E+sum_(i<=j)c_i lambda_i. Therefore a UNIFORM logarithmic house bound is

    log max(1,house(theta_j))<=H+O(log(k+1)+log N_*).        (3)

This is an intrinsic bound in the original roots, independent of the number or output heights of earlier field conversions.

Here is the explicit coordinate estimate used at every node. If theta is an integral primitive element of a degree-N field with house<=exp(H_theta), and z is a field element such that d_z z is integral of house<=exp(H_z), the coordinates of z in 1,theta,...,theta^(N-1) have bit length

    O(N^2(H_theta+log(2N))+H_z+log d_z).                   (4)

To prove this, use the trace Gram Q_(ij)=Tr(theta^(i+j)). Its entries are integers of absolute value at most N exp(2NH_theta), and its nonzero determinant is an integer. The right side Tr(d_z z theta^i) is integral of absolute value at most N exp(H_z+NH_theta). Cramer's rule bounds both numerator determinants and the denominator d_z det Q by (4). This uses no numerical root separation, inverse margin or discriminant factorization.

## 3. Constructing and using the entire tree without height iteration

At a node, factor the remaining monic polynomial over the primitive representation of F_j. Every monic factor has integral coefficients, since its roots are selected among the original integral eigenvalues. Their houses are bounded by elementary symmetric polynomials in at most m roots, hence logarithmic house O(m(H+1)). Formula(4) bounds their CANONICAL coordinate encodings by N_*^{O(1)} poly(n,k)(beta+1)^C0 for a fixed C0. The polynomial-time number-field factoring theorem is uniform in field degree and coefficient bit length; it is not used with a new beta exponent at each level.

To adjoin a root of an irreducible factor g, first use the relative field F_j[T]/g. Its integral Q-basis consists of theta_j^i lambda^(u), with 0<=i<N_j and 0<=u<deg g. Every basis element has logarithmic house at most N_* times the bound in(3). Its trace Gram is again a nonsingular integral matrix. The same Cramer argument bounds coordinates of bounded-house elements in this relative basis by N_*^{O(1)} poly(n,k)(beta+1)^C0. Therefore constructing multiplication matrices, testing the primitive-element candidates and converting the root generators to the new power basis all have polynomial work in N_*,n,k and this one original-height bound. This proves an algorithmic bound on conversion, not just existence of a small abstract representation.

All selected roots, coefficients of h=product_(i<=j)(T-lambda_i), and the original E-data are then represented in the new primitive basis. If an integer d_A clears the original E-matrix entries of A, the entries of d_A^j h(A) are integral and have logarithmic house poly(n,k)(H+1). Compute h(A) afresh from that original matrix and these selected roots. Kernel calculations, pivot forms, identities S_i=T_i h(A), and intersections with the ORIGINAL L are rational linear algebra after expansion in the degree-N_j field. Fraction-free elimination and determinant bounds on matrices of size poly(n,N_*,k) keep all output coordinates within

    N_*^{O(1)} poly(n,k)(beta+1)^C1,                       (5)

for a fixed C1. The number of such linear-algebra stages per node is bounded independently of k; forming h(A) uses direct polynomial multiplication or its k powers, whose intrinsic house bounds were already given. In particular no estimate of the form beta^(C^k) is introduced.

Clear the rational coordinate denominators of T_i on the original ordinary generators and of the formal reading coefficients in S_i. An integer c_i then makes all required values integral in the power order Z[theta_j], hence in O_(F_j). Its bit length obeys(5). Spurious digit tuples remain integral as required in the pinned proof. The norm of each nonzero enumerated value is a determinant of an N_j-by-N_j rational multiplication matrix; its bit length and the work to compute it obey the same type of bound. Quantum factorization of these integers has polynomial cost in that bit length, with factors and product verified. It does not enumerate an integer of exponential numerical size.

The root tree has at most (m+1)^{O(k)} nodes. One representative of each successive irreducible-factor choice suffices, retaining multiplicities; the pinned splitting-field/place argument proves coverage even when distinct characteristic-zero roots coalesce modulo a prime. The algorithms above preserve those E-embeddings. With k=O(log n), both N_* and the number of nodes are 2^{O(log^2 n)}. Applying an ABSOLUTE polynomial arithmetic bound to(5), and multiplying by the node count, preserves a fixed beta exponent.

## 4. Readings, sections and both prime regimes

The short dual frame and the integral elements b_1,...,b_e are acquired once on the original input. Each integer ell_i(b_j x) lies in a D^{O_r(1)} range because B<=2Ds_1(L). A node has h0=dim_F ker h(A)<=rk. For each annihilating row, at most e(h0+1) of these integers are guessed. Thus the original trace tuples cost D^{O_r(e(rk+1))}; their range is independent of beta and of the root-field height. Every original exact section has ordinary rank at most e h0<=erk. Exact section SVP costs 2^{O(erk)} times a polynomial in its written data, which obey(5).

For a discovered LARGE prime, factor the residual characteristic polynomial and enumerate its monic divisors through degree k. There are at most (m+1)^{O(k)} divisors. Field operations are polynomial in log NP, even when the prime is binary-large. Each kernel has |H_P|<=g_P^(erk). The all-height completion parameter log|H_P|/log g_P is therefore at most erk=O(log n). Its large-modulus affordable-hull solve has dimension O(erk); in its small-modulus branch the bound g_P<=poly(D) makes residue enumeration D^{O(erk)}. The inherited marked dual-frame/list calls retain their n^{O_r(log n)} cost. Only depth one is needed to discover these primes.

For the SMALL aggregate regime, truncate a witnessing product at G0<g<=G0^2 with G0=gamma sqrt(B/s_1(L)). At fixed e, the rational colored-divisor sieve bound Z=ceil((2gamma^2D)^e) is polynomial in n. The number of ideals is at most Z^2 zeta(2)^e. For each ideal, direct enumeration of independent monic fixed-ring polynomials through degree k has at most (k+1)^omega g^(ek) possibilities, with omega<=log_2 Z. Their logarithmic count is O_e(log n log(k+1)+k log n). Each coefficient uses O(log Z) bits. Local-depth kernel layers and CRT give |H|<=g^(erk), so all-height completion has the same allowed parameter O(log n). No lifting of characteristic-zero roots to these higher-depth recurrences is assumed.

## 5. Cost and exact scope

Combining the node, field, tuple, divisor, polynomial and completion counts gives, for fixed r,e,gamma, a bound of the form

    2^{O_(r,e,gamma)(log^2(2n)+k log(2n)+log(2n)log(k+1))}
       * (beta+1)^C.                                     (6)

The fixed exponent C absorbs the one original-data preparation, uniform polynomial field arithmetic and exact normal-form/leaf solvers. Amplify the bounded-error marked routines and verified factoring across the full bank; the logarithm of the call count is O(k log n+log^2 n+log(beta+1)), so this does not change(6). All rejected factors, vanished row norms, empty exact sections and unsuccessful coset trials are charged. Taking k<=c log(2n) proves(1). If e or k grows beyond this regime, use the displayed counts rather than inheriting the original fixed-k notation.

This is a complexity extension of the pinned conditional theorem. Its prime-discovery proof, exact row identities and local kernel bounds are unchanged; the new point is the globally bounded representation that makes logarithmic root depth legitimate. The operative short-reading and completion interfaces are [PRIMITIVE_PAIRED_FRAMES.md](../../PRIMITIVE_PAIRED_FRAMES.md) (SHA256 `bdfef74bd9d8ceacde9ec3312337deaab55cbdb30361bee7bba4329f5a609f1d`) and [SMALL_ADDITIVE_RESIDUE_FAMILIES_IN_ANY_MARKED_LATTICE.md](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/SMALL_ADDITIVE_RESIDUE_FAMILIES_IN_ANY_MARKED_LATTICE.md) (SHA256 `ec7dd7c610d6ffa23e478c91f805f44b75d49a0e3393d65752bedcd8b2cc1a3d`), reread analytically. [Landau's number-field factoring theorem](https://doi.org/10.1137/0214015) is used in its uniform polynomial-time form. Its [1991 erratum](https://doi.org/10.1137/0220061) repairs a field-intersection proof and does not withdraw that factoring interface. No claim of fresh formal verification of those primary algorithms is made. The source does not acquire an occupied map or guarantee a recurrence product for a shortest word.

Full analytical coverage through (6), Sections 1–5, including the explicit original-Gram dual-height bound. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.
