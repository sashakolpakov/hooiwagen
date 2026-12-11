# Canonical filtration, vanishing equations, and the quantum sampling interface

**Alexander Kolpakov — Advent 2026**

**WORKING CHAPTER 19 — CANONICAL ALGORITHM UNFINISHED.** Sections 1–6 below prove the elementary geometric, sampling and classical interfaces needed by the grade-nine unary construction. They reuse the completed ordinary quantum decoder chapters. They do not yet construct the canonical filtration in quasipolynomial time: the integral-form improvement, tensor algorithms and real-field tower needed for that construction are explicitly outstanding in Section 7. No unrestricted shortest-vector recovery is claimed.

## 1. Determinants belong to actual lattices

A Euclidean lattice X is a discrete free abelian group in a finite-dimensional real inner-product space. Its determinant det X is its covolume in its real span; det 0=1. Its normalized determinant is nd(X)=(det X)^(1/rank X) for X nonzero. A sublattice A is saturated if A=X intersect span_R(A). For saturated A the quotient X/A is the orthogonal projection of X onto span_R(A)^perp, with the projected group and metric. A basis extended from A to X, followed by orthogonal projection of its remaining vectors, proves

    det X = det A · det(X/A).                         (1)

Saturation decreases covolume by its actual finite index. It is not a harmless change of an input module: whenever an algorithm returns a saturated section, that section is computed as the intersection with the original lattice.

There are only finitely many saturated rank-r sublattices of X with determinant at most any given number B. To see this, map a basis of such a sublattice to its exterior product in the lattice wedge^r X. Its norm is the determinant. A bounded ball in this exterior lattice is finite, and the exterior vector determines the real span; saturation then determines the sublattice. Thus

    delta(X)=min_{0 != A subset X} nd(A)

exists, is positive, and may be minimized over saturated sublattices. This existence argument is not an efficient enumeration algorithm; the exterior ball can be large.

For two saturated sublattices A,B of X put I=A intersect B and S=A+B. The image of A/I in S/B is induced by orthogonal projection onto span_R(B)^perp, hence does not increase volume. Applying (1) to these two groups gives

    det I · det S <= det A · det B.                  (2)

Here I is saturated in A and B, and B is saturated in S. The rank identity rank I+rank S=rank A+rank B includes the case I=0. Replacing S by its saturation in X only strengthens (2).

## 2. The first canonical term and the rest of the filtration

Suppose nd(A)=nd(B)=delta(X). Every nonzero sublattice C satisfies det C>=delta(X)^(rank C), and the same inequality is true for C=0 by convention. Both sides of (2) are consequently forced to equal delta(X)^(rank A+rank B). In particular A+B also has normalized determinant delta(X). By the finiteness just proved, the sum of all minimizing sublattices is a single saturated sublattice D(X), and contains every minimizer. It is the unique largest minimizer.

Call a nonzero lattice Y semistable if every nonzero sublattice A of Y satisfies nd(A)>=nd(Y). The lattice D(X) is semistable: its normalized determinant is delta(X), and every one of its sublattices is a sublattice of X. It equals X precisely when X is semistable.

If D(X) is proper, every nonzero sublattice C of X/D(X) has nd(C)>delta(X). Indeed its inverse image Y has determinant det D(X) det C. A smaller normalized determinant for C would make nd(Y)<delta(X). Equality would make Y another minimizer strictly larger than D(X). Starting with X_1=D(X), and repeating this construction in successive quotients, therefore gives a saturated chain

    0=X_0 < X_1 < ... < X_s=X

whose successive quotients are semistable and whose normalized determinants strictly increase. This recursive chain is the canonical filtration used here. Its construction by largest minimizers is unique, and every isometry of X preserves each term: it preserves determinants and minimizers, then induces an isometry on the next quotient.

For a marked lattice (X,J), where J is an integral isometry with J^n=-1 and n a power of two, J therefore preserves every X_i. Since T^n+1 is irreducible over Q, the rational span of each term is a vector space over K=Q(zeta_(2n)). If X has ordinary rank nk, each term's ordinary rank is a multiple of n and there are at most k nonzero terms. No free R-basis, saturation of a supplied value module, or change of metric is used in this conclusion.

For example, an orthogonal basis of lengths 1/4,1,1,2 gives three nonzero terms: the first basis line, the first three basis lines, and the whole lattice. The middle quotient is a copy of Z^2 with its standard metric. Every sublattice of that copy has positive integral squared determinant, so its normalized determinant is at least one.

## 3. Why a first term supplies an equation

Let Y be semistable of rank r and normalized determinant delta. If Z is a saturated proper sublattice of rank z, (1) and semistability give

    det(Y/Z)=det Y/det Z <= delta^(r-z).

Thus every nonzero quotient has normalized determinant at most delta. This direction of the inequality matters: the semistability condition on sublattices gives an upper bound on quotient determinants.

Let f:Y -> V be an additive map induced by a real-linear contraction. Its kernel Z is saturated, and its induced isomorphism Y/Z -> f(Y) has operator norm at most one, provided f(Y) is discrete. The determinant of this isomorphism in orthonormal coordinates has absolute value at most one. Consequently

    nd(f(Y)) <= nd(Y/Z) <= nd(Y)                    (3)

if f is nonzero.

Now let M be an acquired marked coefficient lattice of native rank P. Suppose that for every protected unknown point a there is a K-linear evaluation map ev_a:M_Q -> K which is a contraction in the written metrics, and every nonzero evaluation image has squared normalized determinant at least E>0. If

    nd(M)^2 < E,                                    (4)

then ev_a vanishes on the entire first canonical term D(M), simultaneously for every protected a. Otherwise the image of this term is a full ordinary-rank-n lattice in K; (3) gives its squared normalized determinant at most nd(D(M))^2<=nd(M)^2<E, a contradiction. The actual evaluation ideal supplies the lower bound E. A denominator ideal used in the proof may depend on a; it need not be acquired to construct M, if the same numerical lower bound holds for every admissible a.

A nonzero vector in D(M) is therefore a nonzero polynomial equation when M is faithfully represented in a polynomial coefficient space. This is an equation in the original common variables. It does not follow that a projected formal coefficient space, an unknown occupied-shell span, or a family of independently supplied values has the same property.

For the grade-nine quotient box, the already written coefficient module has squared determinant Delta and all nonzero images have squared determinant at least E=M_0^(-2sk). The strict inequality Delta/E<1 is exactly (4). Computing D(M) is the additional algorithmic task; its existence alone is not its acquisition.

## 4. The ordinary decoder already supplies the required anisotropic samples

Here we use the completed chapter *The finite Fourier step and acquisition of short dual advice*, Sections 4 and 6. Its proved interface is as follows. Given an ordinary positive-definite integral Gram b on a lattice L of rank D, it acquires valid independent short b-dual advice by a Las Vegas algorithm. For every such valid advice, every rational positive b-self-adjoint covariance Sigma and rational center c', its finite circuit samples the Gaussian on L^# proportional to

    exp(-pi b(y-c', Sigma^(-1)(y-c')))

within statistical error epsilon whenever

    sqrt(Tr Sigma^(-1))
      + sqrt(4 ln(8/epsilon) ||Sigma^(-1)||) <= sqrt(2pi). (5)

The expected advice cost, and the cost and qubits of each subsequent sample, are 2^{O(log^2(2D))} poly(beta), with a fixed exponent on the full original rational input length beta. Every returned advice is checked; conditional sampling accuracy holds uniformly for every valid advice. This is the existing proved circuit and bootstrap, not an assumed Gaussian oracle.

A canonical-filtration sampling instance is an integral b, a rational positive-definite form S, a rational linear functional c, and epsilon in {1/4,1/8}, with

    Tr(S^(-1)b) <= 1/(4 ln(2/epsilon)).                (6)

Write S(x,y)=b(Sigma x,y) and c=b(c', .). Matrix inversion gives both Sigma and c' exactly with polynomial binary height. The operator Sigma is b-self-adjoint and positive, and Sigma^(-1)=S^(-1)b in coordinates. Put l=ln(2/epsilon)>=ln8>1. Its operator norm is at most its trace, and ln(8/epsilon)=l+ln4<=5l/3. Hence the left side of (5) is at most

    1/(2sqrt(l)) + sqrt(ln(8/epsilon)/l)
        <= 1/2 + sqrt(5/3) < 2 < sqrt(2pi).

Thus (6) is sufficient for the already proved circuit. Under y -> b(y, .), the group L^# is exactly L^vee=Hom(L,Z), and the quadratic form in its probability is S^(-1)(b(y,.)-c,b(y,.)-c). The output integers b(y,e_i) are precisely its coordinates in the dual basis. There is no uncharged lattice change or scalar normalization.

Cache the verified advice by the exact integral Gram b. Every newly encountered b gets one Las Vegas acquisition; repeated requests reuse that advice. Each request uses fresh qubits and randomness. Conditioning on the entire preceding classical history fixes a valid advice string, so its conditional statistical error remains at most epsilon. Advice and outputs have polynomial bit height in the particular sampling instance. This conditional statement, rather than only the marginal law of an isolated sample, is what permits adaptive randomized rounding later.

## 5. Composing the sampler with a certified classical construction

This section is a conditional composition lemma, not the missing proof of Find. Suppose a classical algorithm Find always returns only a deterministically verified canonical filtration, even for arbitrary sampling answers. Suppose that with the conditional Gaussian samples above it has expected at most A oracle calls and A other bit operations, and each call has ordinary rank at most R and input height at most B. For now count a cache access as one operation, and exclude its implementation from the counted cost. These are the properties that must be established for the actual construction.

If C=2^{O(log^2(2R))} poly(B) bounds the conditional expected counted cost of a call, including any fresh advice acquisition, then the expected total counted cost is at most O(A(C+1)). Indeed, let X_i be zero when the i-th call is not made and otherwise its cost. The history determines whether that call occurs, and E(X_i | history)<=C on that event. Summing expectations gives E(sum_i X_i)<=C sum_i Pr(call i occurs)=C E(number of calls). No independence of calls is assumed.

Run the combined algorithm until twice a known upper bound T on this expected counted cost and report failure if that clock expires. Markov's inequality gives failure probability at most one half. Any completed output is correct by deterministic verification, including on a run with atypical samples. Classical caching can be implemented by a table of written Gram keys: there are at most 2T accesses, keys and advice have polynomial B-bit lengths, and even linear lookup adds at most poly(T,B) actual work under the hard cutoff. This argument does not infer a bound on the untruncated expected lookup time from a first-moment bound. A rigorous implementation must also bound deterministic work between coarsely clocked events and interrupt an unfinished advice computation. The actual Find construction supplies this in its every-initial-segment bound, primary Lemma D.5; that bound still needs exposition alongside Find. Polynomial overhead preserves the quasipolynomial form of the final bound below.

Only classical data need survive between completed sampling calls. Qubits can be reset and reused, so the simultaneous quantum-space requirement is the largest single-call requirement plus polynomial classical-control registers, not the sum over all calls.

For the primary construction, the promised rank bound is

    R=ceil((2n)^(C k^2) 2^(C k^4)),                  (7)

with B=(R beta)^C and A<=2^{C log^2(2n)}(R beta)^C. Therefore composition costs 2^{O(log^2(2R))} beta^C. For each fixed native rank k this is 2^{O_k(log^2(2n))} beta^C. In the grade-nine proof, P=(k_box+1)^s is a potentially very large but fixed native rank; its constant must not be silently treated as small or allowed to grow with n at this bound. Repeating each certified call O(log(Q/epsilon_total)) times suffices for Q requested filtration answers and total failure at most epsilon_total, by the union bound. This is a failed-call budget, not postselection on a useful equation.

## 6. Two elementary replacements in the grade-nine wrapper

The following replacements concern the classical wrapper around the filtration call. They remove two further imports without changing the fixed grade-nine cutoff.

**Acquiring all bounded positive values.** Let z=sum_(j<n) z_j zeta^j be integral in R, and suppose its mean embedding absolute value is at most a fixed B. Extend its coefficients to an integer function f on Z/(2n) by f(j+n)=-f(j). With normalized Fourier transform, its even-frequency coefficients vanish and its odd-frequency coefficients are the embedding values of z divided by n, up to reversing the frequency. Thus its Fourier algebra norm sum_s |fhat(s)| is exactly the embedding absolute mean, at most B.

Put M=max(1,ceil(sqrt(2)B)). Splitting the real and imaginary parts of the Fourier coefficients expresses f as the expectation of one of 8n+1 known real functions: zero, or M times the real part of a character multiplied by one of 1,-1,i,-i. The probabilities are needed only to prove existence of a good sample; the algorithm does not know them. Their total nonzero mass is at most sqrt(2)B/M<=1.

For K=64M^2 ceil(log2(4n+1)) independent samples, Hoeffding's elementary bounded-variable estimate gives probability at most 2 exp(-K/(32M^2)) that their mean differs from f at one coordinate by at least 1/4. The union bound over 2n coordinates is less than one. Enumerate all (8n+1)^K ordered samples. Evaluate each unscaled character to absolute error at most 1/(16M), average, and round each coordinate to the nearest integer. For at least one sample corresponding to each eligible f, the total error is below 1/4+1/16<1/2, so rounding recovers f exactly. Reject non-antisymmetric outputs. Every output has coefficients bounded by M+1, including false trials. All root-of-unity approximations and rational arithmetic have polynomial bit cost per sample; for example the cosine values are isolated roots of the explicit Chebyshev recurrence. The complete list therefore costs exp(O((1+B^2)log^2(2n))) poly(beta). At B=9 this is strict quasipolynomial time without an idempotent theorem. Total positivity, the actual trace cap, and subsequent original membership are exact filters. One may retain false value candidates until those filters reject them.

**Completing the fixed-degree terminal.** Let the current dyadic field have fixed degree d and let I,h be the actual fractional ideal and totally positive prescribed square. Suppose D=(h)/(I bar(I)) is integral with Norm(D)<=c^d, where c and d are fixed. Enumerate every integral ideal T with T bar(T)=D by its local exponent allocations. Only primes of bounded numerical norm occur, and every exponent is bounded; this is a fixed finite portfolio. Compute J=IT, so J bar(J)=(h).

On the actual group J use b_h(x,y)=av(x bar(y)/h). It is an integral Gram: its arguments lie in R and normalized trace takes R to Z. Its covolume is one because (Norm J)^2=Norm(h). Both statements use the standard normalized-trace self-dual power basis, not an assumed principal generator. For a nonzero x in J, r=x bar(x)/h belongs to R and is totally positive, and

    Norm(r)=Norm((x)/J)^2>=1.

If b_h(x,x)=1, then av(r)=1. AM–GM forces Norm(r)=1 and equality in every embedding, hence r=1. Conversely every x in J with x bar(x)=h is such a unit. Therefore the complete ordinary unit list in (J,b_h) is exactly the prescribed-square generator list for this allocation; all phases are included automatically.

Here that list has a fully elementary fixed-degree algorithm. Apply exact delta=3/4 LLL to the integral Gram, using size reduction |mu_ji|<=1/2. If b_1,...,b_d is its reduced basis, integrality gives ||b_1||^2>=1, and the Lovasz inequalities give ||b_i^*||^2>=2^{-(i-1)}. For a unit x=sum_i z_i b_i, its orthogonal coordinates satisfy

    |z_i+sum_(j>i) mu_ji z_j| <= 2^((d-1)/2).

Backward substitution therefore bounds every |z_i| by 2^((d-1)/2)(3/2)^(d-1)<2^(2d). Enumerating this integer box, checking b_h(x,x)=1 exactly, and transporting all results back to the original field costs 2^{O(d^2)} poly(beta). Since terminal d is fixed by the grade cutoff, this is polynomial in original height. The verified LLL basis has polynomial input height. Thus no general ideal-principalization or prescribed-generator theorem is needed for this terminal; neither a root nor a short unit was supplied.

## 7. The unfinished algorithmic obligation

The completed proofs above explain what a first term does, how the existing quantum circuit answers the actual sampling requests, and how to acquire the bounded value list and finish the bounded-degree terminal. They do not yet establish the primary construction's hypotheses in Section 5. That requires the actual lattices of flag tensors, totally positive integral-form certificates, randomized rounding and integral-form improvement, the quantitative shape bootstrap, the real-field rank-two recursion, exact elementary modifications at the prime above two, and all original-height/every-execution bounds. Those are substantive proofs in primary Sections 15–24 and Appendices C–D. They cannot be replaced by a generic HSP, a cold Gaussian, a tensor-section oracle or the existence of the canonical filtration.

The [primary source](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf) is pinned at anthropics/formal-math commit 487d55985d80f85f6b749248c513ec43eae38336. The geometry here is a new exposition of its Section 10 and Definition 9.3; the sampling adapter follows Definitions 9.5–9.7 and Lemma 9.6, using the [ordinary bootstrap chapter](DUAL_GAUSSIAN_BOOTSTRAP.md), SHA256 46fa7ba3482be671128827f32d7525e044eba3ea6324162502c52e866badb63a. The conditional complexity calculation is the content of Corollaries 9.9–9.11. This chapter does not yet develop all Part 3 internals.

Section 6's explicit Fourier enumeration is the earlier elementary supplier in [Two Galois determinants recover a shortest graph word](https://github.com/sashakolpakov/hooiwagen/blob/6f5ec1174dfa1036eb2f48b7e005a1239c132f6a/research-audits/dyadic-single-row/TWO_GALOIS_DETERMINANTS_RECOVER_A_SHORTEST_GRAPH_WORD.md), before its separate Sanders-based improvement, with its coefficient-enumeration proof in [Above-modulus exterior Fourier search](https://github.com/sashakolpakov/hooiwagen/blob/6f5ec1174dfa1036eb2f48b7e005a1239c132f6a/research-audits/dyadic-single-row/ABOVE_MODULUS_EXTERIOR_FOURIER_SEARCH.md). The fixed-degree terminal reduction is proved above. Effective Linnik’s theorem remains an explicitly named standard number-theoretic input to the reading-prime bound; it is not a quantum-filtration theorem.
