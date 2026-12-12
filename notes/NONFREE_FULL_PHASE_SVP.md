# An exponential-index nonfree family beyond the untwisted trace bound

The [hidden sparse-profile algorithm](HIDDEN_SPARSE_PROFILE_SVP.md) finds every shortest vector from the Gram matrix and scalar action for the following family. The minimum exceeds the earlier fixed determinant-ratio guarantee, and every comparison with a principal fractional ideal has exponential index product. The two minimizing scalar orbits have ratios generating the full field.

Let n=512e be dyadic, R the integers of Q(ζ) for ζ of order 2n, and p=12289. Choose a degree-one prime above p in the degree-512 standard subfield, and extend it to an ideal B of R. Such a prime exists because 1024 divides p−1. Its extension has norm H=p^e, and B is coprime to its conjugate. We do not require the extension to stay prime. Set L=B^(-1). On L use p² times the [width-ten coefficient metric](FULL_DEGREE_PHASE_PAIR.md) evaluated at ζ itself. Integrality follows from pL⊂R. The sum-of-squares identity gives the anchor 1 a normalized profile of mean one, with ten active positive lags and all embedding values at least 51/268. Thus κ=6 suffices. We have 4κ log₂ H < 336e < n. The solver needs neither the anchor nor B.

Every x through q(1)=67p² has coefficient squared length at most 268/51. A nonintegral x of this size cannot occur: its denominator ideal has norm at most H, and the [denominator inequality](SHARP_DENOMINATOR_ENERGY_GAP.md) would give 4 q₀(x) log₂ H ≥ n. Thus the squared minimum is 63p² and its 4n signed vectors are precisely the rotations of 1−ζ+ζ³ and its conjugate. Every phase ratio between these two orbits, after any root adjustment, generates the full field by the same three-involution calculation as for the coefficient metric.

## Untwisted determinant radius

Write h(z)=Σ_{j=−10}^{10} c_|j| z^j for the unscaled profile and let g_R be its geometric mean over the primitive 2n-th roots. Starting with h₀=h form h_{k+1}(z²)=h_k(z)h_k(−z) three times. These Laurent polynomials still have bandwidth ten. Their values at the corresponding roots are positive. Since n/8>10, the arithmetic mean of h₃ over the resulting primitive roots of order 2n/8 is its constant coefficient. This gives the exact bound

    g_R^8 ≤ [z⁰]h₃ = 1275697204357 < 33^8.

The determinant scale g_L=(det G_L)^{1/n} is p² g_R/H^{2/n}, by the index of R in L. Hence μ/g_L > 63/33 > 1.90. The [unshifted trace-bound theorem](TRACE_BOUND_EXACT_SVP.md) guarantees the required shell only up to fixed ratios below 1.733459. The sparse-profile solver changes the metric to find the anchor and returns to the original metric for the shortest vectors. Other specialized methods may also solve this family.

## All principal two-sided comparisons

Take any nonzero scalar g and E=gR. Factor (g)B=A/C with integral coprime A,C. The indices of L∩E in L and E are N(A) and N(C), respectively, by local valuations. Set f=1/g, so (f)=B C/A. If f/bar(f) is a root of unity, equality of the conjugate divisors and coprimality of B and bar(B) imply B divides bar(C)A. Thus N(A)N(C)≥H. Otherwise f/bar(f) is nonintegral of squared coefficient length one. Its denominator divides A·bar(B)·bar(C), and the same denominator theorem gives H N(A)N(C) ≥ 2^{n/4}. As H²<2^{n/4}, the index product again exceeds H. The comparison E=R attains exactly H. In particular L is nonprincipal, and no scalar-stable free rank-one lattice in this rational module has two quasipolynomial comparison indices.

The [integer replay](../code/experiments/nonfree_full_phase.py) checks the three norm steps and the 8,421 signed support shapes. Independently in degree 512 it checks the least coefficient squared length in all 12,288 nonintegral cosets, using their signed rotation symmetry. The least is 485515/12289, greater than 39. The original squared minimum is 9514229823, with 2,048 shortest vectors. This replay certifies the explicit coefficient presentation. Acquisition from a hidden presentation uses the quantum sparse-profile theorem.

## Exponentially many ordinary similarity classes

The same solver covers exponentially many pairwise nonsimilar, ordinarily indecomposable lattices in each sufficiently large dyadic degree n. Their metric has ten active lags and spectral parameter six throughout. The smallest product of comparison indices with a principal fractional ideal is exponential in n.

For n≥128 take any odd positive Q and ideal B dividing QR with B and bar(B) coprime and H=N(B) at most 2^{n/25}. Equip B^(-1) with the metric Q²h. The denominator proof, shortest-orbit calculation and raw determinant-ratio bound hold with H and Q in the roles of index and scale. The two-sided comparison proof gives the sharp lower bound H since H²<2^{n/4}.

The shortest vectors generate exactly R as an ordinary integer lattice. Indeed the integer span of their scalar orbits is fR+f#R with f=1−X+X³ and f#=X³bar(f)=1−X²+X³. The polynomial identity

    (X+1) f# − X f = 1

proves the assertion. The graph of shortest-vector lines joined by nonzero inner product is connected: the two absolute cross-correlations of magnitudes 29 and 30 already give an alternating cycle containing every line. In any ordinary orthogonal splitting all shortest words must lie in the same summand, and their full rank makes the other summand zero. The same cycle, with its edge magnitudes retained, proves that every ordinary isometry of (R,h) is a scalar rotation or its composition with conjugation. [Automorphism proof](research-audits/original-target-2026-12-05/continuation/FULL_PHASE_MARKING_OBSTRUCTION.md)

At fixed n,Q,H every ordinary similarity between two such inputs has scale one by equality of their covolumes. It carries the span of shortest vectors to itself, so its restriction to R is one of those dihedral isometries. This restriction determines the map on the full real span. It follows that B and B′ give the same ordinary similarity class precisely when B′ is B or bar(B).

Choose n distinct rational primes p_i ≡ 1 mod 2n, all of size polynomial in n. For existence choose a power of three b of order n with at least n reduced residue classes (for instance the least power of three at least 2n). Combine each of n distinct units mod b with 1 mod 2n by CRT. Linnik's least-prime theorem gives a prime of size (2nb)^{O(1)} in each class. These primes are distinct. Searching the progressions with primality testing also takes polynomial time in n. [Linnik's bound and its refinements](https://www.impan.pl/shop/en/publication/transaction/download/product/83078#page=1)

Discard primes dividing the absolute field norm of h(ζ). There are only O(n/log n) such split primes: each is at least 2n+1 and the norm is at most 67^n by the arithmetic-geometric mean inequality. Let Pmax be the largest of the original n primes, and let s=floor(n/(25 ceil(log₂ Pmax))). For all sufficiently large n there are more than s remaining, and s=Θ(n/log n). Fix the first s, and let Q be their product. At each such p_i select any **one** of its n primes in R, and let B be the product of these s choices. Here H=Q, log₂ H≤n/25, and log₂ H=Ω(n) because every p_i≥2n+1. Each B is coprime to its conjugate and distinct from it. There are n^s choices and precisely

    n^s / 2 = exp(Θ(n))

ordinary similarity classes. The scale and Q have O(n) bits, and these instances admit polynomial-bit presentations. The common primitive Gram content is exactly Q: its Hermitian value ideal is Q²h/(B·bar(B)), with minimum valuation one over every p_i and rational content prime to the other primes by the primitive coefficients of h. The ordinary Gram content agrees with the rational content of that ideal by scalar invariance and extraction of coefficients of all Hermitian pairings. Thus even after dividing out the input Gram content the squared minimum is 63Q, exponential in n.

The uniform quantum algorithm, which has zero error and expected quasipolynomial time on this class, lists the complete shortest shell from G,J in expected n^{O(log n)} poly(input bits), without enumerating the n^s possibilities or the H cosets. The result concerns this explicit family; it gives no distribution estimate for a cryptographic key generator. If one uses a single polynomial-sized split p instead, choosing s≥1 conjugate pairs and one prime above each chosen pair gives 2^{s−1} binom(n/2,s) ordinary classes whenever s log₂ p≤n/25.

For the simpler fixed-prime example at the beginning, a previously available classical method also applies asymptotically: the order of the downstairs ideal class and the primitive squared cap are bounded independently of the tower height. The [Galois class-relation theorem](SHORT_GALOIS_CLASS_RELATIONS.md) can use that fixed order. The growing-prime construction above has exponential primitive minimum, so this fixed-cap guarantee no longer applies. No claim of a quantum speedup over the best possible classical algorithm follows.

At degree 1024, take the two fixed primes 12289 and 40961. They give Q=503369729 and satisfy Q^{25}≤2^{1024}. The replay checks all 1024 split places at each prime and verifies that none divides h. The ordinary similarity count is exactly 524288 and the content-normalized squared minimum is 31712292927. The count uses the proved isometry classification and the action of conjugation on the pairs of choices. It does not require running a quantum algorithm on these inputs.

## What this family establishes

The metric shape h is fixed in these counting examples. A solver written specifically for them can divide the input Hermitian metric by h(J), then use the repository's [hidden signed-ideal theorem](HIDDEN_SIGNED_IDEAL_SVP.md) with reference R: H^{2/n}≤2^{2/25}<2. This already gives a quantum quasipolynomial route for this fixed shape, without naming the individual ideal B. The sparse-profile theorem automates selection of a suitable twist over unknown supports and coefficients. The family establishes the number of ordinary classes to which the algorithm applies and the explicit gaps from the untwisted trace and principal-comparison bounds. It does not establish first quantum solvability for a known metric template.
