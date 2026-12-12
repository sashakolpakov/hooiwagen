# Modular counts and physical readout after Frobenius carries

Let the original target be t in V=Fp^d, with p odd. Independent bits contribute a written offset and increments a_i in V. A coefficient prime ℓ different from p changes the arithmetic of the counts while keeping every original vector check. The parameters measured below can be computed before a successful target is known.

Remove zero increments first. They contribute independent choices and can be restored after preparing the remaining words. An external grade or circuit condition must either be constant on the considered assignments or included faithfully in the reading. In particular, small modular counts of an unconstrained physical ball do not impose an omitted grade.

## Two signed exponent representations

Write X^a for an additive group-algebra basis element. In characteristic ℓ,

    (1±X^a)^ℓ = 1±X^(ℓa).

Thus ℓ copies of a factor can be replaced by one factor in direction ℓa. Signed changes to its integer exponent vector work wherever the factor is a unit. Carries are exact equalities even when performed only on a few directions. A deterministic bounded search or a finite sequence of local carries qualifies by exhibiting the resulting vector. The cost parameter is its actual signed mass k=Σ|c_a|. There is no presumed optimality of a greedy order. In the positive multiplicity rule an actual bit witness for a merged factor is obtained by setting all ℓ source bits to the chosen merged bit. Expanding the saved merge tree gives an original assignment. The excluded off-diagonal assignments have zero aggregate coefficient modulo ℓ at each target.

For **odd ℓ**, apply signed carries to the multiplicities of 1+X^a directly. These factors are units on the whole vector group algebra. Their exact inverses are

    (1+X^a)^(-1) = (1/2) Σ_(j=0)^(p−1) (−1)^j X^(ja).

A positive residual factor uses a two-choice register. A negative one uses a register 0≤j<p with a parity weight. Splitting those parities gives bounded integer lattice counts in at most k variables, with the complete original vector congruence. Substitute the affine lattice for the congruence by HNF so each new physical check does not add a wrap variable. This prices a coefficient modulo ℓ regardless of the number of distinct physical residues. Numeric p affects the bit length of the bounds.

For **any ℓ≠p**, there is another representation that cancels ordinary doubling chains as well. Group original nonzero directions by their Fp-lines L. In the line algebra put e_L=p^(-1)Σ_(x∈L)X^x. This is an idempotent. On its complementary summand (1−e_L), 1−X^a is a unit for a≠0 in L, with inverse represented by

    J_a = −(1/p) Σ_(j=0)^(p−1) j X^(ja).

Multiplication gives (1−X^a)J_a=1−e_L. Use 1+X^a=(1−X^(2a))/(1−X^a) on this summand, and initialize c_a=b_(a/2)−b_a using the actual bit multiplicities. Signed Frobenius carries now act on the exponents of 1−X^a. Build R_L in the full line algebra from the residual positive factors 1−X^a and one J_a per negative occurrence. If m_L bits were on this line, their actual histogram is precisely

    F_L = R_L + (2^m_L − aug(R_L)) e_L.

Indeed, the two polynomials agree on the complementary summand; their augmentations give the missing constant-character component. This formula also holds at ℓ=2. Compute aug(R_L) from the factors; an augmented J_a is −p(p−1)/(2p), evaluated by doing the integer division before reducing when necessary.

A line requiring no residual factors has R_L=1. If its correction is nonzero modulo ℓ, every x≠0 on that line has a nonzero coefficient modulo ℓ. Its underlying physical cube must attain at least p−1 residues, which requires m_L≥log₂(p−1). Consequently, with total residual mass k, at most

    k + m/log₂(p−1)

lines can have either residual factors or nonzero corrections. Test their corrections explicitly. Expand the two alternatives in F_L over such lines. An e_L is one uniform line register, and a J_a is one line register with linear weight. A product term uses at most 2k+m/log₂(p−1) integer variables, with a polynomial weight of degree at most k, and the original V-valued congruence. There are at most 2^(2k+m/log₂(p−1)) selections including positive factor choices. Standard bounded-dimensional weighted lattice counts give an exact integer result before reducing the weights modulo ℓ. Bit lengths include the count of the original cube and the bounds on the weighted terms, of order O((k+m/log p)log p +m) for their logarithms. Arithmetic is quasipolynomial if the displayed dimension and k are polylogarithmic in the written size. The actual number of corrections can always be used in place of this bound. [Weighted counts and dimension accounting](TOWER_WINDOW_AFFINE_HULL.md)

## Restoring a word and the normalized state

Fixing s specified bit values removes s original factors and shifts the target by the selected increments. The same global carry certificate can be reused by subtracting their contributions from its signed vector. This increases the direct signed mass by at most s, and the doubling-difference mass by at most 2s. Update m_L and its line correction on the actual pinned input. This prices arbitrary literal pins, including positions that are far apart.

Suppose a true target family has a member isolated by s literal pins. Enumerate the (2m+1)^O(s) pin sets. When a pinned count is one modulo ℓ, use the further one-bit marginals at that same prime to propose a word. A true singleton gives its exact bits; test each proposed word, its pins and its original equalities and metric. An accepted word is genuine even when other queries at this prime have count zero from cancellation. Any nonempty family of size at most M has such an isolated member at s≤floor(log₂ M). Repeatedly fix a varying bit to its smaller nonempty side until one word remains. The enumeration need not know those sides or a good bit order.

If M is a known quasipolynomial upper bound, the same single coefficient prime also gives the **uniform state on the entire target family**. Maintain a list of verified distinct words. For each modular query subtract the number of already listed words that match its literal pins. The adjusted queries now concern exactly the remainder. A fresh isolated member exists whenever that remainder is nonempty, at the same bound on s. Require the new candidate to be outside the list. When a complete pass yields no new candidate, the remainder is empty. There are at most M+1 passes. The resulting list supports uniform indexing, reversible physical decoding and index erasure, with ordinary synthesis accuracy. This works even when the initial count is divisible by ℓ. The price includes the pin queries at increased mass k+2s+2, the verifications and the list operations.

Alternatively, several independently affordable coefficient primes with product exceeding a proven upper bound on a count recover that count exactly by CRT. For a prefix within a target fiber its count is at most the original fiber size. Exact CRT counts for the actually queried prefixes give ordinary rank/unrank. Different primes may use different carry schedules. The modular operations do not prove a root fiber-size bound or that sufficiently many primes will be affordable. A separate useful pattern for odd ℓ consists of ℓ−1 copies at each position a,ℓa,…,ℓ^(L−1)a. Their actual digit sums give one register z in [0,ℓ^L−1]. Its physical multiplicity modulo ℓ is (−1)^z, by the congruence binom(ℓ−1,d)≡(−1)^d for each base-ℓ digit. At ℓ=2 the multiplier is one.

## Checks and scope

In degree eight with p=17 and ω=3, all signed physical unit-magnitude patterns were checked at their separate even and odd residues. The replay tests all 289 joint labels against direct enumeration at coefficient primes 2, 3, 5 and 7. At the original scalar target zero, a four-bit signed doubling cycle allows at most one completion per exterior sign assignment, giving an input bound of 16. The unpinned count vanishes modulo two. Using only that coefficient prime, 1,697 distinct pinned queries and verified-word subtraction recovered all 16 original sign patterns, agreeing with independent enumeration. The energies here refer to the unit-magnitude profile.

A separate synthetic vector input uses p=2^61−1, 80 copies of the first unit direction, 26 copies of the second, and one 61-bit doubling register on the dependent diagonal. At ℓ=3 the first two groups reduce to direct signed mass two each by seven carries in total. The diagonal has zero doubling-difference mass but contributes a nonzero full-line correction. The replay prices this correction by intersecting two wrapped intervals and compares 132 vector targets with independent integer counts. A target with one assignment was decoded in all 167 original bit positions using one extra pin per read and a bounded register check. No large-prime table was used in this synthetic run. The native check used small explicit line tables to audit the identities. [Executable modular replay](../code/experiments/modular_frobenius_readout.py)

When original native directions are distinct and their doubled directions are disjoint, all nonzero initial doubling-difference exponents can be ±1. Ordinary same-site Frobenius carries then need not reduce them at an odd small prime. The contribution is a testable supplier and a readout guarantee on the inputs where it is cheap. It does not establish that a dense native minimum always has such a supplier.
