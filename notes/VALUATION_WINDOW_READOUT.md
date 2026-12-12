# What one sparse root window forces about the remaining bit search

Consider independent binary trial bits, as in the canonical full-input compilation. At the root the raw integer score is s₀+Σ d_i x_i. It can record an energy or the packed errors of a circuit that tests an input threshold. Flip negative-increment bits and update the offset. Write D_i=|d_i| for the positive increments, m for their number and W=Σ D_i. Keep zero-increment bits separately. The generating polynomial is F(X)=∏(1+X^{D_i}).

## The directly computable parameter

Let k_j count the D_i of exact 2-adic valuation j. Set E=Σ_j max(0,k_j−1). In each occupied level leave one bit and list the other E bits. For each of the 2^E assignments subtract their contributions from the requested raw target. In order of increasing j, require the residual to be divisible by 2^j. Its j-th bit forces the remaining bit at that level, since D_i/2^j is odd and all later increments are divisible by 2^(j+1). Subtract the forced contribution and check for zero after the last bit. This lists every solution exactly once in 2^E times polynomial bit cost, apart from explicit output of free zero bits. Those bits can be prepared independently.

Count the successful assignments, reversibly unrank a uniform index into the list, and restore the flipped bits. The transcript gives the branch index back. For a canonical circuit this gives the uniform physical state at the target. E is computed from the columns before looking at the target. At small E there is no need for a learned histogram for a fixed-score question.

## A sparse difference bounds E

Suppose the unmarked histogram modulo an odd auxiliary prime P has a mixed finite difference in r nonzero steps with at most K nonzero integer bins. Take P>2^r(W+1)+1 and P>r. The auxiliary prime of the full-input encoding can be chosen this large with polynomially many bits for fixed r. There is an ordinary nonzero K-term integer polynomial N divisible by F whose order ℓ at X=1 is at most r.

Indeed, the 2^r translates of the raw interval [0,W] appearing in the difference leave a gap on the P-cycle. Unwrap at that gap so each translated copy is an ordinary monomial times F. The signed sum N has at most K terms by the cyclic identity. The common rotation only changes the monomial offset. Reduce modulo P and (X−1)^(r+1). Here X^P=1. The same polynomial is a monomial times F times the r differences. Every difference has simple zero at one and F(1)=2^m is nonzero mod P. Thus the r-th Taylor coefficient is nonzero mod P, and the order in characteristic zero is at most r. This also proves N is nonzero.

For every j, (1+X^(2^j))^{k_j} divides N in characteristic zero. Each of the k_j bits contributes one copy. Set V=(X d/dX)^ℓ N. Then V(1)≠0 and the support of V is contained in the K exponents of N. At every depth with k_j>ℓ the factor 1+X^(2^j) still divides V. Reducing modulo this factor shows that in every exponent class modulo 2^j the total coefficients of V on its two children modulo 2^(j+1) are equal. Each class with nonzero sum splits into two nonzero-sum classes at such a depth. At any other depth at least one child of a nonzero-sum class survives.

Number the depths with k_j>ℓ starting at i=1. At the i-th such depth at least 2^(i−1) classes modulo 2^j contain a term of N. For an occupied class a write the section N_a(Y)=Σ_t [X^(a+2^j t)]N · Y^t. The divisor (1+X^(2^j))^{k_j} lies in the subring in X^(2^j), so every nonzero N_a is divisible by (1+Y)^{k_j}. A polynomial with s distinct terms has order at most s−1 at a nonzero root in characteristic zero, by the Vandermonde determinant on the exponents using powers of Y d/dY. Each occupied class needs at least k_j+1 of the K terms. Thus

    k_j+1 ≤ K/2^(i−1),        Σ_{j:k_j>ℓ} k_j < 2K.

**For one unknown direction E<2K.** All original weights are included, even auxiliary gate bits. Every named fiber is decodable at less than 4^K times polynomial cost. This is quasipolynomial for polylogarithmic K. For r>1, fewer than 2K bits lie at depths with more than r occurrences; the remaining levels can still require many decisions when r≥2.

The implication needs only existence of the window. At a named score compute E directly. For an untagged energy score, a verified one-step model also locates the least energy by interval sums. Alternatively compile the threshold comparison into the circuit and query the single target of zero packed error. [Full-input compilation](FULL_INPUT_ROOT_READOUT.md) · [Learning a root direction](NATIVE_JUMP_DIRECTION_SEARCH.md)

## Using all original equalities, with a different check at each bit

Keep the circuit's integer equalities as Vx=b before packing. One may also impose Vx−b∈L₀ for a known lattice L₀. Subtract chosen contributions from b. At a block J of at most w remaining bits compute L(J)=L₀+Σ_i Z v_i over the remaining columns outside J. HNF gives an exact membership test. A pattern a on J requires b−V_J a∈L(J). An empty list proves infeasibility; a singleton fixes the pattern. Check the original equations at every completed leaf.

Suppose that on a solution at most k selected bit values, together with moves that uniquely determine a block of width at most w by this test, suffice to determine every bit. Try all subsets of at most k bits and their values at the beginning. For each, scan all remaining blocks through size w, applying any singleton or empty test until finished or stalled. Additional correct assignments can only delete locally admissible patterns: a pattern passing the new test, extended by the fixed bits of a former test block, passes its earlier test, since the fixed exterior contribution and new exterior lattice both belong to the earlier exterior lattice. Hence on the correct guesses a stalled state would allow replay of the hidden sequence, including its first still-unfixed bit. This contradicts stalling. The cost is (2m+2)^O(k+w+1) times polynomial bit cost, including failed guesses. Deduplicate verified transcripts across guess sets.

For an all-solutions certificate independent of b, require the 2^|J| patterns to have distinct classes modulo L(J). All pair differences are tested exactly. A certified block decodes at every b or proves infeasibility. After deleting other blocks this property persists for its remaining columns. Enumerate a subset of at most k free positions for removal, without assigning their values, and greedily seek a structural schedule on the rest. A successful schedule prices every fiber with only 2^k assignments and prepares a uniform state on each nonempty fiber. If only the right-hand side changes with the energy threshold, one schedule works throughout bisection. Columns that change with the threshold require a new test. A stalled search by itself proves no lower bound.

For exact equalities a scalar combination of the original rows with E surplus bits and no zero increments supplies such a schedule: remove the E extra positions, then each remaining lowest-valuation bit is determined modulo the exterior lattice. For congruences the scalar must annihilate L₀ modulo the power of two used at that step. A bit with scalar reading zero needs a separate original-row test or an explicit free choice if it affects other checks. The multidimensional search may use different checks at each step.

## Checks

An 83-bit scalar example has 54 jumps along one step, 14 surplus bits and 17 zero increments. The readout counts 2,147,483,648 assignments at one specified score in 16,384 surplus-bit trials, with checks of rank and inverse rank. Another 175 exhaustive small-fiber comparisons and 50 signed-window polynomial audits exercise sign flips, zeros and unwrapping. [Scalar replay](../code/experiments/valuation_window_decode.py)

The bound does not establish a small E or a short original-row schedule on every full input. It does establish that one polylogarithmic-jump scalar window forces an affordable untagged physical fiber, without a sparsity assumption on successive prefixes.

The original-row replay uses 120 columns arranged in 60 dyadic levels. Successive pairs use two of the directions \((1,0),(0,1),(1,1)\). Every primitive scalar functional sees both entries as odd after division by the level weight at one out of three levels. The full two-row system decodes all 120 bits by singleton tests. The separate exhaustive eight-bit test includes repeated and zero columns, and compares all 63 occupied target fibers. [Original-row replay](../code/experiments/multirow_window_peeling.py)

For several differences, the literal doubling-chain count gives a stronger bound at an auxiliary prime selected before testing the window. A quotient-chain test also handles long blocks directly on the original checks. [Mixed-window theorem](DOUBLING_CHAIN_WINDOW_BOUND.md) · [Local quotient test](TOWER_QUOTIENT_CHAIN_PREPARATION.md)
