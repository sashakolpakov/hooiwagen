# Removing the input height from exact marked SVP

A solver quasipolynomial in its **total input length** suffices for a solver quasipolynomial in the dyadic field degree and polynomial in the original written bit length, for fixed or polylogarithmic module rank. The distinction matters when the metric or a change of basis has arbitrarily many bits.

**Theorem.** Given a positive rational Gram, an integral primitive scalar marking and ordinary dimension N = nr, deterministic polynomial-bit-time preprocessing produces a positive integral Gram, an integral marking in the same field, and an integer cap. Their combined size is O(N⁸) bits. The new module has rank between one and r. A retained integral injection identifies its ball through that cap with the original ball through a specified incumbent. It preserves equality and strict order of energies on these balls. In particular the full shortest shell lifts exactly, including on nonfree modules. The lift gives original energies in the original Gram. Its size may depend on the original presentation.

Frank–Tardos sign compression of quadratic objectives has direct precedent. Etscheid, Kratsch, Mnich and Röglin preserve every comparison of a polynomial on a bounded integer domain. Aggarwal and Kumar apply Gram compression to Euclidean lattice problems. Here a single globally positive integral marked Gram retains the conductor, all affordable ties and at most the original module rank. [Frank and Tardos](https://doi.org/10.1007/BF02579200) · [Etscheid et al., Lemma 4](https://arxiv.org/abs/1507.03439) · [Aggarwal and Kumar, §5.1 and Theorem 6.2](https://arxiv.org/abs/2211.04385)

## A saturated module containing the input ball

Apply exact Gram LLL with Lovász parameter 3/4 and size reduction. Write b₁,…,b_N for its basis, B = q(b₁) > 0, and sᵢ for squared Gram–Schmidt lengths. The LLL inequalities give sᵢ ≤ 2^(j−i) sⱼ for i ≤ j. If an integral word through B has last nonzero coefficient at j, then sⱼ ≤ B. For every i ≤ j, size reduction gives q(bᵢ) ≤ sᵢ + (1/4) Σ_{k<i} sₖ ≤ 2^(2N) B. Form the rational span W of the first n scalar rotations of **all** reduced basis words of squared length at most 2^(2N) B. Since Jⁿ = −I, the span is stable. It contains every word through B and contains b₁. Compute a basis of M = L ∩ W by integer kernels. Its ordinary rank m is a multiple of n, by irreducibility.

The spanning rotations have length at most 2ᴺ √B. The same last-coordinate estimate gives every nonzero input word length at least 2^(-(N−1)/2) √B. Thus λ₁(M) ≥ 2^(-(N−1)/2) √B and λ_m(M) ≤ 2ᴺ √B, regardless of the unused summands.

Apply LLL to M in the original metric. Let G be its new Gram, A = G/B, and J₀ the scalar matrix. Both ‖A‖₂ and ‖A⁻¹‖₂ are 2^O(N). Indeed for each i, some member of a full independent set of length at most λ_m(M) has last nonzero coefficient j ≥ i. Thus sᵢ ≤ 2^(m−i) λ_m(M)². Also sᵢ ≥ 2^(1−i) s₁ ≥ 2^(1−i) λ₁(M)². The triangular Gram–Schmidt change has diagonal one and off-diagonal entries at most 1/2 in absolute value. Its inverse has norm at most m (3/2)^m by summing over increasing index paths. The Gram factorization gives the bounds. By invariance ‖J₀ʲ‖₂ ≤ √(‖A‖₂ ‖A⁻¹‖₂) for every power.

## Energy comparisons with a positive output Gram

Use Frank–Tardos compression on the upper-triangular entries of G, followed by B. Given P, it preserves signs, including zero, of all integer linear functionals of one-norm below P. With k = 1 + m(m+1)/2 input entries its output integers use O(k³ + k² log P) bits each.

Set D = 1 + ceil(2m tr(A⁻¹)) and aᵢⱼ = floor(D Aᵢⱼ). Pick P larger than each of the following explicitly computable bounds.

* For positivity of the scale and the two grid comparisons at every entry, use D + 2 + max |aᵢⱼ|. The rows encode D Gᵢⱼ − aᵢⱼ B and D Gᵢⱼ − (aᵢⱼ+1) B.
* For the marking use the maximum one-norm of the integer coefficient rows of J₀ᵗ GJ₀ − G, combining symmetric entries. These functionals all vanish.
* For comparing two words of squared length at most 3B, or one such word with B, use 2 + ceil(6m tr(A⁻¹)). Indeed ‖x‖₂² ≤ 3 tr(A⁻¹) and the one-norm of its quadratic monomial row, with cross terms doubled, equals ‖x‖₁² ≤ m‖x‖₂².

Each bound has O(N + log(2N)) bits. Write G′, B′ for the compressed output. Then B′ > 0 and J₀ᵗ G′J₀ = G′ exactly. The grid signs imply |G′ᵢⱼ/B′ − Aᵢⱼ| ≤ 1/D. The operator-norm error is at most m/D < 1/(2 tr(A⁻¹)). Consequently A/2 ≼ G′/B′ ≼ 3A/2. This proves positivity on the whole real space.

Every output word through B′ therefore had original energy at most 2B. Its exact comparison with B was preserved, giving original energy at most B. Conversely all original words through B lie in M, and the same sign comparison puts them through B′. All pairwise energy orders there agree. The incumbent belongs to both balls. Clearing input denominators, exact LLL, saturation and restriction all use polynomial bit time. Sign compression runs in polynomial time in the written size and log P. The weights each have O(N⁶) bits. The Gram, marking and cap therefore take O(N⁸) bits. The lifting map is the computed basis of M expressed in L.

## Consequence and remaining numerical issue

Suppose a quantum solver on these polynomial-height inputs finds a shortest vector in exp((log(2nr))^O(1)) time, uniformly for the specified rank range. One call and an integral lift give time poly(S) + exp((log(2nr))^O(1)) for the original input of written length S. The reverse implication follows by restriction. In rank one W is the entire rational input space. Output-sensitive full-shell versions follow by lifting each word.

For the even unimodular decision targets a basis change alone suffices, and preserves the entire metric. In an integral unimodular LLL basis, s₁ ≥ 1, sⱼ ≥ 2^(1−j) and ∏ sⱼ = 1. Thus sᵢ ≤ 2^(N(N−1)/2−(i−1)). Since q(bᵢ) ≤ 2^(i−1) sᵢ, the Gram entries have O(N²) bits. Determinant one bounds the inverse Gram by its cofactors. The isometry equation then bounds the marking entries by a polynomial number of bits. This argument applies in particular to the norm-six target.

The **numerical** compressed minimum can still be exponential. The repo's free fixed-rank examples have exp(Ω(n/log n)) distinct energies up to (1+1/log n) μ. To protect this window, take the cap twice the LLL incumbent, with an absolute-factor increase in the thresholds in the proof. The distinct input grades map to distinct positive integers. The spectral sandwich bounds each by 3(1+1/log n) μ′, where μ′ is the compressed minimum. The count alone forces μ′ exponential in n/log n. This applies to protecting the window with bounded relative distortion. It places no lower bound on transformations preserving only the first shell. The earlier decision reduction with cost polynomial in the *numerical* minimum therefore still needs another argument. [Near-first population](research-audits/original-target-2026-12-05/continuation/NEAR_FIRST_POPULATION.md) · [Bounded-minimum decision](BOUNDED_MINIMUM_FREE_EVEN_DECISION.md) · [Isometric orbit obstruction](UNIMODULAR_SHORTEST_ORBIT_OBSTRUCTION.md)

## Exact replay

A scrambled ordinary rank-12 Gram with 4,145-bit entries was restricted to rank eight and compressed to 14-bit entries. The scalar still had order eight. Exhaustive checks on this fixture matched 321 words through three times the incumbent and all 15 energy grades in order. The neighboring original grades 2^4096 and 2^4096+1 remained distinct, with eight words each. A separate forced-LLL test exercised the simultaneous approximation in sign compression and checked all 231 integer functionals of one-norm at most five. [PARI/GP replay](../code/experiments/marked_height_compression.gp)

A separate height-256 control compared naive dyadic rounding with exact original enumeration. Rounding the normalized Gram preserved the marking but introduced eight false minima, illustrating the need for the sign constraints. [Independent proof audit and negative control](research-audits/height-compression-audit/AUDIT.md)

## Preserving a relative near-minimum promise

There is a comparison useful when composing preprocessing with the repo's reduction for a low-dimensional cluster of orbit profiles. Fix H ≥ 2. In one compression preserve **all** tests q(x) ≤ (a/b) μ for 1 ≤ b ≤ a ≤ H, a/b ≤ 2. Increase the initial protection to 2B by doubling the cutoff used to form W. Increase the monomial-row bound to 12 H m tr(A⁻¹) + 2 while keeping A = G/B. For x,y of original squared energy at most 6B, the row for b q(x) − a q(y) has one-norm at most 12 H m tr(A⁻¹). All these signs are protected by a single call, without listing the words or the rationals.

Choose any original minimizer y. It survives and remains minimizing by the preceding proof. Every input candidate with q(x) ≤ (a/b) μ lies in M and has q(x) ≤ 2B. Conversely an output candidate through (a/b) μ′ has q(x) ≤ 6μ ≤ 6B by the spectral sandwich. The protected sign therefore proves exact correspondence in both directions. Because the lift intertwines J, the orbit profile Σ_j (Jʲx)(Jʲx)ᵗ of a lifted word is obtained by the same injective linear map on symmetric matrices for every word. Thus the affine dimension of each protected cluster agrees on both inputs, even if it includes many ties. The output bit bound is O(N⁸ + N⁶ log H). Polynomially many bits in the chosen relative threshold remain compatible with a dimension-polynomial representation. This composes with the [repo's near-profile theorem](NEAR_PROFILE_UNIMODULAR_REDUCTION.md) without changing its geometric promise.
