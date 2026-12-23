# Prime-conductor block widths: a proposed generalization

**Alexander Kolpakov — 21 December 2026**

Companion to `LISTED_LATTICE_CUT_WIDTH.md`, which shows that the existing cut decoders are infeasible on every challenge lattice. This note states the prime-conductor analogue of the dyadic block-profile theorem and the small example that motivates it.

## What the dyadic theorem does

For R = Z[X]/(X^n+1) with n = 2^k, a fractional ideal I has valuation v_π(I) = a at the totally ramified prime π = 1-ζ. Stripping π^a leaves an integral ideal J whose norm is odd. The cut widths are then bounded by products of differences between the odd-prime valuations at the subfield primes, measured against their median. The bit-reversed block order is what makes the cuts contiguous in the coefficient sequence, so that at most one unfinished group of coefficients contributes state at each cut. The time is 2^O(d) W^3 poly(beta), with W the largest cut width.

Three things make this work:

1. The modulus X^n+1 splits the coordinates into a tower of subfields indexed by divisors of n, and the Galois group (Z/2^k)^× is a 2-group, so every subfield has index 2.
2. The stripping step removes the ramified prime π entirely, leaving an ideal whose norm is coprime to the ramified prime.
3. The bit-reversed order aligns the cuts with the subfield tower: a cut at block degree d separates coordinates by their residue modulo d, and the unfinished group is the single block containing the cut.

## The prime-conductor analogue

Take R = Z[X]/(Φ_p(X)) with p prime, n = p-1. The Galois group is (Z/pZ)^×, cyclic of order n. The subfields are indexed by the divisors of n. A prime q above an odd prime (not p) has residue degree f = ord_q(p), and the inertia degree at q is (p-1)/f. The ramified prime is π = 1-ζ_p, with norm p.

Stripping: v_π(I) = a. Set J = π^{-a} I. Then J has valuation 0 at π, so its norm is coprime to p. This is identical to the dyadic step.

Cut order: the analogue of bit reversal is ordering the exponents 0, ..., n-1 by their image under the discrete logarithm to the subgroup structure of (Z/pZ)^×. For n = 2^k this is bit reversal. For general n, the natural order is by cosets of the subgroup of size n/d for each block degree d.

The width at a cut should be bounded by the product of valuation differences at the primes above each subfield, measured against the median, exactly as in the dyadic case. The reason is the same: the cut separates the coordinates into a prefix and suffix, and the quotient Λ/(prefix + suffix) is determined by the primes that straddle the cut. In the dyadic case the straddling primes are those with different valuations at the two subfield levels. In the prime case the same holds, but the subfield levels are indexed by divisors of p-1.

## What is missing

The dyadic proof uses the fact that the Galois group is a 2-group: every subfield has index 2, and the bit-reversed order interleaves the cuts so that at most one group is unfinished. For a general cyclic group of order n = p-1, the subfield tower has varying indices. The bit-reversed order generalises to an order by cosets of the subgroup lattice, but the claim that at most one group is unfinished at each cut needs proof for non-2-group cyclic groups.

The arithmetic bound (proposition: median valuation) should generalise, because it is a statement about valuations at primes above subfield primes, not about the group structure. The group structure only affects the ordering of the cuts.

## Small example

Conductor 7 (n = 6). (Z/7Z)^× = {1, 2, 3, 4, 5, 6} ≅ Z/6. Subfields indexed by divisors of 6: 1, 2, 3, 6. The quotient has a unique subgroup of each order.

The challenge lattice for rank 6 would be a single prime ideal of norm 7. Its index q0 = 7. The cut width in natural order is 7 at every interior cut (by the single-congruence argument in LISTED_LATTICE_CUT_WIDTH). A generalised order should reduce this.

I have not yet constructed the subfield basis and run the cut. This is the first concrete test.

## What would follow

If the generalised order reduces the width for prime conductors, the same exact decoder applies to all listed lattices with prime or twice-prime conductor (274 of them). The running time is 2^O(d) W^3 poly(beta) with W the measured width. If W is small, these lattices become exactly decodable.

The dyadic lattices (3 of them) remain infeasible by this decoder, because their width is the full index for a different reason: the index is a 2-power and the ramified prime is not stripped by the challenge's coordinate presentation.

## Open questions

1. Does the generalised order actually reduce the width, or does the single-prime structure force width = q0 regardless of order? The argument in LISTED_LATTICE_CUT_WIDTH says the width is q0 for coordinate cuts. But the block-profile widths are not coordinate cuts; they are cuts in the block order. For dyadic lattices the block order reduces the width. For prime conductors the block order may or may not reduce it.
2. If the width is still q0, is there a different stripping (not just removing π^a) that helps?
3. The manuscript's "single split check modulo p can also be decoded by the classical dynamic program on p partial sums" suggests p is the width in the worst case. The block-profile theorem's improvement comes from the subfield structure. For a single prime ideal, the subfield structure might not help because there is only one prime.

## Next step

Construct the subfield basis for conductor 7 (rank 6) and compute the cut widths under the proposed generalised order. If they are still 7, the answer to question 1 is no, and the block-profile route is closed for prime conductors too. If they are smaller, proceed to conductor 11 (rank 10) and conductor 13 (rank 12).

This is mathematics, not engineering. The test is a computation on a small example, which is the discipline the user asked for.
