# Cut widths of the listed challenge lattices

**Alexander Kolpakov — 21 December 2026**

## Statement

Every lattice in the Ideal Lattice Challenge is given by an HNF of the shape

    row 0 : [q0, 0, ..., 0]
    row i : [qi, ei]        (i >= 1, ei the i-th unit vector)

with each qi coprime to q0. Checked on four fixtures: rank 52 (index 53, seed 5, HNF `70dc3480…`) and the three listed power-of-two lattices. On the first two of these that were tested, rank 52 and rank 256 (index 512, seed 0, HNF `c33b9817…`), q0 is prime. Primality was not tested on rank 512 or rank 1024.

For such a lattice the cut width at every interior cut equals q0, in every coordinate order and for every block degree. The cut width at a cut i is the index in the lattice of the sum of the sublattice supported on the first i coordinates and the sublattice supported on the rest. This is the quantity `block_profile.widths` computes, and the quantity that bounds the work of `basis_decode`.

## Proof

Write Λ for the lattice and q = q0. In coordinates, Λ = {x in Z^n : x0 ≡ Σ_{j>=1} qj xj (mod q)}.

Fix an order of the coordinates and a cut i with 0 < i < n.

* Prefix. If coordinate 0 lies in the first i coordinates, x0 is free modulo q and the prefix has index q in Z^i. Otherwise the prefix is cut out by one congruence Σ_{j<i} qj xj ≡ 0 (mod q) in which at least one coefficient is some qj with j >= 1, and that qj is coprime to q. One independent congruence gives index q.
* Suffix. The same argument with the coordinates from i onward gives index q in Z^(n-i).

So prefix + suffix has index q^2 in Z^n, while Λ has index q. The quotient Λ/(prefix + suffix) therefore has order q. At the two end cuts one of the sublattices is all of Λ and the width is 1.

The argument uses nothing about the conductor. It applies to the dyadic, prime and composite-conductor lattices alike.

## Measurements

| Lattice | Tool | Largest width | q0 |
|---|---|---|---|
| rank 52, index 53, seed 5 | `basis_decode.cut_states` digit box, natural, reversed and BKZ-40-sorted orders | 10^156.36 | 10^156.36, prime |
| rank 256, index 512, seed 0 (listed) | `block_profile`, block degrees 1, 2, 4, 8, 16, 32 | 2^2559.9 at every interior cut | 2^2559.9, prime |
| rank 512, index 1024, seed 0 (listed) | `block_profile`, block degrees 2, 8, 32 | q0 at every interior cut, equal to the index | 2^5119.9 |
| rank 1024, index 2048, seed 0 (listed) | `block_profile`, block degrees 2, 8 | q0 at every interior cut, equal to the index | 2^10239.4 |

On the rank-256 lattice the residue is 0, so there is no ramified exponent to remove, and the widths vector is (1, q0, ..., q0, 1) for every block degree tried. Each block degree took 11 to 16 seconds.

The same `block_profile` call reproduces the manuscript's regression example (widths 843,217 and 49,601 at degrees 16 and 32), so the measurement is not a harness error.


On all three listed lattices the residue is 0. The rank-512 degrees took 104 to 139 seconds each and the rank-1024 degrees 972 and 1,184 seconds. Primality of q0 was tested on the rank-52 and rank-256 lattices only.

Also checked on all three listed fixtures: the HNF has the shape [q0, 0, ..., 0] and [qi, ei], and every qi with i >= 1 is coprime to q0.

## Consequences

1. The measured-width theorem gives no gain on the challenge lattices. Its running time is 2^O(d) W^3 poly(beta) with W the largest width, and W is the full index. This holds on the three listed power-of-two lattices, so the dyadic decoder is infeasible on them. The guide already warns that a large split-prime ideal can have exponential cost; here every listed lattice checked is of that kind.
2. Generalising the block order to prime conductors would not change this. The width is forced by the single-congruence shape of the HNF and by q0 being prime, not by the conductor. When the index is prime the quotient at each cut is cyclic of prime order, so it has no coarser decomposition to exploit.
3. Methods that do not depend on cut widths are unaffected: exact grading of rotations, the centered metric, and theorems about the coefficients of the ideal's generator.

## Correction to an earlier classification

The last line of a challenge file is the cyclotomic polynomial of the conductor, not a generator of the lattice's ideal. For rank 52 it is 1 + x + ... + x^52 = Φ_53 and for index 512 it is x^128 + 1 = Φ_512. An earlier count of "sparse generators" among the listed lattices classified these cyclotomic polynomials. It says nothing about the generators of the ideals, which the challenge files do not contain. The sparse-generator theorems cannot be matched to the listed lattices until a generator is recovered from each HNF.

## Reproduce

From `code/manuscript/dyadic-decoding`, pass the HNF rows of a fixture to `block_profile(H.T, degree)` with `H` the matrix of the first n bracketed rows, and compare `max(widths)` with `H[0, 0]`. Run `python3 block_profile.py` in that directory for the regression example.
