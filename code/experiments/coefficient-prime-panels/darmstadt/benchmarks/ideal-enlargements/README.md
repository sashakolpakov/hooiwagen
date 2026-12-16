# Complete shortest shells in nine strict enlargements

Eight full-rank enlargements of the seed-zero rank-512 principal ideal retain its minimum squared length of 2,251,919,840,742 and all 1,024 signed shortest vectors. At rank 1,024 an enlargement of index 40,961 over the seed-zero principal ideal retains its minimum of 30,451,683,901,498,891,801,671 and all 2,048 signed shortest vectors. Every enlargement is a proper subideal of its official challenge ideal.

| Official rank | Indices over the principal ideal xR | Nonzero labels tested up to signed rotations |
|---:|---|---|
| 512 | 2, 4 | Two dyadic representatives |
| 512 | 13,313, 26,626, 53,252 | 13 split representatives × 4 dyadic patterns |
| 512 | 875,521, 1,751,042, 3,502,084 | 855 split representatives × 4 dyadic patterns |
| 1,024 | 40,961 | 20 split representatives |

## Running the check

Use Python 3 with NumPy and python-flint. From this directory run:

```sh
python3 verify.py --physical-orbits ../physical-orbits
```

The program reads the four public principal-orbit inputs and their checked results, selecting the two seed-zero inputs. It regenerates the official HNF hashes, verifies the signed generating words, computes each absolute resultant, and checks all primes congruent to 1 modulo twice the rank through 8,000,000. It verifies the integral generators, exact index and properness of every listed enlargement, and recomputes the strict exclusion in every new coset. The compressed [certificate file](certificates.json.gz) stores sparse integral filters, their weights, integer inverse bounds and digests of the reference lists. Every exclusion is recomputed before the digest comparison. There is no solver, floating-point arithmetic, or network access in this replay. The first-shell theorem for the starting principal ideal is the premise proved by the [principal-shell verifier](../physical-orbits/principal_orbits.py).

## The added cosets

Write R = ℤ[X]/(Xⁿ+1) and I for the original ideal of index P. Under multiplication by the nonzero word x, the coefficient lattice R corresponds to xR. For a selected split prime p, the recorded root r has order 2n and x(r)=0 modulo p. Adjoin the multiplier u/p, where uⱼ=r⁻ʲ modulo p. It has order p modulo R because u₀=1. Also Xu≡ru modulo p, so its additive span with R is stable under multiplication by X. The program checks that xu/p is integral and satisfies the original evaluation. Signed rotations on the nonzero labels are multiplication by the powers of r, giving (p−1)/(2n) representatives.

At rank 512 the all-half multiplier generates an extension of index two. The half-on-even and half-on-odd multipliers span an extension of index four containing the all-half one. Rotation exchanges the two alternating classes. The program tests the distinct physical generators directly. The dyadic and split groups have coprime orders. In their sum every nonzero split orbit is tested with all four dyadic patterns, covering both mixed extensions in the table. Each listed integer index divides |N(x)|/P strictly, and the indices distinguish the ideals on each input.

## The integer exclusion

Let Q be the squared length of x, and G the negacyclic Gram matrix for multiplication by x. Choose integral convolution filters Fᵢ, nonnegative rational weights wᵢ, and 0<θ≤1. In units of Q set R₀=G/Q−θΣᵢwᵢFᵢᵀFᵢ. The certificate supplies an integral convolution V and a denominator M such that R₀VVᵀ−M²I is strictly diagonally dominant with positive diagonal after clearing denominators. These symmetric convolution operators commute. The inequality proves R₀ is positive definite and R₀⁻¹≤VVᵀ/M².

For any given multiplier coset, every coordinate of Fᵢc has a known fractional part α. Every d in that class satisfies d²≥α(1−α)+(2α−1)d since the difference is k(k+1) for d=k+α. Let A be the weighted sum of the intercepts α(1−α), and g the sum of the slopes pulled back by the transposed filters. Completing the square in R₀ gives

    q(xc) / Q ≥ θ A − θ² ||Vg||² / (4 M²).

The dyadic representatives use the coordinatewise squared distance to the nearest integer in place of the affine inequality. The program takes the ceiling after exact rational scaling and checks it is strictly greater than Q. Therefore every word through Q belongs to xR, whose previously certified shortest shell supplies all ties.
