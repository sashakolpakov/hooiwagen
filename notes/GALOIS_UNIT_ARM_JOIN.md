# A common Galois angle escapes a lower-field ideal obstruction

Let \(n=2m\), \(Y=X^2\), \(F=\mathbb Q(Y)\) with \(Y^m=-1\), and \(\theta=\omega^2\) at the input split prime. The two coefficients of \(A+XB\) in the conductor step belong to \(S=\mathbb Z[Y]\). The signed automorphism \(\sigma_e:Y\mapsto Y^e\) for odd \(e\bmod 2m\) preserves their coefficient energy. A single Galois choice shared between two supplied halves gives a direct native selector. The example below also certifies the failure of the full unit groups acting on the original halves. [Unit corrections and independent relative rotations](LOWER_FIELD_UNIT_ARM_JOIN.md)

## A prime-dependent shared-angle price

Take two input lists of nonzero integral halves. For each pair \(a,b\) compatible with the physical cap \(q(a)+q(b)\le C\), compute over \(\mathbb F_p\)
\[
                  D(T)=\gcd\bigl(T^m+1,\ a(T)+\omega b(T)\bigr).
\]
Its roots among the \(m\) known values \(\theta^e\), \(e\) odd modulo \(2m\), give precisely the accepted choices. Indeed \(\sigma_e(a)(\theta)+\omega\sigma_e(b)(\theta)=a(\theta^e)+\omega b(\theta^e)\). For each root return the actual integral word \(\sigma_e(a)+X\sigma_e(b)\) after checking entrywise energy and the original modular equation. Even the identically zero second gcd argument needs only the \(m\) rotations. The total cost is at most the product of list lengths times a polynomial in degree and written bit height, plus list construction. Uniform preparation on an explicitly deduplicated output list has its ordinary physical word probabilities. No relative phase or unit correction is used here.

There is a larger input family from applying independent lower-field Galois automorphisms to both catalogs, optionally after each unit correction. This costs at most \(m\) signed permutations per affordable catalog item. Join the resulting physical halves on opposite \(2m\)-th powers of their nonzero native evaluations and recover the unique relative rotation as in the unit-arm construction. Every pair receives its actual physical energy. Either constructor needs its source inventory to contain a compatible pair for a shortest word.

## A blind recovery at the degree-64 prime 67,073

At \(p=67073,\omega=1266\), exact Gram LLL with parameter \(0.75\) gives an incumbent of five. The input pool consists of both parities from full LLL rows strictly longer than five. There are 114 distinct nonzero halves, each admissible in either slot. Both selectors use the ordinary total cap. The prime was chosen to investigate a recorded miss of the unmodified unit-arm method.

The shared-angle gcd tested 2,033 pairs. There were two distinct outputs, one of energy four and one of energy five. Thus uniform preparation on its list has ground mass \(1/2\) without a supplied ground energy, angle, norm or prime cofactor. In the energy-four output, the even half of row 20 is \(a=Y\) and the even half of row 49 is \(b=Y^5-Y^6+Y^{24}\) (zero-based indices). The full rows have energies six and seven. The shared choice \(e=13\) returns
\[
                   X^3+X^{26}-X^{29}-X^{49}.
\]
The true conductor energies are one and three.

| Root-rotation join through five | Distinct class keys | Half records | Opposite-key pairs tested | Accepted records | Distinct words at four / five |
|---|---:|---:|---:|---:|---:|
| Bare source halves | 65 | 84 | 94 | 0 | 0 / 0 |
| Unit menu, original Galois orientation | 93 | 186 | 214 | 40 | 0 / 9 |
| Galois images of bare sources | 747 | 2,260 | 5,612 | 1,236 | 39 / 270 |
| Galois images after unit corrections | 754 | 4,136 | 22,448 | 5,512 | 55 / 484 |

Here the unit menu takes all powers of each written \(1+Y^j+Y^{-j}\) with \(1\le j<m/2\). These counts deduplicate each half by its physical value and whether its correction was the identity. The earlier unit-arm replay retains the written correction label as well. Their ordinary unmodified outputs agree. The larger Galois catalog finds more distinct minima, while the single shared angle gives the higher ground fraction on these prepared lists.

From the cheapest actual recovered word the replay computes the integer field norm, factors it, and takes a polynomial gcd over the new residue field. It obtains
\[
 |N_{K/\mathbb Q} f|=2\cdot67073\cdot48779777,\qquad
 f\bmod 48779777\text{ vanishes at the root }27635174.
\]
The gcd with \(X^{64}+1\) over that prime has degree one. None of the 64 full LLL rows or 114 distinct supplier halves has norm divisible by \(48779777\). Automorphisms and unit multiplication preserve those respective norms. The foreign prime appears in the joint native word. The acquisition uses no input valuation or factor base at that prime. On this fixture the replay uses exact FLINT integer factoring. A general bit-complexity claim for the postprocessing may use quantum integer factoring; the word selector itself uses no factorization.

## Exact obstruction for all units before applying Galois

An independent full first-shell audit, performed after the selectors and outgoing factor readout, excludes all 341,504 nonzero physical words through three and finds precisely 128 minima of energy four. They form the entire signed rotation orbit of \(-1-X^{18}-X^{41}+X^{44}\). Thus the two halves of any minimum, allowing exchange and signed rotations, consist of one monomial and the triple \(h=-1-Y^9+Y^{22}\). Their absolute field norms are one and \(49601=193\cdot257\). Rotations and units preserve each principal ideal.

Seven distinct original source halves have absolute norm one. Exactly four have norm \(49601\). Both primes split in \(F\), and each occurs only to the first power. Consequently an ideal of this norm is completely determined by the unique vanishing root at each prime. For \(h\) the ordered roots are \(160\bmod193\) and \(246\bmod257\). The eligible sources give the following values. The last two columns give the unique odd powers carrying the target root to the source root at each prime, so \(\sigma_e\) aligns both ideals precisely when these columns agree.

| Full LLL row and parity | Root at 193 | Root at 257 | Exponent at 193 | Exponent at 257 |
|---|---:|---:|---:|---:|
| 39, odd | 88 | 23 | 23 | 23 |
| 43, odd | 87 | 35 | 45 | 51 |
| 49, even | 106 | 235 | 13 | 13 |
| 62, even | 68 | 190 | 41 | 41 |

No original source has the required triple ideal. The replay also divides \(h\) by every one of these sources in \(\mathbb Q[Y]/(Y^{32}+1)\). All four monic-power-basis coefficient denominators (least common denominators across each quotient) are exactly \(49601\). This proves that independent arbitrary lower-field units, even with unknown exponents and all root rotations, miss every minimum on the original pool. Applying a lower-field Galois automorphism changes the labeled prime ideals. All 32 angles were checked separately for each source by exact division. Three rows can align both primes, and the fourth has no common angle. The blind gcd search above does not use this retrospective ideal test. [Exact native selection and subsequent ideal audit](../code/experiments/galois_unit_arm_join.py)

The two labeled prime factors can also move independently. A determinant criterion then searches both complete half-field ideals and measures the final answer in the original metric. [Two-ideal selector and finite verification](DIAGONAL_HALF_IDEALS.md)
