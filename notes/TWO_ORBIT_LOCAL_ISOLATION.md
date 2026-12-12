# Two shortest scalar orbits with an exponential separating index

For every dyadic degree n≥16 there is an integral rank-one ideal lattice with exactly two shortest scalar orbits, both of the same Hermitian value. The smallest index of a submodule over the original cyclotomic ring containing exactly one orbit is **97^(n/16)**. Even after restriction to the dyadic scalar field of degree m dividing n, with m≥16, separating the representatives requires an index of at least 97^(m/16). Every quadratic metric invariant under that smaller scalar ring still gives the two representatives the same energy. The bound counts numerical index, whose bit length is only linear in n.

## Degree sixteen

Let ξ have order 32. In the power-basis metric take the ideal J of polynomials vanishing at 500 and its inverse modulo 2017. Both residues have order 32. Set

    f = 2ξ − ξ⁴ + ξ⁷ + 2ξ⁸ + ξ¹⁰ + ξ¹¹ − ξ¹² − ξ¹³.

Its closed ball through squared length 14 consists of zero and the disjoint signed rotations of f and its complex conjugate. All 64 nonzero words have squared length 14. Two exhaustive certificates use independent representations. The first constructs the kernel basis of determinant 2017² by inverting the syndrome pivot at 1 and ξ, and enumerates its rational Gram ellipsoid. The second joins opposite two-component syndromes from all 174,737 words in each half-ball of dimension eight subject to the total energy cap. Both compare signed sets, including zero. [Exact GP enumeration](../code/experiments/conjugate_minimum_isolation.gp) · [Independent integer enumeration](../code/experiments/conjugate_minimum_mitm.py)

Write γ=f/bar(f). Its conjugate is its inverse. Both have integral power-basis coefficients after multiplication by 97. The absolute field norm of f is 2·97·2017². At the place ξ=52 modulo 97, f evaluates to zero and its conjugate to 81. The GP replay verifies these identities and the field degree 16 of γ.

## Proof in the tower

Put e=n/16, embed ξ as the e-th power of ζ of order 2n, and take L=J R_n. Grouping coefficient positions by their residue modulo e expresses L as e orthogonal copies of J. A shortest word has exactly one nonzero block occupied by a base minimum. Multiplication by ζ permutes all blocks. Thus there are 4n shortest words in precisely two scalar orbits, of squared length 14.

An R_n-stable sublattice of L is an integral ideal times L. If its quotient has no support over 97, membership of f and its conjugate agrees locally at every relevant prime because γ is a unit there. Since the 2-adic valuation of 97^(2^j)−1 is 5+j, the multiplicative order of 97 modulo 2n is e. Every prime over 97 therefore has norm 97^e. Conversely the base prime at 52 remains prime on extension, since the increase in residue degree is the entire degree e. The ideal Q=(97,ζ^e−52) is coprime to L. Hence QL contains f and excludes its conjugate, attaining the asserted index.

Over the smaller scalar ring R_m, with m≥16, the adjoint of multiplication by γ is its inverse in every scalar-invariant metric. This proves equality of the two energies before and after any such perturbation. At each prime of R_m away from 97, multiplication by γ and its inverse preserves the localization of any R_m-submodule. A nonzero localization of the finite quotient at a prime over 97 gives the quotient at least 97^(m/16) elements. For chains of restrictions in the same scalar ring, steps supported away from 97 can never distinguish the pair. When m<16 the representatives become independent over the smaller field because γ has degree 16, and the new ring rank is at least n/8. In particular quasipolynomial numerical indices and polylogarithmic ring rank together cannot distinguish the pair by these tests.

The parent itself has an elementary solver by descent to degree sixteen. Its two orbits are interchanged by conjugation. The attaining large-index ideal has a short description, and an altered metric can favor another word. The obstruction concerns a strategy that separates original minimizers by invariant perturbations and homogeneous submodule membership. [Affine Gaussian class isolation](AFFINE_GAUSSIAN_CLASS_ISOLATION.md)
