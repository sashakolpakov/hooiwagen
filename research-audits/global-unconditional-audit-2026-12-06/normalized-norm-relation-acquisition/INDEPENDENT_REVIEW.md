# Independent normalized-bank review

The single frozen normalized-input run passed. All four cases completed,
the independent checker passed, and all three corrupted certificates were
rejected. The complete process took **42.9113 seconds**, including the
**13.8002-second** independent-check process. No previous optimizer run or
frozen experiment was repeated.

## Checked outcomes

| Input | Absolute relations, all three references | Relative real rows / Gaussian rank | Readout |
|---|---:|---:|---|
| Native anisotropy | 8 | 4 / 2 | One original-lattice E-line |
| Dense transport of the same lattice | 8 | 4 / 2 | One original-lattice E-line |
| Dense modulus-four graph, cap 5 | 0 | 0 / 0 | Unresolved |
| Isotropic lattice, cap 4 | 0 | 0 / 0 | Unresolved |

Each successful line covers all eight nonzero through-cap words in its
original coordinates. Both methods used the infinity/constant-only branch
in their normalized charts. The new nonconstant Gaussian-gcd and field-root
branch was reviewed mathematically and in source, but was **not exercised
by a successful case in this panel**. No benchmark claim is made for that
branch.

The dense transported input previously acquired no relations. Its normalized
input now has maximum written integer height 65 bits instead of 195 bits,
and acquires the same relation counts as the native input. This demonstrates
removal of this specified large written shear. It does not establish a
canonical basis, equivalence of all banks, or uniform acquisition.

## Exact validation

The checker imports no optimizer. It verifies ordinary Gram--LLL and both
transport identities, the normalized marked input, pinned absolute-bank
checks, and every original-coordinate line transport. Saturation of each
line is checked before transport and preserved by the verified unimodular
matrix.

The relative quadratics are independently rebuilt by multiplication in the
power basis and its sigma_5 conjugate. Primitive real/imaginary coefficient
scalings, all six real coefficient directions, and the full Gaussian
integer span are checked. The independent dual kernel is the ambient
quadratic contraction

    Tr(A_i G^-1 conjugate(A_j) G^-1)/8,

where the factor 1/8 is the proved product-reference normalization. This
does not reuse the producer's field-norm/Vandermonde kernel calculation.
Realification, exact Gram--Schmidt and LLL inequalities, every strict
inequality, i-closure, Gaussian annihilators, gcd divisions, norm-pattern
membership and completed-cover flags are checked.

Independent physical controls retain the two nine-point anisotropic balls,
the graph's 3,729-point ordinary search through cap five with only its zero
word admitted, an explicit graph word of energy six, and the 1,713-point
isotropic ball. Declining a bank is never interpreted as excluding those
physical candidates. Corrupt normalization action, relative kernel, and
Gaussian readout records are rejected.

## Full fixed-bank declines

The smallest saved exact Gram--Schmidt pivot lower-bounds the norm of every
nonzero integer combination, by its last nonzero basis coefficient. Direct
post-run arithmetic confirms:

| Input | Balanced absolute floor times B^4 | Relative floor times B^2 |
|---|---:|---:|
| Dense graph | 625/64 | 125/92 |
| Isotropic | 256 | 8 |

All these values exceed one, so no integer combination in these FIXED
column lattices passes the strict test. This is stronger than observing
that no returned LLL row passes. It does not exclude a larger proved
integer-valued polynomial lattice, another bank, mixed products, a stronger
reference, or additional arithmetic constraints.

## Provenance and execution safety

All **27 frozen hashes** and the saved source/result/process bindings match
after the run. The checkpoint implementation was corrected before freezing:
complete temporary JSON is flushed and atomically published by an exclusive
hard link. Interrupted temporary files remain distinguishable from complete
records. Malformed final records are retained as failures while later fixed
cases continue. No timeout occurred in this run.

The results SHA-256 is
`cc32d93b7eaad1c9509a2fd220f433f79fcb139105e33ea34f9fc141b561a624`;
the independent checker SHA-256 is
`9f60ee0851aafff4626f7b2cceadd88380f75a3dfce0ee2f7c48fe0a1c1b4fe6`.
Producer operation totals and phase times remain labeled instrumentation,
apart from the exact mathematical identities and counters independently
reconstructed by the checker.

This is an input-only normalization and relation-acquisition control with
both positive and negative outcomes. The nontrivial dense graph remains
unresolved by either tested bank, and unrestricted quasipolynomial SVP is
not established.
