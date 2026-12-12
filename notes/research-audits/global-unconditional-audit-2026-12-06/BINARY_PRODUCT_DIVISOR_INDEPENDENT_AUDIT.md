# Independent audit of complete binary product-ray normalization

The complete saved [global theorem](GLOBAL_BINARY_PRODUCT_VALUE_DIVISORS.md)
passes independent review. The improvement is substantive: the local
catalog for rank two has polynomial size in the number of distinct
factors, with numerical multiplicities excluded from the search exponent.
No numerical experiment or old executable was run.

After dividing each local row by a generator of its image ideal, a
primitive binary linear form has one projective kernel. Inside a residue
disk, its valuation is exactly the common prefix length of the source
direction and that kernel. At a disk containing active set S, an empty
child gives no additional valuations. Its vector is componentwise no
larger than those of any continuation through an occupied child. Thus
discarding those continuations preserves the minimum for EVERY
nonnegative weight vector simultaneously.

Only fully occupied nodes expand, and each has at least two nonempty
children which strictly partition its factor set. Consequently there are
O(t) nodes and leaves, depth at most t, and O(t^2) stored valuation entries.
Arbitrarily close roots do not create long unary paths: their missing
sibling stops that disk immediately. One additional digit fixes each
terminal valuation and gives an actual primitive calibration direction.
Nonprimitive source vectors add K times their common valuation and cannot
improve the minimum. Zero forms require a separate zero-polynomial case;
the theorem correctly assumes nonzero forms.

The global prime cutoff is q<t, because q+1 projective residue directions
must all be occupied. Individual image-ideal contents already include
arbitrarily large primes and are acquired by Gaussian module determinants,
without factoring them. Only Gaussian primes of norm below t and extension
components with residue size below t require the new tree. Deterministic
finite-field factorization is polynomial here because the base residue
size is bounded by t; the dyadic component is explicit.

For a nonfree rank-two module, two lifted generators of L/P L form a
local basis by Nakayama. This does not principalize the global module or
its image ideals. Module CRT realizes minimizing directions at all
extension primes above each base prime. Relative norm valuations add
with residue DEGREE, not ramification index. The product of individual
ideal norms and residual prime powers is therefore the FULL Gaussian
value ideal. Different calibration words at different base primes suffice.

Precision depends on t and written coefficient/image heights, rather
than numerical weights. Weighted exponents have polynomial binary length.
Returning a power-product representation is consistent with polynomial
arithmetic cost; expanding the divisor, evaluating the huge product, or
contracting a degree-K kernel remains separately charged. Ray normalization
is not complete saturation of arbitrary mixtures of rays.

This is an unconditional arithmetic operation for EVERY written binary
product, including merged sparse subsets with new joint divisors. It
does not assume or prove that every lattice supplies a product with a
sufficiently strong geometric bound. That distinction is correctly
retained in the theorem.

Reviewed by proof_audit on 2026-12-07.
