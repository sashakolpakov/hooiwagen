# Input-only sparse spectral recognition for unary lattices

Let n be dyadic, R=Z[zeta], zeta^n=-1. Let integral positive G and integral J satisfy J^n=-I and J^T GJ=G. For a nonzero written vector v put C=[v,Jv,...,J^(n-1)v], K=v^TGv and alpha=sum_j(v^TGJ^jv)zeta^j. Irreducibility makes C invertible. The Hermitian profile alpha is totally positive, integral, conjugation-fixed, with normalized trace K.

If beta in R satisfies beta*bar(beta)=alpha, the matrix B=M_beta C^-1 is an exact R-linear isometry into ordinary coefficient space: B^TB=G and BJ=J_standard B. Verify both identities directly. This requires no principal-generator promise for the input ideal, class oracle, or archived canonical presentation. The resulting B need not be coefficientwise integral or unimodular.

Conversely, an R-linear canonical embedding that takes v to an integral coefficient word supplies such a beta. This is the precise recognition promise tested. Even a canonical lattice may have a selected word whose image is fractional and whose profile has no integral spectral factor. A search miss is only a decline.

The independently proved [field-norm example](FIELD_NORM_WITHOUT_INTEGRAL_PHASE_FACTOR.md) makes this limitation concrete for an actual minimum-three word in an integral unimodular unary lattice. Its profile is a field norm but has no integral phase factor. That family has bounded-degree arithmetic descent and is not a hardness example; it rules out silently upgrading this recognizer to a complete minimum-three algorithm.

An integral coefficient word of norm K has at most K nonzero coefficients, each of magnitude at most sqrt(K). Exhaustive signed-support search costs n^{O(K)} times polynomial written-bit arithmetic, with numerical K charged. A root-of-unity phase places a positive coefficient at index zero. At K<=3 all nonzero coefficients are ±1, so the phase-covering list has coefficient zero +1 and K-1 signed positions among1,...,n-1: at most4*binom(n-1,2) tests. The list may contain duplicates. Choosing the first exact factor is a fixed rule.

The chart and verification have polynomial bit cost in written G,J,v,n. The sparse search is quasipolynomial if K is polylogarithmic, but no such incumbent bound is established globally.

If B is coefficientwise integral, every short image word is an ordinary integer coefficient vector. Complete coefficient-shell enumeration and exact B^-1 membership therefore compute the prefix through b in n^{O(b)} work, without a unitary assumption or numerical ideal-index dependence. Through b<=2, enumerate signed coordinate units and signed pairs of distinct units, plus zero.

For rational B with integral unimodular G and verified scalar stability, the existing generic-unitary-theta transfer applies to the newly acquired basis. Its cost is polynomial in numerical N=[R:I intersect R] and the numerical cap, with polynomial bit overhead. HNF obtains N before quotient allocation, allowing a genuine index budget. Recognition does not remove this numerical-index limitation.

A complete strict-prefix exclusion plus original word v certifies the minimum. A factor miss, index cutoff, or other unsupported image remains unresolved.

Separately, [TRACE_TWO_PROFILE_RIGIDITY.md](TRACE_TWO_PROFILE_RIGIDITY.md) proves that for n>=4,K=3 an odd sum of the odd-index real-basis profile coefficients excludes energies one and two. This local norm-class obstruction uses the existing SMALL_ENERGY classification and works without a canonical embedding. It is recorded as a separate branch, not as new classification or a general unary solver.

The [fixed new experiment](sparse-factor-unary-theta/PROPOSAL.md) receives only G,J. Old records bind those matrices and inherited costs; no archived solution enters recognition or lower-certificate acquisition.
