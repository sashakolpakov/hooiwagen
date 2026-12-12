# Independent audit of the exact Boolean arithmetic route

The proposed encoding and the frozen certificates are correct. They do not yet give a uniform algorithm with the requested complexity. The missing claim is a bound on the required Sherali–Adams degree for every homogeneous NO instance, including nonfree sources after the graph reduction. This is a new quantitative hypothesis, rather than a consequence of eventual completeness.

## Independent frozen verification

[The independent checker](../../../code/research-audits/global-unconditional-audit-2026-12-06/exact-arithmetic-sa/independent_check.py) imports neither the original row builder nor its numerical LP solver. It expands literal cylinders directly by inclusion–exclusion, reconstructs every required polynomial row over rational numbers, and checks the supplied sparse certificates. It also enumerates all 4,096 Boolean assignments and every physical word through squared energy four. [Its output](../../../code/research-audits/global-unconditional-audit-2026-12-06/exact-arithmetic-sa/independent_results.json) records the exact source-artifact hash.

For the fixed Gaussian graph with H=1+2X, Q=4, and threshold three:

| Degree | Moments | Equality rows | Inequality rows | Independently verified result |
| --- | ---: | ---: | ---: | --- |
| 2 | 79 | 3 | 339 | Feasible pseudomoments |
| 3 | 299 | 51 | 2,627 | Feasible pseudomoments |
| 4 | 794 | 579 | 14,067 | Farkas refutation |

The genuine minimum is four, with four signed shortest vectors. The degree-four certificate has 268 nonzero multipliers, with numerator and denominator sizes at most 65 and 61 bits respectively. All signs, normalization, and polynomial cancellation were checked exactly. Thus this particular encoding has refutation degree exactly four on this control. No asymptotic lower or upper bound follows.

## Encoding checks

For a bit-encoded magnitude M and Boolean sign s, z=(1-2s)M has square M² on Boolean assignments. The general graph equations have degree at most two. Magnitude bounds and the inequalities 1≤sum M²≤B correctly exclude the origin without introducing an affine closest-vector target. If every physical magnitude is at most C=floor(sqrt(B)), row i of y-Hx-Qk gives the valid quotient bound |k_i|≤floor(C(1+sum_j|H_ij|)/Q). Hence no missing unbounded carry variable invalidates the representation. The tiny test uses one magnitude bit per integer, so its energy is linear; the general hierarchy must use degree-two accounting for energy localizers, as the proposal specifies.

A feasible low-degree moment vector is only failure of this relaxation to refute the threshold. It is not an integer witness. In the verified Farkas convention, nonnegative multipliers on the rows A m≤0 and unrestricted multipliers on E m=e₀ satisfy Aᵀλ+Eᵀν=0 and ν₀=-1, yielding a contradiction for any feasible m.

## Complexity and eventual completeness

With M bits and degree d the displayed system has M^{O(d)} rows and columns. Its coefficients have polynomial bit length in the encoded input; exact rational LP is polynomial in this displayed size and coefficient length. A basic feasible solution or Farkas certificate may require bit length polynomial in the displayed system size, which is already included in that bound. The numerical proposals in the replay are not themselves the promised exact LP algorithm.

Eventual completeness can be shown directly: at degree M+2 every full-assignment cylinder is available as a localizer for every degree-at-most-two constraint. The nonnegative cylinder moments sum to one and define an actual distribution on Boolean assignments. Each localized equality forces its value to vanish on every supported assignment, and each localized inequality forces its value to be nonnegative there. Thus an infeasible Boolean system is refuted by this finite level. This upper bound is exponential in the number of bits when materialized, and gives no polylogarithmic degree theorem. A tighter endpoint is unnecessary for this distinction.

At arbitrary original height, a degree bound polylog(n) by itself would leave a superpolynomial exponent on the bit count in M^{O(d)}. The proposal addresses this by invoking [height compression](../../MARKED_SVP_HEIGHT_COMPRESSION.md) first and then [marked search from values](../../INVARIANT_SEARCH_TO_VALUE.md). The stated compression preserves the relevant ball, ties, the scalar action, and nonfree modules, with O((nr)^8) written bits. The deterministic search reduction refreshes bases so its subsequent queries remain polynomial in this compressed size and has ring rank at most max(r,2). Subject to those reductions, a uniform polylogarithmic degree bound in each query's total written size would indeed give quasipolynomial dimension dependence and polynomial preprocessing/lifting in the original height. Numerical minima may remain exponential; their binary encoding is why a bit-based hierarchy is being considered.

## What the existing obstructions do and do not establish

[TENSOR_CERTIFICATE_ROUTE](../../TENSOR_CERTIFICATE_ROUTE.md) and [ODD_DUAL_TRANSFERENCE_BOUNDARY](../../ODD_DUAL_TRANSFERENCE_BOUNDARY.md) already separate finite certificates from useful quantitative bounds. Their sphere obstruction relaxes exact odd integrality to inequalities of the form ell(x)²≥1. Exact Boolean arithmetic retains additional identities, so those degree lower bounds do not automatically apply here.

Conversely, generic affine nearest-codeword or Tseitin hardness does not prove a lower bound for these homogeneous first-minimum decisions. A valid transfer would have to preserve the original shortest threshold, the scalar graph family, the encoding, and proof degree. No such transfer is supplied by this audit.

The precise outstanding question is therefore the one stated in [the proposal](EXACT_ARITHMETIC_CERTIFICATE_QUESTION.md): is every homogeneous NO instance refutable at degree polylogarithmic in its compressed written size, uniformly over the required fixed ranks? The exact tiny certificates validate the experiment; they supply no evidence sufficient to settle that question.
