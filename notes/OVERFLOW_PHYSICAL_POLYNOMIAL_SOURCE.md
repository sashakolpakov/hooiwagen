# Physical polynomial predictors for the native overflow source

At a paid rounded overflow chart, write \(f=x+y\) for the physical word and \(\Delta=s(x)-t(y)\) for the raw mismatch after absorbing the chart target. Every path has the same positive physical grade \(e\). The previous vector source fixes its value to \(f\) on a genuine pair and fits its nuisance terms using the physical coordinates and the constant. This note lets those nuisance terms use low-degree polynomials **in the physical word**, while still returning a genuine word in the original coordinates. [Vector source](OVERFLOW_VECTOR_SOURCE.md)

## Learn all predictors from separate child moments

For a physical degree \(L\ge1\) and a raw degree \(d\ge1\), fit

\[
     v(f,\Delta)=f+\sum_{j=1}^d \Delta^j P_j(f),\qquad
                           \deg P_j\le L .
\]

The \(P_j\) are vector-valued with independent rational coefficients. The fitted weight is \(\|v\|^2/e\), so it remains one on every genuine word. Enriching the dictionary only decreases its optimal total mass. The scalar count fit is still a candidate by taking every \(P_j\) to be a multiple of \(f\).

For two feature monomials, group the physical factors by their disjoint child sites. Binomial expansion of the raw power expresses the paired moment as a sum of products of separate child moments. Child arcs insert the chosen coordinate and translate the score by a written integer. The moment dictionary has physical degree at most \(2L\) and raw degree at most \(2d\). Therefore a graph transfer and exact rational nuisance elimination cost \(n^{O(L)}\operatorname{poly}(d,S)\) per chart of written size \(S\), including the bits of the raw scores and all failed chart outputs. At an arbitrary physical pin, restrict the same transitions and contract the **already fitted** coefficients. This gives the same nonnegative prefix weights and verified uniform-state construction as the physical linear fit. Any word of weight at least one in a surviving chart can be tested at the leaf, using the exact mismatch and original prime.

The fit also permits a single acquired column to be scored before adding it. Project the proposed column \(\Delta^j f^\alpha\) off the current nuisance span to obtain \(q\), and let \(R_i\) be the current fitted residuals of the physical coordinates. Its exact reduction in mass is

\[
    \frac{\sum_i \langle R_i,q\rangle^2}{e\langle q,q\rangle}
\]

when \(q\ne0\), and zero otherwise. All its terms use the same moments. Multiple selected columns enter the dictionary by a sum. No multiplication of cutoff masks is required. One can either price a complete written bank or charge every candidate examined by a budgeted acquisition. This calculation alone does not guarantee that a small bank has a large gain.

If the mismatch on a chart is a physical polynomial of degree \(a\), the full raw-degree-\(d\), physical-linear fit belongs to the raw-degree-one dictionary at physical degree \(a(d-1)+1\). Indeed factor one \(\Delta\) from the entire nuisance. In particular on a ternary physical chart each rounded edge error is odd and equals the digit times its value at one. The full mismatch there is affine in the digits. Quadratic physical marks can then reproduce every raw-quadratic linear fit and can add other responses. On alphabets with larger magnitudes the edge errors can be represented by the exact per-site interpolation polynomial, with its degree charged. No equality of these fits is assumed on such a chart.

## Verified first-overflow lifts

With raw degree one and physical degree two, score powers stay through order two and physical moments through order four. The exact replay prices all charts before following any prefix. Zero nuisance columns are removed using their exact diagonal moments, and all remaining dependence is handled by rational elimination. The source then follows only prefixes with mass at least one until it finds a genuine word. Independent original enumeration audits the lift and the minimum grade.

| Native prime | Grade | Linear physical mass | Quadratic physical mass | Genuine words | Prefix prices to first lift |
| --- | ---: | ---: | ---: | ---: | ---: |
| 337 | 6 | 28.480321561 | 16.190557463 | 16 | 22 |
| 641 | 4 | 125.248797553 | 96 | 96 | 34 |

The fitted root dictionaries reach 51 and 66 columns on the two inputs after zero pruning. At \(p=641\) the trace equals the independently verified genuine count, so this degree-one source has zero foreign weight. At \(p=337\), one valid lift determines a full signed orbit of 16 words. The total root weight is less than 17, so it certifies that this orbit is the entire grade and that foreign weight is below one. The finite fixtures were selected from earlier published overflows. The replay verifies exact rational weights and original physical lifts. [Replay](../code/experiments/overflow_physical_polynomial_source.py)

## A common fit gives two compatible marginal priors

The same fit can be used when the priced chart records are balanced allocations into two possibly overlapping physical children, provided the transfer already enforces the exact grade of their reconstructed word and the original mismatch. Keep the fit fixed and compute each child marginal of the normalized joint weight by pinning only that child's digits. This needs no query conditional on an exact nonzero label.

Write \(P_L,P_R\) for those marginals and \(Q(u,v)\) for the joint law on physical child pairs. For any one genuine word \(f\), consider its distinct admissible pairs \(u+v=f\). Each has joint probability at least \(1/U\), and \(\min(P_L(u),P_R(v))\ge Q(u,v)\). Thus the overlap sum over that word's allocations is at least their number divided by \(U\). This uses the actual allocation multiplicity even if neither marginal singles out any child. If a physical pair has several chart addresses, \(Q\) sums their weights before this inequality. The disjoint-child replays above have one allocation per word. Applying the bound to a redundant balanced tower still needs a paid joint marked transfer and a useful normalization there.

## Remaining positive and negative routes

One can also condition on a few known physical digits and use the best normalized directional residual in each bin. This sometimes beats fitting more polynomial terms. [Localized covariance source](OVERFLOW_LOCALIZED_VECTOR_SOURCE.md)

The dense paired-cube obstruction extends to the enriched dictionary. On a signed block cube, every such nuisance is a raw linear form times a Boolean polynomial of degree at most \(d+L-1\). Weighted Walsh raising and lowering bound the error of that entire space. Thus low-degree physical marks can be useful on an actual overflow without giving a general guarantee that some first-shell chart is affordable. [Enriched cube obstruction](ENRICHED_SCHUR_CUBE_LIMIT.md)
