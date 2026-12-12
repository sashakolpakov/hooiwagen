# Targeted polynomial fits and exact cached native readout

At an actual rounded overflow, attach its integer normalized key to every physical edge. If the edge carries rounding error \(r\), and its two tick representatives are \(t,t'\) at scale \(Q\), the key is \((r+p(t'-t))/Q\). It is integral by the transition rule. At the prescribed terminal, convert an old raw target \(T\) to \((T+pt')/Q\). Thus the complete normalized discrepancy \(\delta\) is an integer and is zero precisely on a genuine chart record. [Normalized score ranges](OVERFLOW_SHIFTED_RANGE_TILES.md)

## Fit a positive signed certificate

For each chart, keep \(v=f+\sum_{j=1}^d\delta^jP_j(f)\) with physical degree at most \(L\). To find a word it suffices to price one chart with

\[
                 \sum (1-\delta^2)\|v\|^2/e > 0 .
\]

Every foreign term is nonpositive, while a true chart record contributes one. The variable part of the negative objective \(\sum(\delta^2-1)\|v\|^2/e\) is a least-squares fit. All nuisance features vanish at \(\delta=0\), and \(\delta^2-1\) is nonnegative off zero. The nuisance Gram is positive semidefinite and its kernel is orthogonal to the cross block. The same exact Schur fit with moments through raw order \(2d+2\) therefore maximizes the signed score over the written vector dictionary. Physical moments still have order at most \(2L\).

One need not require the trace of the resulting signed Schur matrix to be positive. If it has any positive rational direction, apply that direction to the fixed residual vector and use its single squared value with the sign guard. Its true contributions may vary by word. They suffice for locating one word. Exact symmetric elimination finds a positive rational direction or certifies that the whole tested matrix is negative semidefinite. The latter certificate concerns this dictionary, not the original grade.

After a positive root is found, price its children and retain just one with strictly positive total. This repeats through the physical word and verifies an original lift. There is no amplification cost depending on how small the initial positive value is. The signed and nonnegative routes have different purposes. A nonnegative source is useful for normalized preparation and all-word scans. A positive signed prefix is already enough for one original witness.

## Compile one marker for the actual prefix branch

Square the fitted vector symbolically by its exact coefficient Gram and multiply by the written guard. Combine equal physical monomials and discrepancy powers. Compiling this polynomial does not expand the physical paths. At every depth retain just the suffix monomials of its written terms. A backward chart tape conditions the original bridge and terminal and transfers these monomial moments from one physical edge to the next. A prefix replaces the eliminated physical factors by their known values and translates the remaining discrepancy moments by the prefix reading. This prices the same fixed polynomial on every descendant without replaying either complete child or refitting the residual.

The backward work is polynomial in the actual chart graph size, the number of compiled monomials and the written degrees and heights. A signed positive path takes at most the sum of the reached branching degrees in prefix prices. The same tape can price nonnegative weights, retaining all prefixes of weight at least one until a genuine leaf is seen. A range screen first checks the exact minimum and maximum of both child sums. An incompatible target safely excludes that chart. The finite witness policy then fits the remaining charts in increasing exact path-population order. It stops on a verified word. Failed charts and all their prices are charged. Another criterion is required to resolve any nonempty-looking chart where a budgeted continuation stops.

## Verified native witness search

On \(p=337\) and \(p=641\), at the previously audited first shells, the range screen excludes 74 of 101 and 158 of 229 charts. The first remaining chart in each population order has a positive signed certificate. One backward tape and 8 or 16 prefix prices find an original word. The witness tests do not identify which charts win in advance.

At \(n=16,p=47809,\omega=21588,e=8\), the actual first overflow is at scale 128 and width 676. The complete quadratic nonnegative replay reduces the source mass from \(37864.755520\) to \(16626.367889\), with 32 actual native words. Its older conditional reader uses 4,582 prefix prices and 4,177,006 repeated marked-arc updates before the first weight-one native leaf.

The new range and cached **nonnegative** search excludes 1,556 of 2,640 charts. It fits 333 of the remaining charts before reaching the same verified energy-eight witness, using 417 prefix prices and checking ten leaves. Its conditioning uses 23,579 suffix arc updates and 209,496 individual suffix-monomial updates. The baseline and replacement have different chart orders and preparation work. These are measured operation counts, not an elapsed-time comparison. The trace-only signed fit finds no positive chart on this harder input at raw degree one and physical degree two, after pricing all 1,084 range survivors. The positive-direction test instead finds a certificate on the 333rd chart and follows one genuine word with **21 prefix prices**, one full leaf, 998 suffix arc updates and 2,274 suffix-monomial updates. The degree-one physical dictionary has no positive direction on any of the 1,084 range survivors. Its failure and the quadratic success both price the whole tested signed block, rather than a named target direction. An independent original half join audits the energy-eight shell and excludes every lower positive grade. [Cached and signed replay](../code/experiments/targeted_polynomial_prefix.py) · [Complete quadratic replay](../code/experiments/overflow_physical_polynomial_source.py)
