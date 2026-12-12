# Renewing the source across signed rotations

Literal prefixes taken in different signed rotation orders can overlap at arbitrary physical words. Their union has an exact moment transfer whose state count is linear in the total length of the discarded patterns. The original grade, score and payload transfers run on the same physical digits. This supports repeated Schur refits and a separate exact search charged to the size of a smallest certified cover of the foreign records. [Schur metric and determinant budget](RELATIVE_RESIDUAL_READOUT.md)

## One finite automaton for all the deletions

Fix a finite physical digit alphabet and length \(n\). Extend every word by \(x_{i+n}=-x_i\) for integer \(i\). A forbidden pattern consists of a literal string \(t\) of length \(1\le l\le n\) and a permitted set of starting positions modulo \(2n\). A singleton set gives a position-qualified cut. All positions give a signed-rotation orbit of the cut. A reversed reading is written as the reversed string with its new starting position. Coordinate pins supplied by a later query can occur anywhere.

Take as states the empty string and all prefixes of the patterns and their negatives. On reading a digit \(a\) in state \(s\), move to the longest suffix of \(sa\) in that prefix set. The output consists of all patterns ending there, before truncating to the new state. This is the usual Aho–Corasick construction. At physical position \(i\in\{0,\ldots,n-1\}\), reject an output only if the corresponding start was forbidden. In particular a forbidden match starting at \(j\) ends at \(j+l-1=i+qn\), so the output to reject at position \(i\) is \((-1)^q t\). Multiple matching outputs or repeated patterns cause one rejection.

For each start state \(s_0\), sum the physical transfer over runs ending in \(-s_0\), where negation is applied to the whole state string. **Each physical word has exactly one unpruned run satisfying this boundary.** After reading \(n\) digits the final state is the longest prefix-state suffix of those digits; it no longer depends on the initial state because all states have length at most \(n\). Its negative is the state determined by the preceding signed period. Starting there correctly checks every occurrence crossing the boundary. Pruning deletes this run precisely when the word contains a forbidden occurrence.

With \(A\le 1+2\sum_t |t|\) states, the trace can be evaluated by \(A\) ordinary forward transfers, each with a factor \(A\) in its state count. Standard failure links or direct suffix comparisons construct the transitions and position outputs in polynomial time in \(A,n\) and the alphabet. The bound applies at arbitrarily many iterations. If the original grade/feature transfer is a finite additive-state recurrence, retain its states and all its score or field moments alongside the automaton. A new digit-prefix query simply pins its specified sites. A calculation originally available only as an abstract black-box prefix oracle needs this additional transfer access.

## Acquiring an entire orbit and charging determinant progress

Fix the current Schur fit. Let \(W\) be its additive leverage on live records, normalized to \(W(\mathrm{all})=D\), the field-valued payload dimension. For a string \(t\), let \(E_t\) be the event that \(t\) occurs somewhere in the signed orbit. Compute \(W(E_t)\) by subtracting the moment transfer with \(t\) additionally forbidden from the current transfer. Use the **same fitted coefficients** in the subtraction. At a fixed length each word has at most \(2n\) distinct oriented strings, hence
\[
                  \sum_{|t|=j}W(E_t)\le 2nD .
\]
Moreover \(E_{ta}\subseteq E_t\). Enumerating children of the strings with \(W(E_t)\ge1/K\) therefore finds every such orbit event at any length, with \(O(1+n^2DK|\mathcal A|)\) tests for alphabet \(\mathcal A\). The signed event is unchanged on negating its pattern. The test can succeed when no single starting position has leverage \(1/K\).

Apply a sound emptiness test before deleting a matched event. For example, at each permitted start, pin the physical digits and test the extrema and difference gcd of the attainable raw scores against \(T\); charge the transfers at all starts. If every occurrence is excluded, remove their union. The refitted Gram satisfies \(G'\preceq G-G_{E_t}\) with the removed covariance evaluated in the old fit. Thus each successful heavy deletion drops \(m^{-1}\log N\det G\) by at least \(1/K\), or produces a singular refit. The original determinant budget now applies to cuts at changing starts and orientations, with the accumulated moment costs above.

## An exact alternative charged to the smallest covering dictionary

Suppose genuine words are exactly those with integer score \(h(x)=T\) in the original graded trial. Fix a sound pattern-certification procedure on that original trial. Include the position-qualified full-word certificate, which directly checks the raw score. Let \(M\) be the smallest number of certifiable events whose union covers every foreign record. This parameter is finite and need not be known. A pattern may be very rare under the current leverage.

1. Compute \(\Delta=\sum_{\rm live}(h(x)-T)^2\) with the automaton. At zero, the live language consists exactly of the genuine records. Counts on prefixes locate one, enumerate them, or rank and unrank them uniformly. An empty live language certifies an empty target.
2. If \(\Delta>0\), descend through physical prefixes of positive discrepancy sum to obtain a specific foreign word \(x\).
3. Inspect all candidate occurrences covering \(x\). For position-qualified and all-position signed strings there are \(O(n^2)\) candidates, including both orientations. Add **every** event whose fixed certificate succeeds. Superset events already in the dictionary can subsume narrower additions.

Fix an optimum dictionary of \(M\) events solely for the analysis. Each counterexample belongs to one of those events whose whole event has not yet been covered; otherwise it would already be absent. Testing all matching candidates adds that event or a superset. Consequently at most \(M\) counterexamples suffice. Each round adds at most \(O(n^3)\) total pattern length and uses polynomially many certified transfers and prefix queries. The cost is polynomial in \(M,n\), the physical alphabet size, and the costs of the original trial transfer and certificates. A full-word-only dictionary can be large. With a menu omitting full words, an explicit foreign word with no certifiable occurrence proves the menu has no complete cover. The same argument applies to any family whose matches on one record can be listed affordably and whose accumulated live language can be priced. Total native SVP costs must include every needed grade, split and carry. A quasipolynomial bound for \(M\) on unrestricted native first shells is open.

## Local equal-residue replacements and the canonical minimum

For an ordinary bounded native search, order all nonzero words first by energy, then by global physical lexicographic order. Suppose a pattern \(u\) on specified sites has another written filling \(v\) on the same sites with the same original residue modulo \(p\). If \(v\) has smaller energy, or equal energy and earlier physical lexicographic order on those sites, replacing \(u\) preserves native membership and strictly improves this ordering. Thus \(u\) cannot occur in the chosen canonical minimum, except if that replacement gives zero. In that case the original minimum is the known difference \(u-v\) supported there, so directly check the difference as a native incumbent before deleting the occurrence. This covers ties across overlapping proposed deletions by using the **same** global order throughout. For signed wrapping or reversal, compare the actual global digit locations and signs for each permitted occurrence.

Already acquired patterns on common sites can supply each other's replacements by grouping by native residue and comparing cost and lexicographic order. An acquired pair difference can itself be checked immediately. These operations preserve at least one global minimum or exhibit a valid incumbent. They can discard genuine words of a specified raw target or exact grade. The exact count and preparation conclusion in the preceding section requires certificates excluding all genuine records of the actual trial.

## A finite-range alternative for other gauges

Let the \(t\) known excluded events each have a written rational linear state transfer in a common physical order. For example, literal cylinders on any chosen coordinate sets have one-dimensional product representations, and a small-prime score check has its ordinary residue-state representation. Their direct sum represents \(J(x)\), the integer number of matching excluded events, with width at most the sum of the widths. The true live indicator is \(1_{J=0}\).

At cut \(j\), compute bases of reachable prefix and suffix state vectors by extending one digit at a time. Retain representatives that are actual partial words. Evaluate the resulting matrix of pairings and choose \(r_j\) pivot suffixes for its column space, where \(r_j\) is the exact rational rank of the prefix-by-suffix matrix of \(J\). Values on these pivot suffixes determine the full suffix-response row of any prefix. Those \(r_j\) values are integers in \([0,t]\). Therefore at most \((t+1)^{r_j}\) distinct responses occur. From one representative of each response, extend by every digit and merge identical new signatures. Prefixes with the same full response remain equivalent after the same digit extension. At the last layer retain precisely \(J=0\).

The construction takes \((t+1)^{\max_j r_j}\) times polynomial work in the length, alphabet and written linear transfers, with their bit heights charged. After compilation all physical prefix queries and moment transfers use the resulting deterministic states. This can handle arbitrarily high overlap and noncontiguous supports. For example, with all pair events \(x_i=x_j=1\) between two blocks, \(J\) is the product of the two counts of ones. At every cut in block order it has rank at most two even when the number of simultaneous events is quadratic in the length. Actual ranks or numbers of reachable signatures can be large for other gauges.

## Exact replay

On \(n=8,p=241,\omega=111\), fix grades \(2,3\), left and right raw classes \(0,1\bmod 2\), and \(T=-241\). Fit the constant payload against \(h-T\) and use \(K=8\). The search explores signed orbit patterns through length four, using only pinned score extrema and strides to certify occurrences. The initial 192 records contain one genuine word at this first shell. With current coefficients refitted each round the results are:

| Deleted pattern | Orbit leverage | Largest individual leverage | Live records | Genuine records |
|---|---:|---:|---:|---:|
| \((1,0,-1,-1)\) | 0.1684 | 0.0662 | 154 | 1 |
| \((1,1,-1,0)\) | 0.1598 | 0.0482 | 124 | 1 |

Each round tested 62 patterns. Both strict inequalities against \(1/8\) were checked with exact rationals. An exhaustive physical comparison checks raw-score moments, extrema and stride after both deletions and in a separate position-qualified wrap test. The fixture tests the rotating transfer and orbit acquisition; the cover-size algorithm above is a separate guarantee. [Executable replay](../code/experiments/rotated_prefix_renewal.py)
