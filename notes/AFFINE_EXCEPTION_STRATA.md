# A target selector charged to distinct intersections

Consider Boolean factors of affine readings of a physical vector \(x\) on an affine domain \(X\) over \(\mathbb F_q\). Each has a Boolean background \(b_i\) and a list of affine exceptions. Within one factor the entries are disjoint. On a positive entry the background changes from zero to one, and on a negative entry from one to zero. Charge the local lists, or their acquisition from a written factor. This selector allows arbitrarily many entries to fire on one word. [Acquiring the local description](AFFINE_SEPARATOR_RECOVERY.md)

## The intersection calculation

Pull all \(M\) entries back to \(X\). Starting at \(X\), intersect each newly found flat with every entry. Discard empty or duplicate flats by row reduction. This constructs the \(L\) distinct nonempty intersections, including \(X\), in \(O(ML)\) affine solves up to dictionary costs. An input cap stops the calculation upon discovering one more distinct intersection. Breadth-first traversal records a shortest defining list for each flat.

Every shortest list has length at most \(\lfloor\log_2 L\rfloor\). In an irredundant family of \(j\) entries with nonempty intersection, all \(2^j\) subfamily intersections are distinct. If two were equal, an entry present on just one side would be implied by the other side, and would be redundant in the full family.

The stratum of a flat \(F\) consists of its points outside every proper subflat in this family. An entry is active on this stratum exactly when it contains \(F\). Discard strata with a negative entry. On each remaining stratum let \(c(F)\) count the positive entries containing \(F\). These distinct factors all have background zero. A word thus passes every actual factor precisely when the total number \(u(x)\) of zero backgrounds equals \(c(F)\).

Choose an integer \(A>|X|\) and assign weight \(A^{1-b_i(x)}\) at factor \(i\). For each \(F\) compute \(\sum_{x\in F} A^{u(x)}\). In increasing dimension subtract the previously computed masses of all proper strata contained in \(F\). In the resulting exact stratum mass, the base-\(A\) digit at \(c(F)\) counts the accepting points, since each digit count is at most \(|X|\). Sum these digits on the retained strata. The mass has \(O((N+1)\log A)\) bits for \(N\) factors. The same calculation works under physical pins.

## Pricing the search from one tree

Build signed affine-flat count tables for the unconditioned weighted backgrounds on a tree of depth \(H\). Declare the full local reading spaces, including the rows used by exceptions, even when the backgrounds ignore those rows. Suppose the cached tables and written weighted leaf expressions have at most \(R\) terms each. A weighted leaf has expression \(A+(1-A)b_i\). Charge the actual tree acquisition and compilation. The defining pins for any \(F\) touch at most \(\log_2 L\) leaves.

Fix **full local readings** in depth-first leaf order. All completed leaf weights are known. Open the defining leaves of \(F\), the partly read leaf and the paths to them. Completed leaves supply their actual affine pins and weights. The unvisited suffix and opened paths leave \(O((1+\log L)(1+H))\) untouched subtrees. Use their cached tables, pulled back to \(X\). Expand one term per table or opened leaf, intersect with the pins and sum physical cardinalities with weights. Divide by \(q^{\sum_U(\dim V_U-\dim E_U)}\) over untouched subtrees, where \(V_U\) is the local row space and \(E_U\) the shared boundary. Their internal complements are independent of external pins and each other. The ambient sum repeats the free internal choices whose weighted sum already occurs in the table.

Subtraction and digit extraction give exact prefix counts. Once every leaf is read, solve the physical affine equations. Conditional counts give uniform sampling for a unique physical encoding. For prime \(q\), bisect one partially read field coordinate in canonical integer order. On any affine solution flat its value is fixed or uniform, so the cardinality in one interval follows from a singleton test or its length. This uses \(O(\log q)\) prices per reading.

Per prefix the cost is
\[
 \operatorname{poly}(S,L,\log q)\,
 \max(2,R)^{O((1+\log L)(1+H))}.
\]
Here \(S\) includes the written data and physical readout length. This gives quasipolynomial work when \(R,L\) are quasipolynomial, \(H\) is polylogarithmic and the weighted tree is affordable. It requires a cache for the weighted backgrounds on the full declared row spaces. It incurs no conditioning-dependent table widths.

## Checks

On 38 bits, 36 exceptions can hold simultaneously, and every accepted word requires 18 positive flips. There are only four distinct intersections. One 73-node weighted tree counts 262,144 accepted words and recovers an original assignment. A cap of three detects the overflow. On six bits the replay checks all 11 intersection masses directly, counts 19 accepted words and verifies an empty variant. [Executable replay](../code/experiments/affine_exception_strata.py)
