# A balanced representation in fixed orthants

Let \(s(w)=\sum_{j=1}^n a_jw_j\bmod p\), let \(q(w)=\sum_jw_j^2\), and write \(B\) for a positive trial energy. Use \(a_j=\omega^{j-1}\) for the native cyclotomic problem. The following \(2n\) pairs of fixed orthants cover **every** word of energy \(B\) by a sum \(f=u+v\) in which both child energies are at most \(\lceil B/2\rceil\). In either child, the magnitudes determine every sign. The membership test reads one physical digit at a time.

## The crossing coordinate

For \(1\le i\le n\) and \(\sigma\in\{-1,1\}\), impose these sign rules. Zero is always allowed.

| Coordinate | Sign in \(u\) | Sign in \(v\) |
|---|---|---|
| \(j<i\) | negative | positive |
| \(j=i\) | \(\sigma\) | \(\sigma\) |
| \(j>i\) | positive | negative |

To prove coverage, fix a nonzero \(f\) of energy \(B\). Initially send its positive digits wholly left and its negative digits wholly right. Change this allocation to its reverse, one coordinate at a time in index order. The left energy goes from \(S\) to \(B-S\), and hence crosses \(B/2\) in some nonzero step, including a step having an endpoint at \(B/2\). If initially \(S=B/2\), use the first nonzero coordinate. Call the selected index \(i\) and set \(\sigma=\operatorname{sgn}(f_i)\). The two allocations agree away from \(i\) and have the indicated signs there.

Put \(d=|f_i|\). Let \(A,C\) be the left and right energies away from \(i\), respectively. At the two ends of the crossing the left energies are \(A,A+d^2\) in some order and the right energies are \(C,C+d^2\). Thus \(A,C\le\lceil B/2\rceil\). The remaining capacity bounds \(l=\lceil B/2\rceil-A\) and \(r=\lceil B/2\rceil-C\) are nonnegative integers satisfying \(l+r\ge d^2\).

In this situation \(\lfloor\sqrt l\rfloor+\lfloor\sqrt r\rfloor\ge d\). Indeed, put \(L=\lfloor\sqrt l\rfloor,\ R=\lfloor\sqrt r\rfloor\). If \(L+R\le d-1\), integrality gives
\[
 l+r\le L^2+2L+R^2+2R\le(d-1)^2+2(d-1)=d^2-1 .
\]
Choose \(k=\max(0,d-\lfloor\sqrt r\rfloor)\). Assign the crossing digits \(u_i=\sigma k,\ v_i=\sigma(d-k)\). Both halves obey their capacities, and away from this site they have disjoint supports.

The algorithm tries every \(i,\sigma\). It knows neither the word nor the crossing. Pin the two absolute crossing digits \(a,b\ge0\) with \(1\le a+b\le\lfloor\sqrt B\rfloor\). Try integral child energies \(e_L,e_R\in[0,\lceil B/2\rceil]\) satisfying \(e_L+e_R+2ab=B\). There are \(O(n(B+1)^2)\) such chart and grade choices. Every check used to specify a child language is a coordinate alphabet or an ordinary energy grade.

## Every matching pair through the first shell is physical

At the root compare \(x=s(u)\) with \(y=-s(v)\). For any pair at a common key the word \(u+v\) is native and its crossing digit is \(\sigma(a+b)\ne0\). On every other coordinate \(u_jv_j\le0\). Therefore
\[
             0<q(u+v)=B+2\sum_{j\ne i}u_jv_j\le B.
\]
When \(B\le\mu(P)\), the presence of any matching pair implies \(B=\mu(P)\), \(q(u+v)=B\), and \(u_jv_j=0\) for every \(j\ne i\). Conversely the crossing construction supplies at least one matching pair for every minimum. Within a fixed chart and grades the minimum uniquely determines the pair, by the opposite signs off the pivot and the two pinned digits there. Across charts a given minimum has at most \(n(\lfloor\sqrt B\rfloor+1)\) representations, since choosing its pivot and the size sent left determines the pair.

Each child has energy at most \(\lceil B/2\rceil\). For a fixed residue and \(B\le\mu(P)\), all of its distinct nonzero words have pairwise nonpositive inner products: their squared distances are at least \(\mu(P)\), and their integral dot products are at most \((2\lceil B/2\rceil-B)/2\le1/2\). For \(N\) unit-normalized such vectors the Gram matrix \(G\) satisfies \(\operatorname{tr}G=N\) and \(\operatorname{tr}(G^2)\le 2N\), since \(G_{ij}^2\le-G_{ij}\) off diagonal and the sum of all entries of \(G\) is nonnegative. Its rank is at least \(N/2\), giving \(N\le2n\). With the zero word this bounds each fiber by \(2n+1\).

After the root, bisect each child's physical coordinate interval recursively, retaining its prescribed orthant and any pinned digit it contains. Restricting a true child to a subset of coordinates preserves its budget. All descendants have the same named-fiber bound by embedding their words with zeros into the original coordinates. Single-coordinate leaves include zero and have a direct exact residue check. Thus this version uses depth \(1+\lceil\log_2 n\rceil\), with deterministic choices of all lower coordinate sets.

## Cost of the conditioned marked spans

For digit-additive readings \(U_1,\ldots,U_m\) and any chosen \(D\), the row with coordinates \(x^a\) and \(x^aU_j\), \(0\le a\le D\), transforms linearly under appending a fixed digit. This follows by expanding \((x+\delta)^a(U_j+\eta_j)\) and \((x+\delta)^a\). Maintain a basis of actual prefixes for each energy. Iterate only over the allowed digit signs and magnitudes at that position, including the pinned value when present. The basis dimension is at most \((m+1)(D+1)\). The number of extensions and the finite-field linear algebra cost are polynomial in \(n,B,m,D,\log p\). The same argument carries any additional input finite-state digit mark by keeping its state, or a written linear mark by tensoring its transitions with the power basis.

This supplies the **whole conditioned input span** used by the marked label selector. If the input probe menus and their degrees acquire at most \(K\) labels per parent and preserve one full minimum decomposition, ordinary coordinate recursion gives \((K(B+1)J)^{O(\log n)}\) calls for \(J\) menus, besides polynomial chart overhead and the charged span computation. Try all positive energies through the input incumbent; a truncation that returns no verified word on a higher-energy trial does not certify emptiness. The window construction alone supplies no bound on the number of different foreign residues or on the degree of a marking identity. [Marked label selector](MARKED_TOWER_WINDOWS.md) · [Modular windows for a signed representation tree](NESTED_SHARED_WINDOW_COVERAGE.md)

For instance, a large support-exchange cube can survive a fixed orthant. Given an affordable word in one chart, keep its pinned digit fixed, and take \(t\) disjoint pairs of nonpivot indices, each with one occupied and one vacant index. At each pair one may transfer the entire occupied magnitude to the vacant index and use the required sign there. Leave at least one unit of energy outside the moved digits. Every cube word has the same energy, and every nonzero difference has squared energy at most \(2(e-1)<B\) when \(e\le\lceil B/2\rceil\). Thus all \(2^t\) keys are distinct at the first shell. Moving one digit changes a site-additive mark by a fixed amount. The rational first-difference argument therefore still applies when both sides contain such large cubes through the winning pair. Fixed orthants handle sign ambiguity and conditional transfer costs. Support selection and more general marks require their own analysis. [First-difference argument](MARKED_TOWER_WINDOWS.md#why-conditioning-the-physical-child-domains-matters)

## Exact small checks

The replay checks 7,394 signed words over five boxes in dimensions one through five. Its constructed representations split the pivot into two nonzero digits in 5,067 cases. A separate solver scans every pinned crossing chart and energy split starting at \(B=1\). At each trial it compares all native pairs to an independent enumeration on the original signed shell. For the restricted child transfers it compares the representative span for \(D=2,\ U=\sum_j j\,u_j^2\) to every actual feature row.

| Native input \((n,p,\omega)\) | First energy | Minima | Chart and grade choices through success | Distinct checked child transfers | Enumerated child words with multiplicity across transfers |
|---|---:|---:|---:|---:|---:|
| \((4,17,2)\) | 5 | 8 | 136 | 112 | 240 |
| \((8,337,191)\) | 6 | 16 | 352 | 224 | 2,976 |

The finite join explicitly indexes the child words by residue for audit. On these two inputs the number of matching pairs equals the number of minima even across charts. The general multiplicity statement above is an upper bound. [Reproduce the cover, spans and joins](../code/experiments/orthant_tower_windows.py)
