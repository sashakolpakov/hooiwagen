# Name native repair targets from the energy left after rounding

Fix the ordinary coefficient metric \(q(x)=\sum_i x_i^2\), a power-of-two degree \(n\), and a single native equation \(\sigma(x)=\sum_i\omega^ix_i=0\bmod p\). Start with a cap \(B=\operatorname{poly}(n)\) and a pattern of \(b\) low coefficient bits. A carry chart can give an exact target or certify that the pattern has no affordable completion on that chart. The exterior checksum is computed from the cap and the chart. The procedure takes no exterior key, dyadic quotient, or target word as input. [Named-fiber vacancy and its one-lane version](CENTERED_NATIVE_FIBER_PRICING.md) · [Low-bit scope cuts](DYADIC_LOW_BIT_SCOPE_CUTS.md)

## Find the exterior candidates before decoding the repair

Choose a written set of \(s\) multipliers \(t_j\in\mathbb F_p^\times\), and let row \(a_j\) be the centered integer lift of \((t_j\omega^i)_i\) modulo \(p\). Every native \(x\) satisfies \(a_j x=p k_j\). Cauchy's inequality bounds \(|k_j|\le\sqrt{nB}/2\), so all joint carries of these written rows have a menu of size \((1+\sqrt{nB})^{O(s)}\). The same procedure applies to any written affine system with its labels priced by another method.

At one carry, use rational linear algebra to find the least-norm real point \(c\) of \(A x=p k\), or reject if the equations are inconsistent. All points on this section satisfy
\[
                            q(x)=q(c)+\|x-c\|^2 .
\]
At each coordinate let \(D_i\) be the digits in \([-\lfloor\sqrt B\rfloor,\lfloor\sqrt B\rfloor]\) allowed by the pattern and any literal pins. Reject an empty digit set. Choose a digit \(d_i\in D_i\) nearest to \(c_i\) and put \(m_i=|d_i-c_i|^2\). The available excess is
\[
                           E=B-q(c)-\sum_i m_i .
\]
If \(E<0\), the chart is empty. A change of digit at \(i\) costs at least \(g_i=\min_{d\in D_i\setminus\{d_i\}}|d-c_i|^2-m_i\), with \(g_i=\infty\) when there is no alternative. Ties have \(g_i=0\).

Choose a repair support \(U\) that is the union of at most \(r\) lanes at one dyadic degree. In the degree-\(m\) split a lane is a residue class of coefficient indices modulo \(n/m\). Let \(K(U)\) be the largest \(k\) for which the sum of the \(k\) smallest exterior gaps is at most \(E\). Every possible completion differs from the written nearest digits at at most \(K(U)\) sites outside \(U\). Enumerate only exterior words \(v\) with incremental cost at most \(E\). Their number is at most
\[
        \sum_{j\le K(U)}\binom{n-|U|}{j}
                           (2\lfloor\sqrt B\rfloor)^{j}.
\]
A depth-first digit walk prunes at the exact incremental cap. All remaining coordinates can always take their nearest digit, so every retained prefix extends to an enumerated exterior word. Sorting gaps and trying every union of at most \(r\) lanes takes \(n^{O(r+1)}\) elementary work up to polynomial-bit arithmetic. This can be done before spending any decoder calls on a chart with excessive \(K(U)\).

Small excess is useful when the ambiguous digits are localized. For example, the equation \(\sum_{i=1}^{2B}x_i=B\) and cap \(B\) have excess zero at their real center \(c_i=1/2\), yet have \(\binom{2B}{B}\) physical completions before the prime check. If the ambiguous positions lie inside \(U\), they do not enter the exterior enumeration.

## Price one entire joint repair from its exterior

The exterior word supplies the actual native target \(-\sigma(v)\) on \(U\). It also gives the squared radius \(R^2=B-q(c)-\|v-c_{\bar U}\|^2\) around \(c_U\). Use the remaining affine equations \(A_U u=p k-A_{\bar U}v\) to tighten this radius. If this section is inconsistent, reject the exterior word. Otherwise project \(c_U\) onto it to get \(c'_U\), and replace \(R^2\) by \(R^2-\|c'_U-c_U\|^2\). A negative result certifies rejection before a decoder call.

The homogeneous native repair lattice is
\[
                     M_U=\{u\in\mathbb Z^U:\sigma(u)=0\}.
\]
It has index \(p\) in \(\mathbb Z^U\), and multiplication by the degree-\(m\) scalar preserves it and its metric. Thus it has rank at most \(r\) over the lower cyclotomic ring. Compute its basis and a particular lift of each syndrome by integer normal form. With \(\operatorname{nd}_{\min}(M_U)\ge3R_{\max}\), where \(R_{\max}^2=B-q(c)-\sum_{i\notin U}m_i\), Theorem B(a) with parameter three prices every repair ball, including the shifted centers. When \(R_{\max}>0\), two distinct points would yield a nonzero lattice word of length at most \(2R_{\max}\), below the least normalized determinant. A radius-zero query is a direct exact membership test. The unique candidate must still pass the written carries, digit and parity constraints, exact native check and original energy. Amplify the decoder across the actual bounded number of calls. [Published decoder and cost boundary](PUBLISHED_BOUNDARY.md)

One sufficient certificate consists of \(|U|\) linearly independent vectors in \(M_U^*\) of lengths at most \(1/(3R_{\max})\). Its exact dual membership and independence are testable. On any sublattice span, choose a full independent set of their restrictions. It generates a sublattice of the corresponding dual of covolume at most \((3R_{\max})^{-\dim}\) by Hadamard's inequality. This gives the required primal normalized determinant. A deterministic alternative used in the finite replay is a full basis of \(M_U\) whose smallest Gram–Schmidt length exceeds \(2R_{\max}\). Any point in a repair ball is then recovered by nearest plane, working from the last coefficient backwards. The strict bound forces every chosen integer step. Verify the resulting candidate exactly. [Nearest-plane certificate](LIGHT_HALF_FRAME_COMPLETION.md)

The published short-vector algorithm B(b) provides another threshold test. Its first nonzero output has norm at most \(16D\operatorname{nd}_{\min}(M_U)\) for \(D=|U|\), with the algorithm's stated success probability. An output of length above \(48D R_{\max}\) gives the required lower bound under that guarantee. For \(B=O(n)\), fixed \(r\), and \(p\ge2^{n/4}\), this preflight succeeds on every union with \(D\le(1/4-\epsilon)n/\log_2 n\) outside at most \(2^{(1/4-\epsilon+o(1))n}\) exceptional rational primes. Indeed, a failure under the guarantee requires a native word in the \(D\)-dimensional ball of radius \(48D\sqrt B\). Disjoint unit cubes in a slightly larger Euclidean ball bound the number of integral words by \((C\sqrt{Dn})^D\). There are \(n^{O(r+1)}\) candidate supports. Each nonzero word has absolute field norm at most \(q(x)^{n/2}\) and can charge \(O(\log n)\) primes of this size, including all choices of the primitive root. The exception count concerns the repair preflight only.

With polylogarithmic \(s,b,K(U)\) and fixed lane rank, a priced chart has quasipolynomial total cost, including all exteriors and calls. If every carry of a tested pattern is covered, emptiness certifies that pattern's omission on the full cap. A witness gives its original integral word even if other charts are unresolved. No bound here forces the small exterior edit count on some winning chart or all charts of a forbidden pattern.

## Improve the floor and contract all exactly tied digits

For a written row \(a\) and carry \(y\), every rational \(\lambda\) gives the lower bound
\[
 F(\lambda)=\lambda y+\sum_i\min_{d\in D_i}(d^2-\lambda a_i d)
\]
on the section \(a x=y\). The orthogonal-center bound is \(F(2y/\|a\|^2)\). To maximize \(F\), sort the breakpoints \((d+d')/a_i\) for consecutive allowed digits at each nonzero \(a_i\). Start at the lowest attainable \(a x\) and add the corresponding positive score jumps in breakpoint order. The breakpoint where the sum crosses \(y\) maximizes the concave piecewise-linear \(F\). A value \(y\) outside the full score interval certifies emptiness. For several written rows use the rational LP with variables \(\lambda\) and \(z_i\le d^2-(A^\top\lambda)_i d\), maximizing \(\lambda^\top y+\sum_i z_i\). For any of these centers, the new gap list uses the reduced costs \(d^2-\lambda a_i d-\min_{d'\in D_i}(d'^2-\lambda a_i d')\). The proof of the exterior gap bound still applies. The tilted radius starts at \(B-\lambda y+\sum_i(\lambda a_i/2)^2\) before exterior subtraction. Eligible digits have reduced cost at most \(B-F\). The gcd of their raw score differences from a written baseline gives a further exact exclusion without a residue table.

For one row and \(\lambda\ne0\), the tied digits can be priced without a lane or normalized determinant assumption. Enumerate only changes of strictly positive reduced cost. The sorted positive gaps give the same edit-count bound, now with ties free even outside any chosen repair support. Fix one such choice and at each remaining site take the tied digit of smallest original energy as its baseline \(d_i\). There are at most two minimizing digits at a site. For a tied move to \(d_i'\),
\[
                     \lambda a_i(d_i'-d_i)=d_i'^2-d_i^2\ge0 .
\]
Put \(d=(d_i)_i\) after the fixed positive-cost edits. The residual target \(\lambda(y-a d)\) must be an integer in \([0,B-q(d)]\). A counter over this interval adds the individual tied energy increments. Hitting it is exactly the full raw equality, and the original energy is then the baseline plus this counter value. Thus counting, finding a word and ranking its tied choices cost polynomial work per positive-edit assignment. At \(\lambda=0\) and with only \(b\) prescribed low bits or pins, ties occur on at most \(b\) nontrivially restricted coordinates. They can be tried directly.

There is an alternative when the numerical reduced-cost slack is small. Write \(\lambda=C/D\ne0\) in lowest terms, \(D>0\), and put \(G=\lfloor D(B-F)\rfloor\). Track the two nonnegative integer counters \(q\le B\) and total scaled reduced cost \(g\le G\). At the terminal stage accept exactly \(q=F+g/D\), which is equivalent to \(a x=y\) since \(\lambda\ne0\). This costs polynomial work in the numerical \(B,G\) and the input bits even when many sites can have positive cost. Any written nonzero \(\lambda\) is valid. A modest denominator can give a better \(G\) than the exact optimizer of \(F\).

For a multi-row chart one may clear denominators of \(\lambda^\top A\) and retain just this one raw equality and the same integer digit constraints. If its coefficient vector is a nonzero multiple of the native row modulo \(p\), any witness of this relaxation is still a genuine native word. A negative result excludes the whole chart. A positive result need not satisfy the other written carries, so it provides an original word without certifying occupancy of that named chart.

Small integer multipliers also permit exact counting in the full chart. With \(t_1=1\), retain \(a_1x=p k_1\) as the long raw equality and replace each other row by
\[
                 b_j=(t_j a_1-a_j)/p,\qquad b_j x=t_jk_1-k_j .
\]
The entries of \(b_j\) are integral and bounded by \((|t_j|+1)/2\). Carry their ordinary bounded sums in the tied-digit or reduced-cost transfer. With a multi-row tilt, if \(\sum_jt_j\lambda_j\ne0\), its combined raw equality and these short sums enforce the entire chart. This keeps exact work quasipolynomial for polylogarithmically many polynomial-size multipliers on the same measured slack promise.

## Exact finite replays

The replay tries multipliers 1 and 2, the first four parity positions, and all corresponding raw carries. Its support bank contains single lanes and pairs of lanes. It tries the LLL upper bound minus one, then the upper bound if needed. Its edit limits and the two fixtures were chosen in a diagnostic pass. The solver prices each chart from the input, then an independent full-prime join checks every priced chart and the minimum.

| \(n,p,\omega\) | LLL cap | Recovered cap | Exterior candidates at recovered cap | Decoder calls | Words recovered |
|---|---:|---:|---:|---:|---:|
| \(16,1153,194\) | 4 | 4 | 88 | 74 | 2 of 32 |
| \(16,47809,21588\) | 9 | 8 | 1,814 | 1,440 | 2 of 32 |

The first successful chart at \(p=1153\) has carry \(-1\) with multiplier 2, exterior edit bound one, and a four-coordinate repair lane. At \(p=47809\) the first successful chart has carry \(-2\) with multiplier 1 and exterior edit bound four. At cap eight there are 30 rounding-floor exclusions and 30 fully priced charts. Another 132 charts remain unresolved at the chosen edit cap. The result is a strict incumbent improvement on that input. The independent audit certifies the minimum of eight.

A separate run at \(p=1153\) allows only pairs of degree-two lanes whose union is not a single degree-four lane. At edit cap two it recovers ten of the 32 shortest words. The first priced hit repairs indices \((0,1,8,9)\) jointly at carry \(-1\) of multiplier 1. At energy four it considers 3,280 exterior words and makes 2,946 nearest-plane calls.

On \(p=47809\) the separate one-row optimization and tied-digit walk also finds two words of energy eight, visiting 20,050 positive-edit assignments with no lane decoder calls. Its first hit is a zero-slope chart with four prescribed odd coordinates, so this replay is not evidence of a high-tie speedup on that prime. A distinct arithmetic control has 128 simultaneous ties at nonzero slope, raw equation \(\sum_i x_i=64\) and cap 64. The 65-state counter counts all \(\binom{128}{64}\) completions and reconstructs one, without enumerating the tied words.

The exact replay requires Python and python-flint. [Executable check](../code/experiments/affine_rounding_lane_repair.py)
