# Acquire a centered native raw row by planar CRT alignment

Let \(n\) be dyadic, \(p\) the original odd split prime, and \(\omega\) have order \(2n\) modulo \(p\). Write

\[
              W(t)_j=\operatorname{center}_p(t\omega^j),\qquad t\in\mathbb F_p^\times.
\]

At an auxiliary modulus \(Q>1\) coprime to \(p\), take a written profile \((v_j)\) whose entries on the intended good sites are units. An example is the evaluation profile at one auxiliary split root. The task is to find an actual centered row whose reduction at \(Q\) is a **unit scalar multiple** of the profile on all but \(k\) sites. Both the native multiplier and the auxiliary scalar are unknown. There is a deterministic search of cost

\[
          (1+n)^{O(k+1)}(1+p/Q)\operatorname{poly}(\log(pQ)) .
\]

The dependence is on the ratio of the moduli, even when neither modulus has an affordable full counter. The search either supplies a row or decides that no such row exists. It can also require a common good site set for several independently scaled profiles.

## Two pivot coordinates give a planar CRT lattice

Fix a proposed good set \(G\), and choose \(i\in G\). For any other good site \(j\), put \(x=W(t)_i\), \(y=W(t)_j\). Both lie in the centered interval \([-L,L]\) with \(L=(p-1)/2\), and

\[
      y\equiv \omega^{j-i}x\pmod p,\qquad
      y\equiv v_jv_i^{-1}x\pmod Q.
\]

These are exactly the two-coordinate conditions. Their CRT lattice has basis \((1,b),(0,pQ)\), with \(b\) obtained by CRT from the two displayed slopes. For a chosen \(x\) the original congruence and the centered bound make \(y\) unique. The candidate \(t=x\omega^{-i}\bmod p\) is nonzero exactly when \(x\ne0\). The auxiliary scalar \(xv_i^{-1}\bmod Q\) is a unit exactly when \(\gcd(x,Q)=1\). All conditions are homogeneous, so it suffices to search positive \(x\).

Gauss-reduce the plane lattice. Let \(r\) be the length of the first reduced vector \(b_1\), and \(h=pQ/r\) the perpendicular step of the second vector. The entire centered box lies in the ball of radius \(p\).

- If \(r>p\), the box contains no nonzero point.
- If \(h>p\), every point in the box is an integer multiple of \(b_1\). Its positive first coordinates form one sequence \(d,2d,\ldots,md\), where \(d=|(b_1)_1|\) and \(m=\lfloor L/\|b_1\|_\infty\rfloor\). A first coordinate zero contributes no candidate.
- In the remaining case \(r,h\le p\), enumerate the allowed second Gram–Schmidt coordinates and then the intervals for the first. Before exact clipping, the number of tested integer pairs of coordinates is at most
  \[
     (1+2p/h)(1+2p/r)\le 9p^2/(rh)=9p/Q.
  \]
  Interval endpoints follow from integer dot products and square roots rounded down. Check the centered box and the unit condition on \(x\).

Whenever any site gives a finite list, test the smallest such list at all other required sites. Each test computes the actual original centered row. If all sites give one sequence, take the lcm of their strides and the minimum of their upper endpoints. A feasible unit pivot exists exactly when that lcm is within the endpoint and coprime to \(Q\). Its smallest positive value is already a representative. All solutions on the good set then restrict to a common rational ray in the raw rows. The algorithm does not need to enumerate its scalings. A good set of size one just needs a single unit pivot.

Try the \(\binom nk\) complements of exactly \(k\) sites, assuming \(k<n\). A solution with fewer exceptions covers one of these good sets. The same loop can check each of three profiles at the same site set, with independent native and auxiliary scalars. At an auxiliary split prime, the \(n\) auxiliary roots are obtained from the odd powers of one supplied primitive root. For an evaluation profile one may also try only cyclic representatives of good sets. Rotating a raw row multiplies its native multiplier by a power of \(\omega\), and the auxiliary profile changes by its corresponding common scalar, with the same negacyclic sign at wraps. The absence of a solution on the tested shapes is a genuine negative decision for the stated model.

## A true local slope list without a large auxiliary counter

At one split auxiliary root \(\alpha\), find three actual rows from the input by using the profiles \(v_j=\alpha^{aj}\) for \(a=1,5,-3\). Let \(c_a\) be the unit scale of the found row and \(K\) the common omitted set, or the union of separate omitted sets. Write the residual row modulo \(Q\) as \(E_a=W(t_a)-c_a v\). Then every original native word \(f\) through coefficient energy \(B\) satisfies

\[
 c_a f(\alpha^a)\equiv p h_a-\sum_{j\in K}(E_a)_j f_j\pmod Q,
   \qquad
 |h_a|\le \left\lfloor\frac{\sqrt{B\sum_j W(t_a)_j^2}}p\right\rfloor.
\]

The \(h_a\) are integers because the three rows are actual native multiplier lifts. Guess the bounded integer carry tuple and the exceptional physical digits. The three exact local evaluations follow by division by the unit scales. This gives the true binomial-ratio pair at the selected place, with no supplied signs. For polynomial \(B\) and polylogarithmic \(|K|\), the product of those alphabets is quasipolynomial. On a unit sign chart the correction alphabet is just \(2^{|K|}\). At a named carry tuple the corresponding exact raw equalities can be retained when using the local list. Forgetting the tuple and uniting all menus can give a large list. A single auxiliary place need not pay a global interpolation gap. [Local ratio interpolation](LOCAL_BINOMIAL_RATIO_LISTS.md) · [Shared-characteristic diagnostics](SHARED_CHARACTERISTIC_SLOPE_PROBES.md)

## A dense native obstruction at the closest moduli

The fastest ratio regime of this acquisition has a structural limitation. Suppose \(Q\) has an auxiliary unit \(\alpha\) and the profile is \(v_j=\alpha^j\). Write \(H=\lceil p/Q\rceil\). If \(k+H\le n/40\) and \(n\ge64\), any nonzero alignment on all but \(k\) physical sites is a rational geometric sequence on its good set. To see this let

\[
                          D=n-3k-9H-2.
\]

For every lag \(1\le d\le D\), at least \(n-d-2k>9p/Q\) pairs \((W(t)_j,W(t)_{j+d})\) have both sites good. Their first coordinates are distinct, since \(t\ne0\) and \(\omega\) has order \(2n\). Every pair lies in the same lag-\(d\) CRT lattice. Its finite case above cannot hold, so all pairs are on its first rational line. Their common nonzero ratio is \(r_d\).

For \(2\le d\le D\), some triple \(i,i+d-1,i+d\) has all three sites good because at most \(3k\) of the \(n-d\) eligible starts fail. Its ratios give \(r_d=r_1r_{d-1}\). With the assumed bound on \(k+H\), any endpoints farther apart than \(D\) have an intermediate good site within \(D\) of both, since the common interval has more than \(k\) choices. Therefore every pair of good sites at any distance \(d\) has ratio \(r_1^d\).

Write \(r_1=a/b\) in lowest integer terms. It is congruent to \(\omega\bmod p\) and cannot be \(0,\pm1\). In particular \(\max(|a|,|b|)\ge2\). If the good endpoints differ by \(s\ge n-1-k\), then \(b^s\) divides the earlier nonzero centered value and \(a^s\) divides the later one. Thus \(2^s\le L\). On the native hard interval \(p<2^{1+n/4}\) this is impossible under the same bounds. This obstruction is unconditional over the input, rotation, profile root and multiplier. The remaining search range \(p/Q\gtrsim n\) still permits the stated quasipolynomial acquisition whenever the ratio is quasipolynomial. It does not guarantee an alignment.

## Every broader efficient fit exposes a sparse native relation

Suppose \(k\le n/8\), \(n\ge64\), and \(p<2^{1+n/4}\). A successful fit with \(H=\lceil p/Q\rceil\) produces a nonzero original native word on at most three sites with coefficients of magnitude at most \(8H^2\). Find a lag \(d\le n-3k-3\) whose planar box is in the finite case. Such a lag exists: if every one is thin, the same ratio recursion and bridge argument force a rational geometric sequence with the impossible endpoint growth. For each of those lags there are at least three distinct good starts. The case \(r>p\) cannot occur on an attained pair. In the finite case \(h\le p\) gives \(r=pQ/h\ge Q\), and the Gauss size reduction gives \(h\ge\sqrt3 r/2\). A point in the centered box has integer coordinates \((u,v)\) in the reduced basis with \(|v|\le2H\), \(|u|\le2H\), by the orthogonal projections and the size-reduction coefficient of magnitude at most one half.

Take three such points at distinct starts. The two-by-three matrix of their basis coordinates has a nonzero integer kernel vector of height at most \(8H^2\) by its two-by-two minors. In the rank-one case two entries already suffice. The same integer combination of the original first coordinates is zero. Reducing modulo \(p\) cancels the common nonzero multiplier and gives the asserted physical native relation. This is an explicit extraction after alignment, although its energy bound can exceed the first-shell cap.

For any specified quasipolynomial \(H_0(n)\), this excludes such an alignment with \(p/Q\le H_0(n)\) on almost every hard native prime, even if \(Q,\alpha,t\) and the sites are chosen from the input. There are quasipolynomially many possible three-site words of that bounded height. Each nonzero word has nonzero cyclotomic norm of magnitude at most its squared coefficient energy to the \(n/2\) power. It therefore accounts for at most quasipolynomially many primes in the hard interval, whereas that split interval contains exponentially many. This restriction concerns exact agreement with a geometric profile up to a single scalar. It leaves approximate profiles, arbitrary mixtures, and low-rank corrections on already filtered charts open. [Prime counting in the native interval](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

## Blind finite acquisition and pricing

At \(n=8,p=16369,\omega=172\), use auxiliary 17 and allow three exceptional sites. The input search visits 18 root and cyclic site-set charts, testing 8,661 projected pivots, then selects auxiliary root 10, good sites \(\{0,1,2,3,6\}\), and native multipliers \(1747,333,7630\), in the order (1,5,-3\). The corresponding auxiliary scales are \(13,10,14\). No word or carry is supplied to the acquisition. This finite input was found during exploratory scans for a common site set.

Input native LLL supplies cap 16. A three-coordinate exact pivot on the acquired raw rows checks all 343 integer carry tuples against 5,913 free tails, joining by the three adjugate residues. It recovers all 16 original words of energy 16 and no lower word. For every returned word the local ratio pair from only the three raw carries and the three exceptional digits agrees with direct auxiliary evaluation. The independent half-ball audit checks the entire original cap. The third row also supplies the independent finite-lag native anchor \(-6+7X-10X^2\) of energy 185, by the three-point extraction. A separate line-only control at \(p=193,\omega=3,Q=17,\alpha=3\) with good sites \(\{0,1,2\}\) needs one actual pivot test. The script also compares 192 CRT-box choices with direct enumeration. The terminal physical enumeration is a small-dimensional finite price, not a claim of a uniform terminal solver. [Exact replay](../code/experiments/planar_crt_raw_alignment.py)
