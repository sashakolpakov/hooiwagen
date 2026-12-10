# One odd theta coefficient for a binary-large source ball

Alexander Kolpakov

Exact shortest-vector search on any rank-\(r\) dyadic cyclotomic marked lattice with positive rational invariant Gram has a **bounded-error randomized polynomial-time oracle reduction** to a single-shell bit. Each query specifies a positive integral marked lattice of ring rank at most \(r+2\), dyadic field degree \(N\), and one positive odd grade \(g\). The requested bit is
\[
  \frac{[z^g]\Theta(z)}{2N}\pmod 2 .
\]
The mark acts freely on nonzero words, so the ordinary coefficient modulo \(4N\) suffices. The search makes polynomially many queries.

At fixed \(r\), \(N=n^{O_r(1)}\) for arbitrary original bit length \(\beta\). An evaluator costing \(2^{O_r(\log^2(2N))}\operatorname{poly}(\text{query bits})\) therefore gives \(2^{O_r(\log^2(2n))}\operatorname{poly}(\beta)\) search. The target permits general determinant and queries at arbitrary odd grades. Computing the bit from an unrestricted Gram remains a forward problem.

An alternative complexity route isolates bounded NP witnesses and applies a parsimonious exact-cover reduction and the cyclotomic odd-orbit tag. The construction here acts directly on packets of the source, placing the binary slack in one extra cyclotomic track. The earlier cumulative-bit result keeps the original conductor for arbitrary heights and uses one auxiliary track. [Hunt et al., parsimonious exact-cover reduction](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Lichtenstein/Lichtenstein2.pdf#page=15) · [Odd-orbit tag for exact cover](HARDNESS_OF_THE_LEAST_ODD_NORM_WITH_AN_EMPTY_LOWER_PREFIX.md) · [Split-prime hash and cumulative-bit reduction](SEARCH_FROM_ONE_BIT_OF_ODD_ORBIT_COUNTS.md)

There is also a simpler way to preserve the original conductor at **every** height for shortest-word search. At \(n\ge4\) one cubic track represents every nonnegative slack by four squares. Isolate the pairs consisting of a source word and a slack representation, using a dyadic source-coordinate test to retain a primitive first and exclude source zero. At the source minimum every slack vector is zero. This method changes the hashed population above the minimum. Formula (1) below instead counts each word of an **already specified source bucket** exactly once, regardless of the slack's number of square representations. [Earlier exact-grade four-square padding and pair isolation](../../ONE_PLACE_ORBIT_PARITY.md) · [Same-conductor marked search application](SEARCH_FROM_ONE_BIT_OF_ODD_ORBIT_COUNTS.md)

## Fixing the degree before the search

First apply deterministic marked height compression to the original homogeneous search. In polynomial bit time it produces an integral positive marked source \(L,q\), of degree \(n\) and ring rank \(r_0\le r\), with total bit length \(O((rn)^8)\). A retained integral injection sends its complete first shell to the original first shell. The numerical grades can change. Use the least compressed written basis grade as a positive incumbent \(U\). [Marked height compression](../../MARKED_SVP_HEIGHT_COMPRESSION.md)

Set \(l=\lceil\log_2(U+1)\rceil\), and let \(N\) be the least dyadic integer at least \(\max(n,l)\). With \(e=N/n\), give the orthogonal sum \(L'=L^e\) grade \(q'(x)=\sum_iq(x_i)\) and the scalar action
\[
 (x_0,\ldots,x_{e-1})\longmapsto (Jx_{e-1},x_0,\ldots,x_{e-2}).
\]
Its \(N\)-th power is minus identity. Irreducibility of \(X^N+1\) gives a degree-\(N\) mark and ring rank \(r_0\). A first in one packet attains the original compressed minimum, and every induced first has just one occupied packet. This needs no free basis over the ring. The ball to be hashed is the actual induced ball, which can have additional words above the minimum.

## The slack track

Write \(R_N=\mathbb Z[X]/(X^N+1)\), \(q_0\) for squared coefficient norm, and \(\langle\ ,\ \rangle\) for its dot product. For a trial integer \(1\le B\le U\), take a nonzero target \(b\) for a split-prime reading \(\alpha\) at an order-\(2N\) root \(a\) modulo \(p\). An optional affine dyadic digit condition \(F(x)=d\) uses a module reading on \(L'/2^hL'\). On \(L'\oplus R_N\oplus R_N\), with coordinates \((x,w,t)\), impose
\[
        \alpha(x)=b t(a)\pmod p,\qquad F(x)=dt\bmod 2^h.
\]
Omit the second condition when no digits are prescribed. Both are homogeneous on this larger lattice. Put
\[
 C=\sum_{i=0}^{l-1}X^i,\qquad D=\sum_{i=0}^{l-1}2^i X^i,\qquad S=2^l .
\]
One choice of weights common to all trials is
\[
 A=16(l+1)(S+U+1)^2,\qquad
 W=16\big(A(l+1)+(l+1)S+U+1\big)+1 .
\]
Submit the integral squared grade
\[
 \mathcal Q(x,w,t)=2q'(x)+Aq_0(2w-Ct)+2\langle Dt,w\rangle+Wq_0(t)
 \quad\text{at}\quad g=W+Al+2B.                                    \tag{1}
\]
The congruences and the metric are invariant under simultaneous signed rotation. A kernel HNF yields an ordinary basis and the restricted integral Gram and mark in polynomial bit time.

Set \(v=2w-Ct\). The cross term is \(\langle Dt,v\rangle+\langle Dt,Ct\rangle\). Convolution has \(\|D\|_{\rm op}<S\) and \(\|C\|_{\rm op}\le l\), since each signed shift is an isometry. Consequently
\[
 \mathcal Q\ge 2q'(x)+\tfrac A2 q_0(v)
              +\big(W-lS-S^2/(2A)\big)q_0(t).
\]
This gives positive definiteness. Parity at \(g\) forces \(q_0(t)\) odd. The stated constants give \(3(W-lS-S^2/(2A))>W+Al+2U\), so \(q_0(t)=1\). There are \(2N\) possible signed roots \(t\). Rotating by \(t^{-1}\) gives a unique representative of the full record with \(t=1\), also with pinned digits. Now \(x\ne0\) since \(b\ne0\).

At \(t=1\), \(q_0(v)\ge l\). Equality holds exactly when the first \(l\) coefficients of \(w\) are bits and all the others vanish. If \(q_0(v)=l+j\) with \(j\ge1\), the cross term is at least \(-S(\sqrt l+j)\), by Cauchy–Schwarz, \(\sqrt{l+j}\le\sqrt l+j\), and \(\langle D,C\rangle\ge0\). The choice of \(A\) gives \(Aj-S(\sqrt l+j)>2U\), excluding equality in (1). On bit vectors the grade condition reduces to
\[
                  q'(x)+\sum_{i=0}^{l-1}2^i w_i=B .
\]
Every \(x\) in the specified bucket through \(B\) has exactly one slack vector, since \(0\le B-q'(x)<2^l\). The orbit-normalized coefficient is the cardinality of this physical bucket before taking parity.

## Isolation, readout and costs

Apply the split-prime hash to the actual degree-\(N\) source \(L'\). A coordinate bound \(H\) for every word through \(U\) and all its rotations follows by dual Cauchy–Schwarz from the inverse Gram. A nonzero word or difference has an \(N\)-column rotation matrix with a nonzero minor of log-height \(O(N\log(2NH))\). If its chosen split component vanishes, the prime divides this minor. At scale \(P\ge(2N)^{C_0}\) for a sufficiently large absolute constant \(C_0\), there are \(\gg P/(N\log P)\) split primes in \([P,2P]\). A fresh uniform linear reading of a surviving component vanishes with probability \(1/p\). Thus each word and each nonzero difference is killed with probability at most \(T/P\) for \(T=\operatorname{poly}(N,\log H)\). This estimate requires no independence of hash values on different words. [Effective dyadic prime interval, minor proof and sampling algorithm](SEARCH_FROM_ONE_BIT_OF_ODD_ORBIT_COUNTS.md)

If \(K>0\) words meet the trial cap, at the first dyadic scale \(P\ge\max(P_0,4TK)\), with sufficiently large \(P_0=\operatorname{poly}(N,\log H)\), the expected number with unique nonzero images is at least \(3K/4\). A uniform nonzero target \(b\) gives an odd bucket with probability at least \(3K/(8P)\), an inverse polynomial. Try the polynomially many scales needed to reach the coordinate-box bound on \(4TK\), with independent repetitions. Empty caps always return zero with an exact oracle. Bisection and amplification find the least occupied grade with bounded error. There retain a positive-parity bucket. Its two children under a binary digit have opposite parities, so one bit per step preserves an actual first. A basis modulo \(2^h\) and constraints for consecutive ramified digits are computed by ordinary integer linear algebra; choosing \(2^h>2H\) determines the centered ordinary coordinates. Lift the single occupied packet using the original injection and reprice in the original Gram. The procedure does not enumerate the prime, the box, or the grade interval. A bounded-error evaluator may be amplified over the polynomial query budget. [Digit reconstruction](EXACT_SEARCH_FROM_ODD_NORM_DECISIONS_IN_ONE_ADDITIONAL_TRACK.md)

All weights in (1) have \(O(l+\log(2U))\) bits. After the initial polynomial-\(\beta\) compression, \(N\), the new ordinary dimension, its moduli bit lengths, the number of queries and the total submitted bit lengths are bounded by polynomials in \(rn\). This keeps the original input-height exponent fixed. The construction uses equality at an odd grade with no condition on its distance from the target lattice's minimum.

## Keeping the original degree on coarse grade progressions

One can use the uncompressed source at its original degree whenever \(l\le n\). A second sufficient test uses the grade spacing on each **actual normalized fiber**. Let \(L_0\) be a certified integer lower bound on every nonzero source grade; one always suffices. For a trial fiber, compute by HNF either emptiness or a representation \(x_0+V\) with ordinary basis \(v_i\) of \(V\). Write \((\ ,\ )\) for the integral source bilinear form. The exact positive gcd \(\Delta\) of all \(q(x)-q(x_0)\) on the fiber is the gcd of the following integers:
\[
 q(v_i)+2(x_0,v_i),\qquad 2q(v_i),\qquad 2(v_i,v_j)\quad(i<j),
\]
where the first two lists run over every \(i\). Substitution at \(v_i,2v_i,v_i+v_j\) gives one divisibility, and expansion in the integer basis gives the other. Take \(B'\) to be the greatest member of \(q(x_0)+\Delta\mathbb Z\) no larger than \(B\). If \(B'<L_0\) the bucket is empty. Otherwise set
\[
 l'=\left\lceil\log_2\big(1+\lfloor (B'-L_0)/\Delta\rfloor\big)\right\rceil .
\]
When \(l'\le n\), replace \(l\) by \(l'\), multiply \(D\) by \(\Delta\), set \(S=1+\Delta(2^{l'}-1)\) in the weight bounds, and use \(2B'\) in (1). Each attainable slack is counted exactly once. For \(l'=0\) the digit interval is empty and \(w=0\) is the unique allowed slack vector. This gives original-degree queries whenever the test passes on the requested fibers. For a uniform guarantee it suffices, for example, that \(U-L_0<2^n\) since \(\Delta\ge1\).

For a primitive example of arbitrary binary height take the cubic source \(\mathbb Z^n\), dyadic \(n\ge4\), signed shift \(J\) and Gram \((M+3)I+J+J^t\), \(M>0\) even. One has \(U=M+3\), \(G\succeq(M+1)I\), and the gcd of all grades is one, as seen from an axis and two adjacent axes. Trials below \(L_0=M+1\) are empty. All other fibers need at most two slack bits regardless of \(\log M\).

An integer check of the slack identity at \(N=4,l=3,U=7,p=17,a=2\), with \(q'(x)=q_0(x)\), evaluation \(x\mapsto x(a)\), and no binary pins, compared all 16 nonzero buckets for each \(B=1,\ldots,7\). The sums of the exact single-shell counts were \(64,256,512,704,1024,1728,2176\), respectively. The corresponding normalized nonzero-bucket word counts were \(8,32,64,88,128,216,272\); the numbers of odd buckets were \(8,0,16,8,16,8,16\). The fixed reading misses the occupied cap at \(B=2\), in agreement with the randomized isolation guarantee.
