# All proper modulus levels under changes to their high bits

Alexander Kolpakov

On the original last-bit reduction, an exact algorithm can answer adaptive requests for all words through \((4-\varepsilon)\) times the first squared grade at any proper modulus, even when the requester changes the highest \(\ell\) bits of **every** entry of the multiplier. The work per request is \((O(rn))^{O(4^\ell)}\operatorname{poly}(\beta)\), where \(r\) is the source ring rank, \(n\) the degree, and \(\beta\) the written size of the instance and request. At the deeper proper levels the complete ball is identical for every such change. In particular a quasipolynomial schedule of adaptive requests still has strict quasipolynomial cost for fixed rank and \(4^\ell=O(\log(2n))\). The unaltered top decision in this construction solves unrestricted fixed-rank dyadic marked SVP under its original reduction. [Source reduction and its separation inequalities](ALL_PROPER_DYADIC_BALLS.md)

## Exact answers on every proper level

Use the notation of the source reduction. Its unperturbed multiplier is \(\operatorname{diag}(H_0,1+M_0)\) on \(r+1\) tracks and its top modulus is \(Q=M_0T\). Write \(\Gamma_H(M)=\{(x,e):e=Hx\bmod M\}\) in the ordinary coefficient metric, \(b_M\) for its first squared grade, and \(0<\varepsilon\le1\). Each trial uses the following properties, proved for all words, including ties, in the source reduction.

* For \(m\le M_0\), \(b_m\le2\), including \(b_1=1\).
* If \(m=M_0k_0\mid Q\), every word through \(2T^2\) splits orthogonally into an intended source lift and an anchor pair \((k_0z,k_0z)\), \(z\in R\). Every nonzero source lift costs at least \((K-\Delta)W>(1-\varepsilon/4)2T^2\). This strict inequality is the source reduction's calibrated integer lower bound.
* For proper \(M=M_0k\mid Q\), \(k\le T/2\), so \((4-\varepsilon)2k^2\le(1-\varepsilon/4)2T^2\).

Given a proper \(M\), replace \(\ell\) by \(\min(\ell,\log_2 M)\), and set \(m=M/2^\ell\). Every requested multiplier is \(H'=H+mD\bmod M\) with an arbitrary ring matrix \(D\bmod2^\ell\). For \(M=1\) the graph is the full coefficient lattice. At every other level,
\[
  2^\ell\Gamma_H(m)\subseteq\Gamma_{H'}(M)\subseteq\Gamma_H(m).
\]
If \(m\le M_0\), the first inclusion gives \(b'_M\le2\cdot4^\ell\). Enumerate all ordinary integral vectors through grade \(C=8\cdot4^\ell\), test the actual fine row, find its first grade, then filter to the requested closed cap. Integer vectors of grade at most \(C\) have one-norm at most \(C\); writing them as at most \(C\) signed unit steps bounds all work, including failed candidates, by the claimed quantity. The known anchor supplies the grade bound even if the perturbation couples the anchor and source tracks.

Otherwise \(m=M_0k_0\) with \(k_0\) even, and \(M=M_0k\) with \(k=2^\ell k_0\). The doubled-to-fine ancestor anchor gives \(b'_M\le2k^2\). Every candidate through \((4-\varepsilon)2k^2\) belongs to the ancestor and has zero source part by the displayed strict separation. Inserting its anchor pair \((k_0z,k_0z)\) into the anchor output row gives
\[
       (1+k_0D_{\mathrm{aa}})z=0\bmod 2^\ell R.
\]
The factor is invertible in this finite ring since \(k_0\) is even. Hence \(z=2^\ell z'\). Conversely every resulting pair \((kz',kz')\) satisfies every fine row, including all off-diagonal changes. The minimum is exactly \(2k^2\); the closed ball consists of the anchor pairs with \(q_0(z')\le4-\varepsilon\). Zero changed bits give the same conclusion directly. The work here is polynomial independently of the number of possible high-bit masks.

These are uniform per-request algorithms. They permit arbitrary dependence on earlier answers and on the full written source. A literal table over exponentially many masks, or an arbitrary exact aggregate over that table, has a separate cost. For variable \(\varepsilon\) the original reduction charges \(O(1+\varepsilon^{-1}\log(V+2))\) trials; choosing the tolerance costs more than simply writing its binary representation. When \(\varepsilon b<1\), a supplied closed \((4-\varepsilon)b\) ball through integral grades equals the entire open \(4b\) ball. At the actual predecessor, scanning this list for fine membership and otherwise doubling a predecessor winner already finds the exact top minimum. For even grades the same observation extends to \(\varepsilon b\le2\) when \(b\) is integral and the relevant squared grades are all even.

## Uniform random perturbations

At a low or boundary level, choose every coefficient of \(D\) independently and uniformly modulo \(2^\ell\). With probability at least
\[
  1-(O(rn))^C2^{-n/C},\qquad C=8\cdot4^\ell,
\]
the complete requested ball equals the scaled \((4-\varepsilon)b_m\) ball of \(2^\ell\Gamma_H(m)\), using the scaled minimum \(4^\ell b_m\) for its cap. More explicitly, scale every vector of the ancestor's ball by \(2^\ell\). This conclusion is exact for zero changed bits.

To see this, take a fixed candidate \((x,e)\) of grade at most \(C\) passing the ancestor row. If \(x\notin2^\ell R^{r+1}\), let \(j<\ell\) be the largest common integer power of two dividing its tracks and choose a track \(x_i/2^j\) nonzero modulo two. Its binary weight is \(w\le C\). In any fine output row, condition on all other entries of \(D\). After dividing the row correction by \(2^j\), either its required right side is incompatible or its lowest bit prescribes a named product of the uniform binary entry with \(x_i/2^j\bmod2\). The image dimension of this multiplication is at least \(n/w\): the signed rotations become cyclic shifts modulo two, and the supports of any basis consisting of shifts must together cover every coordinate. Hence that row passes with probability at most \(2^{-n/w}\). One output row suffices for the bound. Union over the actual integral candidate box costs at most \((O(rn))^C\). If \(2^\ell\mid x\), a fine lift forces \(2^\ell\mid e\) since \(2^\ell\mid M\). Dividing both by \(2^\ell\) leaves precisely the ancestor row modulo \(m\). This proves the asserted equality of balls.

For \(4^\ell=O(\log n)\) the total-variation error per level is \(\exp(-\Omega(n/\log n))\). A union bound applies to any collection with those uniform marginals, even with correlated masks and levels; the error is multiplied by the number of sampled requests. If fixed low-bit parity of the multiplier is additionally required, retain that bit in \(m\). The deterministic simulation above also handles named masks with imposed parity. These bounds concern sampling the proper first shells; they leave open direct computation on the unaltered top row.
