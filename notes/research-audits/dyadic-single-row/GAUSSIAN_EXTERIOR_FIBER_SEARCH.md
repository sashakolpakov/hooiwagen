# Exact search using a short integral direction and its determinant readings

Alexander Kolpakov

Write \(K=\mathbb Q(\zeta)\), \(R=\mathbb Z[\zeta]\), where \(\zeta\) has order \(2n\) and \(n\ge2\) is dyadic. Give \(R^r\) its ordinary coefficient metric \(q\). Let a full embedded module \(L\subset R^r\) be given by a basis, with \(r\ge2\) fixed. For any nonzero trial direction \(v\in R^r\) one can compute a cost bound, then search all affordable determinant readings and all physical completions. The trial direction can be outside \(L\). The algorithm uses Gaussian integer divisibility, including on inputs with nonprincipal coordinate ideals. The distinction between the cost of a named reading and the number of readings persists on scalar graphs obtained from unrestricted inputs.

## A measured search on any coefficient module

Use \(i=\zeta^{n/2}\), so the first \(n/2\) powers of \(\zeta\) form a \(\mathbb Z[i]\)-basis of \(R\). Multiplication by any Gaussian integer \(g\) multiplies squared coefficient lengths by \(|g|^2\). For a list of field coordinates, its *Gaussian content* is the gcd in \(\mathbb Z[i]\) of all these Gaussian coefficients. For an ordinary lattice basis the gcd is independent of the basis. Put \(k=q(v)\) and form the integral map
\[
 W_v(x)=(v_i x_j-v_j x_i)_{i<j}.
\]
Compute the following three nonzero Gaussian integers, up to units.

* Let \(\beta\) generate \(\{u\in\mathbb Z[i]:uv\in L\}\). Solve the ordinary integral membership equations with two integer variables for \(u\) and take the Gaussian gcd of a basis of the resulting ideal.
* Let \(\alpha\) be the Gaussian content of \(W_v(L)\), calculated on the supplied basis.
* Compute a basis of \(C=L\cap Kv\) as the integer kernel of \(W_v\) on \(L\). Let \(\rho\) be its Gaussian content in the ambient coordinates.

These are polynomial-bit HNF and Euclidean calculations. Use \(B=|\beta|^2k\), the squared cost of an actual nonzero word. One can decrease \(B\) to the cost of any previously verified nonzero word. Set
\[
 C_v=\sum_{i=1}^r\|v_i\|_1^2,\qquad
 t=\left\lfloor B C_v/|\alpha|^2\right\rfloor,\qquad
 u=\left\lfloor4B/|\rho|^2\right\rfloor .
\]
In zero and small dimensions the sparse lists below are interpreted literally. All nonzero words of \(L\) through \(B\), including the full shortest shell, can be obtained deterministically in
\[
 (2rn)^{O_r(1+t+u)}\operatorname{poly}(\text{written bits}).
\]
At each embedding the squared norm of \(v\wedge x\) is at most the product of the two squared norms. Parseval and the coefficient \(\ell_1\) bounds give \(q(W_v(x))\le C_v q(x)\). Enumerate all coefficient tuples \(z\) of squared norm at most \(t\) and solve \(W_v(x)=\alpha z,\ x\in L\), by HNF. A nonempty solution set is \(x_0+C\). Write its points as \(x=x_0+\rho w\), \(w\in R^r\), retaining the exact membership constraint. Round \(-x_0/\rho\) to its nearest integer coefficient tuple \(w_0\), with either tie choice. The pointwise inequality \(|w_j-(w_0)_j|\le2|w_j+(x_0/\rho)_j|\) shows that every desired \(w\) differs from \(w_0\) by squared norm at most \(u\). Enumerate those corrections, check membership, the reading and the physical cost, and discard zero. An integer tuple of squared norm at most \(s\) is a sum of at most \(s\) signed coordinate units. This prices false readings, empty fibers and all ties with binary input heights. A fiber whose minimum exceeds \(B\) can be discarded without computing its unrestricted CVP.

The search can acquire its direction. For a budget \(k_0\), enumerate every \(0<q(v)\le k_0\), compute the two integer budgets, and run the search only at the smallest sum. The cost adds \((2rn)^{O(k_0)}\operatorname{poly}(\text{written bits})\). Quasipolynomial cost in the target sense follows whenever \(k_0\) and the least measured \(t+u\) are \(O_r(\log n)\). This specializes the earlier named determinant and affine pairing searches to a simultaneous cost for every named value and its completion. [Determinant fibers](../../NATIVE_EXTERIOR_DONORS.md) · [Affine pairing search](../../PAIRING_SEARCH.md)

## Dyadic quotients bound the fiber cost for every short direction

Suppose \([R^r:L]\) is a power of two. With \(\pi=1-\zeta\) let \(\pi^j R=\{c\in R:cv\in L\}\). This ideal has dyadic index by the injection \(c\mapsto cv\bmod L\). Write \(\lambda=v_\pi(\{c\in K:cv\in L\})\), so \(j=\max(0,\lambda)\). Since \(v_\pi(1+i)=n/2\),
\[
 |\beta|^2=2^{\lceil 2j/n\rceil},\qquad
 (1+i)^{\lfloor 2j/n\rfloor}\mid \rho .
\]
For \(j>0\) every scalar \(c\) with \(cv\in L\) has dyadic valuation at least \(j\), and each coordinate of \(cv\) is integral. This proves the divisibility even when \(c\) has odd denominators. For \(j=0\) it is immediate. Consequently every named fiber through the kernel incumbent costs \((2rn)^{O_r(1+k)}\operatorname{poly}(\text{written bits})\), for all dyadic graphs and every such \(v\).

In the scalar graph \(y\equiv Hx\bmod QR\), \(Q=2^b\), write the two trial components as \(a,c\). Put \(h=aH-c\), \(s=v_\pi(h)\), and use \(v_\pi(0)=+\infty\). Then \(j=\max(0,nb-s)\), interpreted as zero for \(h=0\), and the full determinant image is \(D=hR+QaR\). Its dyadic valuation is \(\ell=\min(s,nb+v_\pi(a))\); thus \(|\alpha|^2\ge2^{\lfloor2\ell/n\rfloor}\). In particular, if \(aH\equiv c\bmod SR\) with \(S\mid Q\) a power of two, then
\[
  t\le 4 k C_v (Q/S^2)^2 \quad (S\le Q),\qquad u\le 8k .
\]
Indeed \(j\le n\log_2(Q/S)\), \(\ell\ge n\log_2 S\). The displayed weaker constant covers the Gaussian roundings. This generalizes the half-prefix algorithm, which used \(a=c=1\), to an unknown short numerator and denominator, including common nonunits. For example the fixed trial \((1+2\zeta,1-2\zeta)\) solves every graph with \(Q=S^2\) and the corresponding fractional slope modulo \(S\) in deterministic polynomial time, for all remaining digits and with \(S\) written in binary. The denominator is a unit modulo \(S\). Trying all directions through squared cost ten finds a qualifying direction from \(H,Q\). [Half-prefix algorithm and unrestricted compiler near half precision](HALF_PREFIX_AND_RANK.md)

## Attainable readings before the first winning one

There are polynomial-bit scalar graphs for which every sufficiently short trial direction has many *attainable* determinant readings cheaper in coefficient norm than every winning reading, even after dividing by the full Gaussian content. This bounds the specified increasing-norm search on actual images.

Use the scalar graph compiler on a coefficient ideal in an ordinary class \(c_0\) such that both \(c_0\) and \(c_0^{-1}\) satisfy the integral-reading lower bound. These two conditions hold simultaneously on a fraction \(1-e^{-\Omega(n)}\) of classes, by inversion and the union bound. With \(c_*>0\) absolute, every nonzero value of an integral \(R\)-linear reading on a representative has mean absolute embedding value greater than \(c_* n^{3/4}\). Polynomial-bit representatives and a sufficiently large dyadic modulus give a saturated line \(C_*\) of class \(c_0\) containing every graph minimum. [Class bound, Theorem 2](../../IDEAL_CLASS_MINIMUM.md) · [Compiled line and polynomial height](HALF_PREFIX_AND_RANK.md#changing-the-marked-coordinates)

If \(W_v\) vanishes on \(C_*\), the saturation of \(K(a,c)\) in the graph has class \(c_0\). Its scalar parameter ideal coincides with \((a,c)^{-1}\) at every odd prime, since \(Q\) is dyadic. The unique dyadic prime is principal, so \((a,c)\) has class \(c_0^{-1}\). It is an integral representative containing a nonzero \(a\) or \(c\). The identity reading on that ideal and Parseval give \(k>c_*^2 n^{3/2}\). Thus at any smaller \(k\), \(W_v/\alpha\) restricts to a nonzero integral reading on \(C_*\), and the coefficient norm of every winning normalized reading exceeds \(c_* n^{3/4}\).

Write \(\alpha=(1+i)^e\alpha_o\) up to a unit, with \(\alpha_o\) odd. Away from two, the full image \(D=(aH-c,Qa)\) equals \((a,c)\). Hence \(\alpha_o\) divides both \(a,c\) in \(R\); at odd primes, \((D/\alpha)_P=((a,c)/\alpha_o)_P\). The remaining dyadic valuation of \(D/\alpha\) is less than \(n/2\) by maximal Gaussian content. Choose any nonzero component \(a'\) of \(v\). Then \(w=(1+i)a'/\alpha_o\) lies in \(D/\alpha\) and has squared coefficient norm at most \(2k\).

For \(k\le c_*^2 n^{3/2}/8\), put \(m=\min(n,\lfloor c_*^2 n^{3/2}/(8k)\rfloor)\ge1\). Among the signed coefficient words \(e'\) on \(m\) sites, the mean of \(q(we')\) is \(m q(w)\) by independent signs and rotation invariance. At least \(2^{m-1}\binom nm\) distinct nonzero attainable readings \(we'\) have squared norm at most \(4mk<c_*^2n^{3/2}\). For every fixed \(\epsilon>0\) and every trial with \(k\le n^{3/2-\epsilon}\), this gives \(\exp(\Omega(\min(n,n^\epsilon)))\) cheaper attainable readings for all sufficiently large \(n\). The class choice works simultaneously for all these pivots, including pivots selected from the Gram or from earlier answers. A rule that chooses individual readings by a joint metric estimate can bypass the norm order.

Three frozen small graphs test the named-direction calculation against independent enumeration of every word through the cap. The minima were \(6,6,2\), with \(32,4,8\) signed shortest words. An isolated rerun reproduced the complete output byte for byte. The panel uses supplied directions. [Protocol](exterior-fiber-check/PROTOCOL.md) · [Exact results](../../../code/research-audits/dyadic-single-row/exterior-fiber-check/result.txt)
