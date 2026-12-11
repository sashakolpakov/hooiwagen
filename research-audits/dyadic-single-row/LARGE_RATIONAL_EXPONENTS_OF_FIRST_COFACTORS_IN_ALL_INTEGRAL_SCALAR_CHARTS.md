# Large rational exponents of first cofactors in all integral scalar charts

Let \(n\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), and \(\mathcal H=\{[J/\bar J]\}\) the canonical subgroup of the ordinary ideal class group. Logarithms below are natural. Fix any constant \(0<c<1/8\). For all sufficiently large \(n\), outside a proportion \(\exp(-\Omega_c(n\log\log n))\) of \(\mathcal H\), the following holds simultaneously. For every fractional ideal \(I\) representing the class and every nonzero \(x\in I\) with \(N((x)/I)\le n^{n/2}\), the integral cofactor \(C=(x)/I\) satisfies
\[
              e(C)=\exp(R/C)>\exp(cn\log\log n).
\]
Here \(\exp(R/C)\) denotes the additive group exponent, equivalently the positive generator of \(C\cap\mathbb Z\); \(\exp\) on a real number denotes the exponential function. The same exceptional proportion bound holds among all ordinary classes. In a metric \(q_\alpha(x)=\operatorname{av}_K(\alpha x\bar x)\) with totally positive \(\alpha\), write \(g=\operatorname{GM}(\alpha)(NI)^{2/n}\). Then \(NC\le(q_\alpha(x)/g)^{n/2}\) by AM–GM. The theorem therefore includes every word of normalized squared grade at most \(n\), for every such metric. Minkowski's cube bound places at least one first, hence every first, in this range. The cofactor class is \([I]^{-1}\), independent of the chosen representative and metric. The [canonical class count](../../IDEAL_CLASS_MINIMUM.md) gives \(|\mathcal H|\ge n^{n/4}\exp(-O(n))\), the only class-number estimate used here. The earlier [cofactor-relation example](COFACTOR_RELATIONS_AND_WEIGHTED_INTEGRAL_READINGS_ON_A_DYADIC_GRAPH_LINE.md) exhibits a growing rational contraction on a particular graph line.

## Counting cofactors at fixed rational exponent

Put \(H=\exp(cn\log\log n)\). If \(e(C)=u\le H\), then \(uR\subseteq C\), so every prime of \(C\) lies above a prime divisor of \(u\). At every odd rational prime \(p\), the residue norm of every site above \(p\) is \(p^{f_p}\equiv1\bmod 2n\), since the reduction of the primitive root still has order \(2n\). The residue degrees agree by Galois symmetry and there are at most \(n\) such sites. In particular if \(NC\le n^{n/2}\), the number of odd prime factors of \(C\) counted **with multiplicity** is at most \((n/2)\log n/\log(2n+1)<n/2\). For the sharper estimate below the Euler factors include all possible multiplicities before the norm cutoff. There is one dyadic site of norm two.

The number \(L\) of distinct odd prime divisors of \(u\) is \(O_c(n\log\log n/\log n)\), uniformly for \(1\le u\le H\). Indeed \(L!\le u\); when \(L\ge\sqrt n\) the last \(\lceil L/2\rceil\) factors already give \(\log u\gg L\log n\), and smaller \(L\) satisfies the bound outright. The \(L\) residue norms \(p^{f_p}\) are distinct integers for distinct rational primes by unique factorization in \(\mathbb Z\). In increasing order the \(j\)-th such norm is at least \(2nj+1\).

Choose a fixed \(\varepsilon>0\) with \(c<(1-\varepsilon)/8\) and put
\[
     s=\frac12-\frac{1-\varepsilon}{4}\frac{\log\log n}{\log n}.
\]
For all large \(n\), this stays in \([1/3,1/2]\). Every \(C\) in the count contributes at least one to the sum of \((n^{n/2}/NC)^s\) over integral ideals supported above \(u\). Thus their number is at most
\[
 n^{sn/2}\,(1-2^{-s})^{-1}
       \prod_{p\mid u,\;p\ {\rm odd}}\prod_{\mathfrak p\mid p}
                  (1-(N\mathfrak p)^{-s})^{-1}.
\]
The logarithm of the odd product is at most \(O(n)(2n)^{-s}\sum_{j\le L} j^{-s}=O\big(n^{1-s}L^{1-s}\big)\), interpreted as zero at \(L=0\). This uses the uniform bound \(-\log(1-x)\le2x\) for \(x\le1/2\) and \(1/(1-s)\le2\). At the displayed bound on \(L\), the logarithm of \((nL)^{1-s}/n\) is at most \(-(\varepsilon/2)\log\log n+O_c(\log\log\log n+1)\). The odd product is consequently \(\exp(o(n))\) uniformly in \(u\). The dyadic factor is bounded by an absolute constant.

Sum over the at most \(H\) positive integers \(u\). Relative to the canonical class count, the resulting bound on the number of classes divided by \(|\mathcal H|\) has logarithm at most
\[
     -\big((1-\varepsilon)/8-c\big)n\log\log n+O(n).
\]
Every possible integral ideal \(C\) determines a single class \([I]=[C]^{-1}\), including when more than one word in that class produces it. This proves the asserted simultaneous statement with no counting of bases, gauges or vectors. Replacing \(|\mathcal H|\) by the at least equally large ordinary class group gives the other proportion assertion.

## Exact quartic capture and attainable gauges

Let \(\sigma(\zeta)=\zeta^{-3}\) and \(\theta(w)=w^3\sigma(w)\). Fix a nonzero word \(x\) in \(I\). As *all* nonzero integral scalar charts \(tI\subseteq R\) are tried, the possible values \(w=tx\) are exactly \(C\setminus\{0\}\), by \(tI=wC^{-1}\). In particular the least positive rational value for \(w\) in any such chart is exactly \(e(C)\). For every \(w\) so obtained, \(\theta(w)\in C\) since \(w\in C\) and the remaining factors are integral. If this nonzero quartic label belongs to any subfield \(E\subseteq K\), then
\[
                     e(C)\ \mid\ |N_{E/\mathbb Q}\theta(w)|.
\]
Indeed the norm of an algebraic integer is a multiple of it in the ring of integers. The absolute value of the norm is a rational integer in \(C\), irrespective of whether \(C\) is extended from \(E\).

There is a fourth power improvement for \(E=\mathbb Q(\zeta^r)\) a standard dyadic lower CM field of degree \(b=n/r\ge2\). An exact label \(\theta(w)\in E\) forces \(w=\zeta^j z\) for some \(z\in E\). For \(r=1\) this is immediate. For \(r>1\), the exponent \(1+2b\) defines a generator \(\tau\) of \(\operatorname{Gal}(K/E)\): its \(2^i\)-th power minus one has two-valuation \(v_2(2b)+i\) by repeated squaring. The ratio \(\tau w/w\) lies in the kernel of \(\theta\) by commutation. Each nonzero kernel element is a signed root: iterating \(\sigma(v)=v^{-3}\) to its finite order proves \(v\) has finite order, and the roots of unity in this cyclotomic field are precisely \(\langle\zeta\rangle\). Conversely all of those roots have label one. If \(\tau w/w=\zeta^k\), the cocycle product around the \(r\) powers gives \((2n)\mid k\sum_{i<r}(1+2b)^i\). That sum has two-valuation \(\log_2 r\), by the same squaring computation. Hence \(2b\mid k\), and dividing \(w\) by \(\zeta^{k/(2b)}\) gives \(z\in E\). This packet description is consistent with the [general quartic tag subfield pullback](../global-unconditional-audit-2026-12-06/QUARTIC_TAG_SUBFIELD_PULLBACK.md), which already gives an exact acquired union of lines for a supplied scaled subfield, arbitrary \(E\), and any written ideal chart.

The element \(z\) belongs to \(C\cap O_E\) since \(w\in C\) and roots of unity are integral units. Thus \(e(C)\mid |N_Ez|\). The restriction of \(\sigma\) permutes the embeddings of \(E\), and rotation leaves the label fixed. It follows that \(e(C)^4\mid |N_E\theta(w)|=|N_Ez|^4\). On the typical classes above, the logarithm of the geometric mean magnitude of any captured label exceeds \(cn\log\log n/[E:\mathbb Q]\), or four times this quantity for standard lower CM fields. In particular, if some integral scalar chart has its label in a subfield with every conjugate bounded by \(n^A\), for fixed \(A>0\), that subfield must have degree at least \(c n\log\log n/(A\log n)\). The claim permits the field and chart to be chosen after the word, and concerns the exact label. It does not bound a distance to an unrestricted affine translate.

Conversely, every eligible word admits a word-dependent integral chart with rational label: take \(t=e(C)/x\), so \(w=e(C)\) and \(\theta(w)=e(C)^4\). The integer \(e(C)\) divides \(NC\le n^{n/2}\) and has \(O(n\log n)\) bits. Given the word, \(C\), its contraction and this chart follow by ordinary rational and integer linear algebra at polynomial bit cost. In any written polynomial-bit input and cap, the original word coordinates have polynomial bit length by the inverse-Gram bound, and the inverse field element has polynomial bit length by its multiplication matrix. Existence of a low-dimensional capture in *some* binary-height chart is thus unconditional. Acquiring that chart without a word, or finding a large-norm label by another method, is a separate search. A lower bound on the numerical range for exhaustive searches is not a bit-complexity lower bound for those other methods.
