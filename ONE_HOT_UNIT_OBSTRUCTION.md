# When no unit balances a single exceptional Fourier place

Let \(n\ge8\) be dyadic, \(R=\mathbb Z[\zeta_{2n}]\), \(d=n/2\), and \(\xi=e^{\pi i/n}\). On the explicitly supplied free rank-one module \(R\), take \(q_h(x)=n^{-1}\sum_\sigma \sigma(h)|\sigma(x)|^2\). The coefficient norm is \(q_0(x)=\sum_{j<n}x_j^2\). The following rational metrics have one exceptional conjugate pair, even though the ideal and its generator are known.

- For integer \(T_n=2^{\lceil\sqrt n\rceil}\) at the exceptional pair and all other weights \(1+O(n^{-2})\), the minimum divided by the squared determinant root has limit inferior at least **five**. In particular **every** unit change has arithmetic/geometric mean ratio, spectral condition number and product of forward and inverse arithmetic means at least \(5-o(1)\).
- For \(n^3\ll T_n\ll n^5\), where both asymptotic ratios tend to infinity, the complete first shell is the \(2n\) signed rotations of \((1-\zeta)(1-\zeta^2)\). None is a unit. In particular this holds at \(T_n=n^4\). Thus no change of chart by a unit makes even one shortest word a monomial. At every fixed sufficiently large degree there are also arbitrarily large heights with no unit minimizer, and arbitrarily large heights where a unit and its rotations give the whole shortest shell.

## Rational weights and a short-sum estimate

For any integer \(T\ge1\) construct \(h=h_{n,T}\in K^+\) with hot embedding values in \([T,T+2/n^2]\) and cold ones in \([1,1+2/n^2]\). In the real tensor product let \(e\) be the projector equal to one at \(\xi,\bar\xi\) and zero at the other embeddings. Its power-basis coefficient at \(j\) is \(2\cos(\pi j/n)/n\), by Fourier inversion. Take \(1+1/n^2+(T-1)e\) and round its coefficients to dyadic rationals with error at most \(1/(2n^3)\) per entry. Enforce \(c_{n-j}=-c_j\) for \(1\le j<n\); the middle coefficient is zero. The embedding error is at most \(1/(2n^2)\). Rational intervals for the cosines to \(O(\log T+\log n)\) fractional bits suffice, allowing an arbitrary nearby grid point instead of requiring a tie decision. The construction and its input have polynomial bit cost in \(n,\log(2T)\). The resulting squared determinant root is
\[
 g=\mathrm{gm}(h)=T^{1/d}\bigl(1+O(n^{-2})\bigr)
\]
uniformly in \(T\). The same common integer Gram scaling may be used on every vector if an integral input is desired. [One-place normal form](ONE_HOT_FOURIER_PLACE.md)

A nonzero sum of at most four signed \(2n\)-th roots has magnitude at least \(1/(3n^2)\); for at most three the bound is \(1/(3n)\). Signs can be absorbed into the roots. A sum of two roots has length \(2\cos(\pi j/(2n))\) for \(0\le j\le n\), and its smallest nonzero length is at least \(2/n\). For three, compare this chord length with one. Its angle differs from \(\pi/3\) by at least \(\pi/(6n)\) since \(n\) is dyadic. The cosine difference formula gives the stated gap, also if the chord is zero. For four, compare the lengths of two chords. Unequal lengths differ by at least \(1/n^2\), again by the cosine difference formula. If they are equal and positive, their directions are multiples of \(\pi/(2n)\); a nonzero sum has size at least \(2/n^2\) using the chord length bound. A zero chord removes two summands. A nonzero coefficient word always evaluates nontrivially at \(\xi\) by irreducibility of \(X^n+1\). [Earlier four-root estimate](CRITICAL_BAND_SPARSE_DUAL.md)

## Bounds applying to every unit

Since \(h\ge1\) at all embeddings, \(q_h(x)\ge q_0(x)\). If \(0<q_0(x)\le4\), its coefficient one-norm is at most four, so its hot contribution alone gives \(q_h(x)\ge 2T/(9n^5)\). Therefore whenever \(T>45n^5/2\), every nonzero word has \(q_h(x)\ge5\). At \(T_n=2^{\lceil\sqrt n\rceil}\) we have \(g=1+o(1)\). The same computation gives \(\liminf\mu(q_h)/g\ge5/2^{2c}\) at \(T_n=2^{\lceil cn\rceil}\) for fixed \(c>0\).

For any ring unit \(u\), the chart \(x\mapsto ux\) replaces \(h\) by \(h'=h\,u\bar u\), with \(\mathrm{gm}(h')=g\). Its arithmetic mean is \(q_h(u)\ge\mu(q_h)\). Its maximum/minimum ratio is at least \(\mathrm{av}(h')/g\), and \(\mathrm{av}(h')\mathrm{av}(1/h')\) has the same lower bound by arithmetic–geometric mean. These arguments apply to the entire unit group independently of how \(u\) is selected.

At \(T=n^4\), every nonzero \(x\) of coefficient squared norm at most three has \(q_h(x)\ge 2T/(9n^3)=2n/9\). In contrast \(x=(1-\zeta)(1-\zeta^2)\) has four distinct unit coefficients, and \(|x(\xi)|\le2\pi^2/n^2\). Hence
\[
 q_h(x)\le4(1+2/n^2)+8\pi^4/n<5
\]
for all sufficiently large \(n\). This bound follows by writing \(h\le(1+2/n^2)+(T-1)e\) at the embeddings. Since every word of coefficient squared norm at least five costs at least five, all minimizers have coefficient squared norm exactly four. Reduction modulo the prime \(1-\zeta\) sends \(\zeta\) to one in \(\mathbb F_2\); \(q_0(x)\bmod2\) equals the reduction of \(x\). Thus every minimizer is a nonunit and every unit costs at least five. A unit times a signed monomial is still a unit.

## The complete four-term shell

More generally suppose \(T/n^3\to\infty\) and \(T/n^5\to0\). The preceding comparisons, with \(2T/(9n^3)\) as the lower bound and \(4+8/n^2+8\pi^4 T/n^5\) as the upper bound, force coefficient squared norm four. A doubled axis has hot contribution \(8T/n\), so a minimizing word has four distinct signed coefficient sites. As complex roots these four terms are distinct, with no antipodal pair.

Write \(\theta=\pi/(2n)\). Choose two of the four points separated by an angle at most \(\pi/2\), so their sum is a chord vector of length at least \(\sqrt2\). If the four-term sum has magnitude less than \(\sin\theta/2\), the other chord has length greater than one and must point in exactly the opposite direction. Indeed all chord directions are multiples of \(\theta\), and a nonzero angular deviation from the opposite direction would give a perpendicular component at least \(\sin\theta\) when the deviation is acute. A larger deviation gives magnitude at least the first chord length.

The two chord half-angles now have the form \(j\theta,k\theta\), with \(0<j,k<n\). They have the same parity since their endpoints lie in \(2\theta\mathbb Z\) and the centers differ by \(\pi=2n\theta\). Also \(j\ne k\), since equal half-angles would give antipodal sites. Order them by \(j<k\). The least magnitude \(2(\cos(j\theta)-\cos(k\theta))\) is
\[
                m_1=4\sin(2\theta)\sin\theta
\]
and occurs only at \(j=1,k=3\). Every other pair gives at least \(m_2=4\sin(3\theta)\sin\theta\). Indeed \(k\ge j+2\) and the adjacent differences increase with \(j\); if \(j=1,k\ge5\), the length already exceeds \(m_2\). For sufficiently large \(n\), \(\sin\theta/2>m_2\), so the same lower bound holds for the sums excluded from the collinear case. The sites at \(j=1,k=3\) are precisely the rotations of \(1-X-X^2+X^3\), up to a sign. The raw squared gap is
\[
                   m_2^2-m_1^2=16\sin^3\theta\,\sin(5\theta)
                               \ge 80/n^4 .
\]
In the idealized metric with values \(T,1,\ldots,1\) this gives a physical gap of at least \(160(T-1)/n^5\) among four-site words. The rational construction raises each such word's energy by at most \(8/n^2\). Because \(T/n^3\to\infty\), the gap persists. All rotations have equal cost in the actual invariant metric. This proves the claimed full shell, of size \(2n\), without enumerating candidate units or supports.

## Arbitrarily high examples at each fixed degree

Consider the idealized real metric with weights \(T,1,\ldots,1\) at the \(d\) real places, with paired complex embeddings identified. Its determinant-normalized log vector is \(t v\), where \(t=\log T\) and \(v=e_1-\mathbf1/d\). The vectors \(\log|\sigma u|^2\) of the circular units form a full lattice in the mean-zero hyperplane. Hence there are \(t_j\to\infty\) for which \(t_jv\) tends to zero modulo that lattice. For example apply the pigeonhole principle to integer multiples of \(v\) on a progressively finer torus grid; an exact return gives arbitrary multiples, otherwise the return times are unbounded. [Cramer, Ducas, Peikert and Regev, §2.4, log-cyclotomic unit lattice](https://web.eecs.umich.edu/~cpeikert/pubs/logunit.pdf)

At heights near \(n^4e^{t_j}\), a unit change and a common rescaling therefore bring the idealized metric arbitrarily close in relative error to the idealized \(n^4\) metric. That metric has explicit nonunit energy \(4+O(1/n)\) and every unit costs at least five, as above. Rounding the height to an integer contributes vanishing relative error; replacing the idealized metric by the rational \(h_{n,T}\) costs at most a further factor \(1+2/n^2\) at every place. For each fixed sufficiently large \(n\) the strict unit gap survives. At the base height \(n^4\) even the gap of order \(1/n\) to all other four-site words dominates the rational relative error \(2/n^2\); taking a sufficiently close return preserves the entire tetranomial orbit after the inverse unit change. In the same manner heights near \(e^{t_j}\) give a chart with condition number strictly below two. There the \(2n\) signed monomials have the same energy by rotation, and all other nonzero words have coefficient squared norm at least two and greater energy. Transporting back gives precisely one complete unit orbit. These recurrence statements establish existence at unbounded heights. They do not bound the running time of locating such heights or solving exact SVP on an arbitrary scalar one-place metric.
