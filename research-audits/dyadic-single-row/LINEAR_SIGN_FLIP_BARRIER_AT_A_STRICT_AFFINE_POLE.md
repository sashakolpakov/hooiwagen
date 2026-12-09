# A linear sign-flip barrier at a strict affine pole

Let \(n\ge32\) be dyadic, \(R=\mathbf Z[\zeta]\) with \(\zeta\) of order \(2n\), \(\pi=1-\zeta\), \(W=2/\pi=\sum_{i<n}\zeta^i\), and \(q_0\) the sum of squared power-basis coefficients. There are principal split primes \(P=(p,\zeta-a)=(g)\) of arbitrarily large binary height for which both \(\mu(P)/p^{2/n}\) and the fixed-pole minimum divided by \(p^{2/n}\) are \(\Theta((17/16)^{\log_2(n/16)})\). On these primes every fixed-pole minimizer has a binary sign representation. A suboptimal sign pattern strictly beats every nonzero homogeneous word and admits no improvement through any affine rotation and fewer than \(n/16\) sign changes, in either order. A deterministic polynomial-bit algorithm on the bare input \(n,p,a\) recovers all true minimizers for both problems on the family. On other inputs it can report failure of its recognition test.

The pole is the integral coset \(\pi z-1\in P\). For a verified generator \(g\) its complete parameterization is
\[
 z=\frac{1+gw}{\pi}=\frac{W+gs}{2},\qquad
 w\in R\setminus\pi R,\qquad s=Ww .
\]
Indeed \(g\) is a unit at \(\pi\) and \(R/\pi=\mathbf F_2\). The vector \(s\) has all coefficients odd and conversely every all-odd \(s\) gives such a \(w\). Homogeneous words have the form \(gw/\pi\) with \(w\in\pi R\). The first-shell proof below includes every integral \(w\).

## Sixteen physical coefficients

In \(R_{16}=\mathbf Z[T]/(T^{16}+1)\), put
\[
 A=1+T-T^2-2T^3-T^4+T^5+2T^6+T^7,\qquad
 h=29+6A\bar A,\qquad H(v)=29q_0(v)+6q_0(Av).
\]
The diagonal of this Gram is \(113\). Its first seven lags are \(42,-30,-54,-24,12,18,6\), the eighth vanishes and \(r_{16-j}=-r_j\). A word of coefficient grade at least four costs at least \(116\), or at least \(122\) when its coefficient grade is exactly four, since \(Av\ne0\). Two distinct signed roots cost at least \(226-108=118\), attained exactly on the signed rotations of \(1+T^3\). In particular the minimum on the even-sum sublattice is \(118\). Single roots cost \(113\).

For three distinct signed roots, rotate and change the overall sign to write \(1+eT^j+fT^k\), \(0<j<k<16\). The following finite check uses the integral Gram itself.

~~~python
from itertools import combinations, product

lag = (113, 42, -30, -54, -24, 12, 18, 6, 0,
       -6, -18, -12, 24, 54, 30, -42)
through_113 = []
for j, k in combinations(range(1, 16), 2):
    for e, f in product((-1, 1), repeat=2):
        cost = 339 + 2 * (e * lag[j] + f * lag[k] + e * f * lag[k-j])
        if cost <= 113:
            through_113.append((j, k, e, f, cost))
assert through_113 == [(1, 2, -1, 1, 111), (1, 15, -1, 1, 111),
                       (14, 15, -1, 1, 111)]
~~~

Thus every nonzero word through \(113\) is a signed rotation of \(1\) or of \(v_*=1-T+T^2\); the latter orbit alone has grade \(111\).

## Lifting the two shells

Set \(d=n/16\), \(L=\log_2 d\), \(T=\zeta^d\), \(f=\prod_{j=0}^{L-1}(4+\zeta^{2^j})\). Use the reference squared grade
\[
 H_L(w)=17^{-L}q_{h(T)}(fw),\qquad
 q_h(x)=n^{-1}\operatorname{Tr}_{K/\mathbf Q}(h x\bar x).
\]
At a layer write \(w=u+Xv\), \(Y_0=X^2\), and let \(H'\) be the normalized child metric. The parent grade is
\[
 H'(u)+H'(v)+\tfrac8{17}\langle u,(1+Y_0)v\rangle_{H'}
 \ \ge\ \tfrac9{17}\big(H'(u)+H'(v)\big).
\]
Either singleton has exactly its child grade. The previously priced binomial tower uses this splitting on the ordinary coefficient metric. It applies here because both child copies have the same bottom weight and multiplication by \(Y_0\) is isometric. [Binomial tower in the original pole](POLYNOMIAL_NORMALIZED_MINIMA_AT_THE_AFFINE_POLE.md#the-reference-ideal-and-its-complete-balls)

By induction the minimum at each layer is \(111\); two nonzero children already cost at least \(1998/17>117\). In fact every word through \(119\) has a single nonzero bottom packet. At a first mixed split through \(119\), the child grades \(a,b\ge111\) would satisfy \(a+b\le119\cdot17/9<225\) and hence \(a,b<114\). Since \((1-Y_0)v\ne0\),
\[
 H'((1+Y_0)v)=4b-H'((1-Y_0)v)\le4b-111<345 .
\]
Cauchy–Schwarz would give a parent grade greater than \(222-(8/17)\sqrt{114\cdot345}>119\), a contradiction. Iterate the singleton identity. A surviving packet \(\zeta^j u(T)\) has the parity of the coefficient sum of \(u\). The original first even shell is therefore the signed orbit of \(1+\zeta^{3d}\) at \(118\); every other nonzero even word costs at least \(119\). On the odd coset the unique lowest orbit is that of \(1-\zeta^d+\zeta^{2d}\) at \(111\). The one-root orbit has grade \(113\), and every other odd word costs at least \(114\).

## Transport, price and recognition from the prime

Use the narrow principal-prime sampler for the totally positive input
\(\alpha=\pi\bar\pi\,|f|^2h(\zeta^d)\). Require \(Y^2=(p^2/N\alpha)^{1/n}\), \(Y\ge100\sqrt n\), and
\[
 (1-\varepsilon)Y^2\sigma\alpha
 \le |\sigma g|^2\le(1+\varepsilon)Y^2\sigma\alpha,\qquad
 \varepsilon=2^{-n-10}.
\]
All specified data have polynomial bit length. Sampling takes zero-error expected classical polynomial bit time, including any additional polynomial-bit lower bound on \(\log p\). [Narrow archimedean prime sampler](NARROW_ARCHIMEDEAN_SPLIT_PRIME_SAMPLING.md)

Put \(S=Y17^{L/2}\). For a pole word the length divided by \(S\) is between \(\sqrt{(1-\varepsilon)H_L(w)}-\sqrt n/(2S)\) and \(\sqrt{(1+\varepsilon)H_L(w)}+\sqrt n/(2S)\); for homogeneous words remove the additive term. The additive term is at most \(1/200\). The intervals for \(111,113,114\) are disjoint and ordered, as are the homogeneous intervals for \(118,119\). Every one-root pole lies strictly between the true affine and homogeneous minima. All minimizing pole words come from the \(2n\) signed rotations of the triple, and all \(2n\) rotations of the even reference winner remain homogeneous ties. Exact original coefficient pricing selects every affine tie within its orbit.

The geometric mean of \(h(\zeta^d)\) is a fixed positive constant. At relative degree \(m=32,64,\ldots,n\) the geometric mean of \(|4+\zeta_{2m}|^2\) is \(16(1+4^{-m})^{2/m}\). The product of the correction factors stays between positive absolute constants; \((N(\pi\bar\pi))^{1/n}=2^{2/n}\). Consequently \(p^{2/n}=\Theta(Y^2 16^L)\), giving the two normalized grades in the statement.

From a bare input form \(J=(P\bar P)/(\alpha)\) and \(D=(NJ)^{1/n}\). Every nonzero \(x\in J\) has coefficient length at least \(D\), by the ideal norm and AM–GM. On a generated input \(g\bar g/\alpha\in J\) has distance at most \(\varepsilon D\) from \(D\cdot1\) by Parseval. Approximate \(D\) rationally with error at most \(2^{-n-8}D\). Ordinary LLL and nearest plane recover the element since the total error is strictly below \(2^{-(n+1)/2}\lambda_1(J)\). Multiply it by \(\alpha\) for the prescribed norm, use deterministic prescribed generation on \(P\), and verify \((g)=P\), the displayed shape bounds, and the lower bound on \(Y\). Positive \(n\)-th powers give exact comparisons against \(D^n=NJ\). Changing the recovered generator by a signed root permutes the tested orbits. On every accepted input evaluating the two lists is a deterministic polynomial-bit certificate of both original minima and their ties. [Fractional Babai and prescribed generation](POLYNOMIAL_NORMALIZED_MINIMA_AT_THE_AFFINE_POLE.md#recovering-and-checking-the-scalar-from-the-prime)

## Distance in the binary sign cube

For a binary \(s\in\{-1,1\}^n\), the nonzero entries of \(w=\pi s/2\) record exactly its changes of sign around the negacyclic sequence. The seam changes the sign on the last coefficient before comparing it with the first. Roots \(w\) give the \(2n\) one-change sequences. For the cheapest reference triple \(s=W(1-\zeta^d+\zeta^{2d})\) equals \(1\) except on positions \(d,\ldots,2d-1\), where it equals \(-1\). Its three changes have cyclic gaps \(d,d,n-2d\). A signed rotation transports these changes and preserves the cube.

Compare any one-change string to any of these three-change strings. Their coordinatewise disagreement set is periodic on the ordinary cycle; its interval endpoints are the symmetric difference of the two change sets. If one change is shared, the remaining two bound a disagreement interval or its complement, each of length at least \(d\). If none is shared, the endpoints bound two disjoint disagreement intervals. At least one of those intervals joins two changes of the triple and has length at least \(d\). This proves the Hamming lower bound for every rotation. Choose the physically cheapest one-change word. Every word of smaller physical grade comes from the three-change orbit, by the separated original grade bounds. A sequence of rotations and strictly improving or nonincreasing moves, each changing fewer than \(d\) signs, cannot leave the cheapest one-change orbit for an optimum. Testing the explicitly recovered three-change orbit obtains the actual minimum in polynomial time.

This construction uses a nonflat generator shape. For comparison, any integral principal generator with \(m=\min_\sigma|\sigma g|\ge1\) gives the cap test \(n(m-1)^2/4\le q_0(z)\) on *all* pole words, while \(\mu(P)\le q_0(g)\). In particular a sufficiently tall bounded-distortion generator precludes strict winning at growing \(n\). This observation requires the claimed generator to be supplied or acquired and checked.
