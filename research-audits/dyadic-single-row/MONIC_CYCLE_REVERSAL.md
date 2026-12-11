# Exact first minima for reversible monic cycles

Alexander Kolpakov

Consider the [monic integer kernel](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md) with a signed cycle of even length \(n\), fixed \(k\), and integer constant columns \(c\in\mathbb Z^k\). Up to signs its edge from \(s\) to \(t\) has price
\[
 K(s,t)=t^2+\phi(s+\gamma t),\qquad
 \phi(u)=\min_{c\cdot z=u}\|z\|^2 .
\]
The endpoint after \(n\) steps is the negative of the initial endpoint. Call the scalar minimum-price transfer **reversible** if its support is symmetric and \(K(s,t)-K(t,s)=f(s)-f(t)\) on that support. For every reversible input the complete nonzero minimum and an attaining word are computable deterministically in polynomial bit time at fixed \(k\). A polynomial-bit test recognizes the exact condition for primitive \(c\), as in the compiler. With arbitrary column gcd the sufficient test below includes every reversible input.

## A finite identity and its recognition

First assume \(c\) primitive. Put \(M=\|c\|^2\), \(D=\mathbb Z/M\), \(K_0=\ker_{\mathbb Z}c\), and choose \(b\) with \(c\cdot b=1\). Orthogonal projection to \(c^\perp\) gives \(p=b-c/M\in K_0^\#\). The class of \(p\) modulo \(K_0\) has exact order \(M\) by primitivity. Consequently
\[
 e(u)=\phi(u)-u^2/M=\min_{v\in up+K_0}\|v\|^2
\]
depends only on \(u\in D\), vanishes only at zero, and \(d(u)=\sqrt{e(u)}\) is an even torus distance obeying the triangle inequality. The quadratic part of \(K(s,t)-K(t,s)\) already telescopes. For the rest, evaluation at zero fixes the boundary potential. The test is
\[
 e(s+\gamma t)-e(t+\gamma s)
  =e(s)-e(\gamma s)-e(t)+e(\gamma t)\qquad(s,t\in D).       \tag{1}
\]

There is no scan over \(M\). Compute the Voronoi inequalities for \(K_0\) in fixed dimension. Over \(0\le s,t<M\), introduce one integer lift \(z\) for each of the six arguments \(u\) in (1), constrained by \(c\cdot z=u\) and \(z-uc/M\in\operatorname{Vor}(K_0)\). These are linear constraints defining a bounded rational polytope in at most \(2+6k\) variables. Every pair admits a tuple and every tuple gives the correct six prices through \(e(u)=\|z\|^2-u^2/M\). Sum the square of the cleared defect in (1) over its integer points. The nonnegative sum vanishes exactly when (1) holds, including at Voronoi ties. Fixed-dimensional Voronoi computation and degree-four polynomial-weighted lattice-point summation cost polynomial time in the written bits. [Voronoi algorithm](https://doi.org/10.1137/100811970) · [Weighted rational generating functions, Lemma 3.1](https://www.math.ucdavis.edu/~deloera/RECENT_WORK/mixed-approximation.pdf) · [Earlier rounded-path moment computation](COUPLED_FLOOR_SUM_AUDIT.md)

To see what passing certifies, expand \(e\) in characters of \(D\). Each nonzero Fourier coefficient at \(j\) gives the pair \((j,\gamma j)\) in \(e(s+\gamma t)\). When \(\gamma j\ne0\), (1) requires its transposed pair with the same coefficient, hence \(\gamma^2j=j\) and \(\widehat e(\gamma j)=\widehat e(j)\). The supported frequencies generate the whole dual group since a common period would be a second zero of \(e\). Thus \(\gamma^3=\gamma\bmod M\). Set \(P=\gamma^2\) as an endomorphism of \(D\). It is idempotent. The supported frequencies are fixed or killed by \(P\), and \(\gamma\) permutes the fixed nonzero frequencies with their coefficients. Evaluating the two Fourier parts separately and using \(e(0)=0\) gives
\[
 e(s)=e(Ps)+e((1-P)s),\qquad e(\gamma s)=e(Ps).
                                                        \tag{2}
\]
In particular multiplication by \(\gamma\) is nonexpanding for \(d\). For example, take coprime \(a,b\), \(A=a^2+b^2\ge5\), \(c=(b,-a,A)\) and \(\gamma=A\). Its perpendicular kernel has orthogonal basis \((a,b,0),(-b,a,1)\), whose cross product is \(c\). Its discriminant splits into cyclic factors of orders \(A,A+1\). The squared distance adds over them and \(\gamma\) acts by zero and minus one respectively, so (1) holds.

## The full-cycle solver

Use \(\omega=1+(|\gamma|-1)^2/M\) and the rank-\(k\) ordinary lattice
\[
 T=\{(s,v):s\in\mathbb Z,\ v\in sp+K_0\},
 \qquad G(s,v)=\omega s^2+\|v\|^2 .
\]
Compute its squared minimum \(\lambda\) in fixed dimension. If an attaining vector has \(s=0\), its nonzero second component gives a pure physical word on one site. Otherwise place \(s\) on one input site and choose cheapest local completions. Its grade is \([1+(\gamma^2+1)/M]s^2+e(s)+e(\gamma s)\). The coefficient of \(s^2\) is at most \(5\omega\), and (2) bounds the two remaining terms by \(2\|v\|^2\). Hence the physical squared minimum \(\mu\le5\lambda\).

Write \(x_{i-n}=-x_i\) and \(r_i=x_{i-1}+\gamma x_i\). A minimizing word has \(\omega\sum_i x_i^2\le\mu\) by the reverse triangle inequality on the signed shift, and \(\sum_i e(r_i)\le\mu\). Summing the consecutive residuals with coefficients \(1,-\gamma,\ldots,(-\gamma)^{n-1}\) gives \(-(1+\gamma^n)x_i\). Nonexpansion, Cauchy–Schwarz and \(\gamma^n=P\) on \(D\) yield \(d((1+P)x_i)\le\sqrt{n\mu}\). From (2) and \(d(2u)\le2d(u)\),
\[
 e(2x_i)=e(2Px_i)+e(2(1-P)x_i)\le4e((1+P)x_i).
\]
Thus **every** winning \(x_i\) occurs as half the first coordinate of a point of \(T\) with \(G\le(4+4n)5\lambda\). List that entire ball. For example, enumerate \(T/JT\) for an integer \(J>2\sqrt{5(4+4n)}\), and use exact affine CVP to return its unique ball point if present. There are \(n^{O(k)}\) trials, including the empty ones. The rational metric gives ordinary Euclidean computations after denominator clearing using its displayed sum of rational squares. Join the collected integers by their exact edge costs, try every start, close at its negative, and track whether the input track is nonzero. Also test the separate pure one-site kernel minimum when that kernel has positive rank. All steps take \(n^{O(k)}\operatorname{poly}_k(\beta)\) bit time for written coefficient length \(\beta\). Local CVP and predecessor ties can be retained if all minimizing words are requested, with output time charged.

More generally let \(g=\gcd(c)>1\) and use the primitive row \(c/g\) to define \(M,e,T\). Check \(\gamma^2=1\bmod g\) and (1) for this row. Reversibility implies the former by symmetry of edge support, and the latter by restriction to boundary values divisible by \(g\). Every physical word then has \(u_i=x_i/g\in\tfrac12\mathbb Z\) since the seam and \(\gamma^n=1\bmod g\) force \(2x_i=0\bmod g\). Replace the unit onsite coefficient by \(g^2\) in \(\omega\) and in the one-site test, which uses integral \(u\). The residuals \(u_{i-1}+\gamma u_i\) are integers. Telescoping first gives \(d((1+\gamma^n)u_i)\le\sqrt{n\mu}\); doubling before applying (2) gives \(e(4u_i)\le16n\mu\). List lattice records with first entry \(4u_i\) and grade at most \(5(16+16n)\lambda\). Keep the resulting integral physical \(x_i=gu_i\) and test every edge. If \(c=0\), the signed scalar recurrence forces \(x=0\), leaving just the unconstrained constant tracks.

## Two constant columns

For primitive \(c=(c_1,c_2)\) the explicit edge formula gives \(M e(s)=\operatorname{dist}(\iota s,M\mathbb Z)^2\), where \(\iota^2=-1\bmod M\). All nonconstant Fourier coefficients are nonzero and their magnitudes, after undoing this unit permutation, strictly decrease with circular frequency distance. Indeed the cyclic second difference of the centered square is \(2-2M\mathbf1_{M/2}\) for even \(M\), and \(2-M(\mathbf1_{(M-1)/2}+\mathbf1_{(M+1)/2})\) for odd \(M>1\). Away from zero the Fourier magnitudes are proportional to \(1/\sin^2(\pi j/M)\) or \(|\cos(\pi j/M)|/\sin^2(\pi j/M)\), respectively. Hence when \(\gamma\ne0\bmod M\), the transposed-frequency condition first forces \(\gamma^2=1\) at \(j=1\), then forces \(\gamma=\pm1\) by the unique pair of largest nonconstant magnitudes. Conversely \(0,1,-1\bmod M\) all satisfy (1).

There is a simpler direct price for these cases. Literal \(\gamma=0\) decouples the sites, and literal \(\pm1\) has the [equal-endpoint solver](BALANCED_UNIT_LAG_CYCLES.md). Otherwise \(|\gamma|\ge M-1\). The pure kernel word has grade \(M\). For \(M\ge5\), every affordable track has \(\sum x_i^2\le M^2/[M+(M-2)^2]<2\). Thus the exact minimum is \(\min\{M,1+\phi(1)+\phi(\gamma)\}\), with ties from pure words and signed axes. The remaining coprime sums of squares \(M=1,2\) have bounded local ranges.

## Actual shortest words at every proper blocking level

The unary [exact compiler example](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md#a-limitation-that-persists-when-the-packing-weights-can-change) takes \(s=2^n\), \(m=s^n+1\), and the integral numerator \(m(s-X)^{-1}R\). Its true shortest inputs are the signed rotations of \(m/(s-X)=\sum_{j<n}s^{n-1-j}X^j\). The compiled grade is \(\mu=\alpha\sum_{j<n}s^{2j}\), with full guarded cutoff \(L=\alpha m^2\). On an open block of grade at most \(L\) with initial coordinate of magnitude at most \(\sqrt L\), each local radix residual vanishes by the compiler's coefficient bound. The two endpoints of a length-\(l\) block must obey \(t=s^{-l}u\bmod m\).

The \(2n\) actual winning boundary values \(\{\pm1,\pm s,\ldots,\pm s^{n-1}\}\) are distinct modulo \(m\). For every \(1\le l<n\), the forward permutation on this set has all its block costs at most \(\mu\); every reverse edge costs above \(L\) because \(s\) has order \(2n\bmod m\). Forward and reverse cycle sums cancel any diagonal potential. This precludes detailed balance at every such block length. The same cycle-product test fails for the ordinary positive theta transfer at all sufficiently large inverse temperatures, since the logarithms of its fixed-endpoint discrete Gaussian sums converge after rescaling to these minimum grades.

For any dyadic proper block length \(l\mid n\), even *averaging* opposite block costs can change the first minimum by an arbitrarily large factor. Optimize the two sets of block interiors separately, using the same signed boundary sequence. If both oriented totals are below \(L\), every named boundary is charged in each full orientation and meets the initial bound. The two congruences force every boundary to be zero modulo \(m\), as \(2l\mid n\) and \(\gcd(s^{2l}-1,s^n+1)=1\). Every interior input then vanishes modulo \(m\), and the compiler's isometry through \(L\) rules out any nonzero realization in either orientation. Requiring at least one orientation to be physically nonzero therefore gives averaged cost at least \(L/2\), while \(L/\mu\) grows as \(s^2\). This concerns diagonal rescaling and literal reflection of the actual transfer. The example has a closed-form optimizer, and other ways of using the full input remain open. [Earlier directed block price comparison](RAW_ONE_DELAY_BLOCK_PRICES.md#a-large-separated-rank-at-the-true-cutoff)

## Distinct scalar heights in any common ellipsoid

The same compiler works for every even integer \(s\ge6\). Every true winner has absolute first-track heights \(1,s,\ldots,s^{n-1}\), each occurring once. Let \(T\) be any lattice, \(f:T\to\mathbb Z\) an additive readout, and \(E\) an origin-centered ellipsoid of dimension \(d\) in its span. Suppose \(f(T\cap E)\) contains a signed representative of each of these heights. Symmetry supplies lifts \(w_j\in T\cap E\) with \(f(w_j)=s^j\). Then
\[
              |f(T\cap E)|\ \ge\
          \frac{s^n}{(1+4n(s-1))^d}.
\]
Indeed the \(s^n\) sums \(\sum_{j<n}a_j w_j\) for digits \(0\le a_j<s\) have distinct integer readouts by uniqueness of base-\(s\) expansion. All lie in \(n(s-1)E\). A maximal half-radius separated set covers this dilate by translates of \(E/2\), and its disjoint quarter-radius interiors lie in \((n(s-1)+1/4)E\). Comparing volumes gives the displayed denominator. In a busiest translate subtract one of its lattice points from all the digit sums there. The differences belong to \(T\cap E\) and their readouts are still distinct.

Thus deduplicating boundary heights before a transfer still leaves exponentially many states for bounded \(d\) at fixed \(s\). At \(s=2^n\) the lower bound is \(2^{\Omega(n^2)}\) for \(d\le(1-\varepsilon)n\) and fixed \(\varepsilon>0\). The lattice, metric and readout can all depend on the full input. The claim prices explicit enumeration of the projected ellipsoid under one common additive readout; a procedure selecting a trajectory or evaluating it implicitly need not produce that set.
