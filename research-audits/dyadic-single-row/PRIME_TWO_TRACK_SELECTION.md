# Selecting a label in two prime tracks

Alexander Kolpakov

Let \(n\ge2\) be dyadic, \(p\equiv1\bmod 2n\) prime and \(\xi\in\mathbb F_p\) of order \(2n\). Write \([a]_p\) for the centered integer representative. For any two nonzero track multipliers \(c_1,c_2\), replace the label \(k\) by \(a=c_1k\) and put \(h=c_2/c_1\). The exact squared cost and its nonzero minimum are
\[
 f(a)=p^{-2}\sum_{j=0}^{n-1}[a\xi^j]_p^2,\qquad
 F_h(a)=f(a)+f(ha),\qquad m_h=\min_{a\ne0}F_h(a).
\]
Thus one common list of light unary labels supplies every slope. Choosing an endpoint in this list still requires a search. We price that search, prove a matching lower exponent for slope-independent seed lists, and give a direct lower bound for the sorted search on every output of the unary prime compiler. [Prime compiler and decoder](PRIME_CANONICAL_FIRST_MINIMUM.md)

## Exact unary enumeration and slope-dependent checks

In the following bounds assume \(p\ge(16n)^{8n}\), as holds for the compiled inputs. Smaller \(p\) always allows a direct scan in \(O(np)\) modular operations for one slope. Let \(u=(1,\xi,\ldots,\xi^{n-1})\bmod p\), \(V=\mathbb Z^n+\mathbb Z u/p\), and \(s=\sqrt n\,p^{-1/(2n)}\). The two-track lattice has covolume \(1/p\) in dimension \(2n\). Minkowski's theorem on the coordinate cube gives squared minimum at most \(B=2s^2<1/4\). Thus each shortest word has a nonzero label, is centered, and attains \(m_h\le B\).

The unary covering radius obeys \(\rho(V)\le(n/2)p^{-1/n}\). Indeed \(V\) is stable under the negacyclic shift, and the \(n\) rotations of a shortest unary vector of length \(\lambda\) are rationally independent by irreducibility of \(X^n+1\). In their real basis round each coefficient independently to a neighboring integer with its original mean. The expected squared error is at most \(n\lambda^2/4\). Minkowski on the unary cube gives \(\lambda\le\sqrt n\,p^{-1/n}\). In particular \(\rho/s\le 1/1024\) in the stated prime range.

For \(b\le B\) put \(S_b=\{a\ne0:f(a)\le b\}\). Points of \(V\) in the closed ball of radius \(\sqrt b<1/2\) have distinct labels, all represented by their centered vectors. Their Voronoi cells have disjoint interiors and lie in the ball of radius \(\sqrt b+\rho\). If \(v_n\) denotes unit ball volume, this gives
\[
   |S_b|+1\le p\,v_n(\sqrt b+\rho)^n,\qquad
   |S_B|+1\le 8^n\sqrt p ,
\]
using \(v_n\le(5/\sqrt n)^n\). The list is constructible. Form an HNF basis for \(pV\) and compute all its Voronoi relevant vectors in deterministic \(2^{O(n)}\operatorname{poly}(n,\log p)\) bit time. Every nonzero lattice point violates a facet of the origin's Voronoi cell, hence has a relevant-vector neighbor of strictly smaller norm. Starting at zero, a search over these edges through the cap reaches every required point. There are at most \(2(2^n-1)\) edges to test per point. A min-priority queue also returns these points in nondecreasing norm, by the same strict descent property. All comparisons can use integer squared lengths in \(pV\), including comparison to \(B\) by taking integer powers. [Micciancio and Voulgaris, computing Voronoi relevant vectors](https://epubs.siam.org/doi/10.1137/100811970)

For one given \(h\), process \(a\) in this order, omitting zero. Evaluate both \(f(a)+f(ha)\) and \(f(h^{-1}a)+f(a)\), retaining the minimizing input labels \(a\) and \(h^{-1}a\), respectively. With incumbent \(U\), stop when the next unary value is strictly greater than \(U/2\). Every edge of total cost \(\le U\) has an endpoint already processed at that point. Using \(B/2\) as an additional inclusive cutoff guarantees termination even before a witness has been obtained. Equalities are processed to recover all ties. Each neighbor evaluation takes \(O(n)\) modular operations. The unary method costs at most \(2^{O(n)}\sqrt p\,\operatorname{poly}(n,\log p)\); earlier termination charges only setup and \(2^{O(n)}\) work per visited point. For the original track scaling return \(k=a/c_1\) for each attaining first endpoint.

Alternatively enumerate \(S_B\) once. For each ordered pair \((a,b)\in S_B^2\), update slope \(b/a\) with score \(f(a)+f(b)\) and first label \(a\). This returns every slope minimum, since both endpoints of every winning edge are in \(S_B\). The total cost is \(2^{O(n)}p\,\operatorname{poly}(n,\log p)\), including enumeration. Direct ordinary exact SVP on each of the \(p-1\) two-track lattices has the same coarse batch bound. The join specifies a single reusable unary bank and its exact coverage.

## How many endpoints must a common bank contain?

Suppose a seed list \(A\subset\mathbb F_p^\times\), chosen before \(h\), must touch at least one winning edge for every \(h\). Each touched edge is an ordered pair of elements of \(S_B\), with one endpoint in \(A\), and determines only one ratio. Thus \(p-1\le2|A||S_B|\). Every universal bank needs at least \((p-1)/(2\cdot8^n\sqrt p)\) labels; the preceding bank gives the matching \(\sqrt p\) exponent. These counts use literal labels. Quotienting by their common signed rotation group saves at most \(2n\) per bank entry.

There is also a lower bound on the actual sorted-prefix readout for most slopes. Put \(b_0=s^2/1024\). The same volume bound gives \(|S_{b_0}|+1\le 4^{-n}\sqrt p\). If \(m_h\le b_0\), some ordered pair of labels from \(S_{b_0}\) determines \(h\). Hence at most \(16^{-n}p\) slopes have \(m_h\le b_0\). For every other slope the sorted rule processes all labels with \(f(a)\le b_0/2\), even if given the true incumbent. For \(0<b\le B\), a translate of the radius-\(\sqrt b/2\) ball contains at least \(\lceil p\,v_n(\sqrt b/2)^n\rceil\) points of \(V\), by integrating the occupancy over a fundamental domain. Subtract one such point from all of them. The resulting points lie in the radius-\(\sqrt b\) ball and have distinct labels. The inscribed cube gives
\[
 |S_b|\ge\left\lceil p(\sqrt{b/n})^n\right\rceil-1.
\]
At \(b=b_0/2\) this is at least \(\sqrt p/(32\sqrt2)^n-1\). This proportion concerns the set of all slopes with equal weights.

## The sorted-prefix rule on the compiler's actual slopes

The following direct application of the translate argument is due to the interlocutor in the prime-compiler audit. For **every** unary source \(C\subset R\) and every prime, root, rows and slope produced by the compiler, its parameters satisfy \(p\ge T^{4n}\), \(t=T^3\). The minor bound places every winning word on the image of a nonzero \(x\in C\). Its squared cost is at least \((1-\epsilon)^2\|x\|^2/t^2\ge(1-\epsilon)^2/t^2\), with \(\epsilon\le1/100\), because \(C\) is integral. [Compiler estimates (1), (4) and (6)](PRIME_CANONICAL_FIRST_MINIMUM.md)

Apply the same translate argument to radius \(1/(4t)\) in \(V\). Differences to a basepoint have length at most \(1/(2t)\) and give distinct labels. At least
\[
 \left\lceil p/(2t\sqrt n)^n\right\rceil-1
 \ \ge\ \left\lceil(T/(2\sqrt n))^n\right\rceil-1
\]
nonzero unary labels therefore satisfy \(2f(a)\le1/(2t^2)<m_h\). The sorted-prefix criterion passes every one, independently of the actual slope and of any supplied incumbent. A rotation-orbit implementation still encounters at least this count divided by \(2n\). With the compiler's explicit \(T\), this exceeds quasipolynomial work in the degree even on the sequence of cube sources with \(B=d=1\). The argument charges algorithms that certify optimality by this unary ordering and its \(2f\) stopping rule. Acquisition using the joint arithmetic of the two tracks remains open.
