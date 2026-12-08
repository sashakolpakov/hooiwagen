# Two transference products on a positive one-place deformation

Write \(R=\mathbb Z[\zeta_{2n}]\), \(n\) dyadic, and \(N=rn\). Use ordinary lengths for the successive minima \(\lambda_i\) and let \(L^\#\) be the metric dual. Enumeration with enough primal vectors to span and enough dual probes to span has an intrinsic lower bound \(P_{\rm span}=\lambda_N(L)^2\lambda_N(L^\#)^2\) on its product of squared cutoffs. If only one shortest vector is required on the primal side, the analogous product is \(P_{\rm first}=\lambda_1(L)^2\lambda_N(L^\#)^2\). Banaszczyk's Theorem 2.1, p. 631, gives \(\lambda_i(L)\lambda_{N+1-i}(L^\#)<N\) for \(N>1\), so \(P_{\rm first}<N^2\). The Bergé–Martinet invariant uses the product of the two *first* lengths. All three products of squared lengths coincide at ring rank one because rotations of any nonzero vector give \(n\) independent vectors of equal length, on both sides. [Banaszczyk, *New bounds in some transference theorems*](https://doi.org/10.1007/BF01445125) · [Bergé and Martinet, *Sur un problème de dualité lié aux sphères*](https://doi.org/10.1016/0022-314X%2889%2990095-4)

## An explicit rank-two deformation with an exponentially large spanning ball

Choose the rational totally positive scalar \(h\) from the repository's one-place construction. At a chosen conjugate pair it is at least \(T\), and at the other embeddings it lies in \((1,1+2/n^2]\). The rounding construction gives strictly positive \(h-1\) by its offset and error estimate. Its bit cost is polynomial in \(n,\log T\). Let \(a=(1,1)\) and on the free module \(R^2\) use \(G(t)=1+t(h-1)a^*a/2\), \(0\le t\le1\). The only eigenvalue profile differing from one is \(1+t(h-1)\). [Rational one-place scalar](../../../ONE_HOT_UNIT_OBSTRUCTION.md#rational-weights-and-a-short-sum-estimate)

Let \(q_g(z)=\operatorname{av}_\sigma\sigma(g)|\sigma(z)|^2\), and let \(q_0\) denote the unweighted coefficient energy. At \(t=1\) the primal and the dual on integral coordinate covectors have energies
\[
 \tfrac12\{q_h(x+y)+q_0(x-y)\},\qquad
 \tfrac12\{q_{h^{-1}}(u+v)+q_0(u-v)\}.
\]
Some vector in every spanning primal list has \(x+y\ne0\), hence costs at least \(\operatorname{GM}(h)/2\) by AM–GM and \(|N(x+y)|\ge1\). Some vector in every spanning dual list has \(u-v\ne0\), hence costs at least \(1/2\). Thus \(P_{\rm span}\ge T^{2/n}/4\), while at \(t=0\) it equals one. A common integer Gram scaling preserves the product.

Taking \(T=(4n)^{n/2}\) makes the first primal spanning cutoff at least \(2n\). Its closed ball contains all \(2^n\) words \((z,-z)\) with binary power-basis coefficients in \(z\). For \(n\ge2\) and \(2n>2\) the entire first shell consists of the \(2n\) signed rotations of \((1,-1)\), of squared length two. Increasing \(T\) to \(2^{n^2/2}\) gives \(P_{\rm span}\ge2^{n-2}\) with polynomial input length. This is an explicit output-size obstruction to enumerating the full spanning ball.

## Rank two also attains quadratic order at the shortest primal cutoff

The earlier class-counting theorem supplies polynomial-bit fractional ideals \(I=J/\bar J\) in all sufficiently large dyadic degrees with \(I^\#=I\) under the coefficient metric and \(\lambda_1(I)^2\ge c n\). This holds for a proportion \(1-e^{-\Omega(n)}\) of the indicated group of classes. Clearing denominators gives \(I_0=dI\subset R\), preserving every primal-dual length product. The source is existential. Separately, the mean-value theorem of Gargava and Viazovska gives an existential rank-one bound of the same order using Haar duality on all Arakelov classes. [Coefficient ideal theorem and size of the input](../../../IDEAL_CLASS_MINIMUM.md#consequences-for-the-search) · [Arakelov argument](../../../ODD_DUAL_TRANSFERENCE_BOUNDARY.md#external-input-and-simultaneous-primaldual-minima) · [Gargava and Viazovska, Theorem 1](https://arxiv.org/pdf/2411.14973v3#page=2)

Apply the repository's deterministic two-track graph construction directly to the supplied coefficient ideal \(I_0\). It produces a polynomial-bit one-place positive update on \(R^2\). Every target shortest word lies in the graph \(\Gamma=\{(x,Fx):x\in I_0\}\). On this graph the penalty is zero and the Gram pulled back to \(I_0\) lies between \((k_0-\Delta)q_0\) and \((k_0+\Delta)q_0\), with \(\Delta<k_0/4\). Therefore \(\lambda_1(L)^2\ge(k_0-\Delta)\lambda_1(I_0)^2\). [Two-track construction and quantitative inequalities](../../../ONE_HOT_FOURIER_PLACE.md#deterministic-reduction-on-two-tracks-per-source-lane-for-exact-search)

Orthogonal projection of a spanning set of \(L^\#\) to the graph span gives a spanning set of real vectors belonging to \(\Gamma^\#\), since each restricted covector remains integral on \(\Gamma\). Projection contracts length. Inverting the upper graph Gram bound thus gives
\[
 \lambda_{2n}(L^\#)^2\ge\lambda_n(\Gamma^\#)^2
       \ge (k_0+\Delta)^{-1}\lambda_n(I_0^\#)^2.
\]
Consequently \(P_{\rm first}\ge \frac{k_0-\Delta}{k_0+\Delta}\lambda_1(I_0)^2\lambda_n(I_0^\#)^2=\Omega(n^2)\). Together with Banaszczyk this is \(\Theta(N^2)\) on free two-track instances. The counting theorem selects the source ideals, and the target is obtained deterministically given one such ideal. This result concerns the geometry of a short-dual-spanning certificate. It gives no lower bound for general exact-SVP algorithms. The scalar one-place family on the free module \(R\) is more restrictive; the repository proves a constant lower bound \(5-o(1)\) there at \(T=2^{\lceil\sqrt n\rceil}\) using \(\lambda_1(R,q_{h^{-1}})^2\ge1/\operatorname{GM}(h)\). [Scalar one-place bound](../../../ONE_HOT_UNIT_OBSTRUCTION.md#bounds-applying-to-every-unit)
