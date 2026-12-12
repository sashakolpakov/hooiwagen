# Exact search from a near-determinant dual frame in the original metric

Alexander Kolpakov

Let \(L\) have positive rational Gram \(G\) and an integral isometry \(J\) giving the action of \(R=\mathbb Z[X]/(X^n+1)\), for dyadic \(n\). Write \(D=rn\) and \(g=(\det G)^{-1/D}\), the squared determinant scale of the dual. Logs are natural. All norms below are physical Euclidean norms. No native field chart is supplied.

**Theorem.** Fix the ring rank \(r\) and \(c>0\). A bounded-error quantum algorithm of cost \(2^{O_{r,c}(\log^2(2D))}\operatorname{poly}(\beta)\) recovers an exact shortest vector whenever the dual contains \(r\) field-linearly independent vectors \(t_i\) satisfying
\[
 n\sum_i\|t_i\|^2/g\le D+c\log^2(2D).                                      \tag{1}
\]
Here \(\beta\) is written input length. The algorithm acquires its frame from \(G,J\), including on nonfree modules. Every successful output is an actual global shortest vector. It may decline elsewhere. For rank one the condition is \(\mu(L^\#)/g\le1+c\log^2(2n)/n\). The examples below have primal normalized squared minimum \(\Theta(\log n)\).

## The transference estimate

Fix a frame meeting (1) for the analysis. Its \(D\) scalar rotations give the rows of the real pairing map \(P\) in orthonormal physical coordinates and generate \(U\subset L^\#\). The integer image \(P L\subseteq\mathbb Z^D\) has index \(H=[L^\#:U]\) by duality. For \(B=PP^\mathsf T/g\) with eigenvalues \(a_i\), we have \(\det B=H^2\). Put \(E=c\log^2(2D)\) and \(\phi(u)=u-1-\log u\). Then
\[
 2\log H\le E,\qquad \sum_i\phi(a_i)\le E.                              \tag{2}
\]
Every row of \(P\) has squared length at most \(2rg\) for sufficiently large \(D\), since its \(n\) rotations contribute equally to the trace.

Let \(W\) be the span of the eigenvectors with \(a_i<1/2\), of dimension \(m\). Then \(m\le E/\phi(1/2)\), and \(\sum_{a_i<1/2}\log(1/a_i)\le E+m\). Projections of binary words of weight \(k\) lie in the Euclidean ball of radius \(\sqrt k\) in \(W\). Cover them by translates of the ellipsoid with semiaxes \(\sqrt{k a_i}\). A maximal separated subset of projections in its norm gives a cover. Its translated half-ellipsoids have disjoint interiors and fit in the Euclidean ball of radius \(3\sqrt k/2\). There are at most \(3^m\prod_{a_i<1/2}a_i^{-1/2}\) centers, with one center if \(m=0\).

Group the binary words by this cover and their residue modulo \(P L\). There are at most \(\exp(11E)\) groups by (2). Take \(k=\lceil32(c+1)\log(2D)\rceil\). Eventually \(k\le\sqrt D\) and \(\binom Dk>\exp(11E)\). A difference \(y\ne0\) within one group lies in \(P L\) and has squared norm at most \(2k\). Its contribution to \(y^\mathsf T B^{-1}y\) from \(W\) is at most \(4k\), since the two projections occupy the same ellipsoid. The complement contributes at most \(4k\) since its inverse eigenvalues are at most two. Thus
\[
                         g\mu(L)\le 8k.                                  \tag{3}
\]
The algorithm needs neither the colliding words nor the real ellipsoid cover.

## Acquiring the hidden frame

In original covector coordinates \(L^\#\) has integral labels, Gram \(G^{-1}\), and mark \(J^{-\mathsf T}\). Enumerate its \(R\)-submodules of index at most \(X\ge\exp(E/2)\), taking an integer power of two of log-size \(O_c(\log^2(2D))\). This costs \(X^{O_r(1)}\operatorname{poly}(D,\beta)\) including false candidates. Maximal submodule steps over a prime of norm \(q\) have at most \(2q^{r-1}\) hyperplanes per prime. There is one dyadic prime of norm two. Odd prime norms are at least \(2n+1\) and at most \(n\) prime ideals have any given norm. Weighting a step by \(q^{-(r+4)}\) gives total outgoing weight below one half. Thus even all ordered chains within budget have at most \(2X^{r+4}\) nodes. Enumerate the residue fields and their hyperplanes at polynomial cost in numerical \(X\) and the written input. Ordinary Hermite form keeps the bit lengths polynomial. [Marked submodule enumeration](../../COMMENSURABLE_ORTHOGONAL_SVP.md)

For each candidate \(U\), compute its Gram \(G_U\) and mark \(Y\) in an integral basis. Form the full integral matrix lattice
\[
 \mathcal M=\{Z:YZY^\mathsf T=Z\},\qquad
 q_{\mathcal M}(Z)=n^{-1}\operatorname{tr}(Z^\mathsf T G_U Z G_U).
\]
Its scalar action is \(Z\mapsto YZ\). These are equivariant integral maps from the ordinary covectors of \(U\) to \(U\), of ring rank \(r^2\). An integer kernel and rational linear algebra supply the marked Gram in polynomial bit time. Approximate \(g\) by a positive rational \(g_0\) within relative error \(D^{-2}\) by integer root comparisons. Use the rational target \(g_0G_U^{-1}\in\mathcal M\otimes\mathbb Q\).

In the true unknown orbit basis, \(G_U=gB\) and \(Y\) is the signed shift on each of \(r\) tracks. The hidden tensor \(Z_0=I\) transforms to \(S^{-1}S^{-\mathsf T}\) under basis change by \(S\). Its squared distance from the target is
\[
  (g^2/n)\sum_i(a_i-g_0/g)^2 = O_r(g^2(1+E)^2/n).                       \tag{4}
\]
Indeed \((u-1)^2\le2\max(1,u)\phi(u)\), and (2) bounds \(\max a_i=O(1+E)\).

Fourier transform the \(r\) signed shifts. Let \(m_\sigma\) denote the smallest eigenvalue of \(B_\sigma\) at each of the \(n\) embeddings. All the local eigenvalues together are the \(a_i\). The tensor metric dominates \((g^2/n)\sum_\sigma m_\sigma^2\|Z_\sigma\|_F^2\). In the hidden integral coordinates this lower metric is an orthogonal sum of \(r^2\) copies of the scalar coefficient ring with the indicated weights. Each is semistable by irreducibility of the scalar isometry and uniqueness of the first canonical filtration term. Its length determinant scale is \(g(\prod_\sigma m_\sigma)^{1/n}\). The orthogonal sum retains this minimum normalized determinant. For instance, project a sublattice onto one direct summand and split off the kernel, using Gram volume and induction. Images are discrete in the direct-sum integral coordinates. Metric domination gives the same lower bound on \(\operatorname{nd}_{\min}(\mathcal M)\).

For \(u<1\), \(-\log u=O(\sqrt{\phi(u)}+\phi(u))\) by expansion at one and the bound away from one. Cauchy–Schwarz gives \(\sum_\sigma(-\log m_\sigma)_+=O(\sqrt{DE}+E)\). Thus \(\operatorname{nd}_{\min}(\mathcal M)>g/2\) for sufficiently large \(n\). By (4) the hidden tensor is within \(\operatorname{nd}_{\min}(\mathcal M)/3\) of the target. Use the published list decoder at fixed \(\gamma=3\) on each candidate. Clearing the rational metric scales distances and the radius equally. Its fixed ring rank \(r^2\) gives strict quasipolynomial bit cost on all candidates. This uses invariant-Gram recovery on the covector side. The estimates permit exceptional eigenvalues far from one. [Earlier recovery under bounded condition number](../../INVARIANT_GRAM_RECOVERY.md) · [Published decoder](../../PUBLISHED_BOUNDARY.md)

## Returning a shortest vector of the source

Keep only symmetric positive unimodular integral tensors. For each returned \(Z\), run ordinary orthogonal decomposition on the integral form \(Z^{-1}\). Accept a basis only after verifying that it is unimodular and has Gram \(I\) for this form. On the true branch these unit axes are the hidden orbit axes up to signs and permutation. Transport them through the integral basis of \(U\), obtaining spanning integral covectors of the original \(L\). Measure their largest squared dual norm \(T^2\) with \(G^{-1}\). Run the rounded-pairing tree on the original Gram through squared radius \(16rk/T^2\). It has depth at most \(64rk\). On the true branch \(T^2\le2rg\), so (3) puts a shortest vector in that ball. On every branch using a verified frame, the tree covers the whole ball. Returning its cheapest nonzero point certifies the global minimum whenever the ball is nonempty. [Search for ordinary cube axes](../../SMALL_HULL_CUBE_RECOVERY.md) · [Exact rounded-pairing tree](../../PAIRING_SEARCH.md)

Amplify the quantum routines against the explicit candidate count. The known finite degrees below the effective thresholds depending on \(r,c\) use ordinary fixed-dimensional exact SVP. All basis transformations, tensor centers and final energies use rational data of polynomial bit length in the input and \(\log X\). The radius-doubling or capped tree arguments also cover integer-grade ties. For rank one there is a shorter acquisition: use the fixed-ratio threshold algorithm on an integral rescaling of \(G^{-1}\) to obtain a shortest dual vector through \(5g/4\). For large degrees (1) lies within this ratio. Its scalar rotations already give the frame for (3) and the pairing tree. [Strict fixed-ratio algorithm](../../TRACE_BOUND_EXACT_SVP.md)

A classical control on a named index-two submodule tests the tensor step in a sheared, coupled rank-two Gram of ring degree 16. From the written candidate Gram and action it found an integral tensor in 64 dimensions. Exact rational checks certify that it is the unique closest tensor and matches the reference inverse cube Gram. The original reference primal has squared minimum two and 32 signed minima. The first unreduced attempt timed out at 60 seconds. The successful surrogate-metric computation has an exact final distance certificate. This tests acquisition on the named submodule. Submodule enumeration and the quantum algorithm were not executed. [Control, scope and replay](near-dual-frame-check/README.md)

## The logarithmic primal scale can be attained

Choose a prime \(p=1\bmod 2n\) with \(p\le n^{C_0}\) for an absolute constant \(C_0\) and sufficiently large dyadic \(n\), using Linnik's theorem. Let \(\omega\) have order \(2n\) modulo \(p\). Take \(j\) consecutive checks at \(\omega,\omega^3,\ldots,\omega^{2j-1}\), where \(1\le j=\log^{O(1)}n\). Their common kernel \(A\subset R\) is an integral ideal of index \(p^j\) by CRT. Use its ordinary coefficient metric as the primal source. A nonzero integral word of squared norm at most \(j\) has at most \(j\) nonzero coefficients and is nonzero modulo \(p\). The check matrix on its support is a Vandermonde on distinct powers of \(\omega^2\), with nonzero column factors, giving a contradiction. The sharper split Lee bound gives \(\mu(A)\ge 2j+1\). On the other side choose \(t=\lceil 2(C_0+1)j\rceil\); eventually \(\binom nt>p^j\), so a difference of two weight-\(t\) binary words gives \(\mu(A)\le2t\). [Least-prime bound](https://arxiv.org/abs/0906.2749) · [Split Lee bound](../../NEGACYCLIC_LEE_GRAPH.md)

For any nonintegral word of \(A^\#=\bar A^{-1}\), its denominator ideal has norm at most \(p^j\). Its squared length is at least \(n/(4j\log_2 p)>2\) for all sufficiently large \(n\). Hence the complete dual shortest shell consists of the signed standard axes, with squared length one. The squared dual determinant scale is \(g=p^{-2j/n}\). Taking \(j\) a sufficiently small fixed multiple of \(\log n\) for any prescribed \(c>0\) gives
\[
 \mu(A^\#)/g=1+\Theta(j\log n/n),\qquad
 g\mu(A)=\Theta(j),\qquad \mu(A)\mu(A^\#)=\Theta(j).
\]
This realizes logarithmically growing normalized primal minimum within (1). Orthogonal copies give examples at each fixed rank. If \(j/\log n\to\infty\), still polylogarithmic, the squared pairing product exceeds every constant multiple of \(\log n\) even for the shortest possible probe. It is the cost parameter of this tree that grows. The conclusion does not estimate the cost of every search. The related compiled cyclic examples retain the same order under a sufficiently flat multiplier. [Denominator energy bound](../../SHARP_DENOMINATOR_ENERGY_GAP.md) · [Dense and sparse filters in a cyclic chart](PATH_RADIX_COMPLEMENT.md)

The theorem has a genuine coverage restriction. Canonical unitary ideal classes exist in which both the primal and the dual have squared minimum of order \(n\) at determinant scale one. In those unary inputs every dual word already violates (1). Finding a quasipolynomial exact method for these inputs remains open. [High-minimum ideal classes](../../IDEAL_CLASS_MINIMUM.md)

## A frame in the primal also suffices

There is a separate exact algorithm if (1) holds for a frame in \(L\) using the primal scale \(g_L=(\det G)^{1/D}\). Run the same submodule and tensor search in the primal. For every verified cube basis on a tried \(U\subset L\), compute its physical Gram \(G_U'\) and check that \(\operatorname{tr}(G_U')/g_L\le D+E'\) for an integer upper budget \(E'=O_c(\log^2(2D))\) at least \(E\). This comparison uses integer powers. The true basis passes, since every orthonormal basis of the recovered integral cube differs by signs and a permutation. Use the least squared length of a basis vector as incumbent. Its normalized value is at most \(1+E'/D\le2\) eventually.

Enumerate the at most \(X\) cosets of \(L/U\) from the integral inclusion. On each, enumerate with exact Gram–Schmidt conditional centers in the recovered basis. Let \(p_i\) be its squared Gram–Schmidt pivots divided by \(g_L\). Then \(\sum p_i\le\operatorname{tr}(G_U')/g_L\) and \(\prod p_i=[L:U]^2\), so \(\sum\phi(p_i)\le E'\). If \(p_i\ge1/2\), any choice other than the tie-broken nearest integer costs at least \(1/8\) normalized squared energy. A surviving prefix at normalized cap two can have at most 16 such indices, with at most a constant number of admissible integers at each. For \(p_i<1/2\), there are at most \(1+2\sqrt{2/p_i}\) integers to try. The product of these bounds is \(\exp(O(E'))\) by the bad-index count and logarithmic deficit following (2). A prefix is specified by its depth, the exceptional choices, and the positions and choices of its nonnearest good children. Thus at most \(D^{O(1)}\exp(O(E'))\) prefixes are visited per coset, including dead ends. The actual enumeration uses rational pivots, targets, and physical incumbent. Normalization is only for the work proof.

The same argument lists all words within any specified rational squared cap at most \(C g_L\) of an arbitrary rational target for fixed \(C\), with constants depending on \(C\). A false candidate that passes the measured trace test obeys the same node bound. This covers a qualifying frame on either side of duality, with neither supplied. Earlier triangular search bounds price the individual pivots in a named basis. Here (2) controls their combined cost after the basis is recovered. [Triangular enumeration bounds](../../DUAL_TRIANGULAR_SHELL_COST.md)

## The tensor on canonical high-minimum ideals

For a unary unitary ideal \(I\bar I=R\) with coefficient metric, the ordinary Euclidean dual identifies with \(I\). Its ring-linear tensor module identifies with \(\operatorname{End}_R(I)=R\). Its normalized identity target is already integral on the original \(I\), and recovering it gives back the original metric. In written coordinates its full shortest tensor shell is \(\{\pm J^i G^{-1}:0\le i<n\}\). Applying any of these tensors to the metric covector of a word produces a signed rotation of that same word.

Each rational map linear over the maximal real subfield has form \(x\mapsto ax+b\bar x\), of squared Hilbert–Schmidt norm divided by \(n\) equal to \(q_0(a)+q_0(b)\). Taking its commutator with multiplication by \(\zeta\) gives \((\zeta-\bar\zeta)b\in I/\bar I=I^2\) whenever the map is integral. For \(b\ne0\) its cost is at least \(\mu(I^2)/4\) because \(|\sigma(\zeta-\bar\zeta)|\le2\) everywhere. Conversely a shortest \(b\in I^2\) gives the integral map \(x\mapsto b\bar x\) of cost \(\mu(I^2)\). The same lower bound holds for distance to the identity for \(b\ne0\). Squaring permutes the odd-order unitary class group. The high-minimum class estimate therefore applies to \(I\) and \(I^2\) simultaneously on a proportion tending to one. This prices the first nonscalar direction near the identity on this real-field restriction. An input-dependent center far from the identity requires a different argument.
