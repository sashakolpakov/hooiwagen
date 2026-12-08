# The largest conjugate of a positive sum of primitive cosines

Alexander Kolpakov

For a squarefree odd integer \(Q\) and a written list \(u_1,\ldots,u_N\) of units modulo \(Q\), define
\[
 \lambda(k)=\frac1N\sum_{j=1}^{N}\cos(2\pi k u_j/Q),\qquad
 \lambda^\times=\max_{k\in(\mathbb Z/Q)^\times}\lambda(k).
\]
The numbers in this maximum are precisely the Galois conjugates of \(\lambda(1)\), with possible repetitions. Approximating \(\lambda^\times\) to the inverse-polynomial accuracy specified below is NP-hard, even when the prime factorization of \(Q\) is supplied and every prime factor exceeds \(4N\). Each summand has weight one and the list may contain repetitions. On the very same instances the second-largest eigenvalue of the normalized undirected cyclic Cayley multigraph with steps \(\pm u_j\) has a simple exact formula.

## A cut encoded by nonzero residues

Take a simple graph on \(m\ge2\) vertices with \(\ell\ge1\) edges. Write \(M=200(\ell+1)\) and \(D_*=200m(\ell M+1)+\ell M\). Choose \(m\) distinct primes \(p_i\in[P,2P]\), with \(P\ge64(D_*+m+1)\) polynomial in the graph size. Start with the indicated bound and double until the interval contains enough primes. The ordinary prime number theorem gives a polynomial stopping bound, and sieving the intervals takes deterministic polynomial time. The reduction uses the NP-completeness of unweighted Max Cut. [Garey, Johnson and Stockmeyer](https://doi.org/10.1016/0304-3975%2876%2990059-1)

Let \(a_i=2\pi/p_i\), \(s_i=\sin a_i\), \(c_i=\cos a_i\). We have \(2/P\le s_i\le2\pi/P\). For each edge choose a positive integer \(h_{ij}\) within one of \(M/(P^2s_i s_j)\). These integers are at most \(M\). It suffices to approximate the displayed real number to \(1/4\) and round. Set \(H=\sum h_{ij}\), \(W=200(H+1)\), \(D=mW+H\le D_*\). By the Chinese remainder theorem the residues \(k_i=k\bmod p_i\) vary independently, and for unit \(k\) every one is nonzero. Write \(x_i=a_i k_i\) and
\[
 S(k)=W\sum_i\cos x_i+\sum_{\{i,j\}}h_{ij}\cos(x_i+x_j).
\]
Every maximizer among the units has \(k_i=\epsilon_i\in\{1,-1\}\) at every vertex. Indeed an offending coordinate loses at least \(W(\cos a_i-\cos 2a_i)\ge6W/P^2\) from the maximum unary score. On any sign assignment the entire edge score loses at most \(8\pi^2H/P^2<80H/P^2\) from \(H\). The chosen \(W\) makes even one offending coordinate too expensive.

Put \(C=W\sum_i c_i+\sum_{\{i,j\}}h_{ij}c_ic_j\). Since \(|h_{ij}s_i s_j-M/P^2|<40/P^2\), a sign assignment with cut size \(b\) satisfies
\[
 \left|S(\epsilon)-C-\frac{M}{P^2}(2b-\ell)\right|
 \le\frac{40\ell}{P^2}.
\]
The intervals for consecutive cut sizes are disjoint and ordered. In particular the maximum \(S_*\) over units lies in the interval corresponding to the maximum cut size.

## Making each summand primitive

Choose a further prime \(256PD<p_0<512PD\) by ordinary prime search and put \(Q=p_0\prod_i p_i\). With \(k_0=k\bmod p_0\), let \(\theta=2\sum_i x_i+2\pi k_0/p_0\). Replace each occurrence of \(\cos f\) among the \(D\) unweighted terms in \(S\) by
\[
 2\cos\theta+\cos(\theta+f)+\cos(\theta-f)=2(1+\cos f)\cos\theta .
\]
The resulting sum is \(S'=2(D+S)\cos\theta\) with \(N=4D\) terms. To write each exponent \(u\bmod Q\), replace \(x_i\) by \(Q/p_i\) and \(2\pi k_0/p_0\) by \(Q/p_0\) in its linear form. Its coefficient at each old prime is \(1,2\) or \(3\), and its coefficient at \(p_0\) is one. Thus \(u\) is a unit and every prime divisor of \(Q\) exceeds \(4N\).

For fixed old unit residues, a nonzero \(k_0\) brings \(\theta\) within \(2\pi/p_0\) of zero modulo \(2\pi\). The loss from setting \(\cos\theta=1\) is uniformly at most \(8\pi^2D/p_0^2<1/P^2\). Since \(D+S\ge0\),
\[
 2(D+S_*)-1/P^2\le N\lambda^\times\le2(D+S_*).
\]
Given an approximation \(\widetilde\lambda\) of error at most \(1/(8DP^2)\), compute \(C\) to \(1/P^2\) and take the nearest integer to
\[
 \frac12\left(\ell+\frac{P^2}{M}(2D\widetilde\lambda-D-C)\right).
\]
This integer gives the maximum cut size by the previous bounds, since \(40\ell+2<M\). Equivalently, a comparison at a rational approximation to the midpoint between consecutive cut intervals gives a gap decision reduction. All primes and multiplicities are polynomial in the graph size, \(\log Q=O(m\log(PD))\), and the required trigonometric constants can be computed to the stated precision in polynomial bit time. A maximizing unit returned as a witness also gives the value by direct evaluation.

## What the full Cayley spectrum gives

When some old \(k_i\ne0\), its unary term costs \(W(1-\cos x_i)\ge2W/P^2\). The other deficits are nonnegative, so \(S'\le4D-4W/P^2\). When all old \(k_i=0\), the normalized score is exactly \(\cos(2\pi k_0/p_0)\). Since \(1-\cos(2\pi/p_0)\le2\pi^2/p_0^2<W/(DP^2)\), the second-largest eigenvalue over the whole group is **exactly \(\cos(2\pi/p_0)\)**. It is attained only at the two nonzero frequencies with all old residues zero and \(k_0=\pm1\).

There is also an independent obstruction to a dyadic marking of this step list. Its signed reduction modulo \(p_0\) is supported on the two points \(\pm(Q/p_0)\). A union of signed geometric progressions with common multiplier \(\xi\) satisfying \(\xi^n=-1\bmod Q\), for dyadic \(n\ge2\), contains the full orbit of every primitive step. The order of \(\xi\bmod p_0\) is \(2n\), so each such orbit gives at least four distinct residues there. The modulus roughness and the primitivity of every step therefore coexist here with a trivial unrestricted peak and the absence of the required marking. Hardness on the structured outputs of the same-rank lattice reduction remains open. [Cyclic lattice reduction](SAME_RANK_CYCLIC_CUBE.md) · [Spectral-gap transfer](CYCLIC_CAYLEY_SPECTRAL_GAP.md)

Plaisted previously established hardness results for sparse-polynomial root and divisibility questions using cyclotomic encodings. The calculation above concerns the largest conjugate of a specified positive multiset and includes its additive accuracy and its unrestricted-frequency behavior. [Plaisted, *New NP-hard and NP-complete polynomial and integer divisibility problems*](https://doi.org/10.1016/0304-3975%2884%2990130-0)
