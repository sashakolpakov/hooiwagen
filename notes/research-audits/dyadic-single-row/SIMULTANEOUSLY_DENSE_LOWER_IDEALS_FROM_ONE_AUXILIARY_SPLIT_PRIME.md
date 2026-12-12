# Simultaneously dense lower ideals from one auxiliary split prime

Let \(m\ge2\) be dyadic, \(E=\mathbb Q(\zeta_{2m})\) and \(R=O_E\). The input is a list of \(t\le2^m\) nonzero fractional ideals \(D_i\), each with its own rational positive definite \(\zeta_{2m}\)-invariant Gram \(q_i\). Write \(g_i=\det(\operatorname{Gram}(D_i,q_i))^{1/m}\) and let \(\mu\) denote squared minimum. The list and its metrics may be chosen after reading the original lattice. There is one degree-one split prime ideal \(A\) such that, simultaneously,
\[
       \mu(A D_i,q_i)>c\,m\,g(A D_i,q_i)
                       =c\,m\,(NA)^{2/m}g_i .                 \tag{1}
\]
For every sufficiently large \(m\), one can take \(c=1/4096\) and \(X\le NA\le2X\), with \(X=(2m)^{2m}\). A fraction \(1-e^{-\Omega(m)}\) of the split sites in the progression below work even for the entire list. Deterministic search costs \(2^{O(m\log(2m))}\operatorname{poly}(\beta)\), and zero-error random search has expected cost \(2^{O(m)}\operatorname{poly}(\beta)\). Here \(\beta\) counts the written bases and Grams, and the polynomial exponents are absolute. For \(m=O(\log n)\) these are strict quasipolynomial and expected polynomial bounds in \(n,\beta\), respectively.

## Counting short vectors before imposing the new prime

Fix one entry \((D,q)\), put \(g=g(D,q)\), and use the Euclidean norm \(\sqrt q\). Minkowski's cube bound gives a vector of norm at most \(\sqrt{m g}\). Its first \(m\) rotations are independent by irreducibility and have the same norm. Rounding in this sublattice proves that \(D\) has covering radius at most \(m^{3/2}\sqrt g/2\). For \(v\in D\setminus\{0\}\) the ideal \(\mathfrak b=(v)D^{-1}\) is integral and satisfies
\[
                    N\mathfrak b\le\big(q(v)/g\big)^{m/2}.     \tag{2}
\]
Indeed the power basis is orthonormal in normalized coefficient trace. In any invariant metric with embedding weights \(\alpha\), the squared determinant scale is \((ND)^{2/m}\operatorname{GM}(\alpha)\), and the inequality follows by AM–GM. These facts apply to arbitrary fractional \(D\) and positive rational invariant Grams. [Arakelov metric and finite cofactor formula](../../ARAKELOV_GLOBAL_METRIC_PRICE.md)

Count all \(v\in D\) through \(q(v)\le c\,m\,(2X)^{2/m}g\). Their Voronoi cells have disjoint interiors, volume \(g^{m/2}\), and lie inside the enlarged ball obtained by adding the covering radius. Using \(\operatorname{vol}(B_2^m)\le(2\pi e/m)^{m/2}\) gives the upper bound
\[
   2X\left[\sqrt{2\pi e}
       \left(\sqrt c+\frac{m}{2(2X)^{1/m}}\right)\right]^m
       \le 2X\,8^{-m}
\]
for all sufficiently large \(m\). Each nonzero counted vector disqualifies at most one prime site \(A\) of norm in \([X,2X]\). Indeed \(v\in AD\) means \(A\mid\mathfrak b\) and (2) gives \(N\mathfrak b\le 2X(cm)^{m/2}<X^2\). Two different sites, including two above the same rational prime, would contribute norm at least \(X^2\). This argument allows arbitrary valuations of \(D\) at the selected site.

Take primes \(\ell\in[X,2X]\) with \(\ell\equiv1\bmod 2m\) and \(\ell\equiv2\bmod3\), a reduced class modulo \(6m\). Siegel–Walfisz gives \(\gg X/(m\log X)\) such primes for large \(m\), since \(6m\le(\log X)^2\). There are \(m\) sites per prime. Across all \(t\le2^m\) entries the number of bad sites is at most \(2X\,4^{-m}\); dividing by the site count proves the fraction claimed above. The argument uses a single trial ideal for all metrics and all inputs in the prescribed list. [Siegel–Walfisz theorem](https://kskedlaya.org/ant/chapter-11.html) · [Prior prime-divisibility sieve for short polynomials](../../LIVE_SPLIT_PRIME_TRELLIS.md) · [Class-density bounds for integral metrics](../../IDEAL_CLASS_MINIMUM.md)

## Finding the prime and using its packets

Primality testing is deterministic polynomial bit time. Since \(\ell\equiv1\bmod4\) and \(\ell\equiv2\bmod3\), quadratic reciprocity gives \((3/\ell)=-1\). Consequently \(u=3^{(\ell-1)/(2m)}\bmod\ell\) satisfies \(u^m=-1\) and has exact order \(2m\). Its \(m\) odd powers give all roots of \(Z^m+1\), and \(A=(\ell,\zeta_{2m}-u^{2j+1})\) gives the corresponding site. No factorization of \(\ell-1\) is needed. Compute each \(A D_i\) by ideal multiplication and HNF. Test (1) by exact ordinary \(m\)-dimensional SVP, comparing rational \(m\)-th powers with the rational Gram determinant. One trial takes \(2^{O(m)}\operatorname{poly}(\beta,\log X)\) bit operations, including the full list. All products have representation lengths polynomial in the written inputs and \(m,\log X\). [Deterministic primality testing](https://annals.math.princeton.edu/2004/160-2/p12) · [Micciancio–Voulgaris exact lattice algorithms](https://doi.org/10.1137/100811970)

Scanning the progression and its \(m\) sites gives the deterministic clock. Alternatively sample an integer uniformly from the interval progression, test primality and choose a uniformly random site for a prime. A trial succeeds with probability \(\gg 1/\log X\) for large \(m\), and the exact test certifies its output. For a uniform implementation without a threshold in the code, interleave successful-prime trials with the deterministic scan. If this finite interval is exhausted without a passing pair, take a prime in the same progression by continuing the scan and use the unconditional certificate \(\mu(AD_i,q_i)\ge g(AD_i,q_i)\) from (2). This fallback occurs only in finitely many degrees, independently of the inputs. It gives (1) in every degree with some smaller absolute \(c>0\), with unchanged asymptotic clocks. In the randomized version one deterministic site or progression candidate per random attempt suffices.

For example one can give \(D_i=P^{j_i}\) for any prescribed split prime \(P\), including \(j_i=0\), and use one weight or distinct weights. The height bound charges the written powers. At any returned lower lattice \(L=AD_i\), for fixed \(K>0\) a complete affine list through \(K m\,g(L,q_i)\) about any rational target costs \(2^{O_K(m)}\operatorname{poly}(\beta,\operatorname{bits}(\text{target}))\). Choose an integer \(h>2\sqrt{K/c}\). Two points in the same coset modulo \(hL\) are separated by more than twice the ball radius. One exact CVP in each of the \(h^m\) cosets, followed by the closed physical cap test, gives every answer, including ties. Using the measured \(\mu\) to choose \(h\) also handles the finite-degree fallback. This makes the common multiplier and its individual lower-ball readouts available for a prescribed list. A general upper ideal still needs a proof that its sought word lies in the packet model, or an independently priced way to decode its residual upper constraints. [Actual upper-kernel decoding and model recognition](DECODING_TO_THE_ACTUAL_IDEAL_KERNEL_AT_A_NEAR_LINEAR_NORMALIZED_MINIMUM.md)
