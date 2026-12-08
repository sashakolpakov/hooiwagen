# Polynomially weighted cyclic labels and shortest directions

Alexander Kolpakov

Every integer multiple of a shortest vector gives that vector by division by its integer content in a basis of the source. In higher marked rank a sample can be useful whenever its saturated field line contains a minimum. Consequently the probability of sampling the exact winning frequency alone does not measure this recovery procedure.

Let \(L\subseteq R^r\) be the integral coefficient module, \(D=rn\), \(d=[R^r:L]\), and \(F=sI+W\) the cyclic pencil. For each label \(k\bmod Q\), let \(x(k)=F[ku]_Q/Q\) be its physical representative. Sample nonzero labels with weight \(|p(x(k))|^2\), for any nonzero complex polynomial on physical coefficient space of total degree at most \(h\ge1\). This includes a polynomial in the even and odd half-scores, of physical degree at most twice its joint degree. Its coefficients may depend on the full input and modulus. [Cyclic reduction](SAME_RANK_CYCLIC_CUBE.md) · [Two half-scores](CYCLIC_CAYLEY_SPECTRAL_GAP.md)

Suppose \(s\ge4\sqrt D\|W\|_{\rm op}\) and \(s\ge32dh^2\). For a union of \(N\) linear subspaces of real dimension at most \(b\), its probability is at most
\[
     8N(1+2s\sqrt D)^b(16dh^2/s)^D .                           \tag{1}
\]
It has the same bound under the unit restriction with the roughness conditions below. For a fixed source and \(b<D\) this costs a factor \(s^{b-D}\). Polynomial description length suffices to make the bound small even at a prescribed large binary degree bound \(h\).

## A box on which the weight is large

The centered representatives are precisely \(L\cap P\) for \(P=F[-1/2,1/2]^D\), since \(Q\) is odd. There are no lattice points on the boundary. The parallelotope lies in \([-s,s]^D\) and contains \([-s/4,s/4]^D\) in its interior: writing \(\rho=\|W\|_{\rm op}/s\), we have \(\|F^{-1}z-z/s\|_\infty\le\rho\|z/s\|_2/(1-\rho)\) on the inner cube.

Take \(x_*\in P\) maximizing \(|p|\), with value \(M>0\). For each \(z\) in the inner cube the polynomial along the segment from \(x_*\) to \(z\) has supremum at most \(M\). The univariate Markov inequality on \([0,1]\) bounds its derivative by \(2h^2M\), also for complex coefficients by taking rotated real parts. Put \(\delta=1/(4h^2)\). On the translated cube \((1-\delta)x_*+\delta[-s/4,s/4]^D\) the weight amplitude is at least \(M/2\). The entire cube lies in the interior of \(P\), and its side is \(s/(8h^2)\).

Every side contains at least \(s/(16dh^2)\) elements of \(d\mathbb Z\). The product lies in \(d\mathbb Z^D\subset L\) and consists of distinct labels. Discarding the possible zero removes at most half. Each subspace in the numerator has at most \((1+2s\sqrt D)^b\) integer points in \(P\), by unit separation in a ball in that subspace. Bounding each of their amplitudes by \(M\) proves (1).

For unit-only sampling use the rough construction with its cap enlarged to include \(de_1\), whose label is then a unit. Along each first-coordinate progression in the translated grid box the labels have unit increment modulo \(Q\), meaning the increment is coprime to \(Q\). With \(L_1\ge s/(16dh^2)\) grid sites, the nonunit fraction is at most
\[
 \sum_{p\mid Q}(1/p+1/L_1)\le(\log_2 Q)(1/Y+1/L_1)
\]
if every prime divisor exceeds \(Y\). Requiring \(Y,L_1\ge 4\log_2 Q\) retains at least half. These conditions can be imposed in advance. Choose dyadic \(Y\) above the original index and endomorphism bounds, the exceptional determinant, and any prescribed minimum scale; start the pencil at scale at least \(Y^2\). Its progression and endomorphism are fixed before \(Y\); its search interval has width \(\exp(O_r(\log(2Y)\log\log(3Y)))\). Thus \(\log Q=O_r(D\log^2(2Y))\) over that interval once \(Y\) also exceeds the fixed pencil data. Increasing the binary exponent of \(Y\) meets the conditions and any target suppression in (1) for \(b<D\), at a polynomial bit cost in the data, \(\log h\), and requested suppression bits. [Unit guarantees and finite sieve interval](ROUGH_CYCLIC_CUBE_QUOTIENT.md)

## Primitive normalization and combinations

A first shell contains at most \(3^D\) words, by packing balls of half the minimum distance. The same count applies to the original source before coefficient reduction. Transport its winning directions into the coefficient chart using the known invertible field-linear map. Integer-gcd normalization can succeed only on one of those real lines, so (1) applies with \(N=3^D\), \(b=1\). Exact optimization on the saturated field line through a sample requires landing in one of the associated real \(n\)-planes, giving \(b=n\). This supplies decay for \(r\ge2\); in unary rank the field line contains the entire source.

More generally, draw \(m<r\) samples, with the polynomial for a draw allowed to depend on all previous outcomes. For any shortest word \(w\), if a previously sampled field span \(H\) misses \(w\), the next draw can make the enlarged span contain \(w\) only by falling in \(H+Kw\). At the \(j\)-th draw this has real dimension at most \(jn\). Apply (1) conditionally, then sum over the first successful step and the original shell. This gives \(m\) times the bound with \(b=mn,\ N=3^D\). For a bank of \(T\) draws allowing any subsequent choice of at most \(m\), a further factor \(\sum_{j=1}^m\binom Tj\) suffices by applying the same argument to each fixed subsequence. The conclusion allows an exact optimizer in every selected span. It concerns polynomially weighted sampling at these permissible large scales. Other amplitudes, preconditioning onto a narrower source region, and extracting directions outside the sampled spans require separate analysis.
