# Gaussian mass on native subgroups and their affine classes

Write \(\rho_s(x)=\exp(-\pi\|x\|^2/s^2)\). All norms below use the stated physical metric. A native Gaussian on a lattice or affine class has mass proportional to \(\rho_s\) on that set. [Discrete Gaussian sampling and dyadic combining](https://arxiv.org/abs/1412.7994)

## Inferring a preserving subgroup without seeing a shortest word

For every subgroup \(S\) of an integral lattice \(L\) and any vector \(f\), pairing \(x,-x\in S\) gives
\[
             \rho_s(S+f)\ge e^{-\pi\|f\|^2/s^2}\rho_s(S).
\]
Suppose a sample from \(D_{L,s}\) is available at cost \(T\). If a single word through squared cap \(B\) is missing from \(S\), the class above is disjoint from \(S\). Hence
\[
       \Pr[X\notin S]\ge (1+e^{\pi B/s^2})^{-1}.                   \tag{1}
\]
Initialize \(S\) to contain \(aL\) for a chosen integer \(a\ge2\). On drawing an outside word, adjoin it and any desired integral symmetry images, and restart the test with the enlarged subgroup. There are at most \(N=\lceil\log_2[L:aL]\rceil\) strict enlargements. On a run of \(\lceil(1+e^{\pi B/s^2})\log((N+1)/\delta)\rceil\) consecutive inside samples, accept the current \(S\). Except with probability \(\delta\), it then contains *every* affordable word. At each stage that omitted any such word (1) bounds the probability of its false acceptance, conditionally on the past. A proper accepted subgroup gives its HNF and an integral cut, even if no sampled vector attained the threshold. The full group is a possible outcome. The timing includes \(T\) for every sample. A sampler within total variation \(\varepsilon\) replaces the lower bound in (1) by its positive part after subtracting \(\varepsilon\).

The same idea prices an affine menu before any target is named. Let \(S'\subseteq S\), let \(C=c+S\), and set \(a=\operatorname{pr}_{(\operatorname{span} S)^\perp}c\). For every \(f\in C\) of squared norm at most \(B\),
\[
 \Pr_{X\sim D_{C,s}}[X\in f+S']
 \ \ge\ e^{-\pi(B-\|a\|^2)/s^2}\,\rho_s(S')/\rho_s(S).             \tag{2}
\]
Indeed translate the entire affine space by \(-a\). The common Gaussian factor cancels in the probability. Apply the first inequality to \(f-a\) for the numerator. The shifted theta sum in the denominator is at most its centered value by Poisson summation and the nonnegative Fourier transform of a Gaussian. The ratio in (2) can be estimated by counting membership on *homogeneous* samples in the current direction lattice; the bound then applies to all affine classes with that direction. At most the reciprocal of (2) distinct classes in \(C/S'\) can contain an affordable word. Independent proposals collect all such classes with high confidence at the usual coupon bound, whether or not the other classes are affordable. Along a depth-\(h\) chain, drawing one class per level preserves any fixed affordable target with probability at least the product of its valid bounds. The cost includes the affine sampler at each reached class. At a common scale, homogeneous mass ratios telescope; if the chain ends at zero direction, a uniform bound on those ratios already bounds the centered partition function.

## Centered Gaussian sampling misses the native first shell on most hard split primes

Consider the degree-\(n\) power basis and split primes \(2^{n/4}\le p<2^{n/4+1}\), with \(P=(p,X-\omega)\) for a root of order \(2n\). Write \(b=\mu(P)\) for the squared minimum. Uniformly in this range \(b\le b_{\max}=(1/14+o(1))n\) by the ternary bucket estimate. The number of split primes is \(2^{(1/4-o(1))n}\). Every bounded nonzero word through this cap has nonzero integer field norm, of absolute value at most \(n^{n/2}\), so it charges only \(O(\log n)\) of these primes across *all* possible primitive roots. [Native cap estimate](NATIVE_SOURCE_LIFTING.md#selecting-full-coordinates-of-a-winning-parameter) · [Split-prime count and positive linear lower cap](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

Fix an index budget \(I_n=2^{o(n)}\). Allow every full-rank sublattice \(S\subseteq P\) of index at most \(I_n\), and every scalar Gaussian width. For \(g=(pI_n)^{1/n}\), Poisson summation and the zero term give \(\rho_s(S)\ge\max(1,(s/g)^n)\). Every nonzero \(z\in S\) has squared length at least \(b\). For all sufficiently large \(n\), \(2\pi b<n g^2\); consequently
\[
             \sup_{S,s,z\ne0}\Pr_{D_{S,s}}[z]
                         \le e^{-\pi b/g^2}.                         \tag{3}
\]
Up to \(g\) the point-weight envelope increases with the scale. Above \(g\), the derivative of \(-\pi b/s^2-n\log(s/g)\) is negative. Write \(M\) for the number of shortest words of the given \(P\). For a fixed \(p\), the supremum over roots of \(M e^{-\pi b/g^2}\) is bounded by the sum of \(e^{-\pi q(f)/g^2}\) over all nonzero words through the cap whose field norm is divisible by \(p\). As \(g^2\le\sqrt2(1+o(1))\), summing this upper bound over the hard primes costs at most
\[
 O(\log n)\left(\sum_{j\in\mathbb Z}26^{-j^2}\right)^n
           \left(26e^{-\pi/\sqrt2+o(1)}\right)^{b_{\max}}
               \le 2^{(.215+o(1))n}.
\]
The series is below \(1+2/26+2\cdot26^{-4}/(1-26^{-5})\); this gives the stated exponent by direct substitution. Markov's inequality proves that except for a fraction \(2^{-\Omega(n)}\) of the primes, simultaneously for all chosen roots and all sublattices and scales in (3), the total probability of the shortest shell is at most \(2^{-.01n}\). This grants perfect native Gaussian samples and prior knowledge that a chosen sublattice preserves the minimum.

The estimate also applies to pairing actual native draws. For any fixed value of a first draw \(X\), at most \(M\) distinct nonzero values of \(Y\) make \(X-Y\) a minimum. When \(Y=0\), the first draw must itself be a minimum. Thus one difference has shortest-word probability at most twice the shell envelope \(M e^{-\pi b/g^2}\), also if the parameters of the second fresh draw depend on \(X\). The same proof covers \((X\pm Y)/2\), charging nonintegral outcomes as failures, and written linear combinations with invertible scalar coefficients. For a fixed combination of \(k\) draws, decompose according to the last nonzero draw. Given the earlier draws, there are at most \(M\) candidate nonzero values for that draw. Ignoring requirements on the later zero draws gives the factor \(k\). One may search a quasipolynomial bank of these combinations or all pairs of a quasipolynomial stream. Sampling *conditional* on an exceptionally rare joint address, or fitting a new transform to the observed values outside a bounded family, requires a separate price. Modern Gaussian sieves generate much larger populations and track their correlations. [Gaussian difference dynamics](https://arxiv.org/abs/2611.04336)

Small sampling-center changes are covered as well. For any real center \(c\), the denominator is at least \(e^{-\pi\|c\|^2/s^2}\rho_s(S)\) by symmetry. If \(\|c\|\le .003\sqrt n\) and \(b>n/64\), every nonzero point has effective squared cost \(q(z)-2\langle c,z\rangle\ge b-2\sqrt b\|c\|>0\). Use this last expression in (3). It changes the weighted-sum exponent by at most \((2\pi\cdot .003)/(\sqrt{28}\log 2)+o(1)<.006\). The positive linear lower bound excludes an exponentially small exceptional fraction of the same hard primes. These conclusions concern ambient-center displacement; conditioning a Gaussian on a rare nonzero lattice coset can have a very different normalization.

## Fixed nonzero parity windows

For any nonzero shortest word \(f\) of the full lattice \(L\), \(f\notin 2L\) since otherwise \(f/2\in L\). Take \(T=J-1\) on \(L/2L\). It is nilpotent because \(X^n+1=(X-1)^n\) in characteristic two. Choose linear functionals whose restrictions form a dual basis on \(\ker T\), using binary elimination. Each nonzero cyclic submodule contains a nonzero vector \(T^j f\in\ker T\), which is a linear combination of rotations of \(f\). Some chosen functional is therefore odd on a rotation of \(f\). In fixed cyclotomic rank \(r\) the socle has dimension \(r\), by freeness of the localized lattice over the dyadic discrete valuation ring. In the native coefficient instance it suffices to choose one physical coefficient and take its odd coset.

On each such odd class one can specify a normalized distribution highly concentrated on its class minima. Clear the rational quadratic form's denominators so that every squared energy lies in \(\gamma\mathbb Z\), with input-computable \(\gamma>0\). Let \(D=\operatorname{rank}_{\mathbb Z} L\). If an odd class contains a global minimum of energy \(b\), then \(b\ge\gamma\) and the number of its words with energy \(b+j\gamma\) is at most \((1+2\sqrt{1+j})^D\le 3^D(1+j)^{D/2}\) by packing open balls of radius \(\sqrt b/2\). At \(\pi\gamma/s^2\ge5D+10\), the sum over \(j\ge1\) of these bounds times \(e^{-\pi j\gamma/s^2}\) is less than \(.01\). A Gaussian on a winning odd class at this scale thus hits the global shell with probability above \(.99\). This separates selection of an affine window, which the input already supplies, from sampling at this temperature. Rejection from a centered native source is subject to the preceding bound.

## A computable success lower bound for a native affine sampler

On an arbitrary named affine class \(C=t+S\), use an ordered integral basis of its direction. Let \(l_i\) be the Gram–Schmidt lengths and let
\(c_i(z_{>i})\) denote the conditional center of the integer coefficient at row \(i\). Subtract the common perpendicular component \(a\) from \(C\). Then the squared norm is \(\|a\|^2+\sum_i l_i^2(z_i-c_i(z_{>i}))^2\). For a rational input form, \(l_i^2\) and every coefficient of the affine function \(c_i\) are rational with polynomial bit length. Modulo one, the reachable centers for each row form a single coset of a cyclic subgroup. Its distance \(\delta_i\in[0,1/2]\) to zero is obtained by taking a gcd after clearing denominators; no center list is needed.

For any \(\beta>0\), sample backwards from the one-dimensional conditional Gaussian proportional to \(\exp[-\beta l_i^2(z_i-c_i)^2]\). The entire sampled point belongs to \(C\). Write \(\Theta_i(c)=\sum_{z\in\mathbb Z}\exp[-\beta l_i^2(z-c)^2]\). Then \(\Theta_i(c_i)\le\Theta_i(\delta_i)\): the Poisson expansion is a positive constant times a Jacobi theta function whose product factors are increasing in \(\cos(2\pi c)\). [Jacobi product formula](https://dlmf.nist.gov/20.5.E3)

If \(C\) contains a word of squared length at most \(B\), its probability under these proposals is at least
\[
 e^{-\beta(B-L_C)}
 \prod_i \big[e^{\beta l_i^2\delta_i^2}\Theta_i(\delta_i)\big]^{-1},
 \qquad
 L_C=\|a\|^2+\sum_i l_i^2\delta_i^2.                                 \tag{4}
\]
This follows by multiplying the actual conditional probabilities along that word's coefficient path. The lower bound depends only on the input basis, affine class, cap and chosen temperature. For large \(\beta l_i^2\) evaluate the shifted one-dimensional sum after factoring out its nearest term. For small \(\beta l_i^2\) use its Poisson expansion. Gaussian tails give polynomial bit precision for the desired inverse-polynomial or inverse-quasipolynomial success bounds. One-dimensional proposals can be generated to total variation error below the required success margin, charging that precision in each row.

At \(B=L_C\) there is a simple exact version. Choose a nearest integer in each row, tossing a fair coin at ties. Every point attaining the cap realizes its smallest possible square at each row. Conditional on following one such point so far, its next choice is forced unless \(\delta_i=1/2\). With \(k\) such rows a single pass hits an affordable point with probability at least \(2^{-k}\). If \(B<L_C\), the class is empty through the cap. For larger slack the finite-temperature expression (4) measures the available guarantee. The Gaussian-on-the-class success claim in the preceding section does not itself bound (4) on all inputs.
