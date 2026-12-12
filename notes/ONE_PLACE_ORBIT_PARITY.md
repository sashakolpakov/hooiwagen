# One scalar theta bit suffices for dyadic SVP

Write \(R=\mathbb Z[\zeta_{2n}]\), with \(n\ge2\) a power of two. On an integral positive lattice \(M\) with the given scalar action, define
\[
 \Theta_M(t)=\sum_{x\in M}t^{q(x)},\qquad
 D(M,T)=\left(\frac{\#\{x\in M:q(x)\le T\}-1}{2n}\right)\bmod2 .
\]
Every nonzero orbit under \(\langle\zeta_{2n}\rangle\) has size \(2n\). Thus \(D\) is one bit of a scalar series, namely \([t^T](\Theta_M(t)-1)/(2n(1-t))\bmod2\), also for inputs with other isometries.

**Theorem.** At fixed ring rank \(r\), bounded-energy nonzero-vector decision for an arbitrary integral invariant metric has a one-sided randomized reduction to \(D\) for a single homogeneous split-prime check in the ordinary coefficient norm. Each trial makes one oracle call, has target rank \(4r+2\), and uses polynomial expected bit work. A polynomial number of trials suffices for constant success probability. The same conclusion holds with the quadratic-place LCD targets and their Gram-only LLL plane. A uniform quasipolynomial algorithm for the stated bit would therefore give numerical and search SVP for the original problem. [One split-prime check](SINGLE_SPLIT_SYNDROME_REDUCTION.md) · [Quadratic-place checks and the LLL plane](ONE_PLACE_LCD_SVP.md) · [Search from numerical minima](INVARIANT_SEARCH_TO_VALUE.md)

The scalar series here counts the entire ball through a binary cutoff. The exact-shell construction below instead queries one degree of the ordinary theta series on a lattice with several blockwise checks. The exact saturated embedding now compiles this blockwise lattice to one homogeneous equation at one split prime, preserving the coefficient at its known scaled degree. The prefix reduction can also use an oracle restricted to cutoffs close to the squared minimum. [Exact-grade compiler](EXACT_GRADE_ONE_CHECK.md) · [Near-minimum promise](NEAR_MINIMUM_ORBIT_PARITY.md) The one-sided error statements assume exact oracle answers; a bounded-error oracle can be amplified before composing the reductions.

## A split-prime affine bucket

First work in a coefficient module \(L\subset R^r\), with the standard squared norm \(q\) and integer cutoff \(B\ge1\). Let \(E=\{0\ne x\in L:q(x)\le B\}\), \(W=|E|\) and \(H=\lfloor\sqrt B\rfloor\). For powers of two \(K\) up to the first one exceeding \((2H+1)^{rn}\), try the following hash. If \(W>0\), at least one guess has \(W\le K<2W\).

Let \(s=2n\), \(L_0=n\log(2+2H\sqrt n)\), and choose an integer \(M\) at least a sufficiently large absolute multiple of \(1+sL_0\), and at least \(s^{C}\) for the fixed absolute exponent below. An integer upper estimate of the logarithm suffices. Draw a uniform prime \(p\equiv1\bmod s\) from \([X,2X]\), \(X=KM\), by rejection sampling. Choose any verified primitive \(s\)-th root \(\omega\) modulo \(p\). Draw \(h\) uniformly in \(\mathbb F_p^r\) and \(b\) independently in \(\mathbb F_p\). Set \(\phi(x)=\sum_i h_i x_i(\omega)\).

For distinct \(x,y\in E\), choose a nonzero coordinate \(f\) of \(x-y\). Parseval and AM–GM give \(\log|N(f)|\le L_0\), so at most \(L_0/\log X\) rational primes in the interval can make \(f(\omega)=0\). By the prime count below this is an \(O(sL_0/X)\) fraction of the admissible primes. At any other prime the difference is a nonzero evaluation vector, and the random row annihilates it with probability \(1/p\). In particular the probability of \(\phi(x)=\phi(y)\) is at most \(A/X\) for \(A=O(1+sL_0)\), even on a single \(K_n=\mathbb Q(\zeta_{2n})\)-line. Increase the fixed multiplier in \(M\) to ensure \(M\ge4A\).

Let \(Z_b=\#\{x\in E:\phi(x)=b\}\). Uniformity of \(b\) gives
\[
 \mathbb E Z_b\ge\frac W{2X},\qquad
 \mathbb E[Z_b(Z_b-1)]\le\frac{W(W-1)A}{X^2}.
\]
At a good guess, \(\Pr(Z_b=1)\ge\mathbb E[Z_b-Z_b(Z_b-1)]\ge W/(4X)>1/(8M)\). Thus the parity of \(Z_b\) certifies nonemptiness with inverse-polynomial probability. This argument only uses the finite population bound and applies to every cutoff. It is a Valiant–Vazirani isolation argument with a ring-linear evaluation. Earlier equivariant prefix hashes use pinned coordinates. Here the residue action makes the bucket expressible by an ordinary homogeneous lattice. [Valiant and Vazirani](https://ics.uci.edu/~vazirani/ValVaz.pdf) · [Equivariant prefix isolation](EQUIVARIANT_PREFIX_PARITY_ISOLATION.md)

**Prime count.** There are absolute \(c,C>0\) such that for powers of two \(s\ge4\) and \(X\ge s^C\), the interval \([X,2X]\) contains at least \(cX/(\varphi(s)\log X)\) primes that are one modulo \(s\). Apply Sachpazis's Theorem 1.1 to the von Mangoldt sum in this progression. The real nonprincipal character selected in that theorem comes from conductor \(4\) or \(8\). Indeed every unit congruent to one modulo eight is a square modulo \(s\), so every real character factors through the units modulo eight for \(s\ge8\). The twisted von Mangoldt sum is \(o(x)\) uniformly for these three fixed characters by the prime number theorem for fixed progressions. The relative error in the theorem, apart from this sum divided by \(x\), is \(O(\exp(-c_1\log x/\log(2s))+o(1))\), with absolute constants. Choose \(C\) large enough for relative error at most \(1/8\) at \(X\) and \(2X\), also absorbing the finitely many small arguments. Subtraction gives \(\gg X/\varphi(s)\) total von Mangoldt weight. The contribution of proper prime powers is \(O(\sqrt X\log^2 X)\) even without the congruence restriction and can be absorbed by taking \(C\ge 4\) large enough. Dividing by \(\log(2X)\) proves the bound. Exact prime testing of random progression elements consequently takes \(O(\log X)\) expected trials. Raising a random nonzero field element to \((p-1)/s\) and testing \(\omega^n=-1\) produces the root in two trials on average. All numerical parameters have polynomial bit size, and \(M=\operatorname{poly}(n,\log(2+B))\). [Sachpazis, Theorem 1.1](https://arxiv.org/pdf/2209.14538#page=2) · [Primality testing](https://annals.math.princeton.edu/2004/160-2/p12)

## Homogenization and cancellation

Use the two full modules
\[
   \Lambda_b=\{(x,u)\in L\oplus R:\phi(x)=b\,u(\omega)\},
      \qquad H_0=\{x\in L:\phi(x)=0\}.
\]
Their integral bases follow by taking kernels of the given modular rows. Give \(\Lambda_b\) the invariant squared norm \(q(x)+(B+1)q(u)\) and keep \(q\) on \(H_0\). Put \(T=2B+1\), and write \(N(M,T)=\#\{v\in M:q(v)\le T\}\). The only allowed \(u\) have squared norm zero or one. For \(u=0\) the contribution is \(N(H_0,T)\). For \(u=\zeta_{2n}^j\), the substitution \(x=\zeta_{2n}^j y\) leaves \(q(y)\le B\) and \(\phi(y)=b\). Thus
\[
         N(\Lambda_b,T)-N(H_0,T)=2n\big(Z_b+\mathbf 1_{b=0}\big). \tag{1}
\]
The zero correction is known. To remove the homogeneous background in one call, form \(M_b=\Lambda_b\perp H_0\). The scalar series of an orthogonal sum is the product of the two series. Writing each as \(1+2nA_i(t)\) gives
\[
       \frac{\Theta_{M_b}-1}{2n}\equiv A_1+A_2\pmod2 .
\]
Equivalently, each pair of nonzero coordinates in a fixed total-energy band occurs in a free orbit of size \((2n)^2\) under independent rotations. By (1),
\[
                    Z_b\bmod2=D(M_b,T)+\mathbf 1_{b=0}\pmod2.      \tag{2}
\]
The rank of \(M_b\) is \(2r+1\). An empty input gives zero corrected parity at every trial. A singleton bucket gives one. Repeating at every guess \(O(M\log(1/\delta))\) times bounds the false-negative probability by \(\delta\). There are \(O(rn\log(2H+1))\) guesses.

For an arbitrary input metric or for \(M_b\), the existing coefficient reduction transports the **whole ball** at a named integer cutoff \(T\). Choose its relative error \(\epsilon\le 1/[4(T+1)]\), clear denominators by \(d\), and query the coefficient lattice through \(\lfloor d^2(T+1/2)\rfloor\). The relative estimate separates all original integral squared norms at most \(T\) from those at least \(T+1\). The map is a linear bijection onto its image, including at infeasible cutoffs. The one-place construction gives a second bijection at its explicit cutoff, with the same scalar action and numerical rank doubled. To keep the optional LLL gap, choose its master cutoff to exceed both the desired coefficient cutoff and the required bound on a spanning basis. Its rounding error then separates every smaller pair of neighboring integral grades as well. Both changes add polynomially many bits. This proves the oracle reduction in (2). [Metric transport](COEFFICIENT_REDUCTION.md) · [Whole-ball bijection](SINGLE_SPLIT_SYNDROME_REDUCTION.md) · [LLL gap](ONE_PLACE_LCD_SVP.md#a-minimum-containing-sublattice-can-already-be-acquired-from-the-input)

## Why an exact Fourier gate can still be large on the acquired plane

Take as the source \(P=\{x\in R:x(\alpha)=0\bmod l\}\) with \(l\) an odd split prime. Let \(f\) be any shortest word, \(s_f=|\operatorname{supp}(f)|\). Among all \(2^{s_f}\) signings of the magnitudes of \(f\), two distinct ones with equal evaluation have half-difference in \(P\), because \(2\) is invertible modulo \(l\). Unless every nonzero coordinate changed, its squared norm is positive and strictly less than \(q(f)\). If every sign changed the signings are antipodal and the common evaluation must be zero. Consequently the set has exactly \(2^{s_f}-1\) distinct evaluations, including zero twice as a multiset. All signings have precisely the first source energy.

Consider a complex linear combination of additive characters of \(\mathbb F_l\) whose value at zero is nonzero and which vanishes on every foreign evaluation of this sign family. The function has at least \(2^{s_f}-2\) zeros. Prime-order Fourier uncertainty forces at least \(2^{s_f}-1\) distinct characters in the combination. The same conclusion applies to some summand of any nonnegative sum of squared absolute values of such combinations performing the gate: every summand must vanish at all the foreign residues and one must survive at zero. The frequencies may depend on the prime and the entire magnitude pattern. [Tao, Theorem 1.1](https://arxiv.org/abs/math/0308286)

For all but an exponentially small fraction of the split primes of size \(2^{n/4}\) in the standard native benchmark, every minimum has \(s_f\ge n/100\). These are legitimate sources of the one-place reduction with an LLL-recoverable graph. After the graph is projected back to its first coordinate, the rational graph points at all these signings satisfy the relaxed transported cutoff for \(q(f)\). Integrality of their second coordinate is exactly native membership. An exact additive-character gate in this projected representation therefore still needs exponentially many explicitly supported frequencies. This argument concerns pointwise exclusion. Aggregate trace identities, succinct products with large expanded Fourier support, and other coordinates can have different costs. [Support bound](BLIND_RATIONAL_CARRY_SEARCH.md) · [Earlier sign-cube collision observation](ROTATED_MASKS_ON_CONDUCTOR_LANES.md) · [Scalar tensor identities](NATIVE_TENSOR_CONTRACTION.md)

## Finite check

In \(\mathbb Z[\zeta_8]\), take the source \(x(2)=0\bmod17\). The squared minimum is 5 and has eight signed words. The standard-library replay checks (1) and (2) at **every** affine right side, by enumerating the underlying coefficient words, all possible anchors, and the convolution of the two exact energy histograms. At the auxiliary place \((73,10)\), the cutoffs \(4,5,8\) have \(0,8,24\) singleton buckets respectively. At \((17,8)\) and cutoff 12, there are 40 affordable source words, zero singleton buckets and eight odd buckets. At cutoff 20 all 17 right sides have mixed nonzero contributions to the direct sum, and each such contribution is divisible by 64. The separate packed replay tests whole-ball transport. [Orbit parity replay](../code/experiments/one_place_orbit_parity.py) · [Packed replay](../code/experiments/single_split_syndrome.gp)

## One specified degree of the ordinary theta series

**Exact-shell theorem.** First apply the metric and split-prime reductions to the original rank-\(r\) decision instance and its cutoff. This gives a coefficient lattice \(L\subset R^h\), \(h=2r\), specified by one homogeneous check \(\kappa(x)=0\) at a degree-one place \((p_0,\alpha)\), with the transported integer cutoff \(T\). At every trial the original decision reduces to either of the following observables.

- The XOR of two raw affine shell parities at degree \(T\). Each uses ordinary coefficient energy and one geometric-progression row modulo the squarefree semiprime \(p_0p\).
- One bit of one ordinary scalar theta coefficient, namely \(([t^G]\Theta_{\mathcal M})/(2n)\bmod2\) at an explicit \(G>0\). Here \(\mathcal M\) has ring rank \(4r+10\), an explicit squared scale on two anchor tracks, at most two blockwise rows at the original place, and at most four at a second place.

In both cases the conductor stays fixed, polynomially many randomized trials suffice, and every query parameter has polynomial bit length. For \(n\ge4\) the homogeneous rank can be decreased to \(4r+6\).

**Pad before isolating.** Take \(k=2\), or \(k=1\) when \(n\ge4\), so \(kn\ge4\). Form the finite set
\[
        E_T=\{(x,z)\in L\oplus R^k:x\ne0,\ q(x)+q(z)=T\}.
\]
This is nonempty exactly when \(L\) has a nonzero word through \(T\). Every slack \(T-q(x)\) is a sum of four integer squares, which fit in four fixed padding positions. The isolation argument counts **pairs**, including all representations of each slack. Use the affine hash above on all \(h+k\) tracks, with coefficient height \(\lfloor\sqrt T\rfloor\) and population bound \((2\lfloor\sqrt T\rfloor+1)^{(h+k)n}\). Exclude \(p_0\) when drawing the auxiliary prime \(p\); deleting one prime changes the uniform density and collision bounds by at most a constant after enlarging the fixed lower threshold. Denote the hash by \(\phi(x,z)\), its evaluation root by \(\omega\), and the bucket size on \(E_T\) by \(Z_b\). This keeps the inverse-polynomial singleton probability even when individual slacks have many representations. [Lagrange's four-square theorem](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/descent.pdf#page=14)

**Two affine queries.** Count all \((x,z)\) at degree \(T\) satisfying \(\kappa(x)=0\) and \(\phi(x,z)=b\), then subtract the count for \(x=0\). Modulo two this is XOR and gives \(Z_b\bmod2\). For the first count choose \(\Omega\bmod p_0p\) with residues \((\alpha,\omega)\), so \(\Omega^n=-1\) and \(\Omega\) has order \(2n\). Combine each track multiplier by CRT, assigning zero old-place weights to the padding, and use the right side with residues \((0,b)\). Evaluation of this single row at \(\Omega\) imposes both original constraints. For the padding-only query retain just the padding tracks and the same right side and CRT multipliers. Thus the two ordinary Euclidean affine shells have respective ring dimensions \(h+k\) and \(k\). Both primes are known.

**One homogeneous coefficient.** Write \(Y=L\oplus R^k\), \(P=R^k\), and restrict \(\phi\) on \(P\) by setting \(x=0\). Take \(a=\lfloor\sqrt T\rfloor+1\) and \(G=a^2+T\). For \(S=Y,P\) use
\[
 \Lambda_b(S)=\{(y,u)\in S\oplus R:\phi(y)=b\,u(\omega)\},\qquad
 H(S)=\{y\in S:\phi(y)=0\}.
\]
Give the anchor \(u\) squared cost \(a^2q(u)\); all other tracks have ordinary coefficient energy. On the exact shell at \(G\), \(q(u)\le1\) since \(G<2a^2\). The \(u=0\) contribution is exactly \([t^G]\Theta_{H(S)}\). Each monomial \(u\) gives a copy of the affine count on \(S\) at degree \(T\), by rotating \(y\) by \(u^{-1}\). Consequently
\[
  2n Z_b=[t^G]\big(\Theta_{\Lambda_b(Y)}-\Theta_{H(Y)}
                     -\Theta_{\Lambda_b(P)}+\Theta_{H(P)}\big).        \tag{3}
\]
The last two terms remove all \(x=0\) padding, including the origin if \(T=0\). Form the orthogonal sum \(\mathcal M\) of the four displayed lattices. Every nonconstant coefficient in each factor is divisible by \(2n\). In the product of the four theta series, terms using positive grades from two or more factors are divisible by \((2n)^2\). Since \(G>0\), (3) therefore gives
\[
                  \frac{[t^G]\Theta_{\mathcal M}}{2n}
                      \equiv Z_b\pmod2 .
\]
The four ranks are \(h+k+1,h+k,k+1,k\), summing to \(4r+4k+2\). The first two factors each retain one original and one auxiliary row; the last two use only an auxiliary row. These act on disjoint blocks. Alternatively query their four individual coefficient bits and XOR them, with at most two checks per query. The anchor scale is the square of a binary integer; ordinary coefficients could represent its norm by replacing \(u\) with a track constrained to lie in \(aR\).

This argument uses one-place packing **before** fixing the padded energy. Reapplying the rounded packing afterward can separate words on the same shell, as exhibited in the packed replay. It therefore gives one blockwise homogeneous coefficient, or the two affine semiprime coefficients above. To obtain a single exact coefficient in an unweighted one-prime kernel, apply the exact-grade compiler to the blockwise lattice at the padded degree. Computing that coefficient is still open. [Exact-grade proof](EXACT_GRADE_ONE_CHECK.md)

**Independent check.** The source has two Gaussian tracks and row weights \((1,3)\) at \((17,4)\). The replay tests every auxiliary right side, enumerates the two affine semiprime shells directly on the ambient integer coordinates, and compares their parity difference with the exact coefficient in the product of four separately computed theta polynomials. At \(T=1\) there are four padding-only buckets and no true words. At \(T=3\), prime 37 gives four singleton buckets. At \(T=6\) there are 12 nonzero source words and 136 padded pairs. All buckets at 37 have even cardinality for the displayed hash, while the hash at 101 gives 24 singleton buckets and 40 odd buckets. At both primes mixed terms occur at every right side at \(G=15\); each total is divisible by \(16=(2n)^2\). [Exact-shell and CRT replay](../code/experiments/one_place_exact_shell.py)
