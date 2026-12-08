# One rank-two query from a planted block floor

Alexander Kolpakov

An unknown maximum independent set can be tested at several bit depths of one planted word in a single Euclidean shortest-vector instance. A witness at a later depth agrees exactly with the plant at every earlier depth. A quadratic score that vanishes at the plant makes this agreement usable. All depths share their syndrome, lattice and two physical tracks.

**Theorem.** Under the fixed-margin prime hypothesis of the uniform planted reduction, Independent Set has a uniform randomized polynomial-time many-one reduction to one scalar graph of ring rank two. Its modulus equals its dyadic degree \(N\), its multiplier is one modulo two, and its metric is the ordinary coefficient norm. For sufficiently large inputs each decision is preserved with probability at least \(9/10\). Under the shrinking-margin prime hypothesis the same conclusion holds with quasipolynomial preprocessing and output size. In both cases \(N=n^{O(1)}\) in terms of the chosen arithmetic degree \(n\), with an absolute exponent in the shrinking-margin case. The hypotheses concern the supply of primes \(p\equiv\pm1\bmod 2n\) below the respective golden-ratio bounds. [Fixed-margin hypothesis and reduction](UNIFORM_PLANTED_BLOCK_FLOOR.md) · [Critical-window hypothesis and reduction](UNIFORM_PLANTED_CRITICAL_WINDOW.md)

## Many usable depths on one plant

Let \(s\) be the number of vertices and \(1\le k_0\le s\) the independent-set threshold. Use \(d\) Sidon blocks in degree \(n=2^J\), with block period \(Q\) and \(H=n/Q=2^L\). A planted signed floor word has independent uniform signs \(\sigma_i\) and fine indices \(0\le k_i<H\). Given its odd-moment syndrome \(b\), it is uniform on the signed floor fiber \(\mathcal F_b\). For a protected \(b\), the nonzero integral words through base grade \(h=d+a\) are exactly the root-tag rotations of normalized words in this fiber. [Floor and tag proof](SHATTERED_PLANTED_BLOCK_FLOOR.md#a-large-fiber-with-no-competing-tag)

There are \((2H)^d\) plants and at most \(p^l\) syndromes. The probability of landing in a fiber smaller than \((2H)^d/(1000p^l)\) is at most \(1/1000\), by summing its size over syndromes. At fixed margin the ratio \((2H)^d/p^l\) is at least \(2^{c_\epsilon dJ}\), and the probability of an unprotected syndrome tends to zero. In the critical window the corresponding lower bound is \(2^{c w dJ}\), where \(w=M\lceil\log_2(s+2)\rceil/J\), and the unprotected probability is at most \(2^{-c w dJ}\), for an absolute \(c>0\). Thus outside probability \(1/1000+o(1)\) the syndrome is protected and
\[
                  \log_2|\mathcal F_b|\ \ge 16\gamma d m,\qquad m=L-1.
\]
Take \(\gamma\le1/128\) to be a sufficiently small fixed positive number at fixed margin. In the critical window take a sufficiently small absolute multiple of \(w\). Here \(m\gamma\to\infty\). Indeed \(L=J-\log_2 Q\) in the original arithmetic degree. Since \(Q=O(d^2)\) and that degree is chosen with \(\log_2 Q\le J/2\), we have \(L\ge J/2\) before compiling the scalar graph. These parameters are chosen from the public size bounds. [Finite planted estimates](UNIFORM_PLANTED_CRITICAL_WINDOW.md#margins-in-the-planted-law)

Fix such a fiber. Reveal the signs and top bits at every site, then the \(d\)-bit vectors \(u_j\) of the fine indices at depths \(j=0,\ldots,m-1\), lowest first. For a realized prefix let \(\pi_j\) be the conditional law of \(u_j\). The numbers \(I_j=-\log_2\pi_j(u_j)\) and the initial sign-and-top contribution add to \(\log_2|\mathcal F_b|\), since the complete word is uniform. The initial contribution exceeds \(3d\) with probability at most \(2^{-d}\), since it takes at most \(2^{2d}\) outcomes. At every later node \(I_j>2d\) has conditional probability at most \(2^{-d}\). Except with probability \((m+1)2^{-d}\), at least \(6\gamma m\) depths have \(I_j\ge\gamma d\). Indeed, if \(D_0\) depths satisfy this last inequality, total information is at most \(3d+2dD_0+\gamma dm\).

At a given prefix call atoms of \(\pi_j\) of mass at most \(2^{-\gamma d}\) light, and let \(a_j\) be their total mass. Put \(\tau=\gamma/1000\). The probability of a light draw at a depth with \(a_j<\tau\) is at most \(\tau\). By Markov's inequality, outside probability \(1/1000\), this discards at most \(\gamma m\) depths of the plant. Where \(a_j\ge\tau\), the law conditioned on the light atoms has maximum mass at most \(2^{-\kappa d}\), with \(\kappa=\gamma/2\), for sufficiently large inputs.

Fix a maximum-set indicator \(z\) of this graph, and put \(z'=(z,1)\). Use independent binary matrices \(A_j\) of size \(r\times d\), \(r=s+1\), acting over the integers. Conditional on the prefix and on a light draw where \(a_j\ge\tau\), the integer smoothing theorem bounds the probability, over this draw and \(A_j\), that \(A_ju_j+z'\) misses the image of the light support. An upper bound is
\[
 r\left[(d+1)^{r-1}2^{-\kappa d/2}
   +C\sqrt d\,2^{-\kappa d/8}
   +C\kappa^{-3/2}d^{-1/4}\right].
\]
This follows by conditioning on the other integer row outputs and estimating one random row's squared Fourier difference under translation by one. Every support point has a physical completion in the same fiber with the same prefix. [Integer shift theorem](UNIFORM_PLANTED_BLOCK_FLOOR.md#integer-smoothing-with-a-binary-matrix) · [Uniform constants](UNIFORM_PLANTED_CRITICAL_WINDOW.md#paying-for-entropy-and-the-integer-projection)

Make the displayed bound at most \(\gamma/1000\). At fixed margin it suffices to increase the constant in \(d\ge C_\epsilon(s+2)^4\). At shrinking margin the existing \(d\asymp(s+2)^5\) suffices since \(1/\gamma\) is bounded by a fixed power of \(\log(s+2)\). Markov's inequality over the plant and an entire independent bank of matrices loses at most another \(\gamma m\) depths outside probability \(1/1000\). Consequently, except with probability \(3/1000+o(1)\) including the initial syndrome, at least \(4\gamma m\) depths admit a word with the plant's context and integer matrix output larger by \(z'\).

Select a uniform subset of \(K=\min\{m,\lceil 2/\gamma\rceil\}\) depths, independently of the plant and matrix bank, and sort it in increasing order. Conditional on the preceding conclusion, the chance to miss every successful depth is zero when \(K=m\) and otherwise at most \((1-4\gamma)^K\le e^{-8}<1/1000\). Only the matrices for the selected distinct depths need be generated. Preassigning all of them in the proof justifies using the same plant without assuming independence of the success indicators. Uniform sampling without replacement allows exact rejection with a polynomial time limit and negligible abort probability. One may replace \(2/\gamma\) by a larger explicit rational bound of the same order when choosing the integer \(K\).

## A quadratic score with zero baseline

At a selected depth \(j\), the context pins the signs, top bits and all bits below \(j\) to those of the plant. On that slice write \(u\) for the candidate bit vector and \(u_{*,j}\) for the plant's. Put \((v,t)=A_j(u-u_{*,j})\in\mathbb Z^{s+1}\), whose entries have magnitude at most \(d\). For the edge set \(\mathcal E\) define
\[
\begin{split}
 F(v,t)={}&P\left[t(t-1)+\sum_i v_i(v_i-1)\right]
 +2(1-t)\sum_i v_i\\
 &+2\sum_{\{i,l\}\in\mathcal E}v_i v_l-\sum_i v_i+(k_0-\tfrac12)t .
\end{split}
\]
Take \(P=1+2sd(1+d)+2|\mathcal E|d^2+2sd\). The absolute value of the terms outside the brackets is at most \(P-1\). A non-Boolean integer incurs at least two in the brackets. For Boolean outputs with \(t=0\) the score is nonnegative, with \(F(0,0)=0\). With \(t=1\), deleting one endpoint of an occupied edge decreases \(2|\mathcal E(\operatorname{supp}v)|-|\operatorname{supp}v|\). Its minimum over Boolean vectors is consequently \(-\alpha(G)\). Every output at a NO instance has \(F\ge0\), and \(F(z,1)\le-1/2\) on a YES instance.

This is quadratic in the bits \(u_i\). Reduce \(u_i^2=u_i\), put \(u_i=(1-\chi_i)/2\), and expand as a constant, individual signs \(\chi_i\) and pairs \(\chi_i\chi_l\). These coefficients have polynomial total absolute value in \(s,d\) and fixed denominators. Indeed, each of the \(r\) integer affine output coordinates has coefficient one-norm at most \(2d\) in the sign variables, and these norms are submultiplicative.

To realize the scores at a root tag, normalize the physical word by its tag. The individual signs come from tag-linear tables. For a pair \(i,l\), write \(r_i,r_l\) for the pinned low residues modulo \(2^j\). The two known top halves put \(b'=k_i-k_l\) in an interval of diameter \(H-2\), so its residue modulo \(H\) determines the literal difference uniquely there. Assign the value \(\sigma_i\sigma_l(-1)^{(b'-r_i+r_l)/2^j}\) to the signed monomial \(X^{c_i-c_l+Qb'}\) whenever the exponent of \(-1\) is integral, reducing the monomial with its negacyclic sign. The directed Sidon differences distinguish the ordered pair \(i,l\) from every other ordered pair. Pairing this table with \(x\bar x\) gives \(\chi_i\chi_l\) on the slice. Each individual or pair reading has absolute value at most one on **every** normalized root floor. All pair tables have zero constant coefficient. [Explicit formulas before normalization](UNIFORM_PLANTED_BLOCK_FLOOR.md#reading-an-integer-quadratic-score-from-the-ring)

Let \(T_j\) denote the resulting raw constant-plus-readings score and \(C\) a common integer bound on the sum of absolute coefficients, including the constant. For the sum \(B_j\) of all signed monomials permitted by this context, set
\[
                D_j=T_j+(C+1)(d-\langle x,B_j y\rangle).
\]
On every root floor the parenthesis is a nonnegative integer, zero precisely on the requested slice. Thus \(D_j=F(v,t)\) on the slice and \(D_j\ge1\) off it. Uniformly \(|D_j|\le V=C+2d(C+1)\), including at later depths where a witness has already changed earlier bits. This is a bound on scores at actual floor words. Although a table can have length \(n\), the bound \(V\) is polynomial in \(s,d\) alone.

Write \(j_1<\cdots<j_K\) for the selected depths and take \(W=4V+2\). On root floors use
\[
                     D=\sum_{\ell=1}^K W^{K-\ell}D_{j_\ell}.
\]
Every summand is nonnegative on a protected NO instance. On a protected YES instance with a successful depth \(j_\ell\), take its completed word. Its signs, top halves and all bits below \(j_\ell\) equal those of the plant. At every earlier selected depth it is on the requested slice with \((v,t)=(0,0)\), giving score exactly zero. At \(j_\ell\) its score is at most \(-1/2\). All later depths together contribute less than \(W^{K-\ell}V/(W-1)\) in absolute value. Thus some floor has \(D\le-1/4\). The plant itself realizes \(D=0\). The common decision boundary is \(-1/8\).

## One ordinary scalar graph

Remove the known constant \(C_{\rm sum}\) from \(D\). The remainder has the required form \(2\langle x,E x-F' y/2\rangle\), with \(E\) supported on nonzero lags. The corresponding floor boundary is \(-C_{\rm sum}-1/8\). The two-track free construction puts all fractional tags above base cost \(h+1\), by \(n>32(Q+l\lceil\log_2p\rceil)\). For integral tags, protection of the common syndrome excludes every competing base word through \(h\). [Free rank-two realization](FREE_CANONICAL_BLOCK_FLOOR.md)

In the determinant-one score construction take a small positive rational \(\theta\) and the unnormalized boundary \(h+\theta(-C_{\rm sum}-1/8)\), also imposing \(\theta(|C_{\rm sum}|+1)<1/4\). The root-floor approximation error is less than \(\theta/16\) and the transformed cost is at least \(h+3/4\) on higher base cost. The decision gap is therefore at least \(\theta/16\) before the final rounding. Refine the last shear grid to relative operator error at most \(\theta/[1000(h+1)]\) to preserve both sides. Clearing the rounded denominators gives a scalar graph with multiplier one modulo two. Dyadic padding repeats independent copies in the coefficient metric and makes the final degree equal to its modulus \(N\), preserving the minimum and the cutoff. [Shear bounds, integral graph and padding](../dyadic-single-row/SCALAR_GRAPH_HARDNESS.md#keeping-the-numerical-modulus-polynomial)

Write \(S=\lceil\log_2(s+2)\rceil\). Since \(d\) is polynomial in \(s\) in both regimes, \(\log_2 W=O(S)\), with absolute constants when \(d\asymp(s+2)^5\). In the critical window \(K=O(1/w)=O(J/S)\), so \(W^K=2^{O(J)}\). At fixed margin \(K=O_\epsilon(1)\) and \(S=O(J)\). The coefficient one-norm of a single physical table is at most \(n\), and the weighted sum of all stages contributes a factor of at most \(K W^K\). Thus the combined convolution norms, constant term and reciprocal of the required \(\theta\) have polynomial numerical size in \(n\), with absolute exponents in the critical window. The free basis and its inverse have polynomial numerical size as well. The compiler uses a constant number of shears at grid precision \(O(J)\) bits. This proves \(N=n^{O(1)}\) even as the prime margin shrinks.

Prime search, the finite number of small exceptions and randomized sampling time bounds are handled as in the primary reductions. The estimates give YES failure at most \(4/1000+o(1)\) and NO failure \(o(1)\), leaving room for the stated \(9/10\) guarantee. The reduction reads only the original plant, selected matrices and graph to build its single query.
