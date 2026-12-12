# The unrestricted first minimum at a binary radix

Alexander Kolpakov

Let \(n\ge2\) be dyadic, \(R=\mathbb Z[\zeta_{2n}]\), \(r\ge1\) fixed and \(D=rn\). Write \(\|\cdot\|\) for the ordinary Euclidean coefficient norm. Given a full integral submodule \(C\subset R^r\) by an ordinary basis and an integer \(B\ge\mu(C)=\min_{0\ne x\in C}\|x\|^2\), there is a deterministic polynomial-bit-time reduction to one cyclic coefficient lattice
\[
  V=\mathbb Z^{2D}+\mathbb Z\,u/Q,\qquad Q=2^{sD}+1 ,
\]
where \(s\) is a power of two, polynomial in \(D,\log(2B),\log(2d)\), and \(d=[R^r:C]\). The \(2r\) marked tracks of \(u\) have a common ratio of order \(2n\), and every step is a unit modulo \(Q\). The first \(r\) tracks interleave to one prescribed \(D\)-term radix progression. The least squared length over all nonzero frequencies and the largest normalized adjacency eigenvalue over those frequencies both recover the exact source minimum. Every attaining frequency supplies an actual source shortest word. No integer factorization, prime sampling or assumption on \(d\) relative to \(Q\) is required.

A general marked invariant rational Gram first reduces at the same rank to an explicit integral coefficient module with an integer grade gap. Composition gives the statement for that input model. Earlier cyclic reductions used a general determinant pencil or a large split prime. The scalar radix carry test uses small complementary index or a verified carry budget. Here the extra tracks enforce the ordinary source membership tests in the actual short region of a graph. [Coefficient reduction](../../COEFFICIENT_REDUCTION.md) · [Same-rank cyclic pencil](SAME_RANK_CYCLIC_CUBE.md) · [Single-prime reduction](PRIME_CANONICAL_FIRST_MINIMUM.md) · [Radix carry tests](PATH_RADIX_COMPLEMENT.md) · [A protected unit-frequency CVP construction](SINGLE_INSTANCE_UNIT_ENDPOINT_CVP.md)

## The membership tests and shift

An earlier deterministic reduction also uses a binomial evaluation modulus. Its output is the kernel of a single congruence, and its scalar cycle algorithm prices individual carry states. The lattice here contains the integer cube. A single shared frequency determines all centered coordinates of a candidate at once. The modulus and the radix are fixed by binary lengths and do not require a divisibility relation with the source index. [Homogeneous integer cycle](../../HOMOGENEOUS_INTEGER_CYCLE.md) · [Integral source-membership tests](../../DYADIC_GRAPH_LIFT.md)

Interleave the tracks, placing the coefficient of \(\zeta^j\) on track \(i\) at position \(rj+i\), \(0\le i<r\), \(0\le j<n\). Write \(S e_h=e_{h+1}\) for \(h<D-1\) and \(S e_{D-1}=-e_0\). Then \(S^r\) acts as \(\zeta\). In particular \(S\) is \(R\)-linear on \(R^r\) regardless of whether \(D\) is dyadic.

Compute the row module \(C^\vee=\{v:vC\subset R\}\) by integer linear equations. It contains \(R^{1\times r}\), and \(d C^\vee\subset R^{1\times r}\). Choose an \(r\)-row matrix \(m\) generating \(C^\vee\) modulo \(R^{1\times r}\). Equivalently,
\[
         x\in C\quad\Longleftrightarrow\quad x\in R^r,\quad mx\in R^r .
         \tag{1}
\]
Indeed the double dual of this projective module is \(C\). Here is a factor-free construction for nonfree \(C\). At each prime over \(d\), some \(r\)-tuple of rows of an ordinary basis of \(C^\vee\) generates locally by Nakayama's lemma. Enumerate the at most \(D^r\) tuples; for tuple \(v\) compute the annihilator ideal of \(C^\vee/(R^{1\times r}+\sum Rv_i)\). Split the unassigned ideal \(\mathfrak h\), initially \(dR\), into its bad part \(\mathfrak h+\operatorname{Ann}^{\,e}\), \(e=\lceil\log_2(2\operatorname{Norm}\mathfrak h)\rceil\), and its coprime complementary factor. Ideal CRT patches the good tuples. At the other primes the integral rows already generate. Reduce each entry modulo \(R\) to centered rational coefficients of denominator dividing \(d\). For \(d=1\) one may take \(m=0\). All failed tuple tests and ideal operations have polynomial bit cost at fixed \(r\). [Local patch construction](SAME_RANK_CYCLIC_CUBE.md#a-pencil-with-a-cyclic-vector-away-from-a-known-integer)

## Choosing the scales without a circular bound

The following deliberately generous integer choices suffice:
\[
 \begin{split}
 L&=D+10+\lceil\log_2(2(d+1)(B+1)(D+1))\rceil,\\
 s&=\text{least power of two at least }256L^2,\qquad b=2^s,\qquad Q=b^D+1,\\
 N&=4(sD+1),\qquad g=10^4(B+1)(D+N+2),\qquad t=b/g,\\
 F&=b\,\mathrm{Id}-S .
 \end{split}                                                              \tag{2}
\]
In particular \(b>10d g^2(B+1)\) and \(t>100(B+1)\). For example \(s<512L^2\), \(D\le L\), \(B+1,d+1\le2^L\), and \(g<2^{26}2^L L^3\); the base-two logarithm of \(10d g^2(B+1)\) is less than \(56+4L+6\log_2L<s\). The binary length of \(Q\) is \(sD+1\).

Round each power-basis coefficient of \(mF\) to a nearest integer, obtaining \(H_0=g\,\mathrm{Id}+\operatorname{round}(mF)\). Choose small ordinary integer diagonal corrections and put
\[
       H=H_0+\operatorname{diag}(k_0,\ldots,k_{r-1}),\qquad T=H-mF .
\]
Below \(0\le k_i<N\). In ordinary interleaved coordinates every entry of the rounding error is at most \(1/2\) in absolute value, since coefficient multiplication uses signed negacyclic rotations. Thus
\[
       \|T-g\,\mathrm{Id}\|_{\rm op}\le D/2+N .
       \tag{3}
\]

## The explicit generator and unit steps

Define the full graph
\[
       V=\{(y,z):y\in F^{-1}R^r,\ z-Hy\in R^r\}
\]
in ordinary coefficient coordinates. As \(H\) is integral, \(R^{2r}\subset V\). Reduction modulo the integer lattice identifies \(V/R^{2r}\) with \(F^{-1}R^r/R^r\). The functional \(\chi(x)=\sum_{j=0}^{D-1}b^j x_j\bmod Q\) kills \(FR^r\), is onto and has the same kernel index as \(|\det F|=Q\). A generator of the quotient has numerator
\[
 U=QF^{-1} e_0=(b^{D-1},b^{D-2},\ldots,1),\qquad u=(U,HU)\bmod Q .
 \tag{4}
\]
The ratio on the interleaved first \(D\) coordinates is \(b^{-1}\), and on every marked track the ratio is \(\xi=b^{-r}\bmod Q\). This follows on the second set of tracks because \(H\) commutes with \(S^r\). One has \(\xi^n=-1\); its order is \(2n\) even after reduction modulo any prime dividing the odd \(Q\), since \(n\) is dyadic.

For the first site \(i\) of a top track the possible step is \((H_0U)_i+k_iU_i\). As \(U_i\) is a unit modulo \(Q\), every prime \(p\mid Q\) rules out just one residue of \(k_i\bmod p\). If \(h=\omega(Q)\) is the number of distinct prime divisors, \(h\le sD+1\). Also \(2^{sD}=-1\bmod p\), forcing \(2s\mid\operatorname{ord}_p(2)\), since \(s\) is dyadic. In increasing order \(p_j\ge2sj+1\); hence
\[
           \sum_{p\mid Q}p^{-1}\le(1+\log(sD+1))/(2s)<1/4 .
\]
The number of rejected choices in \(0,\ldots,N-1\) is at most \(N\sum_{p\mid Q}p^{-1}+h<N/2+1\). Testing gcds finds a good \(k_i\) in the displayed numerical range, separately for each track. Equation (4) and the common unit ratio give the claim for all \(2D\) coefficients. Only the bit lengths of the prime factors enter this existence argument; the algorithm never finds them.

## Short words satisfy the exact physical tests

For a candidate \((y,z)\in V\) put \(x=Fy\in R^r\). Directly from the defining graph,
\[
              z-Ty=(z-Hy)+mx\in R^r+mx\subset d^{-1}R^r .
              \tag{5}
\]
If \(\|(y,z)\|\le2\sqrt B/t\), (2)–(3) imply
\[
 \|z-Ty\|\le(1+\|T\|_{\rm op})\,2g\sqrt B/b<1/d.
\]
Every nonzero vector of \(d^{-1}R^r\) has length at least \(1/d\). Thus \(z=Ty\), and (5) implies \(mx\in R^r\), giving \(x\in C\) by (1). Conversely every \(x\in C\) has the exact lift \(A x=(F^{-1}x,\,TF^{-1}x)\) in \(V\), since \(z-Hy=-mx\in R^r\). This argument applies to the entire ball, including ties. The congruence modulo \(d\) is used on ordinary coefficient readings; it does not divide by \(d\) modulo \(Q\).

Let \(\iota(x)=(0,x)\). From \(\|bF^{-1}\|_{\rm op}\le b/(b-1)\), \(\|bF^{-1}-\mathrm{Id}\|_{\rm op}\le1/(b-1)\) and (3) one obtains
\[
 \|tA-\iota\|_{\rm op}
 \le \frac{b}{b-1}\frac{1+D/2+N}{g}+\frac1{b-1}
 \le\epsilon:=1/[100(B+1)] .                                            \tag{6}
\]
In particular every source word through \(B\) lifts to a vector of length at most \((1+\epsilon)\sqrt B/t<1/2\). A nonzero such lift is centered and has a nonzero label in (4); its label is literally \(\chi(x)\).

A source minimum supplies a competitor below \(2\sqrt B/t\). Every shortest nonzero vector of \(V\) therefore equals \(Ax\) for a nonzero \(x\in C\). By (6), \(t^2\|Ax\|^2\) is between \((1-\epsilon)^2\|x\|^2\) and \((1+\epsilon)^2\|x\|^2\). Comparing with a source minimizer separates the integral source grades, proving \(\|x\|^2=\mu(C)\) and \(\operatorname{round}(t^2\mu(V))=\mu(C)\). Given a minimizing frequency \(k\), center the vector \(ku/Q\bmod\mathbb Z^{2D}\), take its first \(D\) entries \(y\), and compute \(Fy\) by exact arithmetic. Every integer axis has squared norm one and lies above these competitors.

For the symmetric Cayley multigraph with steps \(\pm u_i\), write
\[
 S(k)=\sum_i ([ku_i]_Q/Q)^2,\quad
 \lambda(k)=\frac1{2D}\sum_i\cos(2\pi ku_i/Q),\quad
 E(k)=\frac{2D(1-\lambda(k))}{2\pi^2}.
\]
The steps generate the group, so its second largest algebraic adjacency eigenvalue is the maximum over \(k\ne0\) of \(\lambda(k)\), with the displayed normalization. The centered sine bounds give \(4S/\pi^2\le E\le S\) and \(S-E\le(\pi^2/3) S^2\). Comparing any maximizing nonzero frequency with a source minimum gives \(S\le3B/t^2\). Its physical vector passes (5), and \(t^2(S-E)<1/100\). The same integer-grade argument shows that every maximizing frequency decodes to a source minimum and that rounding \(t^2 E(k)\) recovers its squared value. Additive eigenvalue precision \(1/(32 D t^2)\) suffices, with polynomially many binary digits. [Eigenfrequency precision proof](CYCLIC_CAYLEY_SPECTRAL_GAP.md#transferring-the-integer-energy-gap)

All loops, including unsuccessful shifts, are polynomial in the written source and \(D\) at fixed \(r\). The \(2r\) tracks and common radix are given in binary; scanning \(Q\) frequencies is unnecessary for the reduction. In the reverse direction HNF turns any supplied marked steps into the corresponding canonical lattice, whose squared minimum is always \(\min(1,\min_{k\ne0} S(k))\). On the outputs here the second argument is strictly below one. The optimizing frequency is allowed to be any nonzero residue, including a nonunit. The proof preserves the unrestricted objective and leaves the computation of that frequency open.

The ordered steps alone also give a polynomial-time joint operation. The responses at \(r\) prescribed labels recover the exact rank-\(r\) graph and its induced metric by rational reconstruction. A verified cap places every shortest word on that graph. Minimization inside the recovered module still has the original ring rank. [Joint graph recovery and its certificate](BINARY_RADIX_GRAPH_RECOVERY.md)

## A shared-factor check

Take \(R=\mathbb Z[i]\), \(b=65536\), \(F=b-i\) and \(C=fR\) for \(f=25+4i\). Its index is \(641\), which divides \(Q=b^2+1=4294967297\). Here \(m=1/f\), \(F/f=2556-409i\), and \(H=4+F/f\) gives \(T=4\). Its modular multiplier \(4268165633\) is coprime to \(Q\). These hand-chosen scales suffice for this instance. With \(x=Fy\), the residual \(z-4y\) lies in \(f^{-1}R\). At the proposed squared minimum \(17\cdot641/Q\), Cauchy–Schwarz bounds its squared norm by \(17^2\cdot641/Q<1/641\). The residual therefore vanishes. Exactly the four unit multiples of \(f\) attain the source squared minimum \(641\), and each corresponding frequency has gcd \(641\) with \(Q\).

The exact verifier covers all labels through the claimed cap by enumerating all 34,252 nonzero Gaussian integers \(x\) with \(|x|^2\le17\cdot641\). The first track alone excludes every other digit pair. Direct joint scoring gave precisely those four winners. This checks the distinction between a unit coordinate step and a unit winning frequency without scanning the full modulus. [Reproducible shared-factor check](../../../code/research-audits/dyadic-single-row/check_binary_radix_shared_factor.py)

## Exact contraction of a binary congruence filter

Let \(Q=2^\ell+1\), \(\ell\ge1\), and let \(v(x)=\sum_{i=1}^d a_i x_i\bmod Q\) be a specified scalar check on integer coefficient words. For every residue \(u\),
\[
 K(u)=\prod_{j=0}^{\ell-1}\cos^2(\pi2^j u/Q)
      =4^{-\ell}+(1-4^{-\ell})\mathbf1_{u=0}.
\]
At zero every factor is one. At a nonzero residue, iterated sine doubling gives the product as \(4^{-\ell}\sin^2(2^\ell\pi u/Q)/\sin^2(\pi u/Q)\). The squared sines agree since \(2^\ell\equiv-1\pmod Q\). If a finite coefficient ball contains \(M\) ambient words and \(N\) words passing the check, its exact filter sum is \(4^{-\ell}M+(1-4^{-\ell})N\). Repetitions of the whole block replace \(4^{-\ell}\) by the corresponding power. The following contraction computes \(N\) directly. The count \(M\) follows by multiplying the one-coordinate squared-grade series through the specified cutoff. [Earlier positive character filter and its precision cost](../../CYCLIC_CHARACTER_FILTER_STATE.md)

Fix an integer cap \(b_0\ge1\) on \(\sum_i x_i^2\). Write each residue as \(a_i=\sum_{j<\ell}A_{ji}2^j\bmod Q\), with \(A_{ji}\in\{-1,0,1\}\). Use ordinary binary digits for \(0,\ldots,2^\ell-1\) and the single signed digit \(-1\) for the remaining residue \(Q-1=2^\ell\). Any other proposed digits are checked modulo \(Q\). At bit \(j\) put \(t_j=\sum_i A_{ji}x_i\). The zero check is equivalent to the **unique integral carry cycle**
\[
 t_j=2c_j-c_{j-1},\qquad c_{-1}=-c_{\ell-1}.
\]
Summing after multiplication by \(2^j\) gives \(\sum_j2^jt_j=Q c_{\ell-1}\). Conversely division by \(Q\) fixes the seam, and successive divisions by two give integral carries by this same identity reduced modulo successive powers of two. At an index of maximum absolute carry, the local equation gives \(\max_j|c_j|\le\max_j|t_j|\le K_0:=\lceil\sqrt{d b_0}\rceil\). The minus sign at the seam is essential.

Read the bits in order. Immediately before processing bit \(j\), introduce one at a time all variables whose first nonzero digit is there. At any intermediate event let \(S\) be the set of introduced variables and \(R'\) the remaining bit rows, including the current row until its carry has been checked. Define the **cut rank** \(\rho\) as the maximum of \(\operatorname{rank}_{\mathbb Q} A[R',S]\) over these events. Exact rational elimination computes it and chooses a basis of original rows at every event. A state stores the seam carry, the current incoming carry, and the readings \(A[R',S]x_S\) on those basis rows. Every stored reading lies in \([-K_0,K_0]\) by Cauchy–Schwarz. The original rows give this numerical bound even when elimination uses large rational coefficients.

When a variable is introduced, try every integer \(|x_i|\le\lfloor\sqrt{b_0}\rfloor\). Reconstruct the old contribution on each next basis row by its rational linear combination of current basis rows. Add \(A_{ji}x_i\) to the corresponding row reading and charge \(x_i^2\) once. When closing a bit, reconstruct \(t_j\), require \(t_j+c_{j-1}\) to be even, set \(c_j=(t_j+c_{j-1})/2\), and restrict the readings to the remaining rows. Initially guess \(c_{\ell-1}\in[-K_0,K_0]\), use its negative for the incoming carry, and at the end require equality with the guess. A zero digit column represents a free physical coordinate. Process it separately by the same coefficient choices and costs. In a homogeneous nonzero search it supplies an axis of squared norm one.

For minimization, store the least cost and a backpointer for each state and each value of a nonzero flag. All descendants of equal states have the same allowable continuations and incremental costs. Discard partial costs above the cap. For exact counting, store counts by grade through \(b_0\). Uniqueness of the seam counts each passing word exactly once, including the zero word if requested. With \(H_0=\lfloor\sqrt{b_0}\rfloor\), the full minimization, including rejected choices, costs at most
\[
 (d+\ell)(2K_0+1)^{\rho+2}(2H_0+1)\,\operatorname{poly}(\text{input bits}).
\]
Counting adds a factor polynomial in \(b_0+1\). Counts have at most \(1+d\log_2(2H_0+1)\) bits. The changes of row basis have polynomial bit length by the minor bounds for signed binary matrices. This gives strict \(\exp(O(\log^2 d))\) times polynomial input cost for polynomial numerical cap and \(\rho=O(\log d)\). An unknown minimum can use increasing caps, charging the last cap and all preceding calls. [Coefficient-state recurrence](../../COEFFICIENT_TREE.md) · [Other exact integer-cycle costs](../../HOMOGENEOUS_INTEGER_CYCLE.md)

For example take a dyadic \(n\ge4\), \(b=2^s\) between \(n\) and \(2n\), and \(a_i=b^i\) for \(0\le i<n\). Each column has one bit, so \(\rho\le1\). The kernel is \((b-X)R_n\) and its squared minimum is \(b^2+1\). A signed coefficient axis multiplier attains it, while any multiplier of squared norm at least two costs at least \(2(b-1)^2>b^2+1\). At the last empty grade \(b^2\), the binary words on any \(n/2\) fixed sites already give \(2^{n/2}\) distinct affordable partial syndromes by uniqueness of base-\(b\) expansion. The digit calculation has polynomial cost in this example. Its running-time parameter for general checks is measured on their actual digit matrices.

**Applying the check to an endpoint.** For the generator \(u\) of (4), the single equation \(u\cdot x=0\bmod Q\) defines the **dual** of the overcube \(V\) among integral coefficient words. The primal integer lattice \(QV\) instead has a simultaneous system. Choose a unit step, normalize it to \(u_0=1\) by rescaling the generator, and require
\[
                 z_j-u_jz_0=0\bmod Q\qquad (j>0).
\]
All equations must hold on the same \(z\). One can process their bit cycles sequentially with future readings spanning all unprocessed equations, charging a seam guess for each row and retaining the shared coefficient information. For this particular system a simpler exact primal calculation tries every \(|z_0|\le\lfloor\sqrt{b_0}\rfloor\). For each value it takes the centered residues for all other coordinates, which minimize their independent squared costs. If \(z_0=0\), the zero word is discarded for a nonzero search and the integer axes of \(QV\) coming from \(Q\mathbb Z^{2D}\) have squared cost \(Q^2\). Equivalently one may include \(Q^2\) once as a separate incumbent. This costs \(O(D(1+\sqrt{b_0})\operatorname{poly}(\log Q,\log(2+b_0)))\). A physical cap \(B_V\) gives \(b_0=\lfloor Q^2 B_V\rfloor\), potentially enormous on the unrestricted compiler. Applying a digit contraction directly to a recovered source likewise requires its actual membership checks, numerical cap and joint cut ranks.

A Fourier mode count explains why the factored product is useful. Let \(W(u)\) be a linear combination of \(m\) characters on any finite additive syndrome group, with \(W(0)=1\) and \(W(v(z))\ge0\) on every nonzero ambient word of squared norm at most \(b_0\). Suppose their aggregate \(T=\sum_{0<\|z\|^2\le b_0} W(v(z))\) is less than one, certifying emptiness. For any \(N\) distinct ambient points \(x_i\) at pairwise squared distance at most \(b_0\), the matrix \(W(v(x_i-x_j))\) has rank at most \(m\) by character multiplicativity. Its diagonal is one and each row's nonnegative off-diagonal sum is at most \(T\), since the nonzero differences within that row are distinct. Strict diagonal dominance gives \(m\ge N\). On the actual split-prime family with \(\mu\asymp n^\delta\), \(0<\delta<1\), all weight-\(\lfloor(\mu-1)/2\rfloor\) binary words on \(\lfloor n/3\rfloor\) sites give \(N=n^{\Omega_\delta(n^\delta)}\) already at \(b_0=\mu-1\). This argument prices separate character contractions. A succinct product can have full Fourier rank, while its joint contraction can take advantage of the bit structure above. [Split-prime construction](../../LIVE_SPLIT_PRIME_TRELLIS.md)

A triangular change of both physical blocks gives a [single primal congruence with digit minimum below 2g²B](BINARY_RADIX_PRIMAL_DIGITS.md). Every digit minimizer recovers an exact source minimum at general ring rank. This uses the recovered matrix and the radix operator.
