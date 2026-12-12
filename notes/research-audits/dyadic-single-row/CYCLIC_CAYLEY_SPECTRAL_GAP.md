# The second eigenfrequency of a succinct marked circulant

Alexander Kolpakov

For a positive rational invariant Gram on a rank-\(r\) dyadic cyclotomic module of degree \(n\), an eigenfrequency for the second largest adjacency eigenvalue of one cyclic Cayley graph decodes to a shortest vector. The graph is given by \(D=rn\) residues in \(r\) marked orbits. Reduction and decoding take deterministic polynomial bit time at fixed rank, including for nonfree modules.

## Transferring the integer energy gap

Use the same-rank cyclic construction on its integral coefficient module \(L\) of squared minimum \(\mu\). Let \(B\ge\mu\) be an attained integer bound, \(s=td\ge100(B+1)\), \(F=sI+W\), and \(\rho=\|W\|_{\rm op}/s\le1/[100(B+1)]\). It gives \(V=F^{-1}L=\mathbb Z^D+\mathbb Zu/Q\) in the ordinary Euclidean norm. Each track of \(u\bmod Q\) has entries \(c_j\xi^l\), \(0\le l<n\), with \(\xi^n=-1\bmod Q\). Write \(x_i(k)=[ku_i]_Q/Q\) for centered lifts and \(S(k)=\sum x_i(k)^2\). For \(k\ne0\bmod Q\), \(F x(k)\) is a nonzero member of \(L\). A source shortest word has preimage of squared norm at most \(\mu/[s^2(1-\rho)^2]<1/16\), so it occurs as a centered lift. [Same-rank cyclic construction](SAME_RANK_CYCLIC_CUBE.md)

Take the symmetric Cayley multigraph of \(\mathbb Z/Q\) with its \(2D\) labeled steps \(\pm u_i\), including multiplicities. The steps generate because \(\gcd(Q,u_1,\ldots,u_D)=1\). Fourier diagonalization gives the normalized adjacency eigenvalue \(\lambda(k)=D^{-1}\sum_i\cos(2\pi k u_i/Q)\). Define \(E(k)=D(1-\lambda(k))/(2\pi^2)\). On \([-1/2,1/2]\), the chord bound for sine and the first two Taylor terms give
\[
 4S(k)/\pi^2\le E(k)\le S(k),\qquad
 S(k)-E(k)\le(\pi^2/3)\sum_i x_i(k)^4\le(\pi^2/3) S(k)^2 .
\]
At any minimizing nonzero frequency of \(E\), the first bounds give \(S(k)\le3B/s^2\). Hence \(s^2(S(k)-E(k))\le3\pi^2 B^2/s^2<1/100\). Also \(s^2 E(k)\le\mu/(1-\rho)^2\). The corresponding integer word therefore has squared cost at most
\[
 (1+\rho)^2\left(\frac{\mu}{(1-\rho)^2}+\frac1{100}\right)<\mu+1 .
\]
It has cost exactly \(\mu\). Applying the previous decoder recovers a shortest vector of the original Gram. We also have \(s^2E(k)\ge\mu/(1+\rho)^2-1/100\). Thus the nearest integer to \(s^2D(1-\lambda_2)/(2\pi^2)\) is \(\mu\). The same rounding succeeds given additive gap error at most \(1/(8Ds^2)\) with constants evaluated to sufficient polynomial binary precision. Here \(\lambda_2\) is the algebraically second largest eigenvalue of the normalized adjacency matrix.

A frequency specified in binary can be evaluated directly. Scanning frequencies costs \(O(QD)\) modular operations to minimize squared centered length. Polynomial binary precision and an explicit Fourier basis alone do not bound the work needed to choose the best nontrivial frequency.

## Local walk data

For any binary integer \(H\ge1\), increase \(t\) on the same progression so \(s(1-\rho)/d>2H+1\). The integer relations among the steps form the dual lattice
\[
 V^\#=\{z\in\mathbb Z^D:z\cdot u=0\bmod Q\}=F^\mathsf T L^\#.
\]
Since \(d\mathbb Z^D\subset L\), every nonzero word of \(L^\#\) has Euclidean length at least \(1/d\). Thus every nonzero relation has coefficient \(\ell_1\)-length greater than \(2H+1\). The labeled radius-\(H\) ball is the ordinary cubic-grid ball, including its induced edges. The normalized adjacency trace at any odd length through \(2H+1\) is zero and at length \(2j\le2H+1\) is
\[
 \frac{(2j)!}{(2D)^{2j}}\sum_{a_1+\cdots+a_D=j}\prod_{i=1}^D(a_i!)^{-2}.
\]
Indeed every closed walk of these lengths has zero net displacement in the integer grid. The increased scale costs polynomially many extra bits in \(\log(2H)\). These normalized traces depend only on \(D\) and the walk length. The full modular steps and the modulus remain available to an algorithm.

## Computing the stabilizer and the exact number of peak frequencies

Use the optional rough construction with \(Y_0>4D\) and its bounded-relation condition through degree one. All \(u_i\) are then units modulo \(Q\). All peak frequencies are units because their decoded source grade is \(\mu\le B\). [Rough construction and primitive-frequency moments](ROUGH_CYCLIC_CUBE_QUOTIENT.md)

Let \(U=\{\!\{+u_i,-u_i:1\le i\le D\}\!\}\) as a multiset. For any frequencies \(a,b\), \(\lambda(a)=\lambda(b)\) if and only if \(aU=bU\) as multisets modulo \(Q\). Multiset equality suffices by evaluation. For necessity, collect the difference of the sums of roots of unity. A nonzero remaining relation would involve at most \(4D\) distinct \(Q\)-th roots. An irredundant subrelation must contain two distinct roots whose quotient therefore has order divisible by a prime dividing \(Q\). Mann's theorem makes this order divide the product of primes at most the number of terms, which contradicts the cutoff. This uses the classical sparse root-of-unity relation theorem and the character formula. [Mann, *On linear relations between roots of unity*](https://doi.org/10.1112/S0025579300005210) · [Babai, *Spectra of Cayley graphs*](https://doi.org/10.1016/0095-8956(79)90079-0)

For any chosen step \(u_1\), test the at most \(2D\) residues \(v u_1^{-1}\) for \(v\in U\) by multiplying and sorting the multiset. This computes \(T=\{a\in(\mathbb Z/Q)^\times:aU=U\}\) in deterministic polynomial bit time from the prepared steps. The marked root gives \(\langle\xi\rangle\subset T\), so \(2n\le |T|\le2D\). Every unit fiber of the eigenvalue map is a coset of \(T\). The algebraic degree of any unit value is exactly \(\varphi(Q)/|T|\), by Galois orbit-stabilizer. The peak frequencies form a single coset of exactly \(|T|\) elements. Uniform unit sampling hits it with probability \(|T|/\varphi(Q)\). At ring rank one the multiplicity is exactly \(2n\). Selecting the maximizing coset still requires a cost bound.

## Four-dimensional check

An exhaustive two-track Gaussian example with source \(D_4\) and \(Q=4141\) checked all 4,140 nonzero frequencies. The proposed initial generator had order 101. A root with verified order 4141 gave a valid parametrization. All 24 source roots occurred among the centered lifts. The four winning frequencies, 697, 1312, 2829 and 3444, also minimized the centered squared cost. All decoded to source squared length two. Rigorous 128-bit intervals separated the 1,035 distinct cosine multisets. All winning labels shared a factor 41 with \(Q\). The fixture uses a small explicitly checked scale and lacks the optional roughness guarantee. [Executable](../../../code/research-audits/dyadic-single-row/cyclic_cube_spectral_check.py) · [Complete enumeration summary](../../../code/research-audits/dyadic-single-row/cyclic_cube_spectral_check.out)

## Two search costs after the reduction

One direct quantum search uses the computed stabilizer. In the rough construction the accepted factorization of \(Q\) is available. Uniform units can be prepared by indexing the units modulo each prime power and applying CRT. For \(p^e\) the indexing uses division by \(p-1\) and skips the zero remainder modulo \(p\). The product gives a reversible uniform index with polynomial bit cost to the needed accuracy. The integer objective \(D_Q(k)=\sum_i[ku_i]_Q^2\) is invariant on every \(T\)-coset. Binary search its range \([0,DQ^2]\). At every threshold the marked set is empty or contains at least \(|T|\) units. Quantum search with unknown hit count distinguishes these cases and returns a verifiable witness on nonempty sets using \(O(\sqrt{\varphi(Q)/|T|})\) trials for constant error. Amplify each threshold test to succeed throughout the binary search. This gives a bounded-error algorithm returning a shortest vector of the source in \(\sqrt{\varphi(Q)/|T|}\operatorname{poly}(D,\log Q)\) operations after preparation. Among ties of the original source the squared and cosine scores may choose different labels. Exact selection of the Fourier label would additionally require pricing the comparison of close cosine sums. The numerical dependence on \(Q\) can exceed the target even on easy cube sources. [Quantum search with an unknown number of marked items](https://arxiv.org/abs/quant-ph/9605034)

A different search can split every track by even and odd exponents, writing \(S(k)=S_0(k)+S_0(\xi k)\). Both halves use the same label, so agreement can be checked without solving an affine child. In the rough construction all step residues are units. The even projection is a cyclic superlattice in dimension \(h=D/2\) with covolume \(1/Q\). Let \(m=\min_{k\ne0}S(k)<1/16\). The number of distinct labels with \(S_0(k)\le m/2\), including zero, is at least
\[
 Q\,\operatorname{vol} B_h(0,\sqrt{m/2}/2).
\]
A translate of that ball contains at least its volume divided by the projected covolume many lattice points, by averaging over a fundamental domain. Subtract one common point. All differences have norm at most \(\sqrt{m/2}\), and distinct differences have distinct residues since their mutual distance is less than one. For fixed source and arbitrarily large allowed scale \(s\), \(m\) lies between \(\mu/[s^2(1+\rho)^2]\) and \(\mu/[s^2(1-\rho)^2]\), while \(Q\) lies between \(s^D(1-\rho)^D/\operatorname{covol}L\) and \(s^D(1+\rho)^D/\operatorname{covol}L\). The marginal list therefore grows at least as a source-dependent constant times \(s^{D/2}\). The estimate concerns explicit lists. It leaves open a compressed arithmetic intersection using both halves.

The half-scores also admit an input-dependent joint computation. Expand their product into coordinate pairs. For each pair one integer address and two nearest-integer quotients give a bounded three-variable polytope, with one lift per address. Summing the product of two squared residuals there uses fixed-dimensional polynomial-weighted lattice-point summation. The total mixed moment takes polynomial bit time in the written input and retains the actual multiplier pairing. No proof connects this moment to a winning address. One half can always be rotated to cost at most half the minimum. Requiring both halves to satisfy that bound can lose every winner, already for an odd-norm Gaussian prime ideal. [Weighted floor-sum algorithm](COUPLED_FLOOR_SUM_AUDIT.md)

The choice of a largest conjugate for general positive lists of primitive cosines has its own Max Cut reduction. Its hard instances have a growing unrestricted list of directions. Their actual second mode is an explicitly known nonunit and their list has no required dyadic rotation. This prevents using that result as hardness for the marked problem. [Generic conjugate comparison and its scope](LARGEST_CYCLOTOMIC_CONJUGATE.md)

For sampling using polynomials of both half-scores, the cost of recovering a winning direction can be estimated even after integer-content division and exact optimization on several sampled field lines. [Volume and sampling calculation](CYCLIC_LABEL_DIRECTION_SAMPLING.md)
