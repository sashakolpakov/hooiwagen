# Exact SVP with a large odd quotient

The order of the finite quotient in block transfer can be exponentially large even when exact minimization takes quasipolynomial time. Two reductions apply in different circumstances. The first chooses how to impose each odd component by integer gcds. The second proves that every optimum has a representative divisible by a specified prime. All minima below use squared coefficient length. [Block notation and exact transfer](RAMIFIED_BLOCK_TRANSFER.md)

## Choosing between syndromes and allowed tuples

Use \(L\subset E\subset D=\bigoplus_{i<d}D_i\) from the block transfer, with \(2D\subset E\) and \(D_i=X^iP\). Let \(a_2\) be the order of the 2-primary part of \(E/L\). Let \(L_o\) be the kernel of projection of \(D\) onto the odd part of \(D/L\), and set

\[
 K_o=\bigoplus_{i<d}(L_o\cap D_i),\qquad
 a=[D:L_o],\qquad b=[L_o:K_o].
\]

**Theorem.** Exact coefficient SVP and rational-target CVP have deterministic total bit complexity at most
\[
 d\,4^{O(r)}2^{O(rm)}a_2^4\,\gcd(a^2,b)\operatorname{poly}(S).
 \tag{1}
\]

For the proof, write \(L_p\) for the kernel of projection onto the \(p\)-primary part of \(D/L\) for an odd prime \(p\mid a\). Define \(K_p=\bigoplus_i(L_p\cap D_i)\), \(a_p=[D:L_p]\), \(b_p=[L_p:K_p]\). Both indices are powers of \(p\). Imposing the zero syndrome for this component multiplies the table-work bound by \(a_p^2\). Alternatively, enumerate the \(b_p\) cosets \(z+K_p\) in \(L_p\). Fixing such a coset imposes the independent conditions \(x_i\in z_i+(L_p\cap D_i)\) on the local searches. Thus all \(p\)-conditions can be imposed at cost \(\prod_p\min(a_p^2,b_p)\). Intersections of the selected local cosets are ordinary integer-linear problems. The binary transfer imposes \(E\), and the Smith extension for the 2-primary part of \(E/L\) contributes at most \(a_2^4\) to the cost. On \(E\) all these tests together are equivalent to membership in \(L\).

Here \(a=\prod_p a_p\) and \(b=\prod_p b_p\). Indeed \(L_o=\bigcap_p L_p\), \(K_o=\bigcap_p K_p\), and the primary indices are pairwise coprime. Their product formulas give \(\prod_p\min(a_p^2,b_p)=\gcd(a^2,b)\). To construct the optimum split without factoring, compute \(c=\gcd(a^2,b)\), \(u=a^2/c\), and \(a_e=\gcd(a,u^{\lceil\log_2(a+1)\rceil})\). The primes of \(a_e\) are exactly those for which \(b_p<a_p^2\), each with its full multiplicity in \(a\). The integers \(a_e,a/a_e\) are coprime. Bézout projections on the odd quotient split off the corresponding two subgroups. For the first subgroup enumerate the tuples of the associated kernel modulo its direct sum of block shortenings. For the second keep the additive syndrome. All quotient orders, HNF bases and projection maps are computed with polynomially many bits. This proves (1), including when either subgroup is trivial.

## Discarding a prime by an energy bound

Let \(L\subseteq R_n\) be an integral ideal, let \(p\equiv1\pmod{2n}\) be prime, and put \(J=(L:p)=\{x\in R_n:px\in L\}\). The group \(pJ=L\cap pR_n\) has minimum \(p^2\mu(J)\). The other candidates can be bounded using the evaluations of the ideal modulo \(p\).

Write \(S_p\) for the set of roots \(\rho^n=-1\) in \(\mathbb F_p\) at which some element of \(L\) has nonzero evaluation. If \(S_p\) is empty then \(L=pJ\). Otherwise choose \(n=md\). Let \(c_m\) be the number of distinct \(\rho^d\) for \(\rho\in S_p\), and let \(b_m\) be the maximum number of these roots \(\rho\) with a common \(\rho^d\). Define

\[
   H_m=\left\lceil d/b_m\right\rceil\,p^{-2c_m/m}.
\]

**Theorem.** Every \(f\in L\setminus pR_n\) satisfies \(q(f)\ge p^2 H_m\). If \(\mu(J)\le H_m\), multiplying any shortest vector of \(J\) by \(p\) returns a shortest vector of \(L\). An upper bound \(U\) on \(\mu(J)\) suffices to certify the reduction via \(U^m p^{2c_m}\le \lceil d/b_m\rceil^m\).

Write \(f(X)=\sum_{i<d}X^iy_i(X^d)\). Finite Fourier inversion gives, for every child root \(\theta^m=-1\),
\[
 y_i(\theta)=d^{-1}\sum_{\rho^d=\theta} f(\rho)\rho^{-i}\pmod p.
 \tag{2}
\]
This follows by summing the evaluations of \(f\) over the \(d\) lifts of \(\theta\) and using character orthogonality. Each \(y_i\) vanishes at at least \(m-c_m\) child roots mod \(p\). If \(y_i\ne0\bmod p\), its nonzero absolute field norm is consequently divisible by \(p^{m-c_m}\). Parseval and AM–GM give \(q(y_i)\ge p^{2(1-c_m/m)}\).

Choose a fiber in (2) on which \(f\) has some nonzero evaluation. Its sequence \(i\mapsto y_i(\theta)\) is a sum of at most \(b_m\) exponentials with distinct nonzero bases. It cannot vanish at \(b_m\) consecutive indices, by the Vandermonde determinant. Zeros repeat modulo \(d\) because replacing \(i\) by \(i+d\) scales the sum by \(\theta^{-1}\). Every cyclic window of \(b_m\) indices therefore meets a nonzero block. Counting the \(d\) windows gives at least \(\lceil d/b_m\rceil\) nonzero blocks. Adding their squared lengths proves the theorem. With exactly one surviving Fourier coordinate, all \(d\) blocks are nonzero and \(H_m=d\,p^{-2/m}\).

For \(L\subset R_n^r\) with positive row weights \(w_j\), apply the bound to each row projection. For each row whose reduction modulo \(p\) is nonzero, form \(H_{m,j}\) from its allowed spectral support. Every vector outside \(pR_n^r\) has a nonzero residue in at least one such row, so its energy is at least \(p^2\min_j w_j H_{m,j}\). The same colon reduction applies under this bound.

### A family beyond both explicit table sizes

Take \(q_0\equiv1\bmod 2n\) prime of polynomial size and let \(J\) impose \(t\) consecutive odd spectral zeros modulo \(q_0\), as in the block-transfer family. Assume \(1\le t\le(\log n)^A\) for fixed \(A\). Independently choose a split prime \(p\) with \(\log_2p=\Theta(\sqrt n)\), and let \(L\) be the intersection of \(J\) with the ideal allowing only one Fourier coordinate modulo \(p\). Such primes \(p\) exist by Siegel–Walfisz since \(2n=O((\log p)^2)\) in this range. Coprimality gives \((L:p)=J\). The Vandermonde bound and a collision among the binary vectors on the first \(k=1+\lfloor\log_2(q_0^t)\rfloor\le n\) coordinates give
\[
                     t+1\le\mu(J)\le k.
\]
Choose the least dyadic \(m\ge\log_2 p\). Then \(d\,p^{-2/m}\ge n/(4m)> k\) for all sufficiently large \(n\). Thus \(\mu(L)=p^2\mu(J)\). Solving \(J\) by the transfer costs \(n^{O(t)}\operatorname{poly}(S)\), and multiplication by \(p\) returns the original witness. In particular \(t=\lceil\log^*n\rceil\) gives total time \(n^{O(\log^*n)}\) on polynomial-bit inputs.

At every proper block size the allowed line modulo \(p\) projects onto a line in each of the \(d\) blocks, and no nonzero codeword is contained in a single block. Locally at \(p\), the independent block space therefore has dimension \(d\) modulo \(pR_n\), the global code has dimension one and the block shortening code is zero. This gives \(a_p=p^{d-1}\) and \(b_p=p\). Both exceed quasipolynomial size. The energy inequality removes this entire cost. The ordinary Gram determinant scale and minimum satisfy
\[
 g(L)=p^{2-2/n}q_0^{2t/n},\qquad
 \frac{\mu(L)}{g(L)}=\mu(J)p^{2/n}q_0^{-2t/n}=\Omega(t).
\]
Only an integer basis is needed on this family. The quotient has \(p\)-primary part \((\mathbb Z/p)^{n-1}\) and \(q_0\)-primary part \((\mathbb Z/q_0)^t\), so for \(t<n-1\) the smallest nontrivial Smith invariant is \(p\). The one-dimensional image modulo \(p\) is scalar-stable and hence occupies exactly one Fourier coordinate. These tests and forming the colon use polynomial-time integer and finite-field linear algebra. [Consecutive spectral zeros](RAMIFIED_BLOCK_TRANSFER.md#growing-determinant-ratios)

For the large prime ideal defined by the single equation \(f(\omega)=0\), there are \(n-1\) surviving coordinates. At a proper block size \(c_m=m\), and \(b_m=d\) when \(m\ge2\). For those block sizes the resulting lower bound on a vector outside \(pR_n\) is only \(1\). Each block independently maps onto the one prohibited evaluation, giving \(a_p=p\) and \(b_p=p^{d-1}\) on this family. Thus (1) also retains an exponential factor. Finding a shortest vector of that high-dimensional residue code in quasipolynomial time remains open. [One-prime test](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

## Exact replay

In degree \(128\) take \(p=257\), let \(J=(1-X)\) have minimum \(2\), and impose a single surviving Fourier coordinate modulo \(p\). With \(m=8\), the integer test \(2^8\cdot257^2\le16^8\) certifies the reduction. The replay independently enumerates all 256 nonzero residue codewords. Even before enforcing the parity of the coefficient sum, their least possible lift energy is \(707264\). The vector \(257(1-X)\) attains the original minimum \(132098\). Lean checks the implication from the number of nonzero blocks and their energy bounds to the total bound. It also checks that a minimizing witness in a scaled image attains the original minimum under the outside-energy inequality. The norm-divisibility and Fourier estimates are proved above. [Exact replay](experiments/ramified_block_transfer.py) · [Lean lemmas](lean/RamifiedBlockTransfer.lean)
