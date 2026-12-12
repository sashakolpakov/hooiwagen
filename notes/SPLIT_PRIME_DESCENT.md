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

## The single forbidden root as a sum of logarithmically many residues

Return to \(p\in[2^{n/4},2^{n/4+1})\), \(I_\omega=\ker(f\mapsto f(\omega))\), and set \(B=n/4+1\). This upper bound on \(\mu(I_\omega)\) is known before search. Choose the largest dyadic \(m\mid n\) satisfying \((9B)^m\le p^2\). For sufficiently large \(n\) it exists and gives \(m=\Theta(n/\log n)\), \(d=n/m=O(\log n)\). Write \(\alpha=\omega^d\). The child ideal \(C=\ker(y\mapsto y(\alpha))\subset R_m\) has index \(p\) and normalized determinant \(p^{1/m}\). It is semistable: the unique first Harder–Narasimhan subspace is invariant under scalar rotation, and this action is irreducible over \(\mathbb Q\). Thus \(\operatorname{nd}_{\min}(C)=p^{1/m}\ge3\sqrt B\). Also every nonzero \(z\in C\) has \(q(z)\ge p^{2/m}\) by norm divisibility and AM–GM.

For **any specified** \(g\in\mathbb F_p\), take its integer representative \(g_0\) and use Theorem B(a) with parameter \(3\) on \(C\) and target \(g_0\cdot1\). The guaranteed list-decoding radius covers \(\sqrt B\). For each returned \(z\) form \(y=g_0-z\) and check the evaluation and squared length exactly. Distinct eligible \(y\)'s would differ by a nonzero element of \(C\) of length at most \(2\sqrt B\), which is impossible. This computes the unique \(y_g\) of energy at most \(B\), or an empty entry, in quasipolynomial quantum time. Each call returns a correct list with probability at least one half or signals failure. Independent repetitions reduce failure to the required level. The kernel bound also gives the assumptions of the existing Lean uniqueness lemma. [Released Theorem B(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414) · [Unique short lift in Lean](../formalization/SmallModulusRecovery.lean#L155)

The original optimization is now exactly
\[
   \min_{\substack{g_0,\ldots,g_{d-1}\in\mathbb F_p\\
                   \sum_i\omega^i g_i=0,\ (g_i)_i\ne0}}
       \sum_{i<d} q(y_{g_i}) ,
\]
with empty entries assigned infinite cost. Each block of an original minimum has energy at most \(B\). Conversely every finite tuple lifts, and the displayed equation enforces membership in \(I_\omega\). The zero residue has the unique representative zero in the local ball. The number of residue variables is logarithmic, and each variable has an exponential-size domain.

There is an explicit coherent input for this search. Prepare a uniform superposition over the nonzero integer coefficient vectors of total squared length at most \(B\). Suffix counts obey \(N_{j,t}=\sum_{z^2\le t}N_{j-1,t-z^2}\), \(N_{0,t}=1\) for \(t\ge0\). These tables have polynomial size and bit length since \(B=O(n)\). Reversible unranking prepares the finite uniform state to any specified precision. Evaluate every block to obtain its \(g_i\), then erase its coefficients using the unique decoder above. Bounded-error decoding of a unique classical output can be made coherent by amplification, copying the checked output, and reversing the computation, with polynomial overhead in the requested precision bits. On each input the successful filtered output is canonical. If the amplified failure probability is at most \(\varepsilon\), compute-copy-uncompute incurs norm error \(O(\sqrt\varepsilon)\). Retaining the residue as a control makes this bound uniform over superpositions. Across \(d\) blocks it suffices to use \(\varepsilon=O(\eta^2/d^2)\) for total error \(O(\eta)\). Thus quasipolynomial work prepares the joint residue state with the original energy bound intact.

Simply measuring the zero-sum condition on this state typically has exponentially small success. For any fixed nonzero coefficient vector of energy at most \(B\), its nonzero norm, of size at most \(B^{n/2}\), has \(O(\log n)\) prime divisors in the specified interval. There are \(\gg 2^{n/4}/n^2\) eligible primes. For any distribution on these vectors independent of \(p\), averaging over the primes bounds the probability of vanishing at **any** of their primitive roots by \(O(n^2\log n\,2^{-n/4})\). By Markov's inequality all but an \(O(n^2\log n\,2^{-n/8})\) fraction of primes have acceptance at most \(2^{-n/8}\). The joint state supplies reversible local witnesses. An efficient operation selecting the minimum nonzero compatible tuple, including its success probability, remains the missing step.

The [scalar-division certificate](ORBIT_PROJECTION_BOUND.md) applies the block-energy argument over arbitrary integer moduli. On the complementary single-equation family, [tensor phase states](AFFINE_PHASE_BRIDGE.md) enforce the prescribed congruence at length \(O(n^2)\) and give a shorter conditional distribution with a proved witness probability. The exact search at that shorter scale still has an exponential total bound.

## Exact replay

In degree \(128\) take \(p=257\), let \(J=(1-X)\) have minimum \(2\), and impose a single surviving Fourier coordinate modulo \(p\). With \(m=8\), the integer test \(2^8\cdot257^2\le16^8\) certifies the reduction. The replay independently enumerates all 256 nonzero residue codewords. Even before enforcing the parity of the coefficient sum, their least possible lift energy is \(707264\). The vector \(257(1-X)\) attains the original minimum \(132098\). Lean checks the implication from the number of nonzero blocks and their energy bounds to the total bound. It also checks that a minimizing witness in a scaled image attains the original minimum under the outside-energy inequality. The norm-divisibility and Fourier estimates are proved above. [Exact replay](../code/experiments/ramified_block_transfer.py) · [Lean lemmas](../formalization/RamifiedBlockTransfer.lean)
