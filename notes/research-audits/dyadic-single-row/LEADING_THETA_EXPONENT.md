# Exact shortest vectors from the leading exponent at one fixed temperature

Let \(R=\mathbb Z[X]/(X^n+1)\) for dyadic \(n\), and let \(L\subset R^m\) be the coefficient lattice given by one congruence \(e=\sum_{i<m}H_i x_i\bmod QR\). Here \(Q\ge2\) is dyadic, every \(H_i=1\bmod 2R\), and \(D=mn\). Write \(\mu(L)\) for the first positive squared length and define
\[
       F(L)=-\log_2\!\left(\sum_{0\ne v\in L}2^{-\|v\|^2}\right).
\]

**Theorem.** A single estimate of \(F\) to additive error \(3D\) on a computable graph of the same degree and track count recovers the exact value of \(\mu(L)\). In the reverse direction the exact minimum itself estimates \(F(L)\) to that accuracy. The transformation and the arithmetic on the answer take polynomial time in the written input. The oracle may return an integer approximation with a known \(O(D)\) error constant. Thus an estimate of the binary exponent of the *nonzero* sum suffices, even when writing the leading zeros of that sum would take exponentially many digits.

### An absolute estimate independent of the input heights

For every full sublattice \(L\subseteq\mathbb Z^D\) of dimension \(D\ge2\),
\[
                   \mu(L)-3D\ \le F(L)\ \le \mu(L).
\]
One shortest word proves the upper bound. For \(\mu\le D\), the full sum is at most \((\sum_{j\in\mathbb Z}2^{-j^2})^D<3^D\), which gives the lower bound. For \(\mu>D\), disjoint open balls of radius \(\sqrt\mu/2\) about the words through squared grade \(j\) give the count \((1+2\sqrt{j/\mu})^D\) as an upper bound by volume. At \(j=\mu+k\) this is at most \(3^D\exp(Dk/(3\mu))\), using \(\sqrt{1+x}\le1+x/2\). The grades are integers, so the nonzero sum is bounded by \(2^{-\mu}3^D/(1-e^{1/3}/2)\le 2^{-\mu+3D}\).

### Amplification inside the graph family

Write \(U\) for the \(m\)-by-\(m\) upper shift with unit first superdiagonal, and \(C\) for the identity with ones added in the last row in columns \(1,\ldots,m-1\). Choose \(s\) to be the least power of two at least \(256m(Q^2+D+1)\), and set
\[
             A_s=C(sI+U)(sI+U^{\mathsf T})C^{-1}.
\]
This integral integer-track transformation has determinant \(s^{2m}\). Its reduction modulo two is \(C\,\operatorname{diag}(I_{m-1},0)C^{-1}\), the identity on the parity subspace \(e=\sum_{i<m}x_i\). Thus it preserves this entire subspace over \(R/2R\), including its nilpotent elements.

For explicit recovery of a graph equation use the column basis \(M=\left(\begin{smallmatrix}I&0\\H&Q\end{smallmatrix}\right)\) of \(L\), where \(H=(H_1,\ldots,H_{m-1})\). In \(A_sM\), the top left \((m-1)\)-square block is the identity modulo \(2R\). Invert it modulo \(Q'=Qs^{2m}\), for example by Newton lifting. The bottom entries of the first \(m-1\) columns then determine the row \(H'\). The remaining column satisfies the same equation because \(\det(A_sM)=Q'\) and the pivot block is invertible. The new graph has index \((Q')^n\), also the integer index of \(A_sL\), proving equality. Its row reduces to an all-ones row modulo \(2R\).

In the coefficient metric, \(\|C\|,\|C^{-1}\|\le1+\sqrt{m-1}\) and \(\|U\|=1\). Consequently
\[
  \left\|s^{-2}A_s-I\right\|\le(1+\sqrt{m-1})^2(2/s+1/s^2)
                                    \le 6m/s=:\delta .
\]
The squared norm of every word, after dividing the new grade by \(s^4\), is between \((1-\delta)^2\) and \((1+\delta)^2\) times its starting grade. The minimum satisfies the same bounds because \(A_s\) is a bijection onto the new lattice. The original graph contains the length-\(Q\) output-coordinate word, so \(\mu\le Q^2\). This gives \(|\mu(A_sL)/s^4-\mu(L)|<1/8\). A \(3D\)-accurate answer \(f\) on \(A_sL\) satisfies \(|f-\mu(A_sL)|\le6D\). Hence rounding \(f/s^4\) to the nearest integer gives the original squared minimum. The written size uses \(\log Q'=\log Q+2m\log s\); the construction never loops through the \(Q\) possible residues of an integer coefficient.

At fixed module rank, the general reduction to one row and the search-from-values reduction compose with this theorem. They permit nonfree inputs and positive integral marked metrics. With bounded-error answers, amplification across the polynomial number of value calls preserves a bounded overall error. A uniform quantum quasipolynomial algorithm for the exponent with polynomial dependence on written heights would therefore give the requested unrestricted exact search algorithm. [Reduction to one dyadic row](REDUCTION.md) · [Recovery of a word from values](../../INVARIANT_SEARCH_TO_VALUE.md)

### What a proposed measurement must resolve

Estimating the full sum \(\Theta_L(1/2)\) to small relative error can return a value indistinguishable from one. For example, in fixed dyadic degree \(n\ge4\) take \(Q=16\), \(H_0=1\), and \(H_1=1+8(1+\cdots+X^{n-1})\). Their squared minima are two and four. In the second graph no signed unit maps to a signed unit modulo 16. Its parity condition makes the squared grade even, and the diagonal pair \(x=y=1-X\) attains four. Apply the same \(A_s\) to both, with arbitrarily large dyadic \(s\). The new squared minima differ by \((2+O_m(1/s))s^4\), while both full theta values lie between \(1\) and \(1+2^{-\Omega(s^4)}\). Their graph descriptions take \(O_{n,m}(\log s)\) bits. An unconditioned draw at this temperature is nonzero with probability at most \(2^{-\Omega(s^4)}\). Independent such draws require \(2^{\Omega(s^4)}\) trials even to see a nonzero word with constant probability. This calculation models observations from that sampler; the two example multipliers are available explicitly.

The hard-annulus construction encodes a separate NP decision in later digits of the same fixed-temperature sum on graphs whose first shell is supplied. This shows why charging a general high-precision evaluator can overstate the information needed for first-minimum search. No algorithm for computing the coarse logarithm of the nonzero sum in the required time is established here. [Hardness of a guarded annulus and fixed-temperature readout](HOMOGENEOUS_ANNULUS_THETA_HARDNESS.md)

### Removing the zero word using the first nonzero ramified digit

Set \(\pi=1-X\). The equality of ideals \(\pi^nR=2R\) and \(R/\pi R=\mathbb F_2\) give a disjoint partition of \(L\setminus 2L\). For each \(0\le j<n\), take the \(2^m-1\) nonzero classes of \(\pi^jL/\pi^{j+1}L\). These are explicit affine lattices in the free graph basis. Let \(p=n(2^m-1)\), and denote their masses at nome \(1/2\) by \(Z_i\). The nonzero even contribution is at most \(2^{-3\mu}(\Theta_L(1/2)-1)\), by writing each such word as \(2v\). Hence
\[
  \max_i Z_i\ \le\ \Theta_L(1/2)-1
     \ \le\ \frac{p}{1-2^{-3\mu}}\max_i Z_i .
\]
The largest mass suffices to estimate the desired exponent to additive \(\log_2 p+1\). Specifying every class takes polynomial time at fixed track count.

There is a computational cost to estimating each mass in turn. On the two-track graphs of the annulus reduction, a single specified class of \(L/\pi L\) has a mass whose logarithm is NP-hard to approximate to additive \(3D\). The construction also permits the fixed public test that the first physical coefficient lane has odd coefficient sum. Every global shortest word in these examples lies outside the hard class. The hardness therefore applies to an evaluator that must handle all requested classes, including losing ones. Estimating just the largest mass remains sufficient for SVP. [Specified ramified class and fixed parity calculation](FIRST_DIGIT_THETA_HARDNESS.md)

[Exact replay](../../../code/research-audits/dyadic-single-row/check_leading_theta_exponent.py) checks the index, graph equation, parity row, ring action and minimum rounding on eight combinations of graph and scale, using two, three and four tracks.
