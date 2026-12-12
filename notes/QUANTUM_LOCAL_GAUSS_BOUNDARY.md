This independently audited mathematical argument distinguishes complete
finite Gauss invariants from the global window needed for exact SVP. It
is not a Lean proof, a quantum lower bound, or a new state preparation
algorithm. The exact lattice certificates already reside in the repository.

**Two rank-one inputs.** Put
\[
R=\mathbb Z[\zeta_{64}],\quad K=\mathbb Q(\zeta_{64}),\quad
\pi=1-\zeta_{64},\quad
q(x)=\frac1{32}\operatorname{Tr}_{K/\mathbb Q}(x\bar x),
\]
and
\[
\mathfrak p=(193,\zeta_{64}-94),\qquad
\bar{\mathfrak p}=(193,\zeta_{64}-154),\qquad
I=\mathfrak p\bar{\mathfrak p}^{-1}.
\tag{1}
\]
The roots are conjugate because \(94\cdot154\equiv1\pmod{193}\).
In particular \(I\bar I=R\). Both \((R,q)\) and \((I,q)\) are
integral lattices of ring rank one. Their squared minima are
\[
\begin{array}{c|cc}
L&\lambda_1(L)^2&\lambda_1(\pi L)^2\\\hline
R&1&2\\
I&3&4
\end{array}
\tag{2}
\]
For \(R\), coefficient units attain one, and the coefficient-sum-even
kernel has minimum two, attained by \(1-\zeta_{64}\). For \(I\), an
integral unimodular Gram matrix, exact rational-LDL exclusion through
energy two, a norm-three point, even kernel energies, and a norm-four
kernel point are certified in
[WITTPIC_ALLOCATION.md](WITTPIC_ALLOCATION.md),
[nonfree_class.py](../code/experiments/nonfree_class.py), and its
[exact report](../code/experiments/nonfree_class.json).
At the common decision bound \(B=1\), both kernels satisfy the strict
promise \(\lambda_1(\pi L)^2>B\), but only \(R\) has a vector in the
nonzero primitive coset of energy at most \(B\).

**Local unitary isometries.** For each rational prime \(\ell\), write
\(R_\ell=R\otimes\mathbb Z_\ell\) and similarly for \(I\).
If \(\ell\ne193\), then \(I_\ell=R_\ell\); the identity is an
\(R_\ell\)-linear isometry. At 193, complete splitting gives
\[
R_{193}\cong\prod_{a^{32}=-1\bmod193}\mathbb Z_{193},
\]
with the factors indexed by the Hensel lifts of the 32 roots. Complex
conjugation exchanges the factors indexed by \(a\) and \(a^{-1}\).
In this product, \(I_{193}=gR_{193}\), where \(g\) has component 193
at 94, component \(193^{-1}\) at 154, and component one elsewhere.
Thus
\[
g\bar g=1,\qquad x\longmapsto g^{-1}x
\tag{3}
\]
is an \(R_{193}\)-linear isometry from \(I_{193}\) to \(R_{193}\).
Every local isometry commutes with scalar multiplication by
\(\zeta_{64}\), denoted \(J\).

Reducing these isometries modulo prime powers and applying CRT proves,
for every positive integer \(M\),
\[
(I/MI,q\bmod M,J)\cong(R/MR,q\bmod M,J).
\tag{4}
\]
Here \(q\bmod M\) is well-defined because the integral Gram pairing
gives \(q(x+My)-q(x)\in M\mathbb Z\).
For **even** \(M\), we have \(ML\subseteq\pi L\). Hence
\(C_L=L\setminus\pi L\) defines a subset of \(L/ML\), and (4)
preserves that subset. For odd \(M\), primitive membership does not
descend: the image of \(C_L\) is the entire quotient. Primitive-restricted
statements must then use an even modulus, for example \(2M\).

Consequently the intrinsic complete Gauss sums
\[
\frac1{|L/ML|}\sum_{x\in L/ML}
 \exp\!\left(\frac{2\pi i a q(x)}M\right)
\tag{5}
\]
agree for \(L=I,R\), as do their primitive restrictions at even moduli
and other invariants of the finite quadratic modules with \(J\).
Complete Gauss invariants alone therefore cannot determine the minimum
or solve the promised decision problem above.
This statement does **not** identify the coordinate-labeled phase
oracles, nor does it cover a distinguished archimedean window, an
additional ambient period, or extra integral gluing data.

**The actual phase circuit and its cost.** Suppose a finite set
\(S\subseteq C_L\) admits an efficient uniform preparation, and its
integer energies satisfy \(0\le q(x)\le H\). Choose
\(Q=2^h>H\). Reversible evaluation of the integral quadratic form and
the controlled phase \(e^{2\pi i t q(x)/Q}\), followed by an inverse
QFT on uniform \(t\in\mathbb Z/Q\mathbb Z\), implement
\[
\frac1{\sqrt{|S|}}\sum_{x\in S}|x\rangle|0\rangle
\longmapsto
\frac1{\sqrt{|S|}}\sum_{x\in S}|x\rangle|q(x)\rangle.
\tag{6}
\]
The gate cost is polynomial in dimension, coordinate and Gram bit
lengths, \(h\), and \(\log(1/\varepsilon)\) for circuit error
\(\varepsilon\). Controlled phase powers use arithmetic; the cost is
not proportional to numerical \(H\). Directly computing the energy
register gives the same result without a Fourier presentation.

Writing
\[
A_t=\frac1{|S|}\sum_{x\in S}e^{2\pi i t q(x)/Q},\qquad
N_k=|\{x\in S:q(x)=k\}|,
\]
the exact windowed Fourier identity is
\[
\frac{N_k}{|S|}=\frac1Q\sum_{t=0}^{Q-1}A_t e^{-2\pi i tk/Q}.
\tag{7}
\]
Accepting energy at most \(B\) in (6) succeeds with probability
\(p=N_{\le B}/|S|\). Standard amplitude amplification costs
\(O(p^{-1/2})\) preparation and marking calls for constant success,
when \(p>0\). This charges overlap; it is not a lower bound against
other algorithms. Efficient complete Gauss sums do not supply the
windowed coefficients (7), their normalization, or a favorable \(p\).
