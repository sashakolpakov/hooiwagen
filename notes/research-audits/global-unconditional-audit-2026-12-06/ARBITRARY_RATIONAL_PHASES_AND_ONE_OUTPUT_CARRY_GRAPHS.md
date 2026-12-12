# Arbitrary rational phases and one-output carry graphs

Analytical derivation, 11 December 2026.

This note extends the one-output construction from its original phase ideal to every written rational field phase. The extension produces an actual ideal retaining each protected original word with a stated probability. It does not give a lower bound for strict original progress. A half-coordinate phase also has a classical sampler whose cost does not enumerate the numerical quotient.

## 1. Exact input and phase

Let \(K=\mathbb Q(\zeta)\), where \(\zeta=\zeta_{2n}\) and \(n\) is dyadic, and let \(R=\mathbb Z[\zeta]\). Thus \([K:\mathbb Q]=n\). Write
\[
 t(z)=\operatorname{Tr}_{K/\mathbb Q}(z)/n,\qquad
 \langle x,y\rangle=t(x\bar y),\qquad q_0(x)=\langle x,x\rangle .
\]
The power basis is orthonormal for this real pairing. Let \(\mathfrak A\) be any integral invertible ideal, and put
\[
 V=\mathfrak A^{-1},\quad H=V/R,\quad D=N\mathfrak A,\quad Q=D^{1/n}.
 \tag{1}
\]
Conjugate coprimality is not needed for this statement. The Hermitian dual of \(V\) is \(\bar{\mathfrak A}\), so the character group of \(H\) is \(R/\bar{\mathfrak A}\).

For \(h\in H\), let \(z(h)\in V\) be its coefficientwise representative in \([-1/2,1/2)^n\). Fix an arbitrary supplied \(\gamma\in K\). Prepare
\[
 |\psi_\gamma\rangle=D^{-1/2}\sum_{h\in H}
                 e(-\langle\gamma,z(h)\rangle)|h\rangle ,
 \qquad e(s)=\exp(2\pi i s).
 \tag{2}
\]
There is no requirement that \(\gamma\) belong to \(V\), the unitary ideal \(W\), or any fixed ideal. The centered section makes (2) an unambiguous function even if its phase does not descend from a linear character of \(H\).

The plus-sign Fourier transform gives an integral character lift \(d\in R\) with law
\[
 p_\gamma(d)=D^{-2}\left|\sum_{h\in H}
 e\bigl(\langle z(h),d\rangle-\langle\gamma,z(h)\rangle\bigr)\right|^2 .
 \tag{3}
\]
The real pairing is symmetric. Changing \(d\) by \(\bar{\mathfrak A}\) does not change the probability or the constructions below. Put
\[
                         a=\overline{d-\gamma}.
 \tag{4}
\]
Unlike the earlier restricted-phase construction, \(a\) need not belong to \(\bar V\).

## 2. Pointwise translation estimate

Protect a fixed nonzero \(x\in V\) with \(q_0(x)\le U<1/4\). It is centered. Every coordinate of a uniform \(z(h)\) is uniform on a finite cyclic grid modulo \(\mathbb Z\). Its increment \(x_i\) belongs to that same grid. The exact wrap probability is \(|x_i|\), including an even grid with the chosen half-open convention. Thus the probability of any wrap is at most
\[
                        \varepsilon_x=\|x\|_1\le\sqrt{nU}.
 \tag{5}
\]
On the complement, \(z(h+\ell(x))=z(h)+x\). No bound on the phase on the wrap set is needed beyond its modulus being one. Fourier orthogonality gives, for the random centered reading
\[
                         r=[\langle x,d-\gamma\rangle]_{\mathbb R/\mathbb Z},
\]
\[
 \left|1-\mathbb E e(jr)\right|\le 2j\varepsilon_x
 \qquad(j\ge1).
 \tag{6}
\]
Indeed, the characteristic identity is
\[
 \mathbb E e(\langle x,d\rangle)
   =D^{-1}\sum_h f_\gamma(h)\overline{f_\gamma(h+\ell(x))}.
\]
On a no-wrap translation the summand is \(e(\langle\gamma,x\rangle)\). For \(j\) translations, the union of the \(j\) translated wrap events has probability at most \(j\varepsilon_x\).

For \(0<\tau\le1/2\), take \(m=\lceil1/\tau\rceil\). If \(|r|\ge\tau\), the geometric-sum estimate and \(\sin(\pi |r|)\ge2|r|\) show
\[
 \frac1m\sum_{j=1}^m(1-\cos(2\pi jr))\ge\frac12.
\]
Averaging (6) consequently proves
\[
              \Pr(|r|\ge\tau)\le2\varepsilon_x(m+1)
                                  \le4\varepsilon_x/\tau.
 \tag{7}
\]
This is pointwise in the arbitrary rational phase \(\gamma\). It holds for every root rotation of \(x\) with the same right side.

Let \(y=[ax]_R\). Its \(n\) coefficients are the centered rotation readings in (7), in reversed power-basis order. They are actual rational numbers, not formal residues. Without assuming their independence,
\[
\begin{aligned}
 \Pr(q_0(y)>B)
 &\le \sum_i\mathbb E\min(1,y_i^2/B)\\
 &=\sum_i\int_0^1\Pr(|y_i|>\sqrt{Bu})\,du
 \le \frac{8n\varepsilon_x}{\sqrt B}.
\end{aligned}
 \tag{8}
\]
For \(0<\beta<1\), the rational choices
\[
 B=\frac{64n^3U}{\beta^2},\qquad
 \omega=\frac U B=\frac{\beta^2}{64n^3},\qquad E=2U
 \tag{9}
\]
give \(\Pr(q_0(y)\le B)\ge1-\beta\).

## 3. Actual native module and exact original projection

Form the full lattice
\[
 G_a=\{(x,y):x\in V,\ y-a x\in R\},\qquad
 q_\omega(x,y)=q_0(x)+\omega q_0(y).
 \tag{10}
\]
Its exact second projection is \(R+aV\). A phase-only envelope is \(V+\bar\gamma V\). In general the latter cannot be replaced by \(R+\bar\gamma V\): with \(\gamma=0,d=1\), the exact projection is \(V\).

An explicit basis of (10) is obtained from those of \(V\) and \(R\) by the determinant-one shear \((x,r)\mapsto(x,ax+r)\). It follows that the unweighted covolume is \(D^{-1}\), and its squared normalized determinant in ordinary dimension \(2n\) is
\[
                              g(G_a)=\frac{\sqrt\omega}{Q}.
 \tag{11}
\]
There is no extra denominator-index penalty from the second projection. It is already included in this actual shear lattice.

Require
\[
                 E<g(G_a)
 \quad\Longleftrightarrow\quad
                 D^2(4UB)^n<1
 \quad\Longleftrightarrow\quad
                 \beta>16n^{3/2}QU.
 \tag{12}
\]
The rational middle test is the implementation gate. The complete canonical prefix through squared cutoff \(E\), computed by the developed canonical-filtration algorithm, has native rank at most one and contains every vector of (10) through that cutoff. With probability at least \(1-\beta\), it contains the actual pair \((x,[ax]_R)\), whose first coordinate is nonzero.

On that event its \(K\)-span is \(K(1,T)\). The original ideal it returns is exactly
\[
                          C=V\cap(T-a)^{-1}R.
 \tag{13}
\]
An inverse image is meant also at \(T=a\), when \(C=V\). There is no extra condition \(Tx\in V\). Zero or vertical outputs on false trials are recorded as misses. In particular,
\[
                            C=V\quad\Longleftrightarrow\quad T-a\in\mathfrak A.
 \tag{14}
\]
If \(x\) generates \(V\), capture forces \(C=V\). Thus even this larger phase class supplies no universal positive lower bound for the rate of proper captured ideals.

The stronger, separate gate
\[
                        2^{2n+1}E<g(G_a)
 \tag{15}
\]
permits the classical LLL short-prefix and \(R\)-closure implementation. It is the reviewed orbit-Hadamard argument: the closure retains all \(E\)-short vectors and must have proper \(K\)-span. The common phase affects neither determinant argument.

## 4. Written-bit and coherent costs

Ideal bases, centered representatives, character lifts, the graph, its second projection, and (13) use rational field arithmetic and integer normal forms. Their written heights are polynomial in the original ideal data, \(\operatorname{bits}(\gamma)\), and \(\operatorname{bits}(U,\beta)\). A huge numerical denominator of \(\gamma\) is not enumerated.

Prepare the uniform finite group by its Smith factors and compute the rational phase in (2) reversibly. Finite range preparation and arbitrary-modulus Fourier transforms have polynomial cost in the written data and \(\log(1/\nu)\) for total circuit error \(\nu\); the finite-QFT contract is developed in Chapter 6 and used in Chapter 35. The canonical implementation has the fixed-native-rank quasipolynomial cost proved in Chapter 31. Under (15), the postprocessing is deterministic polynomial time. Every false output has the same bounded formation/readout cost.

For a source-computed phase distribution of uniformly bounded written height, the ideal-law capture estimate remains pointwise in \(\gamma\), so its average is unchanged. A joint coherent phase register is also permitted: use a state-vector error for its initial preparation and operator-norm errors for the controlled phase and Fourier gates. In the LLL version, keep all sample and phase registers, reversibly compute the deterministic lattice output, copy its canonical encoding, and uncompute workspace. Measuring these records gives the stated candidate law; there is no additional readout postselection. This is not a shortest-word state.

Total sampling error \(\nu\) and recognized canonical-algorithm failure \(\delta\) reduce the fixed-word capture lower bound to \(1-\beta-\nu-\delta\). These terms must be charged in any repetition or calibrated filter. A source-computed distribution is not presumed to pass a proper-rate test.

## 5. An explicit half-coordinate phase with a classical sampler

Choose one ordinary power-basis vector \(e_i=\zeta^i\), and put \(\gamma=e_i/2\). The phase depends only on the homomorphism
\[
                  h\longmapsto z_i(h)\bmod\mathbb Z.
\]
Let its image have order \(s\). This integer is computed from a true basis by gcd and normal forms; no factorization is needed. The phase Fourier support consists exactly of the characters represented by \(d=j e_i\), \(j\in\mathbb Z/s\). These are all distinct on \(H\).

Write the centered coordinate as \(k/s\) for \(s\) consecutive integers \(k\). The one-dimensional geometric sum gives the exact distribution
\[
 \Pr(d=j e_i)
   =\left|\frac1s\sum_k e((j-\tfrac12)k/s)\right|^2
   =\frac{1}{s^2\sin^2(\pi(j-\tfrac12)/s)}.
 \tag{16}
\]
For \(s=1\), this correctly gives the sole probability one. For general \(s\), set \(r_j=\operatorname{dist}(j-\tfrac12,s\mathbb Z)\). Since \(0<r_j\le s/2\),
\[
                      \Pr(d=j e_i)\le\frac1{4r_j^2}.
 \tag{17}
\]
For each positive half-integer distance there are at most two residues. The tail at distance greater than an integer \(K\ge2\) is at most
\[
       \frac12\sum_{k=K}^{\infty}(k+\tfrac12)^{-2}\le \frac1K.
 \tag{18}
\]
List only the residues with \(r_j\le K\), merging duplicates modulo \(s\). There are at most \(2K+2\). Conditioning (16) on this list changes total variation by at most \(1/K\). Approximate its probabilities by certified trigonometric evaluation and rounded finite sampling, allocating a further error \(\nu/2\). Taking \(K\ge2/\nu\) gives total variation at most \(\nu\), in
\[
               \operatorname{poly}(n,\operatorname{bits}(V),\log s,\nu^{-1})
 \tag{19}
\]
classical bit operations. This is a bounded finite computation; it does not build an \(s\)-entry table or use unbounded rejection. All angle reduction and elementary-function precision have polynomial bit cost.

Combining this sampler with (15) gives an entirely classical candidate-ideal operation for this prescribed phase at fixed native rank. It preserves the probability in Sections 2–3 up to the charged \(\nu\). Combining it with the smaller gate (12) still uses the priced canonical-filtration algorithm. Neither conclusion asserts that the resulting ideal is proper with useful probability.

## 6. Sources and scope

The predecessor is the completely read private note SINGLE_OUTPUT_FOURIER_GRAPHS_AND_PROGRAMMED_PRIMARY_IMAGES.md, SHA256 f3c59e076446a1924b7cb7c2c5708037ac5db818bf443280774a94d60655b0dd. Its restricted phase lay in \(W=\bar{\mathfrak A}\mathfrak A^{-1}\). The present proof explicitly replaces that hypothesis; it must not be silently attributed to the predecessor.

The finite-group translation argument is from the fully read FINITE_ABELIAN_FOURIER_CARRIES_AND_PAIRED_IDEALS.md, SHA256 201fa85469dd42a2ced560c80b5185f3300da39ac37369a82fe48feeb8a913c6. The arbitrary-phase extension, exact projection correction, and half-coordinate sampler are derived here. No numerical experiment or mathematical program was used.
