# Finite circuits, Gaussian amplitudes, and the lattice class state

**Alexander Kolpakov — Advent 2026**

**WORKING MANUSCRIPT CHAPTER — 10 December 2026.** This chapter constructs the actual class-state interface used by the integral-lattice decoder. Its mathematical state construction, normalization, and error estimates are proved below. It does not yet give the subgroup-conversion and generator-recovery algorithm, the acquisition of the short dual input, or unrestricted shortest-vector coverage.

The preceding chapter is [Integral lattices, Boolean projections, and the finite group behind the decoder](CLASSICAL_FOUNDATIONS.md). We recall its notation when needed. Parameter bit bounds use base-two logarithms; \(\ln\) denotes the natural logarithm. Lengths refer to the specified Euclidean metric. Our Gaussian convention is
\[
 \rho_s(x)=e^{-\pi\|x\|^2/s^2},\qquad
 \rho_s(S)=\sum_{x\in S}\rho_s(x),\qquad
 D_{L,s,c}(x)=\frac{\rho_s(x-c)}{\rho_s(L-c)}\quad(x\in L).
 \tag{1}
\]
The amplitude associated with this probability is its positive square root, not \(\rho_s(x-c)\) itself.

## 1. What a finite circuit has to implement

A register with \(b\) qubits has the computational basis indexed by \(b\)-bit strings. A quantum state is a unit vector; computational-basis measurement returns a label with probability equal to the squared absolute value of its amplitude. A unitary circuit is a product of gates on bounded numbers of qubits. We fix a finite universal gate set closed under inverses, containing reversible Boolean gates, Hadamards, and their necessary bounded controls. No operation is supplied by quantum random access to a classical table.

A family is uniform here when a classical algorithm, given the written size and precision parameters, writes its gates in polynomial time per gate. Input integers and rational matrices occupy fixed-length registers used as controls. Branches, list lengths and work-register sizes are bounded in advance from those parameters; unused entries are padded. This permits coherent execution on superpositions of inputs of the prescribed length.

Three circuit facts will be used.

**Reversible arithmetic.** A deterministic \(T\)-step bit computation has a reversible simulation with polynomial overhead. Record its successive Boolean gate outputs, copy the answer, and reverse the computation to erase the history. It implements
\[
 |x\rangle|0\rangle|0\rangle\longmapsto
 |x\rangle|F(x)\rangle|0\rangle.
\]
If \(F\) is a bijection with an efficiently computable inverse, compute \(F(x)\), recover and subtract \(x\) using \(F^{-1}\), and swap registers. Integer normal forms, rational linear algebra, comparisons, modular arithmetic and sorting below are used this way.

**Numerically specified rotations.** A one-qubit rotation or phase specified to \(j\) binary angle bits can be approximated to operator error \(\delta\) with \(\operatorname{poly}(j,\log(1/\delta))\) gates. We use the standard constructive finite-gate approximation theorem for one-qubit unitaries for this compilation step. Its controlled implementation must preserve relative phases. For one angle bit, express the operation as \(UXU^{-1}X\), with \(X\) a controlled NOT and \(U\) a half-angle rotation, or a phase on an auxiliary qubit. An arbitrary global phase in an approximation to \(U\) cancels against its inverse. Apply this construction to the angle bits. Angles, square roots and exponentials are computed to the required binary precision, used, and uncomputed. This general compilation theorem is explicitly a standard circuit foundation; it is not reproved here.

**Error bookkeeping.** A sequence of unitary or isometric steps with errors \(\delta_i\), uniformly on their intended input subspaces, has total error at most \(\sum_i\delta_i\), by telescoping. The same holds for controlled steps when the bound is uniform in every control value. Unit vectors within \(\delta\) have measurement distributions within statistical distance \(\delta\). For a basis measurement this follows by Cauchy–Schwarz on
\(\sum_j\big||a_j|^2-|b_j|^2\big|\); for a general measurement include its implementing isometry first.

These facts provide no Gaussian or subgroup oracle. Below we specify the arithmetic and rotations for the states actually used. Infinite sums such as \(\sum_{x\in L}\sqrt{D(x)}|x\rangle\) are sometimes reference vectors in a countable Hilbert space. Actual registers represent finite label sets, with the norm of the omitted part charged as error. The class state in (9), unlike the untruncated Gaussian, is itself finite.

## 2. Gaussian estimates with the normalizers retained

These estimates hold for Euclidean lattices without an integral-metric hypothesis. Let \(L\) be a full-rank lattice in its Euclidean real span \(V\), of dimension \(r\), with dual \(L^*\) and covolume \(\det L\). Every center \(c\) in this section belongs to \(V\).

**Lemma 1 (Gaussian mass).** For \(s>0\) and \(c\in V\),
\[
 \rho_s(L+c)=\frac{s^r}{\det L}
 \sum_{y\in L^*}e^{-\pi s^2\|y\|^2}e^{2\pi i\langle y,c\rangle}.
 \tag{2}
\]
Consequently \(\rho_s(L+c)\leq\rho_s(L)\), \(\rho_s(L)\geq s^r/\det L\), and, with \(\delta=\rho_{1/s}(L^*\setminus\{0\})\),
\[
 \frac{1-\delta}{1+\delta}\rho_s(L)
 \leq\rho_s(L+c)\leq\rho_s(L).
\]

**Proof.** Periodize \(e^{-\pi\|x\|^2/s^2}\) over \(L\). Its Fourier coefficients on a fundamental domain are its Euclidean Fourier transform at \(L^*\), divided by \(\det L\). The one-dimensional Gaussian integral and multiplication in orthonormal coordinates give that transform as \(s^r e^{-\pi s^2\|y\|^2}\). Absolute convergence permits the Fourier expansion and evaluation at \(c\), giving (2). The triangle inequality bounds the sum by its value at zero. The zero-frequency term and the total \(\delta\) of the other absolute values give the lower bounds. \(\square\)

For \(t\geq1\),
\[
 2\sum_{\ell\geq1}e^{-\pi t^2\ell^2}
 \leq\frac{2e^{-\pi t^2}}{1-e^{-3\pi}}
 <2.01e^{-\pi t^2},                                      \tag{3}
\]
since \(\ell^2-1\geq3(\ell-1)\). Thus, uniformly in real \(c\),
\((1-\theta)t\leq\rho_t(\mathbb Z+c)\leq(1+\theta)t\), where
\(\theta=2.01e^{-\pi t^2}\).

**Lemma 2 (quadratic tail).** Let \(A\ne0\) be positive semidefinite and self-adjoint, \(x\geq0\), and \(Y\sim D_{L,s,c}\). Then
\[
 \Pr\!\left[
 \langle Y-c,A(Y-c)\rangle\geq
 \frac{s^2}{2\pi}
 \left(\sqrt{\operatorname{Tr}A}+\sqrt{2x\|A\|}\right)^2
 \right]
 \leq\frac{\rho_s(L)}{\rho_s(L-c)}e^{-x}.                  \tag{4}
\]
The threshold can be increased to \(s^2(\operatorname{Tr}A+2x\|A\|)/\pi\).

**Proof.** For \(0\leq u<1/\|A\|\), put \(T=(1-uA)^{-1/2}\). The identity
\(\rho_s(z)e^{\pi u\langle z,Az\rangle/s^2}=\rho_s(T^{-1}z)\)
and (2) imply
\[
 \mathbb E e^{\pi u\langle Y-c,A(Y-c)\rangle/s^2}
 \leq\det(T)\frac{\rho_s(L)}{\rho_s(L-c)}.
\]
The dual of \(T^{-1}L\) is \(TL^*\), whose vectors are no shorter, so its centered dual Gaussian mass is no larger. Write \(a=\|A\|\), \(\tau=\operatorname{Tr}A\). The inequality
\(-\log(1-v)\leq v/(1-v)\) gives
\(\log\det T\leq u\tau/[2(1-ua)]\).
For \(x>0\), set \(\vartheta=\sqrt\tau+\sqrt{2xa}\) and \(u=\sqrt{2x/a}/\vartheta\). Markov's inequality has exponent at most
\[
 \frac{u\tau}{2(1-ua)}-\frac{u\vartheta^2}{2}=-x.
\]
The case \(x=0\) is immediate. Finally \((a+b)^2\leq2a^2+2b^2\) gives the weaker threshold. \(\square\)

**Lemma 3 (dual and subspace mass).** If \(L\) has a basis whose Gram–Schmidt lengths are at most \(R_1\), and \(s\geq R_1\), then
\[
 \rho_{1/s}(L^*)\leq
 \left(1+2.01e^{-\pi s^2/R_1^2}\right)^r.                 \tag{5}
\]
For every proper real subspace \(E\),
\[
 D_{L,s}(L\cap E)\leq\tfrac12\rho_{2/s}(L^*).              \tag{6}
\]

**Proof.** For a basis \(v_i\), write
\(\sum_i z_i v_i=\sum_i(z_i+c_i)\widetilde v_i\), where \(c_i\) depends only on \(z_{i+1},\ldots,z_r\), and put \(s_i=s/\|\widetilde v_i\|\). Sum over \(z_1\), then \(z_2\), and so on. Equations (2)–(3) bound each shifted sum by
\(s_i(1+2.01e^{-\pi s^2/R_1^2})\).
Since \(\prod_i s_i=s^r/\det L\), another application of (2) proves (5).

For (6), choose a unit vector perpendicular to \(E\), and let \(T\) double that direction and fix its orthogonal complement. It fixes \(E\), has determinant two, and \(\|T^{-1}y\|\geq\|y\|/2\). Therefore
\[
 \rho_s(L\cap E)\leq\rho_s(TL)
 =\frac{s^r}{2\det L}\rho_{1/s}(T^{-1}L^*)
 \leq\frac{s^r}{2\det L}\rho_{2/s}(L^*).
\]
Divide by \(\rho_s(L)\geq s^r/\det L\). \(\square\)

The norms and widths in these statements use the same specified metric. No covariance normalization or replacement of the original form is implicit.

## 3. Coherent Gaussian preparation from a short basis

**Theorem 4 (finite Gaussian preparation).** Let \(v_1,\ldots,v_r\) be a lattice basis with rational Gram. Suppose \(a^2,s^2>0\) are rational,
\[
 e^{-\pi a^2}\leq\frac1{24r},\qquad
 s\geq a\|\widetilde v_i\|\quad\text{for all }i,
\]
and \(0<\varepsilon\leq1/2\). With total written input length at most \(\beta\), a finite unitary circuit prepares, with clean work, a state within
\(5r e^{-\pi a^2}+\varepsilon\) of
\[
 |\mathsf G_{L,s}\rangle=
 \sum_{z\in\mathbb Z^r}
 \sqrt{D_{L,s}\!\left(\sum_i z_i v_i\right)}\,|z\rangle.
 \tag{7}
\]
Its construction and size are
\(\operatorname{poly}(\beta,a^2,\log(1/\varepsilon))\), with an absolute exponent. The cost is polynomial in numerical \(a^2\), not only its bit length.

**Exact conditional arithmetic.** Write
\(\sum_i z_i v_i=\sum_i(z_i+c_i)\widetilde v_i\) and
\(s_i=s/\|\widetilde v_i\|\geq a\), where \(c_i\) is a rational linear function of the later coordinates. The hypothesis implies \(a\geq1\). Choose \(k_i\geq0\) with
\(s'_i=s_i/2^{k_i}\in[a,2a)\). Rational-square comparisons compute \(k_i\), whose numerical value is polynomial in \(\beta\).

Proceed for \(i=r,r-1,\ldots,1\). Compute \(c_i\), prepare \(u_i\) uniformly on \(0,\ldots,2^{k_i}-1\) using Hadamards, and put
\(c'_i=(c_i+u_i)/2^{k_i}\).
Ideally prepare the one-dimensional distribution proportional to
\(\rho_{s'_i}(y_i+c'_i)\), and pack \(z_i=2^{k_i}y_i+u_i\).
Packing is a bijection by Euclidean division, so its old coordinates and the computed centers can be uncomputed exactly.

The ideal probabilities produced are
\[
 p(z)=\frac{\rho_s(\sum_i z_i v_i)}
 {\prod_i2^{k_i}\rho_{s'_i}(\mathbb Z+c'_i)}.
\]
This denominator depends on the suffix and residue; it is not silently replaced by a constant. Put \(\theta=2.01e^{-\pi a^2}\), so \(r\theta<1/10\). Each denominator factor lies between \((1-\theta)s_i\) and \((1+\theta)s_i\). Hence the ratios of \(p(z)/D_{L,s}(\sum_i z_iv_i)\) at two points differ by at most
\(\gamma=((1+\theta)/(1-\theta))^r\).
Both probabilities sum to one, so each ratio lies in \([\gamma^{-1},\gamma]\). The positive-amplitude vector distance is therefore at most
\[
 \sqrt\gamma-1\leq e^{1.1r\theta}-1
 \leq2r\theta<5r e^{-\pi a^2}.
\]
This accounts for conditional normalization in (7).

**Finite truncation and rotations.** Set \(\eta=\varepsilon/(32r)\),
\(L_0=\lceil\log_2(16/\eta^2)\rceil\), and take the least integer \(K\geq2\) satisfying
\((K-2)^2\geq16a^2L_0\).
Retain only the \(2K\) integers
\[
 -K<y_i+\lfloor c'_i\rfloor\leq K .
\]
Outside them \(|y_i+c'_i|\geq K-1\). Lemma 2 at \(x=L_0\), with \(s'_i<2a\) and the mass ratio from Lemma 1, bounds the omitted conditional probability by
\(2e^{-L_0}\leq\eta^2/8\).
Indeed its one-dimensional length threshold is less than \(4a\sqrt{L_0}<K-1\). The normalized truncated state is within \(\eta\) of the full state.

Approximate the positive weights on these integers by rationals with relative error at most \(\eta\). After normalization their probability ratios lie between \((1-\eta)/(1+\eta)\) and its reciprocal, so the positive-amplitude state changes by at most \(3\eta\). Truncation and rational weights therefore cost at most \(4r\eta\leq\varepsilon/2\).

Prepare this finite distribution by a binary tree of partial sums. For each prefix, rotate the next qubit using the ratio of the masses of its two children; zero child masses are handled exactly. These masses and angles are computed reversibly and uncomputed. There are \(\lceil\log_2(2K)\rceil\) sequential rotations on a path. Computing their partial sums may scan the \(2K\) weights; that polynomial cost is included. Give all rotations total error at most \(\varepsilon/2\). The uniform conditional error bounds and telescoping yield the additional \(\varepsilon\) in (7).

**Heights and uniformity.** The numbers \(s_i^2,(s'_i)^2\) and coefficients of \(c_i\) have polynomial bit length. Exponentially large widths are handled by the \(k_i\) low bits, without enumerating \(2^{k_i}\) residues. The number \(2K\) is polynomial in \(a^2\) and \(\log(1/\varepsilon)\). On the retained interval the exponential's exponent has polynomial magnitude, so relative approximation requires only polynomially many bits. Binary-large center integer parts are stored, not enumerated. The reverse recurrence for \(z_i\) has \(r\) steps with rational coefficients of polynomial height, so all coordinate registers need polynomially many bits. Bounds for these registers can be chosen in advance.

The controlled rotations have the common phase convention of §1. Packing and its inverse are exact. Reversible simulation and finite-gate compilation thus give the claimed size and construction bounds, with no input-dependent unknown phase left in the work. \(\square\)

A short independent set can replace the basis input when the lattice itself is written. Given independent \(\chi_1,\ldots,\chi_r\in L\), use integer kernels and normal forms to choose a basis \(v_i\) whose first \(i\) vectors generate
\(L\cap\operatorname{span}_{\mathbb Q}(\chi_1,\ldots,\chi_i)\).
In each successive one-dimensional quotient, \(\chi_i\) is a nonzero integer multiple of \(v_i\). Thus
\(\|\widetilde v_i\|\leq\|\widetilde\chi_i\|\leq\|\chi_i\|\).
Size reduction leaves these Gram–Schmidt lengths unchanged. The flag operations, coordinate maps and resulting Gram have polynomial bit length in the original data. The independent vectors are not assumed to generate the lattice.

## 4. The class state and its exact stabilizer

Let \(J\) be an integral rank-\(r\) lattice with written Gram \(G\). Recall
\[
 \mathcal G^{(\kappa)}
 =(\mathbb Z/2^{\kappa-1}\mathbb Z)^{r\times r},
 \qquad x*y=x+y+2xGy.
\]
The mixed matrix \(x\) represents \(X:J^\#\to J\), acting by \(1+2X\) on \(J^\#/2^\kappa J\). The subgroup \(H_\kappa\) consists of the classes of mixed matrices \(-p\) for projections onto unimodular summands. By the preceding chapter it is exactly the subgroup whose quotient actions are induced by isometries of \(J\).

We need a canonical description of a spanning tuple
\(Y=(y_1,\ldots,y_\nu)\in(J^\#)^\nu\), \(\nu\geq r\).
Write \(Y=EM\) in a fixed dual basis. Row HNF gives the unique
\(U\in\operatorname{GL}_r(\mathbb Z)\) for which \(T=U^{-1}M\) is in row HNF: positive pivots, increasing pivot positions, zeros before each row's pivot, and entries above a pivot between zero and that pivot minus one. Full row rank makes \(U\) unique. Set \(B_Y=EU\), \(T_Y=T\). Then
\[
 Y=B_YT_Y,\qquad B_Y\text{ is a basis of }J^\# .            \tag{8}
\]
Conversely each such basis and full-row-rank HNF matrix gives a spanning tuple. Both directions are polynomial-time integer computations. The basis \(B_Y\) belongs to the entire dual lattice, not necessarily to the subgroup generated by the tuple.

Choose \(s,s_*>0\) such that dual vectors of length at most \(s_*\) span. Let \(\mathcal Y\) be the finite set of spanning \(\nu\)-tuples whose individual lengths are at most \(s_*\). Put
\[
 F(Y)=(B_Y\bmod2^\kappa J,\operatorname{Gram}(B_Y),T_Y),
\]
and define
\[
 Z=\sum_{Y\in\mathcal Y}\prod_{j=1}^{\nu}\rho_s(y_j),\qquad
 |\Theta\rangle=Z^{-1/2}
 \sum_{Y\in\mathcal Y}\prod_{j=1}^{\nu}\rho_s(y_j)^{1/2}|F(Y)\rangle .
 \tag{9}
\]
The spanning assumption ensures \(Z>0\). Its value is not supplied by a counting oracle.

The action \(\Delta(x)\) changes the first label by \(1+2X\) and leaves its Gram and HNF components fixed. Quotient representatives can use Smith or Hermite normal form of \(2^\kappa G\). Fix strings with invalid first component, giving a permutation representation on the whole finite register. The norm cutoff bounds coordinates, so all valid Gram and HNF labels have polynomial height in the original data and the cutoff's bit length.

**Proposition 5 (exact hiding).** The labels \(F(Y)\) for \(Y\in\mathcal Y\) are distinct, the state (9) is normalized, and
\[
 \langle\Theta,\Delta(x)\Theta\rangle=
 \begin{cases}1,&x\in H_\kappa,\\0,&x\notin H_\kappa.\end{cases}
 \tag{10}
\]

**Proof.** If a support label overlaps its translate, its bases \(B,B'\) have the same Gram. The map \(hB=B'\) is therefore an isometry of \(J^\#\), hence of \(J\). The congruence of their first labels says that its quotient action is \(1+2X\), so \(x\in H_\kappa\). For \(x=0\),
\((h-1)J^\#\subseteq2^\kappa J\subseteq4J^\#\).
Minkowski's lemma forces \(h=1\), and then the bases, HNF matrices and tuples coincide. This proves injectivity and normalization.

If \(x\notin H_\kappa\), the support sets are disjoint, proving the zero. If \(x\in H_\kappa\), its isometry \(h\) sends \(Y\) to \(hY\), preserving cutoff, rank and weight. Uniqueness in (8) sends \(B_Y\) to \(hB_Y\) and leaves \(T_Y\) unchanged. Thus it permutes the summands with unchanged positive amplitudes and fixes \(\Theta\). \(\square\)

The Gram label makes support overlap imply a genuine isometry; the HNF label makes the tuple description canonical and injective. This is a specific state with a computable action, not a generic hidden-subgroup oracle.

## 5. Preparing the class state without postselection

The inputs are \(G\), independent \(\chi_1,\ldots,\chi_r\in J^\#\), and rational \(R\geq2\) with \(\|\chi_i\|^2\leq R\). Choose integers
\[
 d\geq9+4\ln r,\qquad 2^\kappa\geq2dR,\qquad
 \nu=4rd,\quad s^2=dR,\quad
 s_*^2=\tfrac13s^2(r+2d).                                 \tag{11}
\]
The \(\chi_i\) lie inside the cutoff, so \(\Theta\) is defined.

**Theorem 6 (class-state preparation).** For \(0<\varepsilon\leq1/2\), a finite unitary circuit prepares, with work included in the error, a state within
\[
 \sqrt{3(\nu+r+r\nu)e^{-d}}+\varepsilon                    \tag{12}
\]
of \(|0\rangle\otimes|\Theta\rangle\). If \(G,\chi_i,R,\varepsilon\) have total bit length at most \(\beta\), construction and size are
\(\operatorname{poly}(\beta,d,\kappa,\log(1/\varepsilon))\), with an absolute exponent. There is no postselection or division by an unknown tiny success probability.

**Sampling amplitudes.** Construct a basis of \(J^\#\) with Gram–Schmidt lengths at most \(\sqrt R\), as after Theorem 4. Apply that theorem with \(a^2=d\), \(s^2=dR\), and error \(\varepsilon/\nu\) to each of \(\nu\) registers. The result is within \(\varepsilon+5r\nu e^{-\pi d}\) of
\[
 |\Psi\rangle=\sum_Y\sqrt{\mathsf P(Y)}|Y\rangle,\qquad
 \mathsf P(Y)=\prod_{j=1}^{\nu}D_{J^\#,s}(y_j).
\]
All coordinate changes to the written dual basis are reversible. The assumption \(e^{-\pi d}\leq1/(24r)\) follows from (11).

Compute \(F(Y)\) for tuples in \(\mathcal Y\); for others set \(F(Y)=\star\), a reserved string. Membership in \(\mathcal Y\) uses exact rank and rational norm comparisons. Define a recovery function \(F'\) on all labels. For valid first component \(a=(a_1,\ldots,a_r)\) and HNF-shaped last component \(T\), the class of \(y_j\) is \(\sum_l a_lT_{lj}\). It determines each \(b(y_j,\chi_i)\) modulo \(2^\kappa\), since
\(b(2^\kappa J,\chi_i)\subseteq2^\kappa\mathbb Z\).
Take the representative
\(\alpha_{ij}\in(-2^{\kappa-1},2^{\kappa-1}]\) and solve
\[
 b(y'_j,\chi_i)=\alpha_{ij}\qquad(1\leq i\leq r).
\]
If every \(y'_j\) lies in \(J^\#\), return this tuple; otherwise return zero. Return zero on \(\star\) and malformed strings. The recovery does not need the Gram label.

Let \(\mathcal Y'\) consist of tuples with
\(|b(y_j,\chi_i)|<2^{\kappa-1}\) for all \(i,j\).
For \(Y\in\mathcal Y\cap\mathcal Y'\), centered lifting gives \(F'(F(Y))=Y\).
Compute \(F(Y)\) into a fresh register, then subtract \(F'(F(Y))\) from the original tuple register. This is reversible subtraction, not many-to-one erasure. On the ideal input it gives
\[
 |\Xi\rangle=\sum_Y\sqrt{\mathsf P(Y)}
 |Y-F'(F(Y))\rangle|F(Y)\rangle .                          \tag{13}
\]

**Overlap and the unknown normalizer.** The amplitudes in (9) also equal
\(\sqrt{\mathsf P(Y)/\mathsf P(\mathcal Y)}\).
Put \(\delta=1-\mathsf P(\mathcal Y\cap\mathcal Y')\).
All amplitudes in (9) and (13) are nonnegative. The good recovered terms have zero first register and the correct label, so
\[
 \langle0,\Theta\mid\Xi\rangle
 \geq\frac{\mathsf P(\mathcal Y\cap\mathcal Y')}
 {\sqrt{\mathsf P(\mathcal Y)}}\geq1-\delta.
\]
It follows that \(\|\Xi-|0,\Theta\rangle\|\leq\sqrt{2\delta}\).
The normalizer cancels from the bound. It is neither evaluated nor replaced by a volume approximation.

**The three failure events.** A tuple member exceeds \(s_*\) with probability at most \(e^{-d}\), by Lemma 2 with \(A=1\), \(x=d\), and
\(s^2(r+2d)/\pi\leq s_*^2\). Their total contribution is \(\nu e^{-d}\).

Next (5) at width \(s/2\) gives
\[
 \rho_{2/s}(J)\leq(1+2.01e^{-\pi d/4})^r\leq3/2,
\]
because (11) implies \(\pi d/4\geq7+\ln r\).
Equation (6) therefore bounds the probability of any fixed proper subspace by \(3/4\). Divide the samples into \(r\) blocks of \(4d\). Unless the preceding span is full, a block fails to increase it with conditional probability at most \((3/4)^{4d}\leq e^{-d}\). If the final span is proper, some block had this failure. The rank contribution is at most \(r e^{-d}\).

Finally apply (4) to \(A(y)=b(\chi_i,y)\chi_i\), whose trace and norm are at most \(R\). For each pair \(i,j\), its length threshold is
\[
 \frac{s\sqrt R}{\sqrt{2\pi}}(1+\sqrt{2d})
 =\frac{R\sqrt d}{\sqrt{2\pi}}(1+\sqrt{2d})
 <dR\leq2^{\kappa-1}.
\]
Thus failure of any centered pairing contributes at most \(r\nu e^{-d}\). We obtain \(\delta\leq(\nu+r+r\nu)e^{-d}\).

Including preparation error gives
\[
 \sqrt{2(\nu+r+r\nu)e^{-d}}+5r\nu e^{-\pi d}+\varepsilon.
\]
This is at most (12). To check the constants, divide the second term by \(\sqrt{r\nu e^{-d}}\), obtaining \(10r\sqrt d\,e^{-(\pi-1/2)d}\).
Use \(r\leq e^{(d-9)/4}\), \(\sqrt d\leq e^{d/2}\), \(d\geq9\), \(\pi>3\). The result is less than
\(10e^{-9/4}e^{-7d/4}\leq10e^{-18}<1/4<\sqrt3-\sqrt2\).
Since \(r\nu\leq\nu+r+r\nu\), (12) follows.

**Finite work and height.** In the written dual basis the \(i\)-th coordinate of \(y\) is \(b(y,e_i)\), bounded by \(s_*\|e_i\|\) on the cutoff. This has polynomial bit length. HNF transforms, Gram labels, quotient representatives and exact linear recovery also have polynomial heights. The finite Gaussian supports of Theorem 4 have polynomial coordinate height even outside the cutoff. Fixed registers can therefore accommodate all actual arithmetic and recovered tuples.

Complete the unitary on other bit strings by fixed reversible arithmetic conventions. To compare with the countable Gaussian reference, embed the actual registers in its label space and extend the same exact mapping to the other reference labels. Only finite supported inputs are physically computed. Every classical function on those registers has the stated polynomial-time reversible implementation. Nonzero residual registers on failed recovery are retained in (13); their norm contribution is already in (12). No unpriced measurement removes them. \(\square\)

## 6. The supplied interface and the remaining obligations

The ideal state (9) is finite and hides \(H_\kappa\) exactly. Theorem 6 prepares an approximation by an actual uniform circuit. The controlled group action is concrete modular multiplication and quotient reduction on its first register, fixing invalid labels. Preparations and inverses have a consistent phase convention.

For a subsequent use of \(N\) independent copies, a sufficient budget is vector error at most \(\eta/N\) per copy, giving at most \(\eta\) for their tensor product. Parameters \(d,\kappa,\varepsilon\) must meet this through (12), with the numerical \(d\) cost included. The next chapter must determine the actual \(N\), construct subgroup conversion and generator recovery along the central filtration, and prove their joint success. No generic hidden-subgroup oracle, arbitrary-width Gaussian sampler, normalized cold-shell state or unexplained quantum memory has been used here.

The short independent dual frame is still an input. This chapter constructs the Gaussian from it and pays its written height; later integral decoding and iterative short-dual acquisition must provide it. The classical marked-line implication remains conditional on a product-small actual tag and an acquired integral metric covering a desired word.

## Sources and review scope

This is a fresh exposition of complete §3.1–§3.2 and Appendix A.1–A.4 of [the primary manuscript](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), together with the preceding chapter's complete §2.1–§2.2. The explicit one-dimensional cutoff here is deliberately looser than the primary's, with the same final Gaussian error and polynomial cost. The general finite-gate compilation theorem is identified in §1 as a standard foundation, not proved here.

The historical readable primary extraction has SHA256 bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729; the accessible primary is linked above. The [preceding chapter](CLASSICAL_FOUNDATIONS.md) was reviewed at private precursor SHA256 acea8d5fc7ad30fb91fa6b6b1597bbbc381332e3136e422962e3ba3b31692e36. No mathematical program, numerical experiment, test or build was used to prepare this chapter.
