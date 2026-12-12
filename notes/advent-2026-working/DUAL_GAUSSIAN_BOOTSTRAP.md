# The finite Fourier step and acquisition of short dual advice

**Alexander Kolpakov — Advent 2026**

**WORKING MANUSCRIPT CHAPTER — 10 December 2026.** This chapter closes the apparent circularity in the integral-lattice algorithm: the decoder uses short dual vectors, but those vectors are acquired by repeated Gaussian improvement on integer rescalings of the original form. We prove the finite Fourier construction, its full residual-register error estimate, the Gaussian sampling interface, and the advice bootstrap. Together with the preceding chapters this supplies the ordinary integral-lattice quantum algorithm used for unit-vector extraction. It does not supply the separate one-minimum metric-coverage premise needed for unrestricted SVP.

We retain \(\rho_s(x)=e^{-\pi\|x\|^2/s^2}\) and normalized discrete Gaussians from the Gaussian chapter. Covolumes are denoted \(\det\Lambda\), not confused with Gram determinants. All finite arithmetic has written rational inputs and binary registers.

## 1. Finite cosets, phases and the decoder register

For this section let \(\Lambda\) be a rank-\(m\) Euclidean lattice with rational Gram matrix for an inner product \(\langle\ ,\ \rangle\), and let \(c\) be a rational point in its real span. Write \(\Lambda^*\) for its dual in this metric. Let \(0<\epsilon\leq1/2\) be rational. Increase a total input-height bound \(\beta\geq2\), if necessary, so that
\[
 m\leq\beta,\quad \|e_i\|^2\leq2^\beta,\quad
 \epsilon\geq2^{-\beta},
\]
and all Gram entries and numbers \(\langle c,e_i\rangle\) are included.

Choose the least power of two satisfying
\[
 M\geq 2^{\beta+6}(\beta+1),\qquad L=M^{-1}\Lambda.
 \tag{1}
\]
This slightly larger fine-grid parameter simplifies the finite error accounting. Its logarithm is \(O(\beta)\); we never enumerate its \(M^m\) cosets. The coset \(z+\Lambda\), for \(z=M^{-1}\sum_i k_i e_i\), is encoded by \(k_i\bmod M\).

Let \(C\) be a finite circuit which, on such a coset, outputs either “none” or an element of \(L\) with a polynomial-height coordinate encoding. It may use measurements and leave arbitrary work. Replace it by its deferred-measurement unitary \(C^\circ\), keeping every measured outcome register. The coset input is retained and used only as control. On that register,
\[
 C^\circ|t\rangle|0\rangle
  =|t\rangle\sum_o |o\rangle|\xi_{t,o}\rangle .
 \tag{2}
\]
For \(z\in L\), let \(P(z)=\|\xi_{z+\Lambda,z}\|^2\), the probability that the decoder returns exactly \(z\).

The sampling circuit performs five concrete operations.

1. Prepare a finite approximation to
   \[
    \|f\|^{-1}\sum_{z\in L}f(z)|z\rangle,\qquad
    f(z)=\rho_{1/\sqrt2}(z)e^{2\pi i\langle c,z\rangle},
    \quad \|f\|^2=\rho_{1/2}(L).
    \tag{3}
   \]
   Prepare the Gaussian first and then compute, apply and uncompute its phase.
2. Compute \(z+\Lambda\) in a second register by reducing the \(m\) coordinates modulo \(M\).
3. Apply \(C^\circ\) to that register, subtract its output from the first register unless the output is “none”, and apply \((C^\circ)^{-1}\).
4. Apply the Fourier transform on \((\mathbb Z/M)^m\) to the coset register, with kernel \(M^{-m/2}e^{-2\pi i k\cdot j/M}\).
5. Replace \(j\) by the unique \(y\in\Lambda^*\) satisfying
   \[
    \langle y,e_i\rangle\equiv j_i\pmod M,\qquad
    \langle y-c,e_i\rangle\in(-M/2,M/2].
    \tag{4}
   \]
   This is exact rational centered reduction of the dual integer labels.

The first register is not measured or discarded in step 3. Its residual and all decoder work remain in the final state. The proof will bound their joint contribution; no success-probability normalization is assumed.

Here are finite implementation details for step 1. In the basis \(e_i/M\), the Gram--Schmidt lengths are at most \(2^{\beta/2}/M\). For width \(1/2\), the Gaussian preparation theorem of the earlier chapter applies with \(a^2=4(\beta+1)\), since \(a\,2^{\beta/2}/M\leq1/2\). Its intrinsic error is
\(5m e^{-4\pi(\beta+1)}\leq\epsilon/128\); using \(\pi>3\), \(e>2\) reduces this to an immediate inequality in powers of two. Give that preparation an additional error \(\epsilon/128\), so its total is at most \(\epsilon/64\).
Assign the center phase and the Fourier transform error at most \(\epsilon/64\) each.

Because \(M\) is a power of two, its Fourier transform is a circuit of Hadamards and controlled binary-angle rotations, with \(O(m(\log M)^2)\) elementary rotation positions. The earlier phase-consistent compiler and telescoping error bound apply after assigning the total tolerance across these positions. Gaussian cutoff coordinates, the centered dual labels in (4), and all phase arithmetic have polynomial bit height. Choose the signed first-register range large enough for every supported \(z\) minus every possible finite decoder output. There is then no unintended wraparound in the subtraction. The whole construction uses \(C^\circ\), its inverse, and \(\operatorname{poly}(\beta)\) additional gates; the description is constructed with polynomial overhead per gate of \(C\).

## 2. Why subtracting and uncomputing actually works

Define two measured errors:
\[
 \delta_C=\frac{\sum_{z\in L}(1-P(z))\rho_{1/2}(z)}
                     {\rho_{1/2}(L)},\qquad
 \delta_\Lambda=\rho_1(\Lambda\setminus\{0\}).
 \tag{5}
\]
Assume \(\delta_C\leq1/2\) and \(\delta_\Lambda\leq1/3\).

For the mathematical comparison, extend the finite first register to the countable basis \(|z\rangle\), \(z\in L\), and extend subtraction by each decoder output to the corresponding translation. Only finite supported vectors are physically computed. With ideal input (3), the exact vector after step 3 is
\[
 \Upsilon=\|f\|^{-1}\sum_{z\in L}
 f(z)(C^\circ)^{-1}\mathrm{Sub}\,C^\circ
       |z\rangle|z+\Lambda\rangle|0\rangle .
 \tag{6}
\]
The inner product of the summand's last two operations with
\(|0\rangle|z+\Lambda\rangle|0\rangle\) is \(a(z)\), where
\[
 a(z)=P(z)\ (z\ne0),\qquad P(0)\leq a(0)\leq1.
 \tag{7}
\]
Indeed before uncomputation the zero-residual overlap is the squared norm of the decoder branch whose output is \(z\). For \(z=0\), a “none” output also leaves zero residual. No assumption about the work state's phase or cleanliness is needed; applying the exact inverse is what turns this overlap into a probability.

Let the unnormalized coset vector be
\[
 F=\sum_{z\in L}f(z)|z+\Lambda\rangle.
\]
Cross terms between \(z\) and \(z+v\), \(v\in\Lambda\), are controlled by
\[
 \sum_{z\in L}|f(z)f(z+v)|
 =\rho_1(v)\rho_{1/2}(L+v/2)
 \leq\rho_1(v)\|f\|^2.
 \tag{8}
\]
The identity follows by completing the square; the inequality is the shifted Gaussian-mass bound proved earlier by Poisson summation. Thus
\[
 (1-\delta_\Lambda)\|f\|^2\leq\|F\|^2
 \leq(1+\delta_\Lambda)\|f\|^2.
 \tag{9}
\]
In particular \(F\ne0\), with an explicit normalizer.

The overlap with \(|0\rangle(F/\|F\|)|0\rangle\) in its first argument and \(\Upsilon\) in its second has numerator
\(\sum_{z\in L,v\in\Lambda}\overline{f(z+v)}\,a(z)f(z)\), divided by \(\|F\|\|f\|\). The complex conjugation is essential; only the subsequent absolute bound discards phase information. Its diagonal contribution is at least
\((1-\delta_C)\|f\|/\|F\|\), by (7). The absolute sum of its off-diagonal contributions is at most
\(\delta_\Lambda\|f\|/\|F\|\), by (8) and \(0\leq a(z)\leq1\).
Since \(1-\delta_C-\delta_\Lambda\geq0\), its real part is at least
\[
 \frac{1-\delta_C-\delta_\Lambda}{\sqrt{1+\delta_\Lambda}}
 \geq(1-\delta_C-\delta_\Lambda)(1-\delta_\Lambda/2)
 \geq1-\delta_C-\tfrac32\delta_\Lambda.
\]
The vector distance is therefore at most
\[
 \sqrt{2\delta_C+3\delta_\Lambda}.
 \tag{10}
\]
This estimate concerns the complete pure state, including the residual and all ancillas. It is not a postselected fidelity statement.

## 3. The finite Fourier output and its normalization

Let \(Q\) be the representative set specified by (4), and put
\(g(y)=\rho_{\sqrt2}(y-c)\).
For a Fourier output label corresponding to \(y\), the coefficient in the transform of \(F\) is
\[
 M^{-m/2}\sum_{z\in L}
   \rho_{1/\sqrt2}(z)e^{2\pi i\langle c-y,z\rangle}
 =\frac{(M/2)^{m/2}}{\det\Lambda}
       \sum_{y'\in y+M\Lambda^*}g(y').
 \tag{11}
\]
This is Poisson summation for \(L\), whose dual is \(M\Lambda^*\). The prefactor is positive and cancels when the vector is normalized. The output after step 5 is consequently the normalization of
\[
 \Phi'=\sum_{y\in Q}\left(\sum_{y'\in y+M\Lambda^*}g(y')\right)|y\rangle.
\]
The desired Gaussian amplitude vector is
\[
 \Phi=\sum_{y\in\Lambda^*}g(y)|y\rangle,\qquad
 \|\Phi\|^2=\rho_1(\Lambda^*-c).
 \tag{12}
\]
Thus \(\Phi/\|\Phi\|\) has squared amplitudes exactly \(D_{\Lambda^*,1,c}\).

Write \(\delta'=\sum_{y\notin Q}g(y)\).
Folding an outside coefficient into its representative changes the sum of absolute coefficients by at most twice that coefficient, so
\(\|\Phi'-\Phi\|\leq2\delta'\).
For nonzero vectors, normalization changes distance by at most twice the unnormalized distance divided by \(\|\Phi\|\); hence
\[
 \left\|\frac{\Phi'}{\|\Phi'\|}-\frac{\Phi}{\|\Phi\|}\right\|
 \leq\frac{4\delta'}{\|\Phi\|}.
 \tag{13}
\]

We verify a finite bound rather than pass to an infinite-grid limit. Put \(x=9\beta^2\). If \(y\notin Q\), then
\(|\langle y-c,e_i\rangle|\geq M/2\) for some \(i\).
Equation (1) ensures
\[
 M^2/4\geq(2/\pi)(1+2x)\|e_i\|^2.
\]
Apply the earlier quadratic-tail lemma, in its weaker trace-plus-norm form, to the rank-one operator \(v\mapsto\langle v,e_i\rangle e_i\), width \(\sqrt2\), and center \(c\). Multiplying by the shifted Gaussian mass cancels the mass ratio in that lemma, giving
\[
 \delta'\leq m e^{-x}\rho_{\sqrt2}(\Lambda^*).
\]
Poisson summation gives
\[
 \rho_{\sqrt2}(\Lambda^*)\leq2^{m/2}\det\Lambda(1+\delta_\Lambda),
 \qquad
 \|\Phi\|^2\geq\det\Lambda(1-\delta_\Lambda).
\]
Hadamard's bound gives \(\det\Lambda\leq2^{m\beta/2}\).
As \(\delta_\Lambda\leq1/3\),
\[
 4\delta'/\|\Phi\|
 \leq8m e^{-9\beta^2}2^{m/2+m\beta/4}
 \leq2^{-\beta}/8\leq\epsilon/8.
 \tag{14}
\]
For the middle inequality, take base-two logarithms, use \(m\leq\beta\), \(\log_2m\leq\beta\), and \(\log_2e>7/5\). The resulting upper bound
\(3+3\beta/2-(247/20)\beta^2\) is at most \(-\beta-3\) for \(\beta\geq2\).

Adding the Gaussian, phase and Fourier circuit errors \(3\epsilon/64\), the folding error \(\epsilon/8\), and (10), proves the following full-state statement.

**Theorem 1 (finite Fourier sampling step).** The finite circuit of §1 prepares a vector within
\[
 \sqrt{2\delta_C+3\delta_\Lambda}+\epsilon/2
 \tag{15}
\]
of
\(\sum_{y\in\Lambda^*}D_{\Lambda^*,1,c}(y)^{1/2}|y\rangle|0\rangle\).
It uses one coherent decoder, its inverse, and polynomial additional finite work. The same bound applies to the statistical distance of its measured dual output. Neither an unknown partition function nor a successful decoder branch is supplied as an oracle.

## 4. Applying the integral half-radius decoder

Now distinguish two inner products on the same rational space. Let \(b\) be the integral original form on \(\Lambda\), and let \(\langle\ ,\ \rangle\) be a rational Euclidean form used for Gaussian sampling. Let \(A\) be the positive self-adjoint operator determined by
\[
 b(u,v)=\langle u,Av\rangle.
\]
The integral dual is \(\Lambda^\#\), and the Gaussian dual is \(\Lambda^*\).
The map \(u\mapsto Au\) identifies them, because
\(\langle Au,e_i\rangle=b(u,e_i)\). Thus their integer dual-coordinate encodings agree under this map.

We need two elementary bounds. If \(s>0,x\geq1\) satisfy
\[
 \sqrt{\operatorname{Tr}A}+\sqrt{2x\|A\|}
 \leq\sqrt{2\pi}\,s,
 \tag{16}
\]
then
\[
 \Pr_{z\sim D_{L,1/(2s)}}[b(z,z)\geq1/4]\leq e^{-x},
 \qquad
 \rho_{1/s}(\Lambda\setminus\{0\})\leq2e^{-x}.
 \tag{17}
\]
The first is the quadratic-tail lemma with width \(1/(2s)\).
For the second apply the same lemma to \(D_{\Lambda,1/s}\).
Every nonzero \(\Lambda\)-vector has \(b\)-squared norm at least one, so, writing
\(u=\rho_{1/s}(\Lambda\setminus\{0\})\), the bound gives
\(u/(1+u)\leq e^{-x}\).
Therefore \(u\leq e^{-x}/(1-e^{-x})\leq2e^{-x}\), since \(x\geq1\).
No Gaussian mass estimate is inferred from a lattice determinant alone.

Suppose a full independent \(b\)-dual frame of lengths at most \(12m\) is supplied, with written rational \(s^2>0\), rational center \(c\), and rational \(0<\eta\leq1/2\). If
\[
 \sqrt{\operatorname{Tr}A}
 +\sqrt{4\ln(8/\eta)\|A\|}
 \leq\sqrt{2\pi}\,s,
 \tag{18}
\]
we can prepare the amplitude state for \(D_{\Lambda^*,s,c}\) within vector error \(\eta\), at cost
\(\mathcal N(m+1,145m^2)\operatorname{poly}(\beta)\),
where \(\beta\) includes the complete rational input and \(\eta\).

First reduce to \(s=1\) by replacing the Euclidean inner product by \(s^2\langle\ ,\ \rangle\). Its dual is \(s^{-2}\Lambda^*\), its center is \(s^{-2}c\), and its operator is \(s^{-2}A\). The encoded integers remain
\(s^2\langle s^{-2}y,e_i\rangle=\langle y,e_i\rangle\).
Thus this reduction changes neither the output labels nor their intended distribution.

In the width-one setting, use the preceding strict half-radius decoder on each fine-grid coset, with its failure parameter
\(\delta=\eta^2/16\). Its accepted output is always an actual residual, and for every \(z\) with \(b(z,z)<1/4\) its probability of returning that \(z\) is at least \(1-\delta\). Set \(x=2\ln(8/\eta)\) in (16)--(17). Then
\[
 \delta_C\leq\delta+e^{-x},\qquad
 \delta_\Lambda\leq2e^{-x},\qquad
 2\delta_C+3\delta_\Lambda
 \leq2\delta+8e^{-x}=\eta^2/4.
 \tag{19}
\]
These bounds satisfy the hypotheses of Theorem 1. Use its finite-circuit tolerance \(\eta\); (15) is at most \(\eta\).

All decoder inputs are rational cosets with \(m\log M\) bits. Its finite output has polynomial height. Writing fixed input data into clean registers and undoing that writing afterward gives a unitary preparation with the claimed zero ancillary reference. The total circuit contains the decoder and its inverse once, not an unbounded number of oracle queries. Its output distribution has the same statistical-error bound, conditional on any fixed valid short frame and on preceding executions using fresh registers.

For covariance notation, the same construction samples on \(\Lambda^\#\) with covariance \(\Sigma\) when
\(\langle u,v\rangle=b(u,\Sigma v)\), \(s=1\), and the Gaussian center is \(\Sigma^{-1}c\). Then \(A=\Sigma^{-1}\), and returning the vector with the measured integer \(b\)-dual coordinates gives \(D_{\Lambda^\#,\sqrt\Sigma,c}\). This is the exact metric transport, not a silently rescaled original-lattice call.

## 5. Improving an existing dual frame

We only need centered isotropic sampling for advice acquisition. Here \(\langle\ ,\ \rangle=b\), so \(A=1\) and \(\Lambda^*=\Lambda^\#\).
Choose the simple rational width
\[
 s^2=18m.
 \tag{20}
\]
It is slightly larger than the primary's minimal-width choice, but still yields the same output-length bound \(6m\). The inequality
\[
 (\sqrt m+\sqrt{17})^2
 \leq m(1+\sqrt{17})^2<27m<9\pi m
 =2\pi(s/2)^2
 \tag{21}
\]
uses only \(\sqrt{17}<9/2\) and \(\pi>3\).
Thus (18) holds for approximation error \(1/8\), since
\(4\ln64<17\); the stronger width-\(s/2\) bound in (21) will control proper subspaces.

Take samples from the resulting distribution, each within statistical distance \(1/8\) of \(D_{\Lambda^\#,s}\). Accept a sample only when its exact original length is at most
\(s\sqrt{2m}=6m\) and it is linearly independent of earlier accepted samples.

For an exact Gaussian sample, the earlier proper-subspace lemma gives
\[
 \Pr[y\in E]\leq\tfrac12\rho_{2/s}(\Lambda)
 \leq\tfrac12(1+2e^{-17/2})
\]
for any proper real subspace \(E\): apply (17) with \(s/2\) and \(x=17/2\), using (21).
The norm-tail lemma with \(x=3\) gives
\[
 \Pr[\|y\|>s\sqrt{2m}]\leq e^{-3},
\]
because \((\sqrt m+\sqrt6)^2\leq m(1+\sqrt6)^2<12m<4\pi m\).
Here \(2e^{-17/2}<1/1000\) and \(e^{-3}<1/16\); the first follows already from \(e>8/3\) and \((8/3)^8>2000\).
Subtracting these two failure bounds and the sampling error \(1/8\) shows that, whenever the accepted span is proper, the next sample extends it with probability at least \(3/10\), conditional on all preceding outcomes.

Use \(m\) successive blocks of
\[
 \ell=4\left\lceil\log_2(m/\epsilon)\right\rceil
 \tag{22}
\]
fresh samples, where \(0<\epsilon\leq1/2\).
If fewer than \(m\) independent samples are accepted, some block began with proper span and made no progress. The probability of that event is at most
\[
 m(7/10)^\ell
 \leq m(\epsilon/m)^2\leq\epsilon,
\]
using \((7/10)^4<1/4\).
Return the accepted full frame if it has rank \(m\), and “failure” otherwise.
Every returned vector really belongs to \(\Lambda^\#\) and has original length at most \(6m\); both assertions are checked exactly. The cost is
\(\mathcal N(m+1,145m^2)\operatorname{poly}(\beta,\log(1/\epsilon))\).

This proves a genuine improvement routine: a supplied valid \(12m\)-frame gives a verified \(6m\)-frame or an explicitly signaled failure. Its analysis does not assume that a likely Gaussian sample is automatically an independent short vector.

## 6. Acquiring the advice from the written Gram

Begin with the basis \(X_0\) of \(\Lambda^\#\) dual to the submitted basis of \(\Lambda\), obtained by rational inversion of the original integral Gram. Let \(\ell_0\) be the maximum length of its vectors. The squared length \(\ell_0^2\) is rational, and \(\log\max(1,\ell_0)\) is polynomial in the original input height by adjugate/determinant bounds.

Given a full frame \(X_i\subseteq\Lambda^\#\) of maximum length
\(\ell_i>12m\), compute the positive integer
\[
 a=\left\lceil\frac{\ell_i^2}{(12m)^2}\right\rceil.
 \tag{23}
\]
The form \(ab\) is integral. Its dual is \(a^{-1}\Lambda^\#\), and the frame \(a^{-1}X_i\) has lengths at most \(12m\) in that form, because
\(\|y/a\|_{ab}=\|y\|_b/\sqrt a\).
Apply §5 to this integral form and advice. If it signals failure, signal failure for the whole run. Otherwise multiply its returned vectors by \(a\) to obtain \(X_{i+1}\subseteq\Lambda^\#\). Their original lengths satisfy
\[
 \ell_{i+1}\leq6m\sqrt a\leq\ell_i/\sqrt2,
 \tag{24}
\]
since \(\ell_i^2/(12m)^2>1\) implies
\(a\leq2\ell_i^2/(12m)^2\).

If \(\ell_0\leq12m\), return \(X_0\) immediately. Otherwise
\(K=\lceil2\log_2\ell_0\rceil\) is a polynomial upper bound on the number of iterations needed. It can be obtained by comparisons with the rational \(\ell_0^2\), without computing a transcendental logarithm. Give every improvement call failure bound \(\epsilon/K\). The total probability of any signaled failure is at most \(\epsilon\).

The original-height reset is essential. Every intermediate vector has original length at most \(\ell_0\), and its integer encoding satisfies
\[
 |b(y,e_j)|\leq\ell_0\|e_j\|.
 \tag{25}
\]
Thus every such coordinate has polynomial bit length in the **original** Gram input. The integers \(a\) have the same bound, and the rescaled Grams \(aG\) and fractional dual inputs have polynomial original height. The polynomial number of iterations cannot compound auxiliary output heights into an iterated exponential. Each returned frame is verified by exact rank and norm tests.

We have obtained a bounded-time quantum algorithm that returns a valid full \(12m\)-frame, or with probability at most \(\epsilon\) signals failure, within
\[
 \mathcal N(m+1,145m^2)\operatorname{poly}(\beta,\log(1/\epsilon))
 \tag{26}
\]
steps and qubits. Repeating with \(\epsilon=1/2\) until it succeeds gives a Las Vegas acquisition algorithm with at most two expected runs. Every returned advice string is valid; later bounded-error statements hold for every such string.

## 7. What the complete pipeline now establishes

Combine the advice acquisition with the supplied-advice summand circuit, whose parameter is \(R=144m^2\). For an ordinary integral Gram in dimension \(m\), the expected advice cost and the subsequent bounded-error decomposition cost are bounded by
\[
 \bigl(\mathcal N(m+1,145m^2)+\mathcal N(m,144m^2)\bigr)
 \operatorname{poly}(\beta,\log(1/\epsilon)).
 \tag{27}
\]
The preceding parameter estimate makes this
\(m^{O(\log m+\log\log(4m))}\operatorname{poly}(\beta,\log(1/\epsilon))\)
with a fixed exponent on original bit height.
The decomposition always gives valid pairwise orthogonal unimodular summands, and gives all indecomposable ones with the prescribed completeness probability. Rank-one summands yield every ordinary unit vector on that event.

The rational-tag manuscript can therefore apply this algorithm directly to each acquired ordinary integral metric on its exact value lattice. Its projective readers and exact original-energy comparison are classical. The general marked-line construction remains available with its own paid ordinary dimension. None of these quantum proofs turns completeness within a declared metric family into a proof that some acquired family protects an original minimum on every input.

Standard finite-gate compilation and polynomial-time exact integer linear algebra remain explicitly identified foundations. The [introduction, Section 5](INTRODUCTION.md#5-an-elementary-finite-bank-hits-every-unit-success-in-a-two-form-cone) supplies an elementary classical metric-bank construction by dyadic rectangles and Euclidean floor sums. The finite class-state construction, subgroup recovery, integral decoder, Fourier sampling step and short-advice bootstrap are now supplied as proof chapters rather than substituted by an HSP or Gaussian oracle.

## Sources and exact scope

This is a fresh exposition of the complete primary Appendix B and §7.1--§7.3, using the already proved Gaussian-mass, quadratic-tail and proper-subspace lemmas. Lemmas A.5--A.6 in Appendix A were freshly read with their proofs. The choices (1), (20) and (22) deliberately simplify finite-grid and sampling constants; their stronger bounds and the unchanged output guarantees are proved explicitly above. The primary's numerical experiments and timing comparisons are not used.

The primary is pinned at [primary manuscript](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf); readable extraction SHA256 bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729. The [preceding decoder chapter](INTEGRAL_DECODER.md) was reviewed at historical private precursor SHA256 ab46135e2a029dbfa299822e14ed0af5af4b405a9f773cd108e6e55a21d0787f.

This is a working proof chapter. No mathematical program, experiment, test or build was used.

