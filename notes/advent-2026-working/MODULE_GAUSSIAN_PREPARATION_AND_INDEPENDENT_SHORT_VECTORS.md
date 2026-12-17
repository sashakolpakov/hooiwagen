# Module Gaussian Preparation and Independent Short Vectors

Alexander Kolpakov — Advent 2026

Working Chapter 35, 10 December 2026.

The exact canonical-filtration algorithm can be used as a decoder inside a finite Fourier circuit. This produces a broad discrete Gaussian on an arbitrary written marked module. Repeated samples then give independent short vectors. The purpose of this chapter is to prove this dependency, including the decoder, the distribution bounds, the bounded circuits and the original-height cost. We do not take module Gaussian preparation or primary Theorem B(b) as an additional oracle.

Our constants are deliberately loose. We obtain the successive-minima approximation factor \(\Phi_D=2000D\) in ordinary dimension \(D\). This is enough for the polynomial numerical reading cap in Chapter 33. It does not put noticeable mass on an exact first shell, and it is not an exact shortest-vector algorithm.

## 1. The two already proved interfaces

Let \(R=\mathbb Z[\zeta]\), where \(\zeta\) is a primitive \(2n\)-th root and \(n\) is a power of two. A written marked lattice \(M\) has an ordinary integer basis, a positive rational Gram \(b\), and an integral isometry \(J\) representing multiplication by \(\zeta\). Its native rank is \(k\) and its ordinary dimension is \(D=nk\). The dual \(M^*\) is the Euclidean dual for \(b\). It is again marked: an isometry preserving \(M\) also preserves \(M^*\). Rational Gram inversion supplies its actual basis and metric.

We use two earlier results, with their proved algorithms.

* [Chapter 31](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) computes the exact canonical filtration of any such input, or returns recognized failure with probability at most one half. Every completed chain has a deterministic certificate. On native rank \(h\) and ring degree \(n\) its bounded cost is

  \[
  Q(n,h)\,\beta^C,\qquad Q(n,h)=2^{O(h^4\log^2(2n)+h^8)}.
  \tag{1}
  \]

  The exponent \(C\) is absolute. Repeated fresh attempts reduce failure to \(2^{-t}\) at \(t\) times this cost. The output terms have polynomial original-height bases; the larger certificates are included in (1).

* [Chapter 6, Sections 1--3](DUAL_GAUSSIAN_BOOTSTRAP.md) proves a finite Fourier theorem for every rational Euclidean lattice \(\Lambda\), with no integrality assumption on its Gram. Its input includes a rational center \(c\) and a bounded decoder circuit on the cosets of \(\Lambda\) in a fine grid \(q^{-1}\Lambda\). Let \(P(z)\) be the probability that the decoder returns the exact residual \(z\) from its coset. In the metric used by that theorem put

  \[
  \begin{aligned}
  \delta_C&=\mathbb E_{z\sim D_{q^{-1}\Lambda,1/2}}\bigl[1-P(z)\bigr],\\
  \delta_\Lambda&=\rho_1(\Lambda\setminus\{0\}).
  \end{aligned}
  \]

  If \(\delta_C\leq 1/2\) and \(\delta_{\Lambda}\leq 1/3\), the finite circuit prepares the width-one Gaussian amplitude state on the metric dual within vector error

  \[
  \sqrt{2\delta_C+3\delta_\Lambda}+\epsilon/2.
  \tag{2}
  \]

  The residual register and every decoder ancilla are included in this bound. The circuit uses the deferred-measurement decoder, its inverse, and polynomial additional work. Its power-of-two grid \(q\) has polynomial binary length; no \(q^D\)-element table is formed.

For clarity, the vector norm in (2) is the Hilbert-space norm of two normalized amplitude states. It bounds the statistical distance of their measured outputs. The theorem is a construction, not an assumption about an unknown Gaussian normalizer: it prepares a fine-grid Gaussian, applies a center phase, computes the coset, subtracts the decoder output, uncomputes the decoder, applies the finite Fourier transform and performs exact centered dual-coordinate reduction. Chapter 6 proves the complete residual and alias estimates for those operations.

The canonical algorithm in (1) ultimately uses the ordinary integral-lattice sampler proved in the early chapters. It does not use the module sampler developed here. Thus applying (1) inside (2) introduces no circular sampling dependency.

## 2. Determinants and canonical prefixes

Here \(\det A\) means the Euclidean covolume of a lattice \(A\), so \(\det A\) is the square root of its Gram determinant. For positive ordinary rank \(d\) define

\[
\operatorname{nd}(A)=(\det A)^{1/d}.
\]

These are length scales, not squared scales. A saturated sublattice is the intersection of its real span with its ambient lattice. Quotients have their orthogonal projection metrics.

Write the canonical filtration of \(M\) as

\[
\begin{gathered}
0=M_0<M_1<\cdots<M_l=M,\\
\alpha_i=\operatorname{nd}(M_i/M_{i-1}),\qquad \alpha_1<\cdots<\alpha_l.
\end{gathered}
\tag{3}
\]

The chain is the ordinary canonical chain, and all its terms are \(R\)-submodules. Indeed the ordinary chain is unique and hence invariant under every isometry, in particular \(J\). Chapter 31 proves this identification while implementing the computation over the real subfield. If its real-field interface is used, native rank \(h\) becomes at most \(2h\); its returned unique chain is \(J\)-stable. Thus (1), with an enlarged absolute constant, applies to the native ranks used below.

We recall the required consequences and explain the determinant arguments. Semistability at scale \(\alpha\) means that every nonzero sublattice has normalized determinant at least \(\alpha\). Consequently

\[
\begin{aligned}
\operatorname{nd}_{\min}(M)&=\alpha_1,\\
\operatorname{nd}(A)&\geq\alpha_1\qquad\text{for every nonzero }A\subseteq M.
\end{aligned}
\tag{4}
\]

For \(t>0\) let \(M_{\leq t}\) be the last term whose quotient scales are at most \(t\), or zero if there is none. Product of quotient covolumes gives

\[
\det M_{\leq t}\leq t^{\operatorname{rk}_{\mathbb Z} M_{\leq t}}.
\tag{5}
\]

Every vector \(v\in M\) of length at most \(t\) belongs to this prefix. Otherwise its nonzero projection into the remaining quotient would generate a rank-one ordinary lattice of normalized determinant at most \(t\), contradicting that quotient's least scale greater than \(t\). This also proves

\[
\operatorname{nd}_j(M)\leq\lambda_j(M),
\tag{6}
\]

where \(\operatorname{nd}_j\) repeats \(\alpha_i\) for \(\operatorname{rk}M_{i-1}<j\leq\operatorname{rk}M_i\), and \(\lambda_j\) is the ordinary \(j\)-th successive minimum: \(j\) independent vectors of length at most \(\lambda_j\) must lie in a prefix of rank at least \(j\).

Duality reverses the chain and inverts its quotient scales. To check the semistable step, every orthogonal lattice quotient \(Q/A\) by a saturated \(A\) of a semistable \(Q\) at scale \(\alpha\) has normalized determinant at most \(\alpha\), by \(\det Q=\det A\,\det(Q/A)\). A saturated sublattice of \(Q^*\) is dual to such a quotient, so its normalized determinant is at least \(\alpha^{-1}\). Thus \(Q^*\) is semistable at scale \(\alpha^{-1}\), proving the assertion by uniqueness. Define

\[
\eta_{\det}(M)=\frac{1}{\operatorname{nd}_{\min}(M^*)}=\alpha_l.
\tag{7}
\]

In particular \(\eta_{\det}(M_i)=\alpha_i\). These identities use the actual quotient metric. Replacing a quotient by an arbitrary coordinate complement would not preserve them.

All comparisons needed by the algorithms are exact. If \(A\) has rank \(d\), then \(\operatorname{nd}(A)^{2d}=\det\operatorname{Gram}(A)\) is rational. Prefix cutoff tests against \(t\) with \(t^2\) rational are rational determinant-power comparisons. Constant-relative rational approximations to any \(\alpha_i^2\) are also computed in polynomial time by binary root comparisons. No minimum slope separation is assumed.

## 3. One canonical query gives a half-scale decoder

Let \(\Lambda\) have native rank \(h\), and let \(t\) be a rational point in its span. Fix \(\rho>0\) with \(\rho^2\) rational. Form the actual marked lattice

\[
\begin{aligned}
X&=(\Lambda,0)+R(t,1),\\
\lVert(y,a)\rVert_X^2&=\lVert y\rVert^2+\rho^2 q_0(a),
\end{aligned}
\tag{8}
\]

where \(q_0\) on \(R\) is the Euclidean coefficient norm. Its mark acts simultaneously on both coordinates. An ordinary basis consists of the supplied basis of \(\Lambda\) together with \(J^j(t,1)\), \(0\leq j<n\). Its native rank is \(h+1\), and its rational Gram has polynomial height in the written input.

The last-coordinate map \(z\colon X\to R\) has kernel \(\Lambda\). Its orthogonal quotient is \(\rho R\), of normalized determinant \(\rho\). Every \(x\in \Lambda\) with \(\lVert t-x\rVert\leq\rho\) gives

\[
(t-x,1)\in X,\qquad \lVert(t-x,1)\rVert\leq\sqrt{2}\,\rho.
\tag{9}
\]

Compute the full canonical prefix \(F=X_{\leq\sqrt{2}\rho}\). By Section 2 it contains every vector (9). Use exact integer linear algebra to test whether \(1\) belongs to \(z(F)\).

If it does not, return the empty list. If it does, compute \(D_{\ker}=F\cap\Lambda\). When \(D_{\ker}=0\), \(z\) is injective on \(F\) and there is a unique \((y,1)\) in \(F\). Return \(t-y\) if \(\lVert y\rVert\leq\rho\), and the empty list otherwise. These membership, preimage and intersection computations are integer normal-form computations in the actual bases.

Suppose instead \(D_{\ker}\) has positive native rank \(j\). The image of \(F\) in \(\rho R\) has finite index and covolume at least \(\rho^n\). Determinant additivity and contraction under projection give

\[
\det F\geq\det(D_{\ker})\,\rho^n.
\]

On the other hand \(\operatorname{rk}_R F=j+1\) and (5) gives \(\det F\leq(\sqrt{2}\rho)^{(j+1)n}\). Hence

\[
\begin{aligned}
\operatorname{nd}(D_{\ker})^j&\leq 2^{(j+1)/2}\rho^j,\\
\operatorname{nd}(D_{\ker})&\leq2\rho.
\end{aligned}
\tag{10}
\]

The last inequality uses \((j+1)/(2j)\leq1\). Thus this case cannot occur if

\[
2\rho<\operatorname{nd}_{\min}(\Lambda).
\tag{11}
\]

Under (11) the algorithm returns exactly all points within the closed radius \(\rho\), and there is at most one. Uniqueness follows also from \(\lambda_1(\Lambda)\geq \operatorname{nd}_{\min}(\Lambda)>2\rho\). On unrestricted inputs the \(D_{\ker}\) branch can instead return that explicit nonzero lattice satisfying (10); it must not silently assert that a ball is empty.

**Lemma 1 (bounded canonical decoder).** Under (11), the decoder returns the unique radius-\(\rho\) point or the empty list, or recognized failure inherited from its one canonical query. Its cost is \(Q(n,h+1)\) times a fixed polynomial in its input height. After a prescribed number of retries its failure probability is correspondingly reduced, while every completed output remains correct.

The cutoff in this construction has square \(2\rho^2\), so it is decided exactly. The output is the actual lattice point, not only its field line. No subfield descent or residual enumeration is needed when the kernel is zero. This is the \(J=1\) case of primary Construction 11.13, with its determinant proof included.

## 4. A uniform Gaussian tail from Poisson summation

Put \(\rho_s(x)=\exp(-\pi\lVert x\rVert^2/s^2)\), and let \(D_{L,s}\) denote the centered normalized discrete Gaussian on an arbitrary Euclidean lattice \(L\) of ordinary rank \(D\). Poisson summation gives

\[
\begin{aligned}
\frac{\rho_{\sqrt{2}s}(L)}{\rho_s(L)} &=2^{D/2}\frac{\rho_{1/(\sqrt{2}s)}(L^*)}{\rho_{1/s}(L^*)}\\
&\leq 2^{D/2}.
\end{aligned}
\tag{12}
\]

Multiplying the Gaussian weight by \(\exp\bigl(\pi\lVert x\rVert^2/(2s^2)\bigr)\) changes its width to \(\sqrt{2}s\). Markov's inequality therefore proves, for every \(R\geq 0\),

\[
\Pr_{x\sim D_{L,s}}\bigl[\lVert x\rVert\geq R\bigr]\leq 2^{D/2}\exp\!\left(-\frac{\pi R^2}{2s^2}\right).
\tag{13}
\]

This bound is uniform in the mesh, determinant and basis of \(L\). In particular it applies to a very fine grid \(q^{-1}L\) without a factor equal to its number of cosets.

There is also a direct nonzero-mass estimate. If \(a\leq \lambda_1(L)\) and

\[
p_a=2^{D/2}\exp(-\pi s^2a^2/2)<1,
\]

then for \(u=\rho_{1/s}(L\setminus\{0\})\), equation (13) gives \(u/(1+u)\leq p_a\), and consequently

\[
\rho_{1/s}(L\setminus\{0\})\leq\frac{p_a}{1-p_a}.
\tag{14}
\]

The same proof applies to \(L/2\), whose first minimum is half that of \(L\). These elementary inequalities will control the fine-grid decoder error, the Fourier alias mass and the distribution modulo twice the original lattice. No counting of lattice points by numerical coordinate boxes is used.

## 5. Preparing a module Gaussian with an explicit width

Supply a marked \(M\), a rational center \(c\) in its span, and rational \(0<\epsilon\leq 1/2\). Let \(\lambda\geq \eta_{\det}(M)\). The bound \(\lambda\) may be represented by an integer \(a\geq 1\) in unary and a positive rational \(\lambda^{2a}\). Let \(s>0\) have rational square and satisfy

\[
\ell=\left\lceil\log_2(1/\epsilon)\right\rceil,\qquad s\geq 100\sqrt{D+\ell}\,\lambda.
\tag{15}
\]

All comparisons or constant-relative choices of these powers use rational arithmetic. For example one can choose a rational squared decoder radius with

\[
\frac{1}{8\lambda}\leq\rho\leq\frac{1}{4\lambda}.
\tag{16}
\]

Set \(\Lambda=M^*\), with its original dual metric \(b\). By (7), \(\operatorname{nd}_{\min}(\Lambda)\geq 1/\lambda\). Thus (16) gives \(2\rho<\operatorname{nd}_{\min}(\Lambda)\), uniformly for every rational target in the decoder.

Use Lemma 1 on each fine-grid coset of \(\Lambda\), returning its short residual \(z\) rather than the nearby lattice point. Execute enough fresh bounded canonical attempts that failure is at most

\[
\delta_{\mathrm{dec}}=\frac{\epsilon^2}{64}
\tag{17}
\]

on every individual target. If all attempts fail, output `none`. Empty balls also yield `none`. A successful near-target answer is unique, and for every residual \(z\) with \(\lVert z\rVert\leq\rho\) the probability \(P(z)\) of returning exactly \(z\) is at least \(1-\delta_{\mathrm{dec}}\).

Apply the finite Fourier theorem in the rational metric \(S=s^2 b\) on \(\Lambda\), with center \(s^{-2}c\). The fine-grid distribution entering \(\delta_C\) is, in the original \(b\) metric, \(D_{q^{-1}\Lambda,1/(2s)}\). Equation (13) and \(\rho\geq 1/(8\lambda)\) give

\[
\begin{aligned}
\Pr\bigl[\lVert z\rVert>\rho\bigr]&\leq 2^{D/2}\exp(-2\pi s^2\rho^2)\\
&\leq 2^{D/2}\exp\!\left(-\frac{\pi s^2}{32\lambda^2}\right)\\
&\leq\epsilon^2/256.
\end{aligned}
\tag{18}
\]

Here and below the constants have substantial slack. To verify them without numerical evaluation, use \(\pi>3\) and \(\exp(1)>2\) in (15). The displayed exponential bound is smaller than \(2^{-10(D+\ell)}\), which is at most \(2^{-2\ell-8}\leq\epsilon^2/256\). The latter comparison uses \(D\geq 1\), \(\ell\geq 1\) and \(\epsilon\geq 2^{-\ell}\).

Apply (14) to \(\Lambda\), with \(a=1/\lambda\). The same slack gives

\[
\delta_\Lambda=\rho_{1/s}(\Lambda\setminus\{0\})\leq\epsilon^2/256.
\tag{19}
\]

Consequently

\[
\begin{aligned}
\delta_C&\leq\epsilon^2/64+\epsilon^2/256,\\
2\delta_C+3\delta_\Lambda&\leq 13\epsilon^2/256<\epsilon^2/4.
\end{aligned}
\tag{20}
\]

The hypotheses of (2) hold. Giving its finite implementation tolerance \(\epsilon\) yields total vector error at most \(\epsilon\).

There is an exact metric transport to identify the output. The \(S\)-dual of \(\Lambda=M^*\) is \(s^{-2}M\). Under multiplication by \(s^2\) its width-one Gaussian with center \(s^{-2}c\) becomes \(D_{M,s,c}\), since

\[
S(y-s^{-2}c,y-s^{-2}c)=s^{-2}\lVert s^2y-c\rVert^2.
\tag{21}
\]

The integer dual-coordinate labels are unchanged by this transport: \(S(s^{-2}x,e_i)=b(x,e_i)\). Thus no approximate rescaling of a measured vector is needed.

**Theorem 2 (finite module Gaussian preparation).** Under (15), a bounded quantum circuit prepares the Gaussian amplitude state for \(D_{M,s,c}\), with zero ancillary reference state, within vector error \(\epsilon\). Its measured lattice output has statistical error at most \(\epsilon\). Its cost and circuit-description construction are

\[
Q(n,k+1)\,\operatorname{poly}\bigl(\beta,\log(1/\epsilon)\bigr),
\tag{22}
\]

with a fixed exponent, where \(\beta\) includes \(M,c,s^2,a\) and \(\lambda^{2a}\). The output coordinates have polynomial binary length in this written input and \(\log(1/\epsilon)\).

This is an approximate state-preparation theorem. It does not certify that a measured sample has an ideal Gaussian probability, and it need not return a certificate or a failure flag. Later exact norm and rank checks provide the zero-error independent-vector interface.

## 6. Uniform clocks, coherent work and heights

We spell out the circuit point because the decoder itself is quantum. On the finite input range, every target has coordinates of the form \(j_i/q\) with \(0\leq j_i<q\) in a fixed \(\Lambda\) basis. Chapter 6 chooses \(\log q\) polynomial in the total rational metric, center and accuracy height. Hence every target and every embedding lattice (8) has polynomial original height, uniformly over all targets in the superposition.

Each canonical attempt is clocked as in Chapter 31. Its verifier rejects incorrect chains. Defer each measurement by retaining its outcome and using that register as the control for subsequent bounded operations. Reversible classical control and a fixed maximal clock give a single finite circuit for all these targets. A stopped attempt outputs `failure`; the selection of the first completed certified answer is also a bounded reversible computation. All records remain in scratch.

This deferred circuit is the \(C^{\circ}\) in the finite Fourier theorem. That theorem uses its inverse after subtraction and proves (2) for its actual probabilities \(P(z)\), even when its work registers and certificates depend on the target and on internal outcomes. A clean deterministic successful decoder is not assumed. Nor is any successful branch postselected. If a clean canonical-answer oracle is wanted for another composition, Chapter 32's unique-output copy-and-uncompute construction applies; it is not needed to strengthen the \(P(z)\) contract here.

The decoder output register has a uniform polynomial-height bound. On a successful answer its residual norm is at most \(\rho\). In the fixed rational basis, the smallest Gram eigenvalue is at least \(2^{-\operatorname{poly}(\beta)}\); \(\rho\), the fine-grid denominator and the basis heights have polynomial binary length. Thus every output coordinate has polynomially many bits. A failed or empty answer has a fixed short encoding. Chapter 6 chooses its finite Gaussian coordinate cutoff, phase accuracy, binary Fourier rotations and subtraction range from these bounds, avoiding unintended wraparound.

There are \(O\bigl(\log(1/\epsilon)\bigr)\) canonical retries per target, but they are circuit blocks, not a numerical enumeration of targets. Reversible simulation can raise a bounded clock to a fixed polynomial power; replacing \(Q\) by such a power preserves the form (1) and leaves a fixed original-height exponent. Gate-approximation errors are allocated across the finite circuit with logarithmic accuracy cost. Exact inverses mean inverses of the actual compiled unitary gates, so the uncomputation uses the same finite implementation.

The lattice \(\Lambda\), its rational scale \(S\), its fine-grid cosets and all target embeddings are formed directly from the original written data. There is no sequence in which a new height bound is repeatedly exponentiated in the preceding bound. The bound (22) follows from the uniform polynomial source heights, Chapter 31's fixed-height clock, and Chapter 6's proved finite preparation and Fourier estimates.

## 7. A broad Gaussian leaves every proper span

We now use centered samples and constant accuracy \(\epsilon_0=1/64\). Suppose (15) holds for this accuracy. Write \(\Lambda=M^*\) and put

\[
\xi=\rho_{1/s}\bigl((1/2)\Lambda\setminus\{0\}\bigr).
\]

Equation (14), using \(\lambda_1\bigl((1/2)\Lambda\bigr)\geq1/(2\lambda)\), implies \(\xi<1/8\). More explicitly its exponent is \(-\pi s^2/(8\lambda^2)\), which is even smaller than the exponent in (18).

Poisson summation on \(2M\) gives, for each \(c\in M/2M\),

\[
\rho_s(c+2M)=\frac{s^D}{2^D\det M}(1+e_c),\qquad |e_c|\leq\xi.
\tag{23}
\]

Poisson on \(M\) gives \(\rho_s(M)\geq s^D/\det M\). Thus every residue class modulo \(2M\) has probability at most \(2^{-D}(1+\xi)\). This estimate uses the whole dual \((1/2)\Lambda\), rather than only the primitive dual vectors.

Let \(E\) be a proper real subspace. The lattice \(A=M\cap E\) is primitive in \(M\). If its rank is \(h<D\), then \(A\cap 2M=2A\), so its image in \(M/2M\) has exactly \(2^h\) elements. Since every point of \(A\) lies in one of those classes, (23) proves

\[
\Pr_{y\sim D_{M,s}}[y\in E]\leq 2^{h-D}(1+\xi)\leq 9/16<3/4.
\tag{24}
\]

This applies to a span chosen adaptively from earlier samples, because for each fixed earlier history it is an ordinary proper subspace and the next sample uses fresh registers.

The same Gaussian also has a simple length bound. At \(R=2\sqrt{D}s\), equation (13) gives

\[
\Pr\bigl[\lVert y\rVert>2\sqrt{D}\,s\bigr]\leq 2^{D/2}\exp(-2\pi D)<1/64.
\tag{25}
\]

For the final strict inequality, use \(\pi>3\), \(\sqrt{2}<2\) and \(\exp(1)>5/2\). Already at \(D=1\) the bound is below \(2(2/5)^6<1/64\), and it decreases with \(D\). A measured Theorem 2 sample differs in statistical distance by at most \(1/64\), so its probability of simultaneously leaving \(E\) and satisfying the norm bound is at least

\[
1-3/4-1/64-1/64=7/32>1/8.
\tag{26}
\]

Only a constant probability is required. The factor \(s\) is still a broad Gaussian width; this estimate says nothing about the first shell.

## 8. Independent vectors at the last canonical scale

Let \(\lambda\geq \eta_{\det}(M)\) have rational square, and set

\[
s^2=10000(D+6)\lambda^2,\qquad \tau^2=4Ds^2.
\tag{27}
\]

Both are rational. Theorem 2 applies with \(\epsilon_0=1/64\). Begin with the zero \(K\)-span, where \(K=\mathbb Q(\zeta)\). For each sample, first check its original membership and exact squared norm \(\leq \tau^2\). Keep it only if it is \(K\)-independent of the samples already kept. Field elimination, or rational elimination on all \(n\) rotations, decides this exactly.

Stop after \(k\) accepted samples. Return those samples and their \(n\) rotations. Their \(D\) vectors are ordinarily independent because \(1,\zeta,\ldots,\zeta^{n-1}\) are a \(\mathbb Q\)-basis of \(K\); their norms are unchanged by rotation. Signal `failure` if \(k\) accepted samples have not appeared after \(16k\) trials.

While the \(K\)-span is proper it is a proper real subspace, so (26) gives conditional progress probability at least \(1/8\). The expected number of trials needed for \(k\) increases is at most \(8k\): for each increase the conditional waiting-time tail is at most \((7/8)^j\). Markov's inequality therefore bounds the probability of needing more than \(16k\) trials by one half. This proof requires no independence between the adaptively selected spans.

Every returned vector is an exact original lattice word, and its norm and independence have been checked. Thus this is a bounded zero-error computation with recognized failure, even though its sampler is approximate. The final norm bound is

\[
\lVert y_j\rVert\leq\tau=200\sqrt{D(D+6)}\,\lambda\leq600D\lambda.
\tag{28}
\]

Here \(D+6\leq 7D\) and \(\sqrt{7}<3\). If \(\lambda\) is chosen in \([\eta_{\det}(M),2\eta_{\det}(M)]\) with rational square, the upper bound becomes \(1200D \eta_{\det}(M)\). Such a choice has polynomial encoding and is computable from the last certified slope by exact binary comparisons.

The number \(16k\) counts samples, not all lower-level elementary gates. Every sample includes the cost (22), with its canonical query of native rank \(k+1\). The total time and qubit budget remain \(Q(n,k+1)\operatorname{poly}(\beta)\) after enlarging absolute constants. No list of short vectors or lattice cosets is stored or enumerated.

## 9. The complete successive-minima algorithm

Fix a rational failure bound \(0<\delta\leq 1/2\) and compute the certified chain (3). There are at most \(k\) nonzero terms, since their ranks over \(R\) strictly increase. For each \(M_i\), use its actual original metric and choose \(\lambda_i\) with rational square such that

\[
\alpha_i\leq\lambda_i\leq2\alpha_i.
\]

Section 8, applied in ordinary dimension \(D_i=\operatorname{rk}_{\mathbb Z}M_i\), returns a full-rank set \(Y_i\) of vectors in \(M_i\) of length at most \(1200D_i \alpha_i\), or recognized failure. On each term retry the bounded procedure enough times that all term computations and the initial filtration succeed with the desired total probability. For failure bound \(\delta\), \(O\bigl(\log((k+1)/\delta)\bigr)\) repetitions per component suffice. All completed component outputs are sound.

For \(i=1,\ldots,l\), extend the ordinary rational span of the previously selected vectors, which is \(M_{i-1}\otimes\mathbb Q\), using vectors of \(Y_i\) until it equals \(M_i\otimes\mathbb Q\). This is exact rational elimination. Label the newly selected vectors \(y_j\) for \(\operatorname{rk}_{\mathbb Z}M_{i-1}<j\leq\operatorname{rk}_{\mathbb Z}M_i\). Their norms satisfy

\[
\begin{aligned}
\lVert y_j\rVert&\leq1200D\alpha_i\\
&\leq\Phi_D\operatorname{nd}_j(M)\leq\Phi_D\lambda_j(M),\\
\Phi_D&=2000D.
\end{aligned}
\tag{29}
\]

The extra constant slack is intentional. There is no need to optimize the primary's asymptotic constant to obtain a polynomial coefficient cap.

**Theorem 3 (independent short vectors from the written marked Gram).** For every marked \(M\) of native rank \(k\), ring degree \(n\) and ordinary dimension \(D=nk\), a bounded quantum algorithm returns \(D\) ordinarily independent vectors satisfying (29), or recognized failure with probability at most \(\delta\). Its cost is

\[
2^{O((k+1)^4\log^2(2n)+(k+1)^8)}\,\operatorname{poly}\bigl(\beta,\log(1/\delta)\bigr),
\tag{30}
\]

with an absolute exponent on the original data. In particular fixed \(k\) gives strict \(2^{O_k(\log^2(2n))}\operatorname{poly}(\beta)\). Repeating the \(\delta=1/2\) version until it succeeds has at most two expected runs.

The same algorithm applies to \(M^*\) from rational inversion of the original Gram. A primal first-index output gives an incumbent \(U\) with \(\mu(M)\leq U\leq \Phi_D^2 \mu(M)\); a full dual output gives independent integral covectors of lengths at most \(\Phi_D \lambda_D(M^*)\). These are precisely the two preparation inputs used by Chapter 33. They are now constructed, not supplied by an independent module-SIVP oracle.

## 10. Original-height and dependency closure

The canonical terms \(M_i\) are saturated sublattices of the original \(M\), represented in polynomial original height by Chapter 31. Their quotient Gram determinants are rational of polynomial bit length. Constant-relative \(\lambda_i^2\), the squared widths (27), and the dual matrices have the same property. Each sample's finite coordinate bound comes from these actual source heights and its rational norm cutoff.

There is also a direct height bound for the accepted original outputs. Their lengths are bounded by a constant times \(D \alpha_l\), whose logarithm is polynomial in the original Gram height. If \(B\) is the original basis and \(G\) its Gram, \(\lambda_{\min}(G)\geq2^{-\operatorname{poly}(\beta)}\), by determinant and eigenvalue bounds. Hence an accepted coordinate array \(z\) satisfies \(\lVert z\rVert_2\leq\lVert Bz\rVert/\sqrt{\lambda_{\min}(G)}\leq 2^{\operatorname{poly}(\beta)}\). Its binary encoding is polynomial original height. Exact rotations and the final span tests stay within that bound.

No recursive output-height estimate is needed for the sequence of terms: every term is recomputed in the same original basis, and every accepted word is bounded in the same original metric. At fixed \(k\) there are only \(O\bigl(k^2\log((k+1)/\delta)\bigr)\) sample blocks across all repeated term calls. The source heights, the fine-grid bit lengths and the uniform decoder clocks therefore give the fixed exponent in (30), rather than a bound merely quasipolynomial in the total bit length.

The dependency order is worth making explicit. Early chapters prove the ordinary integral-lattice Gaussian machinery. Chapters 28--31 use it to construct exact canonical filtrations, including their deterministic certificates and bounded clocks. The general finite Fourier theorem of Chapter 6 then uses the rank-\((k+1)\) canonical decoder of Section 3 to prepare module Gaussians. Finally Sections 7--9 turn those broad samples into independent short vectors. At no point does the canonical algorithm call the module sampler whose construction it is enabling.

Theorem 2 supports coherent finite composition. Its ideal output is an amplitude state and its error is charged before measurement, including all work registers. Theorem 3 is instead a verified sampling algorithm: independence and norm checks may be measured, and every completed classical output is correct. Neither statement asserts a polynomial-time normalized preparation of a cold affine first-shell Gaussian. The only minimum-approximation conclusion here is (29).

We can also prove the weak transference inequality needed for the reading cap without importing a sharper transference theorem.

**Lemma 4 (weak ordinary transference).** Every ordinary rank-\(D\) Euclidean lattice \(L\) satisfies

\[
\lambda_1(L)\lambda_D(L^*)\leq C_TD,\qquad C_T=1000.
\tag{31}
\]

**Proof.** Put \(a=\lambda_1(L)>0\) and consider the exact mathematical Gaussian on \(L^*\) of width \(s=100\sqrt{D}/a\). This is an existence argument; we do not need to compute \(a\) or prepare this particular Gaussian. Apply (14) to \(L/2\). Since \(\lambda_1(L/2)=a/2\), its nonzero Gaussian mass is at most \(p/(1-p)\), with \(p=2^{D/2}\exp(-\pi s^2 a^2/8)\). This is less than \(1/8\) by the same elementary bounds as Section 5. The Poisson calculation (23)--(24), with \(M=L^*\), shows that every proper real span has Gaussian mass at most \(9/16\). Equation (25) gives mass less than \(1/64\) outside the ball of radius \(2\sqrt{D}s=200D/a\). Therefore a short point outside any given proper span exists. Choose one, enlarge the span, and repeat \(D\) times. The resulting \(D\) independent vectors show \(\lambda_D(L^*)\leq 200D/a\), which implies (31) with the stated slack. No sampler or shortest-vector oracle is involved. \(\square\)

In particular the primal and dual outputs used by Chapter 33 obey \(\nu \sqrt{U}\leq C_T D \Phi_D^2\). The corresponding coefficient cap contains the explicit factor \(C_T^2\). This changes only an absolute constant, not the polynomial numerical cap or any quasipolynomial exponent.

## 11. Sources and scope

This chapter gives the module-preparation argument of primary Construction 11.13, Theorem 11.14 and Corollary 11.15, followed by Sections 13.1--13.3, using deliberately weaker absolute constants. The [primary manuscript](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf) is pinned at formal-math commit 487d55985d80f85f6b749248c513ec43eae38336. Its Appendix B finite Fourier operation has already been developed in [Chapter 6](DUAL_GAUSSIAN_BOOTSTRAP.md), including the complete residual-register bound used here. The Poisson and moment estimates in Section 4 are elementary consequences of the Gaussian chapter's Poisson formula and correspond to Appendix A.2.

The [completed canonical algorithm](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) supplies actual exact chains and bounded recognized failure. The [coherent-composition chapter](COHERENT_EQUATION_ACQUISITION_AND_FINITE_ORIGINAL_WORD_READOUT.md) explains the general canonical-output copy/uncompute convention; our Fourier application only needs the weaker randomized decoder probability contract already proved in Chapter 6. No unproved module Gaussian or independent-vector oracle is used in Theorems 2--3.

Ordinary Poisson summation, exact rational and integer normal forms, finite-gate reversible compilation and the previously proved canonical-filtration interface are the explicit foundations. The proofs here use no mathematical program, numerical experiment, test or build. The separate question of acquiring a minimum-bearing local model in [Chapter 33](MIXED_FROBENIUS_READINGS_AND_COMPLETE_ORIGINAL_WORD_RECOVERY.md) is unchanged by the broad Gaussian and approximation results.
