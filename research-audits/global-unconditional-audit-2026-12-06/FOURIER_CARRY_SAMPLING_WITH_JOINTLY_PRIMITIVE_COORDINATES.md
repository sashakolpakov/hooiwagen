# Collective primitivity suffices for Fourier carry sections

**Alexander Kolpakov — Advent 2026**

Analytical improvement · 11 December 2026

The individual-unit-tap hypothesis in the Fourier carry theorem can be replaced by collective primitivity. The deterministic same-rank cyclic compiler already supplies the latter. This removes rough-modulus factoring from the all-input forward construction in every fixed native rank. With the separately stronger LLL gate, the resulting tag-section operation has bounded polynomial quantum bit cost, with conditional Fourier sampling as its sole quantum operation. It remains a tag-section operation, not an original shortest-word algorithm.

The observation arose in the full Chapter 36 review. Two independent reviewers checked the argument separately before this note was frozen. The frozen stronger-hypothesis theorem remains correct.

## 1. The weaker input contract

Let \(n\ge2\) be dyadic, \(N=rn\), \(q>1\) odd, and \(t^n=-1\bmod q\). Allow arbitrary amplitudes \(c_\nu\bmod q\), including zero or nonunits, and choose an integral vector
\[
 u_{\nu,j}\equiv c_\nu t^j\pmod q,\qquad
 \gcd(q,u_1,\ldots,u_N)=1.
 \tag{1}
\]
Thus \(u/q\) has additive order \(q\) modulo \(\mathbb Z^N\). Define
\[
 V=\mathbb Z^N+\mathbb Z u/q,\qquad
 x(k)=[ku]_q/q .
 \tag{2}
\]
Use the coefficient metric, the block negacyclic mark, and the certified dual lower bound and rational determinant gates of [the frozen forward theorem](FOURIER_CARRY_SAMPLING_AND_A_PROPER_NATIVE_PREFIX.md), SHA-256 cb5b45ed82c02451dca888741dcb7871a523017caeb12f0574789e521ba67795.

The geometric sum proving \(s_0=\|u\|^2/q\in\mathbb Z\) does not use invertibility of any amplitude. Nor does mark covariance. Every prime dividing \(q\) is \(1\bmod 2n\), since the order of \(t\) at that prime is exactly \(2n\).

The dual is still
\[
 V^*=\{z\in\mathbb Z^N:u\cdot z=0\bmod q\}.
\]
The additive discriminant map
\[
 \Phi(w)=\left(l(w),\,s_0l(w)/2-u\cdot w\right)
 \tag{3}
\]
is onto \((\mathbb Z/q)^2\). For the second coordinate on the integral cube, use a Bezout combination of all coordinates of \(u\) and \(q\), available by (1), instead of a single unit coordinate. Its kernel, hyperbolic quadratic form and exact mark action are unchanged.

## 2. The actual coordinate grid gives the same wrap bound

For a coordinate \(i\), set
\[
 q_i=\frac{q}{\gcd(u_i,q)}.
 \tag{4}
\]
As \(k\) is uniform modulo \(q\), the coordinate \(x_i(k)\) is uniform on the centered \(q_i\)-point grid. Let \(w=x(l)\) be any centered source word. Its coordinate \(w_i\) belongs to this same grid; write \(w_i=s_i/q_i\), with \(s_i\) the centered integer.

Adding \(w_i\) to the uniform coordinate crosses the centering boundary at exactly \(|s_i|\) of those \(q_i\) grid points. Hence its wrap probability is exactly
\[
                         |s_i|/q_i=|w_i|.
 \tag{5}
\]
This includes \(q_i=1\), where the coordinate and its wrap probability are both zero. No coordinate-unit assumption is used.

The union bound, telescoping through repeated additions, plus-sign Fourier characteristic identity, and finite trigonometric averaging consequently give the identical conditional tail bound
\[
 \Pr_{a\sim p_b}\!\left[
  \operatorname{dist}\big((al+b\,d(w))/q,\mathbb Z\big)\ge\tau
 \right]\le \frac{4\|w\|_1}{\tau}
 \tag{6}
\]
for every fixed \(b\). Apply it to the same \(n(m+1)\) rotations and samples. With the unchanged \(m=r+1\), \(\eta,\tau,B\), the event that all actual tags are small still has probability at least \(15/16\).

## 3. A nonzero coordinate gives the same collision estimate

Fix a nonzero label \(l\), and let \(d\) be its additive order modulo \(q\). Collective primitivity implies that \(l u_i\ne0\bmod q\) for at least one coordinate \(i\). Choose such an \(i\) only in the proof; the algorithm need not know this coordinate or \(l\). Set
\[
 d_i=\operatorname{ord}_{\mathbb Z/q}(l u_i)
     =\frac{q}{\gcd(lu_i,q)}.
 \tag{7}
\]
Then \(1<d_i\mid d\), and every prime factor of \(d_i\) is at least \(2n+1\). In particular \(d_i\ge2n+1\ge5\).

The frozen Parseval and averaging-over-\(b\) argument bounds the collision probability of \(al\) by the collision probability of the actual wrap patterns. The certified dual bound makes equality of carry increments imply equality of these patterns, exactly as before. Equality of complete patterns implies equality of the chosen coordinate's wrap indicator.

As \(j\) ranges modulo \(d\), the value \(x_i(jl)\) repeats each point of the centered \(d_i\)-grid exactly \(d/d_i\) times. Therefore its indicator collision average is
\[
 \frac1d\sum_{j<d}
 \left((1-|x_i(jl)|)^2+|x_i(jl)|^2\right)
 =\frac23+\frac1{3d_i^2}.
 \tag{8}
\]
The formula follows from the same two elementary sums of absolute centered grid coordinates and their squares, now at order \(d_i\), not order \(d\). It proves
\[
 \Pr_{b,a_0,a_1}[(a_1-a_0)l\ne0]
 \ge\frac{1-d_i^{-2}}3\ge\frac8{25}.
 \tag{9}
\]
Subtracting the smallness failure \(1/16\) retains the exact lower bound \(103/400\) for a nonzero small tag. The coordinate in this argument is never selected by the algorithm, and no amplitude, label, or modulus divisor is guessed.

## 4. All later target-lattice steps are unchanged

The sampled differences \(A_s\), centered tags
\[
 Y_s(w)=\sum_{j<n}[A_s t^{-j}l(w)]_q\zeta^{-j},
\]
and one-site target
\[
                 \mathcal M=qR^m+R e_-(A_1,\ldots,A_m)
\]
depend on the actual label and root \(t\), not on inverting any \(c_\nu\). Exact tag containment and the lower determinant bound \(g(\mathcal M)\ge q^{2-2/(nm)}\) remain valid. The complete canonical-prefix retention proof, finite-circuit error budgets and all false-branch costs are unchanged.

The classical LLL replacement in [the frozen short-prefix lemma](CLASSICAL_SHORT_PREFIX_READER_FOR_FOURIER_SECTIONS.md), SHA-256 0df46fcaf6d32bd4b0152bed4b58fa5c8e9ae67151a1439a60a55ae97ae42fb7, also makes no unit-tap assumption. Under its stronger exactly checked gate, the paid capture probability is at least \(103/400-1/100>1/5\), and all target-section arithmetic is classical polynomial bit time.

## 5. Deterministic all-input compilation and exact scope

The fully read [same-rank cyclic-cube theorem](../dyadic-single-row/SAME_RANK_CYCLIC_CUBE.md), SHA-256 4f5ccf2a5666a23dc91a81eb742859828f41d7c49e625ebfc091b697b690c130, deterministically produces (1)–(2), an original-word inverse, and the common root \(t\), without factoring. Its generator has order \(q\), which is precisely (1). It does not need to make every amplitude a unit.

In its notation, after obtaining an integral coefficient source \(L\subset R^r\) of index \(d_L\), the pencil is \(F=sI+W\), with \(s=d_L T\) and an explicitly computable arithmetic progression for \(T\). Since \(L^*\subset d_L^{-1}\mathbb Z^N\),
\[
             \lambda_1((F^{-1}L)^*)
             \ge\frac{s-\|W\|_{\mathrm{op}}}{d_L}.
 \tag{10}
\]
A written norm upper bound and a sufficiently large progression member certify the required dual inequality. The compiler chooses the least progression member above any supplied bound by integer division. Its near-scalar comparison and integral grade gap retain the assertion that every compiled first maps to an original first; they do not assert that all original ties remain tied.

The modulus satisfies \(q=|\det_{\mathbb Q}F|/d_L\). Singular-value bounds therefore give a computable polynomial-bit lower bound on \(s\) enforcing the forward, paired when applicable, or classical LLL gates. The LLL strengthening adds only \(O_r(n^2)\) to the sufficient bound on \(\log q\), beyond the already written source requirements. This is a binary-height operation, not a search through \(q\) residues.

It follows that the all-input forward construction with canonical filtration has bounded \(2^{O_r(\log^2(2n))}\operatorname{poly}(\beta)\) quantum cost, now with deterministic classical compilation. With the separate LLL gate, it has bounded polynomial quantum bit cost at fixed native rank. In the latter implementation its sole quantum operation is the actual conditional Fourier sampling; no rough-modulus factoring or canonical call is needed. Here \(\beta\) is the original input length, and all polynomial exponents are fixed at fixed \(r\).

The unit-label property of every affordable original word, supplied by the rough compiler, is a different and stronger statement. This lemma does not supply it and does not remove that premise wherever a subsequent ideal argument explicitly needs it. In unary rank the unique amplitude is a unit already by collective primitivity, so the previously proved paired-ideal construction applies as stated; its properness equivalence for the stronger candidate still needs its separately stated unit first label, unless the complete-basis neutrality argument is used.

No useful inverse-image rank drop, positive probability of a proper first-retaining ideal, recursive descent, or original shortest-word selector follows merely from this improvement. The separate complete-basis linearization condition and its unary neutrality conclusion remain separate. The derivation and review used no mathematical programs, numerical experiments, tests or builds.
