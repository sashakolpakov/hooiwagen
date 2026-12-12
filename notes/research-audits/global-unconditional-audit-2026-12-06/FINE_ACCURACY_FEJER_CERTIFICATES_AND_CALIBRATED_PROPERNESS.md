# Fine-accuracy Fejér certificates and calibrated properness

Alexander Kolpakov — Advent 2026

Analytical refinement, 11 December 2026.

This concerns the particular finite-Fejér classical simulator already proved for actual zero-offset Fourier carries. It is not a lower bound against classical sampling algorithms in general. The distinction between a certificate using only the ideal norm and one using a stronger actual dual minimum is explicit.

## 1. The single-output graph and comparison law

Use the unary notation of the calibrated-filter note: \(V=\mathfrak A^{-1}\), \(q=N\mathfrak A\), \(Q=q^{1/n}\), and \(\mathfrak A+\bar{\mathfrak A}=R\). A source-computed phase \(\gamma\in W=\bar{\mathfrak A}\mathfrak A^{-1}\) gives the plus-Fourier output \(d\bmod\bar{\mathfrak A}\) and
\[
 a=\overline{d-\gamma},\qquad
 \mathcal G_a=\{(x,y):x\in V,\ y-ax\in R\}.
 \tag{1}
\]
For a protected word \(x\), its actual tag is \(y=[ax]_R\).
Assume the certified cap
\[
 q_0(x)\le U=n\eta^2,\qquad \eta\le2/Q,
 \tag{2}
\]
and the single-output weighted gate at tail failure \(\beta\), so every fixed protected pair is captured by its complete prefix except with probability at most \(\beta\).

Write the ordinary coefficients of \(\gamma\) as
\(\gamma_i=h_i+\delta_i\), with \(h_i\in\mathbb Z\) and
\(|\delta_i|\le1/2\). On its actual coordinate grids, the finite-Fejér construction with frequency cutoff \(L\) produces a comparison output
\[
               d_e=h-e\pmod{\bar{\mathfrak A}},
               \qquad e_i\in\{-L,\ldots,L\}.
 \tag{3}
\]
The \(e_i\) have the explicitly normalized independent Fejér weights; one does not enumerate the product box. The comparison-to-actual total-variation bound is
\[
                         \Delta_L\le2\sqrt3\,n/\sqrt L,
 \tag{4}
\]
provided \(\lambda_1(V^*)>2L\sqrt n\). This is the finite, coherently aliased theorem, not an assumption that untruncated physical Fourier coefficients form a probability mixture.

The representative in (3) gives
\[
                       a_e=-\overline{e+\delta}.
 \tag{5}
\]
An algorithm's alternative lift changes \(a_e\) by \(\mathfrak A\), hence leaves the actual graph and centered tag unchanged.

## 2. Neutrality at a fixed comparison cutoff

Suppose \(Q\ge16n\) and choose
\[
                          L=\lfloor Q/(8n)\rfloor .
 \tag{6}
\]
Every nonzero ideal dual vector has norm at least \(Q\), by ideal norm and AM–GM. Thus the separation needed in (4) holds. The actual coordinate grid orders also exceed \(2L\), since the corresponding integer coordinate vector belongs to \(V^*\).

For every comparison output and every word satisfying (2), each coefficient of the product has
\[
 \|a_e x\|_\infty
 \le\|a_e\|_2\|x\|_2
 \le n\eta(L+1/2)
 \le\frac14+\frac nQ
 \le\frac5{16}<\frac12 .
 \tag{7}
\]
The coefficient convolution bound uses Cauchy–Schwarz on the signed power-basis convolution; conjugation preserves coefficient norm. Consequently the actual centered tag is exactly \(a_e x\).

If the proper native-rank-one prefix captures this actual pair, its line is \(K(1,a_e)\). In the single-output reader its original projection is
\[
              C=V\cap(T-a)^{-1}R.
 \tag{8}
\]
Here \(T=a_e\) and \(a-a_e\in\mathfrak A\), so \(C=V\).
This is simultaneous for every protected word: no union over a first shell is required.

Let \(\pi\) be the actual probability of a proper candidate, optionally subject to an additional exact original-index budget. For any one fixed protected first, split proper outcomes according to whether the actual tag pair was captured. The noncapture part has probability at most \(\beta\); the captured-and-proper event is empty in the comparison law. Therefore
\[
 \pi\le\beta+\Delta_L
      \le\beta+\frac{8\sqrt3\,n^{3/2}}{\sqrt Q}.
 \tag{9}
\]
For the last inequality use \(L\ge Q/(16n)\).
It is valid for any supplied distribution of the phase parameter, because (4) is uniform in that parameter.

Equation (9) is a statement about the exact original sampling law and reader. Numerical implementation errors are additional and must be subtracted or added explicitly in any empirical test. The zero comparison event concerns **actual-pair capture**. It does not assert that a proper comparison candidate cannot accidentally retain a protected word via a different second coordinate.

## 3. Fine accuracy for the known classical sampler

To obtain total-variation accuracy \(\epsilon\), the known sufficient Fejér choice is
\[
                       L_F\ge48n^2/\epsilon^2,
 \qquad \lambda_1(V^*)>2L_F\sqrt n.
 \tag{10}
\]
Ceilings can only strengthen these inequalities. Numerical evaluation of the finite weights has its separately charged budget. A calibration whose Bernoulli bias is controlled at scale \(\beta\) can, for example, allocate sampler accuracy \(\epsilon\le\beta/16\), with a further smaller budget for its exact-reader implementation.

First consider the certificate which uses only
\(\lambda_1(V^*)\ge Q\). It requires
\[
 Q>2L_F\sqrt n
       \ge\frac{24576\,n^{5/2}}{\beta^2}.
 \tag{11}
\]
Combining (9) and (11) gives the explicit necessary bound
\[
                    \frac{\pi}{\beta}
                  <1+\frac{n^{1/4}}{8\sqrt2}.
 \tag{12}
\]
Thus a calibration threshold \(\pi\ge\kappa\beta\) with
\(\kappa>1+n^{1/4}/(8\sqrt2)\) cannot pass in the ideal law under this certificate.

A stronger actual-dual certificate need not imply (11). It still cannot evade an ordinary Minkowski upper bound:
\[
                        \lambda_1(V^*)\le\sqrt n\,Q.
 \tag{13}
\]
Hence (10), even with an independently proved better dual minimum, requires
\[
                       Q>2L_F
                         \ge\frac{24576\,n^2}{\beta^2}.
 \tag{14}
\]
The corresponding, weaker but more general consequence is
\[
                      \frac{\pi}{\beta}
                    <1+\frac{\sqrt n}{8\sqrt2}.
 \tag{15}
\]
This covers **any** sufficient dual-separation certificate for this Fejér construction, not merely the ideal-norm one. In particular a high-retention chain using \(\kappa=\Theta(n\log n)\) cannot have its calibration condition pass in this certified fine-accuracy regime for sufficiently large \(n\). A constant \(\kappa\), a different sampler, or another reader is not excluded.

A coarser sampler might also have a separately proved small bias for the particular properness flag, even without this full-distribution accuracy certificate. No such observable-specific assertion is inferred or ruled out here.

## 4. Compact quantum calibration is a different price

The quantum phase preparation and finite Fourier transform reach error \(\epsilon\) with polynomial dependence on \(\log(1/\epsilon)\), followed by the already priced canonical oracle. They do not require (10). The empirical rate estimator still pays its numerical \(O(\beta^{-2})\) number of trials; this cost is not replaced by precision bits.

On an accepted unary compact frame,
\[
 U=\frac{n}{(1-\varepsilon)^2D_{\rm fr}^2},
 \qquad
 (1-\varepsilon)D_{\rm fr}\le Q\le(1+\varepsilon)D_{\rm fr},
 \qquad\varepsilon\le1/4.
\]
In particular
\[
       \frac n{Q^2}\le U<\frac{3n}{Q^2}.
 \tag{16}
\]
The single-output quantum graph gate is only
\[
                         \beta>16n^{3/2}QU.
 \tag{17}
\]
At the smallest admissible negative-power-of-two choice,
\[
              \frac{16n^{5/2}}Q<\beta
                           \le\frac{96n^{5/2}}Q.
 \tag{18}
\]
When this choice is below \(1/8\), it forces \(Q>128n^{5/2}\). In contrast, inserting its upper bound into the norm-only Fejér certificate (11) would force
\(Q<(3/8)n^{5/2}\). These sufficient regimes therefore do not overlap at that minimal choice.

With a stronger actual-dual certificate, (14) and (18) instead force
\(Q<(3/8)n^3\); this remains incompatible with the declared large polynomial frame scale in Chapter 39. These comparisons price the particular known classical simulation, not the existence of an alternative classical algorithm.

Since \(Q=n^{O(1)}\) on the compact frames, the numerical inverse \(\beta^{-1}\) in (18) is polynomial in \(n\). Quantum calibration is therefore paid within the fixed-native-rank quasipolynomial budget at that accuracy, despite failure of the known fine-accuracy Fejér certificate. A sufficiently large **actual properness rate** is still required. Neither these inequalities nor the quantum preparation supply that rate.

## 5. Sources and boundary

The operative law and graph are the reviewed finite-abelian source 201fa854 and the single-output Section 4 of the companion canonical note f3c59e076446a1924b7cb7c2c5708037ac5db818bf443280774a94d60655b0dd. Formula (4) and the exact finite-coordinate comparison model are the developed zero-offset Fejér proof ee8a2ea58f08efd047f6d8a11f12e4c5880b091419a45edc1bab652844bac3f6, extended to the actual ideal quotient in the finite-abelian source. The calibrated-filter statement is frozen separately at d0d4bea3162327d90c74faed99bc89d2d8662cbedcc44fed7832afeb79f62e79.

The parent proposed comparing fine calibration accuracy with the Fejér cutoff. The single-output constants, the distinction between norm-only and actual-dual certificates, and the explicit bounds (12), (15) and (18) were checked analytically here. No mathematical program, numerical experiment, test, build or repository edit was used.
