# Calibrated Fourier sections and original shortest-word retention

Alexander Kolpakov — Advent 2026

Chapter 40.

The preceding chapter constructs a compact cyclic presentation of an arbitrary fixed-rank marked lattice. In native rank one it retains the entire original ideal, together with its exact weighted objective. This chapter explains a further operation on that presentation: retain the Fourier phase parameter, use one Fourier output to form an actual rank-two lattice, and project a canonical line back to the original ideal.

The operation can retain any fixed original first with probability arbitrarily close to one at a suitably priced scale. A retained ideal may nevertheless be the whole input. We therefore measure its actual proper-output probability and compare that probability with the proved omission bound. A passing comparison supplies a conditional progress guarantee and a coherent filter with a fully specified normalization. It does not supply a theorem that the comparison passes on every input.

We also give finite source-derived phase banks, a bounded sequence of calibrated cuts, and two genuine word terminals. The last section distinguishes these conclusions from an unconditional shortest-vector algorithm.

## 1. Original data and the compact unary presentation

Let \(n\ge4\) be dyadic,
\[
 K=\mathbb Q(\zeta_{2n}),\qquad R=\mathbb Z[\zeta],
\]
and let the original source be an invertible fractional ideal \(I\), with totally positive weight \(\alpha\in K^+\). Its metric and squared determinant scale are
\[
 q_I(z)=\frac1n\operatorname{Tr}(\alpha z\bar z),\qquad
 g_I=(NI)^{2/n}(N\alpha)^{1/n}.
 \tag{40.1}
\]
The original binary input length is denoted by \(B_{\rm in}\). Tail probabilities below use a different symbol, \(\beta\).

The unary specialization of [Chapter 39](COMPACT_CYCLIC_FRAMES_FOR_MARKED_LATTICES.md) gives, or reports recognized failure, an actual multiplier \(F\in I\setminus\{0\}\) and a large polynomial numerical scale \(D_{\rm fr}\). For a fixed \(0<\varepsilon\le1/4\), its exact output satisfies
\[
 \mathfrak A=(F)I^{-1}\subset R,\quad
 V=\mathfrak A^{-1}=F^{-1}I,\quad q=N\mathfrak A,\quad Q=q^{1/n},
 \tag{40.2}
\]
\[
 \mathfrak A+\bar{\mathfrak A}=R,\qquad
 (1-\varepsilon)D_{\rm fr}\le Q\le(1+\varepsilon)D_{\rm fr},
 \qquad \log q=O(n\log(2n)).
 \tag{40.3}
\]
The additive quotient \(V/R\) is cyclic and odd in that construction. The arguments below also work for any written conjugate-coprime ideal \(\mathfrak A\), with an arbitrary finite abelian quotient.

The actual map back to the source is \(x\mapsto Fx\). It retains the rational objective
\[
 q_I(Fx)=\frac1n\operatorname{Tr}(\alpha F\bar F x\bar x).
 \tag{40.4}
\]
We never replace this objective by the coefficient norm when choosing an original minimum.

In unary rank, the nonzero marked prefix in Chapter 39 must be the entire source. Its physical comparison and the ordinary Minkowski bound \(\mu(I)\le ng_I\) give the rational common cap
\[
 U=\frac{n}{(1-\varepsilon)^2D_{\rm fr}^2}
       \le\frac{25n}{9Q^2}<\frac{3n}{Q^2}.
 \tag{40.5}
\]
Every original first \(z\), on every accepted compiler output, has \(x=z/F\in V\) and \(q_0(x)\le U\), where
\[
 \langle x,y\rangle=\frac1n\operatorname{Tr}(x\bar y),
 \qquad q_0(x)=\langle x,x\rangle.
\]
The power basis is orthonormal for this pairing. We choose the scale so that \(U<1/4\); each protected word is then coefficientwise centered and has a nonzero label modulo \(R\).

This quantifier matters. The compiler may be randomized and may change the ordering of coefficient lengths. Its accepted physical comparison protects all original ties. No favorable-frame event concerning an unknown minimum is assumed.

Only the developed canonical and independent-vector algorithms are quantum in the compiler. Their bounded clocks, recognized failures and polynomial original-height outputs are supplied by Chapters 31 and 35. The subsequent pencil trials and their exact Smith tests are classical. Increasing a declared polynomial frame magnitude remains within the proof and cost of Chapter 39.

## 2. The finite carry phase, including arbitrary known phases

Put
\[
 H=V/R,\qquad B=R/\bar{\mathfrak A},\qquad
 W=\bar{\mathfrak A}\mathfrak A^{-1}.
 \tag{40.6}
\]
The lattice \(R\) is selfdual in the normalized trace metric, so
\[
 V^*=\bar{\mathfrak A},\quad W\bar W=R,\quad
 R+W=V,\quad R\cap W=\bar{\mathfrak A}.
 \tag{40.7}
\]
For the last two equalities, multiply by \(\mathfrak A\), and use coprimality and
\(\mathfrak A\cap\bar{\mathfrak A}=\mathfrak A\bar{\mathfrak A}\).
Thus \(W\) is an actual integral selfdual lattice.

There is a perfect pairing
\[
 \lambda:H\times B\longrightarrow\mathbb Q/\mathbb Z,\qquad
 \lambda(h,d)=\langle\widetilde h,\widetilde d\rangle\bmod\mathbb Z.
 \tag{40.8}
\]
Smith coordinates compute both groups and this pairing. No numerical enumeration of their \(q\) elements is needed.

Choose \(a_0\in\mathfrak A\) with \(a_0\equiv1\bmod\bar{\mathfrak A}\), by an ideal-sum decomposition. For \(v\in V\), let
\[
 \ell(v)=v\bmod R,\qquad d(v)=-a_0v\bmod\bar{\mathfrak A}.
\]
The map \(d\) is additive and \(R\)-linear. On \(R\) it is minus reduction modulo \(\bar{\mathfrak A}\).
Let \(x(h)\) be the coefficientwise centered representative of \(h\), and put \(\mathcal D(h)=d(x(h))\).

For a known parameter \(b\in H\), use a written lift \(\widetilde b\in V\) and set \(\gamma=\bar a_0\widetilde b\in W\). Prepare the normalized phase state
\[
 |f_b\rangle=q^{-1/2}\sum_{h\in H}
       e^{2\pi i\lambda(b,\mathcal D(h))}|h\rangle
   =q^{-1/2}\sum_{h\in H}
       e^{-2\pi i\langle\gamma,x(h)\rangle}|h\rangle .
 \tag{40.9}
\]
The equality follows by moving \(a_0\) through the Hermitian pairing.
Apply the plus-sign Fourier transform, with output \(d\in B\). Its exact conditional law is
\[
 p_b(d)=q^{-2}\left|
     \sum_{h\in H}
       e^{2\pi i(\lambda(h,d)+\lambda(b,\mathcal D(h)))}
                       \right|^2 .
 \tag{40.10}
\]
This is the actual zero-offset law. No independent-coordinate or dephased substitute is used.

Any known \(\gamma\in W\) is also allowed. Its class modulo \(R\) supplies \(b\); two \(W\)-representatives of the same class differ by \(V^*\), so they give exactly the same phase. We may therefore use a supplied finite phase list or a source-computed distribution, provided its formation and preparation are charged. No output conditioning is included in that permission.

The finite circuit is explicit. It prepares the known uniform Smith-coordinate ranges, computes centered rational coefficients by reversible integer division, applies controlled rational phases, and uses the Fourier transforms of the written cyclic factors. Chapter 6 supplies the bounded approximate finite transforms. Range preparation is charged in state-vector norm, and controlled phases and transforms in uniform operator norm. Phase representatives and denominators have polynomial written height. There is no Gaussian normalizer or exponentially small state-preparation postselection.

## 3. One output and a tunable actual-pair cap

Retain \(b\) and its physical phase. For one Fourier output, choose an integral lift \(d\in R\) and define
\[
                  a=\overline{d-\gamma}\in\bar V.
 \tag{40.11}
\]
Changing either lift changes \(a\) by an element of \(\mathfrak A\). The actual graph, centered tag, canonical prefix and projected ideal are invariant under that change. A spectral test on the embedding magnitudes of \(a\), as in Section 12, instead uses one fixed written representative; that test need not be representative-invariant.

Fix a protected centered \(x\in V\). Adding its label to a uniform \(h\in H\) wraps the \(i\)-th coefficient with probability exactly \(|x_i|\): the coordinate marginal is uniform on its actual finite cyclic grid, and the increment belongs to the same grid. There is no independence assumption between coordinates.
If no coordinate wraps, \(x(h+\ell(x))=x(h)+x\). Telescoping \(t\) additions and applying Fourier orthogonality to (40.10) gives
\[
 1-\operatorname{Re}\mathbb E_{d\mid b}
       e^{2\pi i t\langle\zeta^j x,d-\gamma\rangle}
       \le2t\|x\|_1
 \quad(t\ge1).
 \tag{40.12}
\]
Indeed the phase ratio is the required constant off the wrap event; on that event two unit complex numbers differ by at most two. Rotations preserve the coefficient \(\ell^1\)-norm.

For a centered real residue \(Z\), average \(1-\cos(2\pi tZ)\) over \(1\le t\le\lceil1/u\rceil\).
When \(|Z|\ge u\), the geometric-sum bound makes that average at least \(1/2\). Averaging the right side of (40.12) is at most \(2\|x\|_1/u\) for \(0<u\le1/2\). Therefore
\[
 \Pr[|[\langle\zeta^jx,d-\gamma\rangle]_{\mathbb R/\mathbb Z}|
                  \ge u\mid b]\le4\|x\|_1/u.
 \tag{40.13}
\]
The reversed power-basis readings in (40.13) are exactly the coefficients of
\[
                         y_a(x)=\operatorname{center}(ax).
 \tag{40.14}
\]
Thus \(y_a(x)-ax\in R\), and \(y_a(x)\in V\bar V\).

Choose rational \(0<\beta<1/8\). For a vector \(y\), the event \(\sum_i y_i^2>B\) implies \(\sum_i\min(1,y_i^2/B)\ge1\). Integrating (40.13) gives
\[
 \begin{split}
 \Pr[q_0(y_a(x))>B\mid b]
 &\le\sum_i\int_0^1
              \Pr(|y_i|>\sqrt{Bt}\mid b)\,dt\\
 &\le 8n\|x\|_1/\sqrt B
 \le 8n^{3/2}\sqrt U/\sqrt B .
 \end{split}
 \tag{40.15}
\]
The tail is zero above \(1/2\); using the larger displayed bound is harmless.
Set
\[
 B_\beta=\frac{64n^3U}{\beta^2},\qquad
 \rho=\frac{\beta^2}{64n^3},\qquad E=2U.
 \tag{40.16}
\]
Then the tail in (40.15) is at most \(\beta\), pointwise in every phase.

Construct the actual module
\[
 \Gamma_a=\{(z,w):z\in V,\ w-az\in R\},\qquad
 q_\rho(z,w)=q_0(z)+\rho q_0(w).
 \tag{40.17}
\]
It is the determinant-one shear of \(V\oplus R\). Its ordinary covolume is \(q^{-1}\), and its weighted squared normalized determinant in ordinary dimension \(2n\) is
\[
                              g_\rho(\Gamma_a)=\sqrt\rho/Q.
 \tag{40.18}
\]
The second projection is \(R+aV\), contained in \(V\bar V\). It must not be silently replaced by \(V\), or treated as an independent full product lattice.

Require the strict gate
\[
 E<\sqrt\rho/Q
 \quad\Longleftrightarrow\quad
 \beta>16n^{3/2}QU
 \quad\Longleftrightarrow\quad
                       q^2(4UB_\beta)^n<1 .
 \tag{40.19}
\]
The last test is rational and exact. A basis of (40.17), its metric, and every false branch have polynomial written height.

## 4. Complete prefixes, horizontal lines and omission

[Chapter 31](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) computes the entire canonical prefix through a squared cutoff, including equality. Every word of squared norm at most the cutoff belongs to that prefix: its nonzero projection beyond the prefix would generate an \(R\)-line whose orbit Hadamard determinant is at most the cutoff, contradicting the next canonical scale.

Apply this contract to (40.17) at \(E\). Its prefix is proper by (40.19), and hence has native rank at most one. If zero or vertical, record an invalid candidate. Otherwise write its field line as \(K(1,T)\), **including \(T=0\)**, and compute
\[
                       C_T=V\cap(T-a)^{-1}R .
 \tag{40.20}
\]
The inverse means multiplication preimage; if \(T=a\), it imposes no condition. Exact ideal intersections or ordinary HNF compute the full ideal \(C_T\).

On the event \(q_0(y_a(x))\le B_\beta\), the actual pair
\((x,y_a(x))\) has \(q_\rho\)-norm at most \(E\). Its first coordinate is nonzero, so the prefix is a graph, with
\[
                      T x=y_a(x),\qquad x\in C_T.
 \tag{40.21}
\]
This proves more than possible membership with another second coordinate.

**Theorem 1 (pointwise actual-pair retention).**
For every fixed protected word \(x\), the ideal exact reader contains its actual pair with probability at least \(1-\beta\), for each fixed phase and hence for any charged source-derived phase distribution. Invalid candidates count as failures. The original output is \(FC_T\subset I\) with its unchanged \(\alpha\)-metric.

Keeping the horizontal graph is essential. If the centered second coordinate is zero, the pair \((x,0)\) is still nonzero and must not be discarded.
Also
\[
                         C_T=V\quad\Longleftrightarrow\quad
                                   T-a\in\mathfrak A.
 \tag{40.22}
\]
There is no extra requirement \(TV\subseteq V\).

The two-output alternative has integral \(c=\overline{d_1-d_0}\), with the outputs independent conditional on their common phase. Its vector-tail constant is \(16n\|x\|_1/\sqrt B\); replace \(64\) by \(256\) in (40.16), and \(16\) by \(32\) in (40.19). All arguments below then apply to that actual module as well. The one-output formulation avoids any nonzero-tag collision premise.

## 5. An executable calibration of actual properness

Let \(P\) be an exact predicate on a valid graph candidate. It may require \(C_T\subsetneq V\), a measured original-index budget, or a separately specified terminal test. Invalid candidates have \(P=0\).
For the ideal law and exact canonical output, put
\[
 \pi=\Pr[P],\qquad
 p_x=\Pr[P\text{ and the actual pair of }x
                         \text{ belongs to the prefix}].
\]
Theorem 1 gives, without independence,
\[
                    p_x\ge\pi-\beta,\qquad
 \Pr[\text{actual pair captured}\mid P]\ge1-\beta/\pi
 \quad(\pi>0).
 \tag{40.23}
\]

Fix an integer \(\kappa\ge2\), with \((\kappa+1)\beta<1\).
Run bounded independent implementations whose Bernoulli \(P\)-probability differs from \(\pi\) by at most \(\beta/16\). With
\[
 N_{\rm cal}\ge8\beta^{-2}\log(2/\delta_{\rm cal}),
 \tag{40.24}
\]
the sample mean differs from that implemented probability by at most \(\beta/4\), except with probability \(\delta_{\rm cal}\). This follows directly from
\(2\exp(-2N_{\rm cal}(\beta/4)^2)\le\delta_{\rm cal}\).
Including the implementation bias gives an error strictly below \(\beta/2\).

Accept calibration only if
\[
                           \widehat\pi\ge(\kappa+1/2)\beta.
 \tag{40.25}
\]
Except on its declared confidence error, acceptance implies \(\pi\ge\kappa\beta\); if \(\pi\ge(\kappa+1)\beta\), acceptance occurs except on that error. On a correctly accepted calibration, every fixed protected first obeys
\[
                  \Pr[\text{actual pair captured}\mid P]
                                  \ge1-\kappa^{-1}.
 \tag{40.26}
\]
All calibration trials, rejected predicates and recognized failures are paid.

This is a probabilistic confidence statement, not a deterministic algebraic certificate of a quantum probability. Rejection means only that these parameters did not provide the specified progress certificate. It does not assert that no original first exists or that every other phase or scale fails.

## 6. The clean reader used by a coherent filter

A bounded canonical algorithm returns a certified correct filtration or recognized failure. Its filtration is mathematically unique. Encode the selected prefix uniquely by HNF in the fixed actual lattice basis, exact determinant comparisons, and a fixed field row-echelon convention. Candidate ideals and the predicate \(P\) then have unique exact encodings.

Here is the bounded coherent implementation, recalling the argument of [Chapter 32](COHERENT_EQUATION_ACQUISITION_AND_FINITE_ORIGINAL_WORD_READOUT.md).
Fix a worst-case clock and register bound for every label in the prepared family. Purify all measurements by retaining their outcome registers. Run \(t\) fresh bounded attempts, select the first verified result reversibly, and retain all histories. The probability of no successful result on each input is at most \(2^{-t}\). Copy only the unique prefix encoding to a clean output register, then reverse the entire producer.

If the producer's failure probability is \(e\), this clean operation differs from ideal canonical XOR by at most \(2\sqrt e\) in operator norm on clean workspace. On the successful sector the copied string is exactly the same regardless of the history; on the complementary sector the two possible XOR actions differ by at most two. Uncomputation removes producer phases. Orthogonality of the input-label blocks makes the maximum error bound uniform on arbitrary superpositions, including those entangled with an external register.

Thus \(t=O(\log(1/\eta_{\rm coh}))\) gives error at most \(\eta_{\rm coh}\), with polynomial reversible overhead. Retained measurement histories, bounded memory access, certificate verification and gate synthesis are all included. No quantum random-access-memory primitive or variable-time unit-cost subroutine is assumed.

For a chosen phase law \(\nu\), the ideal preparation and clean reader give
\[
 |\Psi\rangle
  =\sum_{b,d} A_{b,d}\,
      |b,d,\gamma,a,C_{b,d},P(b,d)\rangle,
 \qquad
 \sum_{P(b,d)=1}|A_{b,d}|^2=\pi .
 \tag{40.27}
\]
For a list with repeated phases, keep its list index as well. This is a normalized state on known labels and computed candidates, not a state initialized at an unknown first.

Every finite approximation is charged at the interface where it occurs: state-vector error for label-independent range preparation, uniform operator error for controlled phases, Fourier transforms and clean canonical calls. Divide the final error allowance among the bounded number of operations. Only logarithmically many additional precision bits and repetitions are required.

## 7. Coherent conditioning preserves the proven law

Assume calibration has correctly certified \(\pi\ge\pi_0:=\kappa\beta\).
Choose a power of two \(L\) with
\[
                         2/\sqrt{\pi_0}\le L<4/\sqrt{\pi_0}.
\]
A filtering trial chooses with equal probability either no Grover iteration, or a uniform \(j\in\{0,\ldots,L-1\}\) iterations. Each iteration uses the reflection about \(|\Psi\rangle\), implemented by the bounded preparation and its inverse, and the sign flip on the exactly computed flag \(P\).

If \(\pi\ge1/4\), the no-iteration half alone succeeds with probability at least \(1/8\). Otherwise let \(\sin^2\theta=\pi\). The uniform-iteration half has mean success
\[
 \frac1L\sum_{j<L}\sin^2((2j+1)\theta)
   =\frac12-\frac{\sin(4L\theta)}{4L\sin(2\theta)}
   \ge\frac12-\frac1{4L\sqrt{3\pi_0}}>\frac14 .
 \tag{40.28}
\]
Thus the whole trial succeeds with probability at least \(1/8\).

For every \(j\), the successful component is a scalar multiple of the original good component of (40.27). Conditional on success, its candidate distribution is therefore exactly the original law conditioned on \(P\). Mixing the iteration counts does not change it. In particular (40.26), including actual-pair capture, survives this amplification.

Use \(O(\log(1/\delta_{\rm stop}))\) trials, with a declared exhaustion outcome. The total number of preparation/reader uses is
\[
 O\!\left((\kappa\beta)^{-1/2}\log(1/\delta_{\rm stop})\right).
 \tag{40.29}
\]
A telescoping operator-norm bound budgets all circuit errors so that the entire bounded output experiment changes by at most \(\delta_{\rm out}\) in total variation. There is no unpriced division by the small original \(\pi\): the ideal amplified trial has the proved constant success probability.

After measurement, check original ideal inclusion, nonzeroness, the predicate and every claimed index exactly. Recompute the canonical prefix on the measured label with its bounded certified algorithm if exact canonical provenance is required; recognized failure returns exhaustion. The resulting extra error is included in the declared output budget. Spurious strings never authorize an invalid lattice output.

The classical-label wrapper may instead repeat measured trials until \(P\), costing \(O(\pi^{-1})\) candidate calls with a bounded clock. It still invokes the quantum canonical algorithm unless a separate classical implementation has been proved. Coherent filtering improves this dependence to inverse square root. Calibration itself costs (40.24) and may dominate; no complexity-class separation is asserted.

## 8. Scale, height and complete cost

The tail parameter cannot be reduced without checking (40.19).
For the compact cap (40.5), its threshold is
\[
                         16n^{3/2}QU<48n^{5/2}/Q.
 \tag{40.30}
\]
Select the smallest negative power of two above the exact threshold that also satisfies \((\kappa+1)\beta<1\), or report that the declared scale provides no admissible parameter. This uses the rational test in (40.19), not approximate slope comparisons.

For any fixed polynomial budget on \(\kappa\), the declared compiler magnitude can be increased by a polynomial factor to ensure an admissible interval. Its accepted \(Q\) remains between known polynomial bounds independent of original numerical heights. A suitable \(\beta\) has polynomial numerical inverse. All such choices and clocks are fixed before observing a favorable outcome.

The formation cost, every rejected trial, calibration and filtering therefore have total bound
\[
             2^{O(\log^2(2n))}
                      \operatorname{poly}(B_{\rm in})
 \tag{40.31}
\]
when \(\kappa,\beta^{-1}\) and the inverse confidence allowances are polynomial in \(n\), with fixed degree bounds. More generally their displayed numerical factors in (40.24) and (40.29) must be included. A short binary encoding of a very small probability is not sufficient.

The native rank of the graph algorithm is two. Canonical query inputs have polynomial original bit height, uniformly over all labels: field lifts, CRT maps, rational shears and weights do not hide a scan over \(q\). Clean compilation raises cost only to a fixed polynomial in this bounded cost. The exponent on \(B_{\rm in}\) is consequently fixed.

The stronger classical LLL line reader requires its own inequality \(2^{2n+1}E<g_\rho(\Gamma_a)\). Classical measured-law Fourier simulation requires its separately proved frequency-separation or structural contract. Neither follows from the balanced gate. Increasing the compiler scale can alter the actual properness rate, so it cannot be assumed to improve \(\pi/\beta\).

There is a useful finite-accuracy distinction. The finite-Fejér simulator of [Chapter 37](CLASSICAL_SIMULATION_OF_FOURIER_CARRY_SAMPLING.md) reaches sampling accuracy \(\epsilon_{\rm sam}\) under the sufficient conditions
\[
 L_F\ge48n^2/\epsilon_{\rm sam}^2,\qquad
                  \lambda_1(V^*)>2L_F\sqrt n.
\]
Calibration at bias scale \(\beta\) may take \(\epsilon_{\rm sam}\le\beta/16\).
Even an independently improved actual-dual certificate is bounded by ordinary Minkowski, \(\lambda_1(V^*)\le\sqrt n\,Q\). Thus this particular simulator requires
\[
                           Q>24576n^2/\beta^2.
\]
For the smallest admissible negative-power-of-two tail parameter, (40.5) also gives
\[
              16n^{5/2}/Q<\beta\le96n^{5/2}/Q.
\]
Combining the last two inequalities would force \(Q<(3/8)n^3\), incompatible with Chapter 39's declared large polynomial frame scale. The norm-only dual certificate is still stronger. Quantum phase preparation and canonical computation pay only logarithmic dependence on their approximation accuracy, while the empirical estimator still pays its numerical \(\beta^{-2}\) trial count. This comparison concerns the known sufficient Fejér certificate; it proves neither a classical lower bound nor positive proper mass.

## 9. Finite phase banks acquired before calibration

Uniform \(H\) is already preparable. A finite bank nevertheless makes phase-by-phase calibration explicit without enumerating \(H\).

First, let \(\gamma_1,\ldots,\gamma_n\) be any written ordinary basis of \(W\), and put
\[
 M=2\lceil Q\rceil\lceil\sqrt n\rceil+1,\qquad
 \Omega_{\rm det}=\{r\zeta^j\gamma_i: i\le n,\ j<n,\ 0\le r<M\}.
 \tag{40.32}
\]
Every nonzero \(z\in V\) has \(q_0(z)\ge Q^{-2}\), because \((z)\mathfrak A\) is integral and AM–GM bounds its norm.
For \(w\in R\setminus\bar{\mathfrak A}\), selfduality supplies \(i\) with \(\langle\gamma_i,w\rangle\notin\mathbb Z\). Center the coefficients of \(\gamma_i\bar w\). This is a nonzero word of \(V\), so one coefficient has centered absolute value at least \(1/(Q\sqrt n)\). A root rotation reads it. The finite geometric-sum estimate then gives
\[
 \left|M^{-1}\sum_{r<M}e^{2\pi i r\langle\zeta^j\gamma_i,w\rangle}\right|
             \le\frac14 .
\]
Consequently the uniform list, including multiplicities, satisfies
\[
 1-\operatorname{Re}\mathbb E_{\gamma\in\Omega_{\rm det}}
                           e^{2\pi i\langle\gamma,w\rangle}
                         \ge\frac1{2n^2}.
 \tag{40.33}
\]
Its size is \(O(n^{5/2}(Q+1))\), polynomial at compact scale. Its phases need only have polynomial written height; physical shortness is not assumed.

There is a smaller randomized bank. For rational \(0<\epsilon,\delta<1/2\), take
\[
 L_{\rm bank}=\left\lceil16\epsilon^{-2}
      (2+\lceil\log_2q\rceil+\lceil\log_2\delta^{-1}\rceil)\right\rceil
 \tag{40.34}
\]
independent uniform labels and their actual \(W\)-representatives. With probability at least \(1-\delta\),
\[
 \left|\mathbb E_{\gamma\in\Omega}
             e^{2\pi i\langle\gamma,w\rangle}\right|\le\epsilon
 \quad\text{for all }w\notin\bar{\mathfrak A}.
 \tag{40.35}
\]
For each nonzero character its uniform mean is zero. The bounded-variable exponential-moment bound on real and imaginary components gives failure at most \(4e^{-L_{\rm bank}\epsilon^2/8}\); a proof-only union over \(q-1\) characters proves (40.35). The algorithm performs no such enumeration or test. Finite uniform rejection clocks add their declared failure.

For comparison with the two-output nonzero-tag calculation, cyclic Parseval on a protected label \(h_0\) of order \(d\) gives
\[
 \Pr[\lambda(h_0,\Delta)\ne0]
 =d^{-1}\sum_{j<d}\mathbb E_{h,h'}
   [1-\operatorname{Re}\phi_\Omega(
       U_{jh_0}(h)-U_{jh_0}(h'))],
 \tag{40.36}
\]
where \(U_a(h)=\mathcal D(h+a)-\mathcal D(h)\) and
\(\phi_\Omega(w)=\mathbb E_\gamma e^{2\pi i\langle\gamma,w\rangle}\).
The differences are actual integer carry classes modulo \(\bar{\mathfrak A}\).
Under the usual dual-separation hypothesis, the repeated odd-grid collision proof gives \(8/27\) with uniform phases. A bank of contrast \(\kappa_{\rm ph}\) therefore gives at least \(\kappa_{\rm ph}8/27\); use \(\kappa_{\rm ph}=1/(2n^2)\) or \(1-\epsilon\).

The one-output retention theorem does not need this nonzero-tag estimate. Its tail is pointwise in phase, so every known bank can be tested directly by Sections 5–7. Exhaustive calibration costs the bank size times its per-phase budget; randomized banks carry their failure probability. Neither contrast nor the small number of phase parameters proves a useful proper-output rate.

If a stage tests at most \(J\) phase/scale candidates and selects the first empirical pass, assign each candidate calibration confidence at most \(\delta_{\rm cal}/J\), and likewise divide every probabilistic sampler/preprocessing confidence allocated to that search. The union bound then controls the whole bounded, possibly adaptive search; the calibration logarithm grows by \(\log J\), while the \(J\) candidate trials themselves remain fully charged.

## 10. A bounded original-index chain

Let \(I_0,G_0\) denote the original source and Gram, and let \(U_0\) be the squared norm of an acquired incumbent.
The developed independent-vector algorithm gives one with
\(U_0\le(2000n)^2\mu(I_0)\).
Keep every later ideal in original coordinates. Include in \(P\) the exact condition
\[
                       [I_0:C]^2\det G_0\le U_0^n.
 \tag{40.37}
\]
Any subideal retaining an original first satisfies it: the rotations of that first span a sublattice contained in \(C\), and Hadamard bounds their Gram determinant by its squared norm to the \(n\)-th power.

Every accepted proper cut has index at least two. Thus a branch has at most
\[
 T_0=\left\lfloor\frac n2\log_2(U_0/g_{I_0})\right\rfloor
                                      =O(n\log(2n))
 \tag{40.38}
\]
proper cuts. Use an integer upper bound and (40.37) to implement the clock; no transcendental comparison is necessary.

Choose, for example, \(\kappa=32(T_0+1)\). At each stage recompile the actual current ideal and recalibrate its actual rate. Assign calibration, exhaustion and output-error allowances each at most \(1/[32(T_0+1)]\). On a correctly passed stage, a fixed original first still in the current ideal remains there with conditional probability at least \(1-1/\kappa\). These statements hold for every previous successful history. A union bound over the bounded chain preserves that fixed first with probability at least \(7/8\). If Section 12's probabilistically acquired lower bounds are used, assign them a further total budget at most \(1/16\); the combined bound is still greater than \(3/4\).

Each displayed stage allowance applies to the entire portfolio search, with the subdivision just specified, rather than independently to every unadjusted phase test. Any randomized phase-bank guarantee used in the inference is charged within that same stage budget.

Recognized preprocessing failure, compiler exhaustion or rejected calibration halts and returns the current ideal. Such a halt creates no new first-loss event. It is not declared a solved shortest-vector instance.

Write every accepted subideal by HNF relative to \(I_0\), and recompute its Gram from \(G_0\). The index bound gives polynomial original-coordinate height in \(B_{\rm in}+\log[I_0:C]\). It prevents repeated transformations from taking a new power of the previous input height. Oversized candidates are rejected before recursion, and all branch clocks remain bounded by (40.31).

## 11. Principal firsts and a measured word terminal

If a protected first \(x\) generates the current ideal, every proper \(R\)-subideal omits it. The omission theorem therefore forces
\[
                                  \pi\le\beta.
 \tag{40.39}
\]
A correctly calibrated properness test must reject. This concerns a first that generates the ideal, not every weighted ideal which happens to be principal. Rejection alone does not certify principality or identify a word.

There is an input-checkable terminal when an actual acquired word \(u\) passes the exact HNF test \(I=Ru\). Write
\[
 \tau=\alpha u\bar u,\quad M=q_\tau(1),\quad
 0<l\le\min_\sigma\tau_\sigma
\]
with certified rational \(l\). Every original first \(uz\) then has
\[
                                  q_0(z)\le M/l.
 \tag{40.40}
\]
If \(K=\lceil M/l\rceil=O(\log n)\), enumerate the complete coefficient ball through \(K\), evaluate the original metric exactly and return all minima. There are at most \((2n+1)^{O(K)}\) trials: an integer coefficient vector of squared norm at most \(K\) has \(\ell^1\)-norm at most \(K\) and can be written as at most \(K\) signed unit steps.

If \(2\min_\sigma\tau_\sigma>M\), every nonroot word has cost greater than \(M\), so the first shell is exactly the root orbit of \(u\). Boundary cases belong to the complete enumeration. Neither a generator nor a small ratio in (40.40) is assumed to appear whenever an unknown first generates the current ideal.

## 12. A source-only cofactor bound and a second word terminal

A further measured criterion uses the known unitary ideal
\[
                                  W_0=I\bar I^{-1}.
\]
For every nonzero \(z\in I\), its integral cofactor \(\mathfrak C_z=(z)I^{-1}\) obeys
\[
                         \mu(\mathfrak C_z,q_0)\ge\mu(W_0,q_0).
 \tag{40.41}
\]
If \(0\ne w\in\mathfrak C_z\), then \(w\bar z/z\in\bar I I^{-1}\), with exactly the same magnitude at every embedding as \(w\). Conjugation proves (40.41). This needs no shortestness or class-number assertion.
Moreover the compiled \(W=(\bar F/F)W_0\) is isometric to \(W_0\).

For an actual captured pair let
\[
 w=ax-y_a(x)=(a-T)x\in R,\qquad
                  \mathfrak C_x=(x)\mathfrak A .
\]
The exact projection formula gives
\[
                             C_T=V\quad\Longleftrightarrow\quad
                                          w\in\mathfrak C_x .
 \tag{40.42}
\]
Indeed \(T-a=-w/x\), so (40.22) is precisely \(w/x\in\mathfrak A\).
This includes nonintegral \(a\) and nonunit labels. Changing the residue lift changes \(w\) by an element of \(\mathfrak C_x\).

Suppose a rational \(L>0\) has been certified below \(\mu(W_0,q_0)\).
The developed [closed radius-one algorithm](CLOSED_RADIUS_ONE_LIST_DECODING.md), including its acquired dual advice, is always sound and complete with any prescribed confidence \(1-\delta_L\). An empty unit list gives \(L=2\) on its completeness event, since this integral selfdual lattice has integer squared grades. Charge the possible omission to a separate failure budget; emptiness by itself is not a deterministic certificate. On a fixed source \(W_0\), acquire the list once and reuse that event over all phases and compiler outputs. If the current ideal changes during a chain, sum the budgets over the bounded number of new acquisitions, as in Section 10. Alternatively use a deterministically proved lower bound. Higher empty caps can be used only when their complete listing cost and confidence have independently been paid.
Choose rational \(0<u_0\le Q^{-2}\), \(r_x,r_y>0\) with \(r_x^2\ge U\), \(r_y^2\ge B_\beta\), and certified embedding bounds
\(0\le l_a\le\min|a_\sigma|\), \(h_a\ge\max|a_\sigma|\).
The sufficient test is
\[
                    l_a^2u_0>B_\beta,\qquad
                         (h_a r_x+r_y)^2<L .
 \tag{40.43}
\]
The first inequality forces \(w\ne0\); otherwise \(y=ax\) is too large. The second gives \(q_0(w)<L\). Equation (40.41) then excludes \(w\in\mathfrak C_x\), proving properness on actual-pair capture. These are source- and outcome-dependent rational tests, not a supplied first. Fix a finite interval-refinement budget; unresolved tests are rejected.

There is also a complete word reader. If (40.43) and actual-pair capture hold, then
\[
                         x=\frac{w}{a-T},\qquad
                          0<q_0(w)<L,\quad w\in R.
 \tag{40.44}
\]
For numerical \(L=O(\log n)\), enumerate all such coefficient words and divide by the known nonzero \(a-T\). Test original membership and the original objective after multiplying by \(F\). The complete list contains a first; its least verified nonzero word is therefore a first. All false trials and duplicates are paid.

For \(L=2\), \(w\) is a coefficient root. Thus \(F/(a-T)\), when the actual pair is captured, is itself an original first up to rotation. One field division suffices. A false branch may give an invalid word or a valid nonminimum; membership and norm tests alone do not certify that the unknown first was captured. The calibrated actual-pair guarantee, or a separately proved event, supplies the success probability. Complete listing in (40.44) introduces no extra root-hit factor.

The spectral flag (40.43) can be computed before the canonical call. If that flag is the entire predicate, calibrate and coherently filter the sampler together with the bounded interval arithmetic, then run the canonical reader on the accepted multiplier. The same \(p-\beta\) bound follows from (40.15). This can reduce the cost per calibration trial. A predicate using actual properness or an original-index bound still requires its candidate computation. No positive probability for either flag is inferred.

This criterion puts a computable lower bound in place of an unknown cofactor minimum. It still needs a paid probability of a passing event. Phase contrast modulo \(\bar{\mathfrak A}\) is not that event: properness in (40.42) concerns the different unknown ideal \(\mathfrak C_x\).

## 13. An explicit selected-phase control

The following example demonstrates a genuine proper captured pair, while also making clear why such a control is not a general rate theorem.

Let \(b\ge8\) divide \(n\) dyadically, \(\theta=\zeta^{n/b}\), \(\pi_b=1-\theta\), and take
\[
                I=R,\qquad \alpha=(\pi_b\bar\pi_b)^{-1}.
\]
Its first shell is \(\pi_b\zeta^j\). In the lower field, the other coset of \(\pi_b^{-1}R/R\) has all \(b\) coefficients half-integral and norm at least \(b/4>1\); orthogonal extension proves this assertion.

Choose fixed even \(m\ge16\), \(F=m+i\), \(q_G=m^2+1\). Here \(N(FR)=q_G^{n/2}\), so the paired determinant scale is \(q_G^{-1/2}\). Prepare the known phase
\[
                \gamma_*=(\bar F/F)\sum_{\ell<b/2}\theta^\ell.
 \tag{40.45}
\]
The Gaussian factors in these positions have phase \(\bar F/F\); all others have phase zero and deterministic zero Fourier output.

For completeness, the relevant exact scalar bound is elementary. Put \(s=m/2\), \(h=(q_G-1)/2\), and parameterize centered \(F^{-1}\mathbb Z[i]/\mathbb Z[i]\) by
\(x(t)=([-mt]_{q_G}+it)/q_G\), \(-h\le t\le h\).
Writing \(z(t)=\operatorname{round}(mt/q_G)\), the residual phase after the integer character \(1\) is \(e^{4\pi i z(t)/q_G}\).
At \(d_0=1\) the amplitude has real part at least \(1/2\).
At \(d_1=1-s(1+i)\), let \(k=s(1-m)\).
The internal jumps occur at \(jm-s\) for \(j\le0\), and \(jm-s+1\) for \(j\ge1\). Each half is geometric with ratio
\(-e^{\pi i(5-m)/q_G}\), whose distance from \(1\) is at least one.
Their total discrete-derivative Fourier contribution is at most \(16\pi/q_G\).
The cyclic seam has magnitude \(2\sin(2\pi m/q_G)\ge8m/q_G\).
Summation by parts, whose denominator is at most two, gives
\[
                   p(d_0)\ge1/4,\qquad p(d_1)\ge4m^2/q_G^4.
 \tag{40.46}
\]

Use two outputs at the fixed phase. The ordered target pair in every active factor has probability at least \((m^2/q_G^4)^{b/2}\).
Conjugation of their difference gives
\[
 c=\frac{1+i}{2}\sum_{\ell<b/2}\theta^{-\ell}
                         =\frac{-i\theta}{\pi_b}\pmod{FR}.
\]
The actual tag of \(x=\pi_b/F\) is exactly \(-i\theta/F\), with no outside components. In the unweighted pair metric its squared norm is \(3/q_G<q_G^{-1/2}\).
The proper canonical line therefore has \(T=-i\theta/\pi_b\), and exact projection gives
\[
                                C=\pi_bV,\qquad FC=\pi_bR .
 \tag{40.47}
\]
It retains every original first and has index \(2^{n/b}\).

For fixed \(b,m\) this is a constant-probability actual-law control. The completely independent Gaussian factors may instead be sampled locally until their named ordered pairs occur, costing expected \(O(bq_G^4/m^2)\) local trials. That is an altered conditioned procedure, not the original unconditioned law. Its cap certificate is the exact displayed pair, not an inherited tail bound.

All scalar factor probabilities can also be approximated and sampled classically in polynomial numerical \(q_G\) time. The target residue is writable directly, and the family already has an elementary first-shell description. Thus the example proves neither a quantum advantage nor a universally passing calibration. It illustrates what a source-acquired phase structure and an independently justified cap pattern can accomplish.

## 14. The proved boundary

**Theorem 2 (bounded calibrated unary processing).**
On an arbitrary weighted unary input, the compact compiler and single-output construction provide a bounded actual candidate reader with omission at most \(\beta\), uniformly for every fixed original first and every accepted frame. A correctly passed properness calibration yields a conditional actual-pair retention probability at least \(1-1/\kappa\). The coherent filter preserves that conditioned law with the stated query, clock and approximation costs. A sequence obeying the original-index budget has bounded length and polynomial original height, and retains a fixed first with the declared overall confidence.

The algorithm may halt at the original input because calibration does not pass. It may halt at a proper ideal without producing a word. The measured generator terminal or the finite-wrap terminal gives exact original-word recovery only on its explicitly checked and probabilistically retained branch. No universal passing rate, universally acquired terminal, or unconditional exact-SVP conclusion follows.

The two central missing quantitative claims are now distinct: an actual phase/reader family must supply useful proper mass at an admissible cap; and an eventual retained source must pass a complete original-word terminal. Compact coordinates, a unique canonical prefix and coherent amplification do not establish either claim by themselves.

## 15. Sources and attribution

The compact original-input acquisition is developed in [Chapter 39](COMPACT_CYCLIC_FRAMES_FOR_MARKED_LATTICES.md); canonical computation, coherent compilation and independent-vector preparation are respectively [Chapter 31](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md), [Chapter 32](COHERENT_EQUATION_ACQUISITION_AND_FINITE_ORIGINAL_WORD_READOUT.md) and [Chapter 35](MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md). The finite carry operation and weighted quantile are developed in [Chapters 36](FOURIER_CARRY_SAMPLING_AND_EQUATIONS_ON_AN_ORIGINAL_MINIMUM.md) and [38](WEIGHTED_FOURIER_PAIRS_AND_ORIGINAL_READOUT.md), with the actual general quotient proof [Finite abelian Fourier carries and paired ideals](../../research-audits/global-unconditional-audit-2026-12-06/FINITE_ABELIAN_FOURIER_CARRIES_AND_PAIRED_IDEALS.md).

The single-output graph was independently derived in the frozen source *Programmed primary images and uncancelled Fourier affine graphs*, SHA-256 f3c59e076446a1924b7cb7c2c5708037ac5db818bf443280774a94d60655b0dd. The calibration, coherent filter and bounded chain were developed in *Calibrated properness filters and original first retention*, SHA-256 d0d4bea3162327d90c74faed99bc89d2d8662cbedcc44fed7832afeb79f62e79. Their operative arguments are proved in full above; these identifiers give provenance, not inaccessible missing proofs.

The finite phase-bank source is 069904daf9fb996114b8a9e4afa0bbba09254c0311c62d6781ac760bf146485f; the unitary cofactor bound is 8779e842fa636d5b6c9f9654eb15051612e552313d4356cda804b1422707765a, with the completeness-confidence clarification frozen separately at 390842218db3d60967c78e6bb98de037fd8adbb648f95d8fe96931bea40fd9a7. The randomized simultaneous phase bank was supplied by the parent derivation. The finite-wrap division reader was sharpened in independent review and frozen at 7500cd31c844171adfbcb24ec3f2a270db4f8054e278c0e6ef4b65d2dcbfe0b2. The fine-accuracy comparison is the analytically reviewed source 4dbcd2a38b05363f049ad827e2109460724ace899dfa36f0673edf2ce817a1d4; its operative algebra appears in Section 8. The selected-phase control ace1c42829a31100972382a2c8eecd2fcfe54516b06448b5b073c83690b23e12 uses the published [Gaussian carry-seam proof](../../research-audits/global-unconditional-audit-2026-12-06/PROPER_FOURIER_PAIR_CAPTURE_FROM_A_GAUSSIAN_CARRY_SEAM.md), frozen corrected source 8e7470656957366f09a15da4e94c6cc320e05eff0c946e94f35c1cfe656ab3f2.

The finite-wrap reader's corresponding completeness-confidence clarification is frozen at 61d0afda9a0d3cb1bb84b53f7a4619c73c77fd4373c4876b752e5bd977055ecf. Section 12 includes that qualification explicitly.

No mathematical programs, numerical experiments, tests, builds, repository edits or Git mutations were used in this derivation.
