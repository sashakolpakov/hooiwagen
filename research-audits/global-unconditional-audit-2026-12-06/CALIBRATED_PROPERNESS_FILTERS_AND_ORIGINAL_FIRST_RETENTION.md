# Calibrated properness filters and original first retention

Alexander Kolpakov — Advent 2026

Analytical note, 11 December 2026.

This note gives an executable conditional progress test for an actual Fourier graph reader. It does not guarantee that the test passes on an arbitrary source. Its new point is that recognizable properness can be calibrated against a *tunable omission bound*. The primary variant retains the phase parameter and uses one Fourier output; the two-output paired variant is also recorded. On a passing source, a coherent properness filter has a proved conditional original-first retention ratio. No probability of drawing a named first is assumed.

The statement is unary. A fixed-rank compiler may expose a unary prefix, but this note does not silently extend the graph argument to a higher-rank prefix with a vertical kernel.

## 1. Actual input and the tunable pair

Let \(K=\mathbb Q(\zeta_{2n})\), \(n\ge4\) dyadic, \(R=\mathbb Z[\zeta]\), and use the coefficient metric \(q_0\). Let \(\mathfrak A\) be a written integral ideal satisfying
\[
 \mathfrak A+\overline{\mathfrak A}=R,\qquad
 q=N\mathfrak A,\qquad V=\mathfrak A^{-1},\qquad Q=q^{1/n}.
 \tag{1}
\]
The actual original source \(I\) comes with a written marked isomorphism \(\mathcal F:V\longrightarrow I\). Retain its exact pulled-back original metric \(q_I(\mathcal Fz)\), which need not equal \(q_0(z)\). A rational cap \(U>0\) is supplied with the guarantee that every original first, transported to \(V\), satisfies \(q_0(x)\le U\). We require \(U<1/4\).

Use the source-computable finite-abelian carry phase and the **actual zero-offset** law. Choose \(a_0\in\mathfrak A\) with \(a_0\equiv1\bmod\overline{\mathfrak A}\). For a uniform retained parameter \(b\in H=V/R\), choose its written lift and put
\[
 \gamma=\bar a_0\widetilde b\in
       W=\overline{\mathfrak A}\mathfrak A^{-1}.
\]
One plus-sign Fourier output has a lift \(d\in R\) modulo \(\overline{\mathfrak A}\). Define
\[
                 a=\overline{d-\gamma}\in\overline V.
\]
Indeed \(R+W=V\). Changing either lift changes \(a\) by an element of \(\mathfrak A\).

For each fixed protected \(x\), the rotation readings are
\(\langle\zeta^jx,d-\gamma\rangle\bmod\mathbb Z\). Their centered tag is exactly \(y_a(x)=[ax]_R\), so
\[
 y_a(x)\in V\overline V,\qquad y_a(x)-ax\in R.
 \tag{2}
\]
These statements use the actual perfect pairing, not an independent-coordinate or dephased replacement law.

Choose a rational \(0<\beta<1/8\), and put
\[
 B_\beta=\frac{64n^3U}{\beta^2},\qquad
 \rho=\frac{\beta^2}{64n^3},\qquad E=2U.
 \tag{3}
\]
For one output the telescoping characteristic estimate is
\(1-\operatorname{Re}\mathbb E e^{2\pi ihZ_j}\le2h\|x\|_1\).
Averaging \(1\le h\le\lceil1/t\rceil\) gives
\(\Pr[|[Z_j]_{\mathbb R/\mathbb Z}|\ge t\mid b]\le4\|x\|_1/t\).
Integrate the capped squares and sum over the coordinates, exactly as in the vector-quantile proof. Uniformly in the fixed carry parameter,
\[
 \Pr\bigl[q_0(y_a(x))>B_\beta\mid b\bigr]
 \le \frac{8n\|x\|_1}{\sqrt{B_\beta}}
 \le\beta.
 \tag{4}
\]
The second inequality uses \(\|x\|_1\le\sqrt{nU}\). No independence of the \(n\) tag coordinates is used.

Because (4) is pointwise in \(b\), the same conclusions hold for a supplied input-dependent probability law on \(b\), provided its actual preparation and normalization are charged. Uniform \(b\) requires no such additional supplier. Conditioning on selected output labels is a different operation and does not inherit (4) for free.

Construct the actual rank-two module
\[
 \mathcal G_a=\{(z,w)\in K^2:z\in V,\ w-az\in R\},\qquad
 q_\rho(z,w)=q_0(z)+\rho q_0(w).
 \tag{5}
\]
The map \((z,r)\mapsto(z,az+r)\) is a determinant-one shear from \(V\oplus R\). Thus its unweighted length covolume is \(q^{-1}\); its squared normalized determinant in the weighted metric is \(\sqrt\rho/Q\). The second-coordinate ambient ideal is \(V\overline V\), not necessarily \(V\). The module is unchanged by \(a\mapsto a+\mathfrak A\). We require the exact gate
\[
 E<\frac{\sqrt\rho}{Q}
 \quad\Longleftrightarrow\quad
 \beta>16n^{3/2}QU.
 \tag{6}
\]
It is checked without numerical root comparisons by
\[
                         q^2(4UB_\beta)^n<1.
 \tag{7}
\]

## 2. A reader that keeps the horizontal graph

Compute the complete canonical prefix through the **squared** cutoff \(E\). Gate (6) makes it proper, hence of native rank at most one. If it is zero or vertical, declare an invalid candidate. Otherwise write its field line as \(K(1,T)\), allowing \(T=0\), and compute exactly
\[
 C_T=\{z\in V:(T-a)z\in R\}.
 \tag{8}
\]
This is a full fractional ideal contained in \(V\). Its original metric is the unchanged original metric restricted to it.

Keeping \(T=0\) is essential for the following omission statement. On the event in (4) complementary to its tail, the nonzero pair \((x,y_a(x))\) has \(q_\rho\)-norm at most \(E\). The complete prefix contains it. Its first coordinate is nonzero, so the prefix is a graph and
\[
                              x\in C_T.
 \tag{9}
\]
The second coordinate may be zero. No nonzero-tag collision estimate is needed.

Define invalid-candidate outcomes to omit every protected word. For every fixed protected \(x\), the **ideal exact** reader therefore satisfies
\[
                         \Pr[x\notin C_T]\le\beta.
 \tag{10}
\]
This is a separate statement for each fixed word; it is not simultaneous containment of the whole shell. It also bounds the expected omitted fraction of any fixed probability measure on protected words.

For this shear reader \(C_T=V\) exactly when \(T-a\in\mathfrak A\). There is no extra condition \(TV\subseteq V\); imposing one would discard valid captured pairs.

The earlier two-output variant fits the same proof. Use \(c=\overline{d_1-d_0}\in R\bmod\mathfrak A\), the module \(\mathcal L_c\subset V^2\), and the projection
\(C_T=\{z\in V:Tz\in V,(T-c)z\in R\}\).
Its vector-tail constant is \(16n\|x\|_1/\sqrt B\), so replace \(64\) in (3) by \(256\), and \(16\) in (6) by \(32\). Its two outputs must remain independent conditional on the same \(b\). All calibration and filtering conclusions below are otherwise identical.

Let \(P\) be any exact computable predicate on a graph candidate. In particular it may require \(C_T\subsetneq V\) and an additional index bound. Put
\[
 \pi=\Pr[P],\qquad p_x=\Pr[P\text{ and }x\in C_T].
\]
Then, without independence,
\[
 p_x\ge\pi-\beta,\qquad
 \Pr[x\in C_T\mid P]\ge1-\frac{\beta}{\pi}\quad(\pi>0).
 \tag{11}
\]
All probabilities refer to the original carry law and the exact canonical reader. The inequality remains valid for a complicated predicate: only its actual mass changes.

## 3. Measuring a sufficient rate

Fix an integer \(\kappa\ge2\), with \((\kappa+1)\beta<1\). The goal is to certify \(\pi\ge\kappa\beta\). All parameters here are rational or integer input data.

Run independent bounded implementations of the actual preparation and candidate test, making the resulting Bernoulli probability differ from \(\pi\) by at most \(\beta/16\). For
\[
 N_{\rm cal}\ge
       8\beta^{-2}\log(2/\delta_{\rm cal})
 \tag{12}
\]
trials, Hoeffding's inequality gives empirical error at most \(\beta/4\), except with probability \(\delta_{\rm cal}\). Indeed \(2\exp(-2N_{\rm cal}(\beta/4)^2)\le\delta_{\rm cal}\). Including the implementation bias gives an error smaller than \(\beta/2\).

Accept the calibration only if
\[
                    \widehat\pi\ge(\kappa+1/2)\beta.
 \tag{13}
\]
Except on the stated calibration error, acceptance implies \(\pi\ge\kappa\beta\). Conversely, if \(\pi\ge(\kappa+1)\beta\), the calibration accepts except on that error. A rejected calibration is reported as *no progress certificate at these parameters*. It is not evidence that the source has no first or that no other phase family can pass.

On a correctly accepted calibration, equation (11) gives
\[
                    \Pr[x\in C_T\mid P]\ge1-\kappa^{-1}
 \tag{14}
\]
for every fixed protected original first.

The empirical calibration is a confidence statement with a declared failure allowance, not a deterministic algebraic certificate of a quantum probability. The cost includes all \(N_{\rm cal}\) trials, successful or not.

## 4. The actual coherent filter

Let \(\mathcal U\) prepare the uniform parameter and its Fourier output, retaining all registers. Compute \(a\), the canonical prefix, (8), and \(P\) reversibly. In the exact ideal implementation this produces
\[
 |\Psi\rangle=\sum_\omega a_\omega
       |\omega,C_\omega,P(\omega)\rangle,\qquad
 \sum_{\omega:P(\omega)=1}|a_\omega|^2=\pi.
 \tag{15}
\]
Here \(\omega\) includes the parameter and the output label. No word register has been initialized at an unknown minimum. The properness flag is an exact ideal-index comparison, not a test for first containment.

Canonical-prefix computation has bounded correct-output or recognized-failure algorithms. Its canonical submodule can be encoded uniquely by normalized exact HNF data. The developed compute-copy-uncompute construction, with amplified failure before uncomputation, supplies an arbitrarily accurate clean oracle for this encoding. This copies computational-basis data; it does not clone an unknown amplitude state. Choose the per-use operator error inversely proportional to the total number of uses. Its logarithmic precision and bounded retries are charged.

All purely algebraic candidate operations are reversible polynomial-bit computations. On malformed or inadmissible encodings return an invalid flag. Every measured output can be checked directly as a proper actual subideal, even if a small circuit-error component does not correspond to the intended prefix. Such errors affect retention probability and are included below; they do not authorize an invalid lattice output.

Put \(\pi_0=\kappa\beta\), and choose a power of two
\[
                         L\ge2/\sqrt{\pi_0}
\]
within a factor of two of that lower bound. A trial uses, with equal probabilities, either no Grover iteration or a uniformly chosen \(j\in\{0,\ldots,L-1\}\) iterations of the usual two reflections: the reflection about \(|\Psi\rangle\), implemented with \(\mathcal U\) and its inverse, and the sign flip on \(P=1\).

This has success probability at least \(1/8\) whenever \(\pi\ge\pi_0\). If \(\pi\ge1/4\), the no-iteration half alone gives \(1/8\). Otherwise write \(\sin^2\theta=\pi\). The mean success in the uniform-iteration half is
\[
 \frac1L\sum_{j<L}\sin^2((2j+1)\theta)
 =\frac12-\frac{\sin(4L\theta)}{4L\sin(2\theta)}
 \ge\frac12-\frac1{4L\sqrt{3\pi_0}}>\frac14.
 \tag{16}
\]
No phase-estimation gap or unproved fast forwarding is used.

For every chosen iteration count, the component in the good subspace is a scalar multiple of the original good component. Conditional on success, the candidate distribution is therefore **exactly** the distribution in (15) conditioned on \(P\). Randomizing the iteration count does not alter it. Equation (14) consequently survives this coherent amplification.

Repeating this trial \(O(\log(1/\delta_{\rm stop}))\) times gives bounded recognized exhaustion at most \(\delta_{\rm stop}\). Choosing uniform gate/oracle errors to make the complete bounded experiment differ in total variation by at most \(\delta_{\rm out}\) changes any retained-first probability by at most \(\delta_{\rm out}\). The cost after calibration is
\[
 O\!\left((\kappa\beta)^{-1/2}
           \log(1/\delta_{\rm stop})\right)
\]
uses of the clean preparation/reader, with the corresponding logarithmic accuracy overhead.

The classical label wrapper could instead repeat measured trials until \(P\), at cost \(O(\pi^{-1})\). It still calls the quantum canonical reader unless a separate classical implementation is available. Amplification gives the familiar square-root improvement in this filtering stage; by itself it is not a complexity-class separation. The calibration cost (12) is stated explicitly and may dominate.

## 5. What the compact compiler pays

For a unary input, Chapter 39 retains the entire source. Let \(D_{\rm fr}\) be its integer frame scale and \(0<\varepsilon\le1/4\) its relative error. The actual index satisfies
\[
 (1-\varepsilon)D_{\rm fr}\le Q
                  \le(1+\varepsilon)D_{\rm fr}.
\]
Minkowski's bound on the original unary lattice and the lower physical comparison supply the rational cap
\[
 U=\frac{n}{(1-\varepsilon)^2D_{\rm fr}^2}
       \le\frac{25n}{9Q^2}<\frac{3n}{Q^2}.
 \tag{17}
\]
This holds for every accepted frame and every original first, not just for one favorable randomized frame.

The unary cyclic quotient has one split prime ideal above each rational prime divisor and odd index; hence its integral inverse ideal satisfies (1). The compiler gives \(Q=n^{O(1)}\), bounded above and below by its declared large polynomial frame scale, independently of the original numerical height.

The smallest negative power of two \(\beta<1/8\) that passes (7), when one exists, lies within a factor two of \(16n^{3/2}QU\), apart from a harmless endpoint choice. By (17), a constant-factor choice of order \(n^{5/2}/Q\) suffices. Its inverse is polynomial in \(n\) for these compact frames. The exact power test (7) determines it using polynomially many binary comparisons; no scan over \(q\) labels occurs.

Thus calibration, coherent filtering, every rejected branch and fixed-native-rank canonical work have cost
\[
                  2^{O(\log^2(2n))}\operatorname{poly}(\beta_{\rm in})
 \tag{18}
\]
when \(\kappa\) and the inverse confidence budgets are polynomial in \(n\). Here \(\beta_{\rm in}\) is the original written input length, distinct from the tail parameter \(\beta\). Numerical inverse probabilities, not just their binary encodings, have been charged.

This cost statement does not assert that \(\pi\ge\kappa\beta\). Nor does making a compiler taller automatically improve that measured ratio: it changes the actual law and candidate reader. The original zero-offset neutrality bounds remain applicable in their stated regimes.

For comparison, the previously proved two-output Gaussian-seam event has lower bound of order \(Q^{-4b}\) at packet degree \(b\) and large Gaussian scale \(Q\). In that construction the feasible tail parameter has a floor of order \(n^{5/2}/Q\). That particular lower bound alone therefore cannot certify (13) for the two-output variant. This comparison is not an upper bound on its actual properness rate, and it makes no assertion about the different single-output law or a separately analyzed selected-phase reader.

## 6. A bounded original-index progress chain

Let \(I_0\) be the original unary lattice, \(G_0\) its original ordinary Gram, and \(U_0\) the squared norm of an acquired incumbent. Keep every later ideal in original coordinates and include in \(P\) the exact budget
\[
                  [I_0:C]^2\det G_0\le U_0^n.
 \tag{19}
\]
Here \(C\) denotes the candidate transported from its current \(V\)-chart back into the original source coordinates.
Every subideal containing an original first satisfies (19). Indeed \(Rx\subseteq C\subseteq I_0\), and the Gram of the \(n\) rotations of \(x\) has determinant at most \(q(x)^n\) by Hadamard. This proves the budget without knowing \(x\).

Each accepted proper cut has integer index at least two. Consequently every branch has at most
\[
 T_0=\left\lfloor
       \frac n2\log_2\!\left(\frac{U_0}{g(I_0)}\right)
       \right\rfloor,\qquad g(I_0)=(\det G_0)^{1/n},
 \tag{20}
\]
proper cuts. The developed independent-vector incumbent has
\(U_0\le(2000n)^2\mu(I_0)\), and Minkowski gives
\(\mu(I_0)\le n g(I_0)\). Hence \(T_0=O(n\log(2n))\).
One can use an integer upper bound computed by the rational test (19) instead of evaluating the logarithm exactly.

For example, choose \(\kappa=16(T_0+1)\), and assign calibration, bounded-filter-exhaustion and output-error budgets each at most \(1/[16(T_0+1)]\) per stage. Recompile the actual current source and recalibrate its rate. On any recognized recompilation or preprocessing failure, halt and return the current ideal; such a halt adds no first-loss event. On passing stages, (14) and a union bound preserve a fixed original first through the whole bounded chain with probability at least \(3/4\). On a correctly rejected calibration, halt and return the current candidate rather than inventing a progress step.

The current original metric is always inherited from \(G_0\). An accepted HNF sublattice of index within (19) has original-coordinate height polynomial in the original bits and \(\log[I_0:C]\). Recompute its Gram from \(G_0\) and that HNF. This prevents repeated source transformations from taking a power of the previous input height. Oversized-index candidates are rejected before recursion. The stage count and all such rejections are charged.

This is a bounded sequence of *certified-rate progress steps*, with a high-probability retained first. It can stop immediately without improvement. Its stopping point is not asserted to reveal a shortest word.

## 7. Primitive firsts and a measured terminal

If a fixed original first \(x\) generates the current ideal, \(I=Rx\), every proper \(R\)-subideal omits it. Therefore its properness probability necessarily satisfies
\[
                              \pi\le\beta.
 \tag{21}
\]
Except on its declared estimation error, calibration (13) must reject. No universal theorem that this particular properness test always passes is possible, even on elementary sources. This observation does not rule out another phase, a non-ideal operation, or direct word recovery.

There is an elementary input-checkable terminal on a useful subclass. Suppose an actually acquired word \(u\) satisfies \(I=Ru\), as checked by HNF. In that chart the original metric is
\[
 q(uz)=q_\tau(z),\qquad \tau=\alpha u\bar u>0.
\]
Compute \(M=q_\tau(1)=\operatorname{av}(\tau)\), and a certified rational lower bound \(l>0\) for all real conjugates of \(\tau\). Every original first has
\[
                           q_0(z)\le M/l.
 \tag{22}
\]
If \(\lceil M/l\rceil=O(\log n)\), enumerate this actual coefficient ball in
\((2n+1)^{O(\lceil M/l\rceil)}\) trials, evaluate the original metric exactly, and return all minimum words. The enumeration is complete because an integer coefficient vector of squared norm at most \(K\) has coefficient \(\ell^1\)-norm at most \(K\). It can be encoded by at most \(K\) signed unit steps.

If the stronger exact inequality \(2\min_\sigma\tau_\sigma>M\) holds, every nonroot coefficient word has norm strictly greater than \(M\), so the first shell is precisely the root orbit of \(u\). Equality is handled by the finite enumeration, not discarded.

Both generator equality and the spectral/trace bound are measured from the actual source. Candidate generators may be taken from an existing paid word bank. This supplies no guarantee that such a generator or a small ratio is acquired whenever some unknown first is primitive. In particular a principal first at the end of (20) does not automatically solve an arbitrary weighted-unit minimization problem.

## 8. Operative sources and exact boundary

The actual carry law and paired ideal are from [finite-abelian carries](FINITE_ABELIAN_FOURIER_CARRIES_AND_PAIRED_IDEALS.md), reviewed private source SHA256 201fa85469dd42a2ced560c80b5185f3300da39ac37369a82fe48feeb8a913c6. The direct tail and balanced metric are from [weighted paired quantiles](WEIGHTED_PAIRED_FOURIER_QUANTILES.md), reviewed source SHA256 453606f9912f29fe8355c5d076457beea5426a190b288390c1d36525ba30d4bb. The compact acquisition is [Chapter 39](../../manuscript/advent-2026-working/COMPACT_CYCLIC_FRAMES_FOR_MARKED_LATTICES.md), reviewed private source SHA256 75ccf7449017e752c6128e8872757a1ad4cb044d9b68e1858b3e43aa8ae35464. The clean canonical-output and finite-reader interfaces are the developed Chapter 32 contracts.

The single-output shear law and its improvement of the vector-tail constant are from Section 4 of [the companion single-output derivation](SINGLE_OUTPUT_FOURIER_GRAPHS_AND_PROGRAMMED_PRIMARY_IMAGES.md), SHA256 f3c59e076446a1924b7cb7c2c5708037ac5db818bf443280774a94d60655b0dd; that operative section was independently checked here. Its Section 7 independently records the same calibration inequality. The concrete development here is the horizontal-inclusive omission contract, an explicit confidence-controlled properness-rate test, a coherent filter preserving the proven conditional retention law, and an original-height-safe bounded chain. No passing rate on all inputs, initial minimum amplitude, unrestricted Fourier optimizer, or unconditional exact-SVP conclusion is inferred.

No mathematical program, numerical experiment, test, build or repository edit was used.
