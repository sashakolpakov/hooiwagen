# Erasing overlapping representations of a physical tower word

When a word has many additive representations, a sampler can keep the entire representation while it runs. A circuit controlled by the **output word** can erase these records even if their number is exponential. The circuit needs a way to generate a reference representation of that word. Balanced integer rounding gives such a circuit, including when both child energies are capped. The probability analysis charges the actual conditional entropy of the splits on the visited path.

## From a state on histories to a state on physical words

Let \(A\) be a nonempty verifiable set of physical words with unknown size \(N\le M\). A proposal generates positive amplitudes \(\sqrt{Q(f,h)}\) on distinct canonical word–history pairs. Its mass on these pairs can be less than one. Rejected proposals have a separate flag. For each known \(f\in A\) suppose a controlled circuit \(U_f\) prepares amplitudes \(\sqrt{R_f(h)}\), with \(\sum_h R_f(h)=1\). Require coherent evaluation of \(Q(f,h)\) and \(R_f(h)\) at a single record and a resource cap for both circuits on every attempted input. The proposal can implement \(Q\) as a product of its step probabilities. Include every random choice that affects the proposal, or fix it before preparation. Clean ancillary registers are required in both preparations.

Use natural logarithms and put
\[
 D=\mathbb E_{f\sim{\rm Unif}(A),\,h\sim R_f}
              \log\frac{R_f(h)}{NQ(f,h)} .
\]
If \(D\le D_0\), the original proposal hits \(A\) with probability at least \(e^{-D_0}\). This follows by Jensen applied to \(NQ/R_f\) under the reference law. The inequality remains true if some proposal mass on true words has \(R_f(h)=0\).

For preparation of the **pure uniform physical state** take \(0<\epsilon\le1/4\). Set \(t=2^{-\lceil(D_0+1)/(\epsilon\log 2)\rceil}\). The construction also accepts any \(0<t\le1\) with the directly proved tail bound
\[
  \Pr_{f,h}\!\left[\frac{NQ(f,h)}{R_f(h)}<t\right]\le\epsilon.       \tag{1}
\]
To obtain (1) from \(D_0\), write \(L=NQ/R_f\). We have \(\mathbb E L\le1\), hence \(\mathbb E(\log L)_+\le1\) and \(\mathbb E(-\log L)_+\le D_0+1\). Markov's inequality gives (1). This elementary smoothing step is related to the substate theorem. The amplitude adjustment below uses coherent rejection sampling. [Jain, Radhakrishnan and Sen](https://arxiv.org/abs/quant-ph/0506210) · [Ozols, Roetteler and Roland](https://arxiv.org/abs/1103.2774)

Verify \(f\in A\). At a record with positive \(Q,R_f\), attenuate its amplitude by \(\min(1,\sqrt{cR_f(h)/Q(f,h)})\), and reject records with zero reference weight. The pass probability is \(Z(c)=\sum_{f\in A,h}\min(Q(f,h),cR_f(h))\). For \(c\le t/N\), at least \(1-\epsilon\) of the reference law attains the cap, so \(Z(c)\ge(1-\epsilon)Nc\).

Calibrate \(c\) before erasing histories. In increasing order try dyadics starting at \(2^{-\lceil\log_2(2M/t)\rceil}\) and ending at one. Estimate each \(Z(c)\) within \(t/32\), using the first estimate at least \(t/4\). The largest dyadic \(c_*\le t/N\) has \(Z(c_*)\ge3t/8\). On simultaneous accuracy the chosen cap therefore satisfies \(c\le c_*\) and \(Z(c)\ge7t/32\). With \(J=O(1+\log M+\log(1/t))\) dyadics, \(O(t^{-2}\log(J/\eta))\) trials apiece give simultaneous confidence \(1-\eta\). Keep the chosen cap as a classical parameter. Reprepare and herald the clipped state.

Write \(a(f,h)=\min(1,Q(f,h)/(cR_f(h)))\) on reference support. The squared overlap with
\[
   |\Psi\rangle=\frac{1}{\sqrt N}\sum_{f\in A}|f\rangle U_f|0\rangle
\]
is \((\mathbb E\sqrt a)^2/\mathbb E a\ge\mathbb E a=Z(c)/(Nc)\ge1-\epsilon\). Apply \(U_f^\dagger\) controlled by \(f\), and **herald history zero**. This projection fixes the ideal state after the inverse. Its success probability conditional on the first herald is at least \(1-\epsilon\), and the normalized physical output has squared fidelity at least \(1-\epsilon\). Its ideal state is pure for each recorded cap. This calculation uses no sum over all histories of a specified word in the implementation.

The trial cost includes generating failed proposals and calibrating the cap. Polylogarithmic \(D_0\) and quasipolynomial local costs give quasipolynomial preparation at fixed infidelity. To realize the arithmetic approximately, require uniformly evaluable log probabilities on positive support, controlled detection of zero terms, and charge all bit lengths. Clip rotations using log ratios and truncate negligible amplitudes. A uniform Euclidean error \(o(t\sqrt\epsilon)\) per assembled trial suffices after heralding. Budget the Bernoulli estimates and numerical errors together within \(t/32\). The prepared state for a calibrated cap then has infidelity \(O(\epsilon)\). An empty threshold requires its own decision or a charged optimization schedule.

## The entropy of a split on the actual path

At a node with a known additive syndrome target, represent the current word as \(w=u+v\). The two key readings can be written \(r=\sigma(u)=\sigma(w)-\sigma(v)\). In the proposal, choose a tag \(a\) from a computable law \(\tau\), then flip a fair coin and prepare one entire physical side with weights \(e^{P_a(r)}\) on the left or \(e^{-P_a(r)}\) on the right. Use that side's unjoined normalizer \(Z_{L,a}\) or \(Z_{R,a}\). Compute the other target by subtraction and recurse only there. At a terminal node use uniform unranking in its named fiber of cardinality \(N_b\), or return failure when empty. Check the original query on the reconstructed word. Additional deterministic verification of chosen splits may be included. Price every tag and ordinary physical side preparation, including infeasible branches.

Here is the reference circuit controlled by \(f\). At the current known word \(w\), sample a legal ordered split \(z=(u,v)\) with a computable law \(K(\cdot\mid w)\). Draw \(a\) from \(\kappa(\cdot\mid z,w)\) supported on tags admitting both halves, flip a fair coin, and retain the same fields as the proposal. The other word becomes the next \(w\). For a given \(w\), orientation and revealed half determine both members of \(z\). All computed residuals and the terminal forced word are reconstructible from the root word and this history. This permits clean reversible preparations. A shared random multiplier may be drawn once with the same law in both circuits. Selection rules before each split may depend on the preceding history and the input.

The exact joint excess is
\[
D=-\log N+\mathbb E\left[\log N_b+
\sum_{\text{visited }v}
\left\{\tfrac12\log (Z_{L,a}Z_{R,a})
       +\log K(z\mid w)+\log\frac{\kappa(a\mid z,w)}{\tau(a)}
\right\}\right].                                                     \tag{2}
\]
Expectation is over uniform target words and their reference histories. Indeed the fair-coin factors cancel in each probability ratio. Conditional on \(z,a\) the two reciprocal log weights cancel upon averaging that coin. With the continuation word forced, the terminal proposal contributes \(+\log N_b\). Add the log ratios along the path. In expectation \(\log K\) is minus the split's conditional entropy. The same expression is an upper bound whenever the product of the two unnormalized weights on each allowed split is at least one.

For a cyclic prime window, draw a uniform shift in \(\mathbb F_p\) in the proposal. In the reference choose a uniform position in the prescribed interval of length \(\ell\), then subtract the multiplied true reading to obtain the shift. The last log ratio is exactly \(\log(p/\ell)\). This handles exponentially narrow shifts after the output is available for erasure. The two unjoined normalizers in (2) are evaluated **with** that same shift, and the proposal still needs to prepare the narrowed sides. The interval density has been paid once per sampled tag. [Shared prime windows on balanced representations](NESTED_SHARED_WINDOW_COVERAGE.md)

## A reference circuit with an unconditional entropy bound

In the ordinary physical coefficient metric \(q(w)=\sum_i w_i^2\), start from an integer cap \(b_0=B\). At each predetermined depth with \(b_j\ge16\), use
\[
                     b_{j+1}=\lfloor b_j/2+\sqrt{b_j}\rfloor .
\]
Stop at the first cap below 16. The depth \(d\) is \(O(\log(B+1))\). Given \(w\), use uniform balanced splits \(u_i\in\{\lfloor w_i/2\rfloor,\lceil w_i/2\rceil\}\), \(v=w-u\), restricted to \(q(u),q(v)\le b_{j+1}\). With \(\nu(w)\) odd coefficients, there are \(2^{\nu(w)}\) unrestricted ordered splits. Their common mean child energy is \((q(w)+\nu(w))/4\le b_j/2\). The deviations of the two energies are opposite. In the uniform independent rounding the variance of either energy is \(\sum_{i:w_i\ {\rm odd}} w_i^2/4\le b_j/4\). Chebyshev gives probability at least \(3/4\) for both caps, using integrality for the floor. Thus
\[
             H(K(\cdot\mid w))\ \ge\ \nu(w)\log2+\log(3/4).           \tag{3}
\]
A coordinate dynamic program on the two energies counts and uniformly unranks the admissible splits in \({\rm poly}(n,B)\) time. A reversible sequential conditional preparation gives their positive amplitudes with the same precision convention as above. Terminal fibers are decidable by listing all integer words through the constant cap, in \(n^{O(1)}{\rm poly}(\log p)\) time. The \({\rm poly}(n,B)\) cost applies to numerical coefficient budgets, such as the native \(B=O(n)\).

For fixed \(f\), let \(w_j\) be the residual word at depth \(j\) of the reference. For each coordinate and any balanced split, a fair orientation preserves half of its preceding conditional mean. Also \(w_{j,i}\) is always one of the two rounded values of \(f_i/2^j\), by induction on nested integer rounding. Consequently
\[
           \mathbb E[\nu(w_j)\mid f]
                =2^{-j}\sum_i {\rm dist}(f_i,2^{j+1}\mathbb Z).
\]
Neither coordinate independence after screening nor uniformity of the screened splits is needed for this identity. The depth schedule is deterministic and the orientation remains fair after the tag is chosen. For a ternary word with support \(s\), (3) therefore pays a total conditional entropy of at least
\[
                 2s(1-2^{-d})\log 2+d\log(3/4).                       \tag{4}
\]
For general words use the preceding distance sum in (3). This counts only choices on the path visited by the preparation. It applies even when a representation off that path would have a large number of additional refinements.

Equations (2)–(4) provide a sufficient test for a pure shell state with overlapping representations, unknown shell cardinality and no marginal-history oracle. They provide the split entropy and the cost of the planted shift unconditionally. For a uniform complexity theorem one must still acquire and prepare actual physical side distributions for which the remaining normalizer excess is polylogarithmic, or price a preserving cut when it is large. [Physical tower with unique child decomposition](PHYSICAL_CHILD_TOWER_PREPARATION.md) · [How many initial anchors an enlarged opposite cap supplies](BALANCED_ANCHOR_NEIGHBORHOODS.md)
