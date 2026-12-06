# Moving a sampled prime window through a coined join

Consider a translation-invariant finite-group walk with score group \(G\), a finite coin, and a normalized state \(\psi\). A translation-invariant segment \(U\) is specified by its small Fourier matrices \(U(h)\) for \(h\in\widehat G\). In particular these are available for the two-arm coined packet. Let \(\ell:G\to\mathbb Z/Q\) be a scalar reading, including any chosen modular multiplier. A unit-step interval \(I\subset\mathbb Z/Q\) has length \(L>0\). An invertible AP step is handled by a change of reading. Write \(P_s=\mathbf1_{\ell(x)\in I+s}\) for its score projector. [Coined packet and exact Fourier products](COINED_HALF_PACKET_JOIN.md)

## A shift drawn from the actual state

Introduce the isometry \(V_I=L^{-1/2}\sum_s P_s\otimes |s\rangle\). On input score \(x\), prepare uniform \(u\in I\), compute \(s=\ell(x)-u\), and erase \(u\) using \(x,s\). This gives an explicit normalized shift register. Measuring it produces a size-biased context: its probability is \(\|P_s\psi\|^2/L\), with conditional state \(P_s\psi/\|P_s\psi\|\). The circuit works at arbitrary interval density \(L/Q\) and requires no successful projection of a uniformly chosen external shift.

For a proposed drift \(c\in\mathbb Z/Q\), compare the two states
\[
 \Xi=(U\otimes I_{\rm reg})V_I\psi,\qquad \Phi_c=V_{I+c}U\psi,\qquad
 \delta(c)=\|\Xi-\Phi_c\|.
\]
Their squared distance is \(L^{-1}\sum_s\|(U P_s-P_{s+c} U)\psi\|^2\). The second state always has \(\ell(x)-s\in I+c\). Consequently the first state satisfies both the initial window at its original checkpoint and the translated final window with probability at least \(1-\delta(c)^2\). For any eligible final event \(E\) commuting with the score projectors, let \(P\) be its probability on the unmarked \(U\psi\). The joint probability of \(E\) and the translated check in the actual run is at least \((\sqrt P-\delta(c))_+^2\), by the reverse triangle inequality for the event projector. A final public observation of the shift can thus provide a genuine intermediate window on successful physical paths.

The defect has an input price uniform in \(L/Q\). Use the Fourier convention \(\hat\psi(h)=\sum_x\chi_h(x)\psi(x)\), with normalized character averages. Put \(D_I(k)=\sum_{u\in I}\overline{\chi_k(u)}\), \(\gamma(k)=|D_I(k)|^2/(QL)\), and \(a_k=\ell^*k\). Parseval in the shift and in the score gives the nonnegative expression
\[
 \delta(c)^2
  =\mathbb E_{k\sim\gamma,\,h\ {\rm uniform}}
       \left\|\left[\overline{\chi_k(c)}\, U(h+a_k)-U(h)\right]
                           \hat\psi(h+a_k)\right\|^2 .              \tag{1}
\]
For a coined prefix starting at a known score with a unit coin state, every \(\|\hat\psi(h)\|=1\). Thus (1) has sample range \([0,4]\) and costs \(O(\varepsilon^{-2}\log(1/\zeta))\) Fourier matrix products to determine \(\delta^2\) with additive error \(\varepsilon\) and failure probability \(\zeta\). In particular estimating \(\delta\) at scale \(\eta\) by this method costs \(O(\eta^{-4}\log(1/\zeta))\) products. More general incoming states require a charged bounded Fourier evaluator or the quantum overlap test on the two prepared states.

The law \(\gamma\) is normalized by Parseval. At zero it has mass \(L/Q\). At nonzero distance \(d=|k|_Q\) it is bounded by \(\min(L/Q,Q/(4Ld^2))\). Dyadic shells using their left endpoints give a pointwise envelope of total mass \(O(1)\): there are \(O(Q/L)\) positions on the flat part, and the inverse-square tail sums geometrically in dyadic shells. Use rational weights to draw from this envelope and correct by rejection to the desired numerical accuracy, or use bounded importance ratios to estimate (1). Finite precision is charged in \(\log Q,\log L\) and the desired error. This square-kernel sampler avoids any inverse-density penalty at a tiny window.

## Finding a good drift without enumerating score residues

Suppose some unknown \(c\) satisfies \(\delta(c)\le\eta\). Independently sample \(\Xi\) and read \(d=\ell(x_{\rm end})-s\). The true probability of \(d\notin I+c\) is at most \(\eta^2\). Find a cyclic interval \(I+c'\) of the same length with largest empirical mass by sorting the sample endpoints and sweeping the observed positions. Using \(O(\eta^{-4}\log(2Q/\zeta))\) realizations ensures uniform absolute error at most \(\eta^2\) for all \(Q\) candidate intervals, by the elementary bounded-average tail bound. Hence its true outside probability under \(\Xi\) is at most \(3\eta^2\).

Under \(\Phi_c\), \(d\) is exactly uniform on \(I+c\), independently of the final score. Project both states onto \(d\notin I+c'\). The triangle inequality gives
\[
              |(I+c)\setminus(I+c')|/L\le(1+\sqrt3)^2\eta^2 .
\]
For two ideal registers \(\|\Phi_c-\Phi_{c'}\|^2=2|(I+c)\setminus(I+c')|/L\), because the two intervals have the same length. Therefore \(\delta(c')\le[1+\sqrt2(1+\sqrt3)]\eta<5\eta\). The certificate (1) can be applied directly to the acquired \(c'\) with an independent sample. The acquisition draws need an unfiltered preparation of the coined segment; no true pivot or first-shell event enters the draws.

## Keeping several windows through the full computation

For any list of \(m\) simultaneously recorded windows, the product isometry writes \(m\) independent shifts conditional on one score. Suppose the predicted drifts through the next translation-invariant segment are \(c_i\). Draw \(k_i\) independently from the above square-kernel laws for their respective intervals. In (1) replace \(a_k\) by the single character \(\sum_i\ell_i^* k_i\), and replace \(\overline{\chi_k(c)}\) by \(\prod_i\overline{\chi_{k_i}(c_i)}\). The same derivation gives the exact squared defect for transporting all pending registers *together*. The random-frequency sum can be formed in time polynomial in the list length and sizes of the written moduli. A common prime multiplier in many \(\ell_i\) does not require any independence between the physical readings.

The individual square-kernel laws can be sampled separately by rejection at expected constant trials each. One must not importance-weight the single joint sample by a product of independent envelopes of constant greater than one. Alternatively the full joint defect is a direct overlap of two efficient isometries. If the drifts are unknown but one joint tuple has defect at most \(\eta\), acquire each of its inferred interval centers from the marginals of the *same* \(\Xi\) samples as above, with a union bound over the \(m\) scans. In the ideal state the joint offsets \(d_i\) are uniform on the product of the \(I_i+c_i\). The overlap loss between the two ideal shift registers is at most the sum of the \(m\) interval losses. This gives a recovered joint defect at most \((1+\sqrt{2m}(1+\sqrt3))\eta\), followed by a single direct test.

At step \(j\) of a sequence maintain all the windows written thus far, predicting cumulative drifts at each step. Define \(\delta_j\) by the joint test on the actual *unmarked* state just before that step. By induction the marked state differs from the ideal state with all its previous shifts written at the current score by norm at most \(\sum_{i\le j}\delta_i\). Indeed transporting the ideal previous registers through the current unitary has error \(\delta_j\); the prior error norm is preserved by that unitary and appending any newly scheduled isometry. Ideal registers are all diagonal score controls and can be reordered. At the end, all the final predicted checks hold in the ideal state. Thus on an eligible original output event of unmarked probability \(P\) commuting with the final score controls, the actual probability jointly with *every* final prediction is at least
\[
                         \big(\sqrt P-\textstyle\sum_j\delta_j\big)_+^2 .    \tag{2}
\]
The physical increment and grade tests defining eligibility must already be in the walk. Link (2) allows repeated correlated refinements with a measured additive budget and no product of the window densities. It covers fixed or input-precalibrated schedules; changing later gates using the observed shifts needs a new analysis of that controlled computation. It supplies no unconditional lower bound on the original return \(P\).

## Occupancy alone on fair physical coins

Even if a fair source is prepared directly on the *exact* first shell, common shifts need not give a large aggregate return. The following statement permits arbitrary prime-dependent phases and partitions. For the original coefficient metric write \(N_e=\#\{x\in\mathbb Z^n:q(x)=e\}\), and let \(M_{p,e}\) count the words there vanishing at at least one primitive \(2n\)-th root modulo \(p\). This union bounds the count at every chosen native root. On all but an exponentially small fraction of split primes \(2^{n/4}\le p<2^{1+n/4}\), simultaneously for \(1\le e\le n\),
\[
                          M_{p,e}/N_e\le 2^{-(1/4-.01)n}.
\]
Indeed each nonzero word in that grade has nonzero integral cyclotomic norm of absolute value at most \(n^{n/2}\), by arithmetic-geometric mean in the embeddings. It charges only \(O(\log n)\) primes in this interval. The number of split primes is \(2^{n/4-o(n)}\); averaging and a union bound over \(e\) give the assertion with exceptional proportion \(2^{-.01n+o(n)}\). Grades with \(N_e=0\) need no ratio. [Norm and split-prime count](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

At the actual minimum \(e=\mu\), the ternary bucket bound gives \(\mu\le(1/14+o(1))n\). Thus \(N_\mu\le 2^{(.45+o(1))n}\): in \((\sum_{a\in\mathbb Z}26^{-a^2})^n\) each word contributes \(26^{-\mu}\); the binary logarithm of the resulting base is less than \(.45\), bounding the terms with \(a\ge2\) by \(26^{-4}/(1-26^{-5})\) per sign. It follows that
\[
                       M_{p,\mu}^2/N_\mu\le 2^{-(.03-o(1))n}.
\]
[Uniform first-shell energy bound](NATIVE_SOURCE_LIFTING.md#selecting-full-coordinates-of-a-winning-parameter)

For a *one-history-per-parent* walk take the local physical digit choices with probabilities proportional to the exact number of remaining completions of grade \(e\), so each complete word has squared path amplitude \(1/N_e\). These probabilities require only a digit-and-energy recurrence of polynomial size at \(e\le n\); all phases may depend on the input prime. One can allow a factor \(\kappa\) in the final per-word squared amplitudes. In any coherent walk with this path-amplitude bound, the probability of a native first-shell return, even when different native words are erased to a common output, is at most \(\kappa M_{p,\mu}^2/N_\mu\): the eligible contributions are vectors of norm at most \(\sqrt{\kappa/N_\mu}\) and the triangle inequality bounds their sum. This includes the fully specified fair preparation that retains the physical parent. Erasing a parent requires a genuine circuit; the bound applies even if all eligible path contributions could be made to align perfectly. Each energy in \(1,\dots,n\) is an input-listed trial, so granting the correct energy cannot explain the loss.

More generally let a random written window \(C\) produce a unique-path conditional law \(\pi_C\), in any correlated or adaptive manner, with arbitrary phases. Its average coherent success is at most
\[
   M_{p,\mu}\,\mathbb E_C \pi_C(\mathrm{native})
   \le \kappa M_{p,\mu}^2/N_\mu
       \quad\hbox{if}\quad
   \mathbb E_C\pi_C(x)\le\kappa/N_\mu\quad\text{for every grade-\(\mu\) word }x .
\]
The first inequality is Cauchy–Schwarz per context. In particular any recursively input-chosen partition of the entire shell, with a final cell sampled by its cardinality and normalized uniformly inside, has \(\kappa=1\), for every realization of the partition. Such fair size-biased choices have an exponentially small upper bound even though the tree contains every shortest word. The statement still allows improvement from multiple coherent histories of one parent or a prime-dependent law concentrating on rare physical parents. Formula (2) controls preservation of an existing return through the tested windows.

## Adaptive windows with translation-covariant transcripts

The policy choosing further windows can depend on earlier relative addresses. A sufficient condition is that the entire record space carries a reversible unitary action \(R_g\) of the score group, with the ideal history at current score \(x\) given by \(R_x|\alpha\rangle\) from a normalized preparable seed. When appending a new record, require the conditional isometries \(B_x\) to intertwine the old action with the new one:
\[
                 B_{x+g}R_g=R'_g B_x .
\]
For instance, an earlier common shift can specify the absolute center of a new window, while differences of earlier centers can specify its width or the next legal reading, provided the whole transition obeys this identity. A direct example on a single circle stores two earlier shifts \(s_1,s_2\), chooses a new length from their difference, then writes \(s_3=x-u\) for a uniform offset \(u\) at that length. Translation adds the same \(g\) to all three shifts and preserves the chosen length.

Choose a predicted score drift \(c\in G\) through a segment \(U\). Write \(V_\alpha|x\rangle=|x\rangle R_x|\alpha\rangle\), suppressing the unaffected coin, and compare \((U\otimes I)V_\alpha\psi\) with \(V_{R_{-c}\alpha}U\psi\). In the simultaneous eigenspaces \(R_x\Pi_k=\chi_k(x)\Pi_k\), the two terms have the same ancillary vector \(\Pi_k\alpha\) and differ in the physical register by \(U D_k\psi-\overline{\chi_k(c)}D_k U\psi\), with \(D_k|x\rangle=\chi_k(x)|x\rangle\). Thus (1) holds with \(a_k=k\) and the law \(\gamma(k)=\|\Pi_k\alpha\|^2\). One can sample this law without enumerating transcripts or irreducibles: prepare uniform \(g\in G\), apply controlled \(R_g\) to the seed, and apply the inverse Fourier transform to \(g\). This costs the implemented controlled group action, state preparation and finite-abelian Fourier transform at the desired accuracy. Independent intervals give the preceding classical Fejér samplers.

After the segment, appending the new record to the transported ideal register produces the new seed \(B_0 R_{-c}\alpha\), by the intertwining equality. It can be prepared directly without observing any rare context. Induction therefore proves the same cumulative norm bound and preservation of every event commuting with endpoint score labels. If the registers use basis permutations and encode feasible windows, the support of the final ideal history supplies the corresponding final compatibility check. This extension permits adaptive transcript formation while the physical segments \(U\) stay independent of absolute unmeasured transcripts. It does not impose a lower bound on the native return before adding windows.

## Choosing the window geometry from the right packet

Write the segment in score coordinates as \(U=\sum_{d\in G}T_d\otimes U_d\), where \(D\) is the coin dimension. Its displacement law
\[
                     w(d)=\|U_d\|_{\mathrm F}^2/D
\]
is sampled by starting the right packet at score zero with a uniformly random computational-basis coin and measuring its final displacement. Parseval and unitarity give \(\sum w=1\). Reversals, grades and any linear projection of the score can be included. These trials require no native event or left endpoint.

Suppose \(S\) is a union of proposed final offsets and the original window is \(I\). At final score \(x\), accept the earlier shift when \(\ell(x)-s\in S\). Projection of the shift register onto the uniform vector of these \(|S|\) allowed values gives exactly
\[
 \sqrt{L/|S|}\,\widetilde U\psi,\qquad
 \widetilde U=\sum_d g(d)T_d\otimes U_d,\qquad
 g(d)= |(I+\ell(d))\cap S|/L.
\]
Indeed the inner product of the input and allowed final register vectors counts their common shifts. For a Fourier-flat coined prefix \(\|\hat\psi(h)\|=1\), Parseval and the Frobenius matrix norm give \(\|(U-\widetilde U)\psi\|^2\le D\,\mathbb E_w(1-g(d))^2\). If \(J\) is a union of \(K\) arcs containing \(1-\eta\) of the \(\ell(d)\) mass, take \(S=I+J\). Then \(g=1\) on the covered displacements, and \(|S|\le |J|+K(L-1)\). The actual joint next-window and eligible-event probability is at least
\[
                 \frac{L}{|S|}\big(\sqrt P-\sqrt{D\eta}\big)_+^2 .
\]
The rank-one projection used in the proof lies inside the ordinary allowed-offset projector, so the algorithm can simply measure and check. The final eligible event here tests score and coin in a way commuting with the score control. To learn \(J\), sample the right displacements and optimize covered point count at a declared union-length and arc-count budget. Sorted sample positions suffice as endpoints of length-minimal covered arcs; a dynamic program on the sorted cyclic positions, number of arcs, and number of covered observations stores the least total length. One can try a start after each gap, and include the full circle separately. All budgets and arithmetic use \(\log Q\) bits for the coordinate values. Uniform empirical mass error \(\tau\) for these unions costs \(O(\tau^{-2}(K\log(2Q)+\log(1/\zeta)))\) samples since there are at most \((2Q)^{2K}\) possible unions. This prices multiple well-separated displacement clusters with no need to name a native endpoint.

### A tensor-product offset with quasipolynomial support

A stronger choice removes the factor \(|S|/L\) when the displacement clusters share a few additive directions. For a scalar reading into \(\mathbb F_p\), let \(b(d)=\ell(d)\). For an arbitrary probability law \(\nu\) on this circle use the seed \(\alpha(z)=\sqrt{\nu(z)}\) and coherently write \(s=\ell(x)-z\). The preceding spectral law and Parseval imply an input-independent upper bound over all Fourier-flat prefixes:
\[
      \delta(c)^2 \ \le\ D\,\mathbb E_{w(d)}
                \|\tau_{\,b(d)-c}\sqrt\nu-\sqrt\nu\|_2^2.            \tag{3}
\]
Indeed, in (1) bound the pointwise matrix action on the unit prefix vector by the Frobenius norm. At fixed frequency \(k\), integrating that norm squared over \(h\) gives \(\sum_d\|U_d\|_{\rm F}^2|\chi_k(b(d)-c)-1|^2\). Integrating \(k\) against the spectral law of the seed gives (3).

Suppose first that \(1-\eta\) of the \(w\)-mass obeys \(b(d)\in c+\sum_{i=1}^k[-H',H']g_i\), with integral coefficient ranges. Push the uniform distribution on the integer box \([-R,R]^k\) forward under \(z=\sum_i t_i g_i\bmod p\), and prepare the square roots of its **actual** masses. Enumeration and grouping the box gives a reversible preparation at cost polynomial in \((2R+1)^k,\log p\) and the required precision. A common register of \(z\) is necessary for interference when several coefficient tuples give the same \(z\). For any covered displacement, total variation between the box and its translate by the corresponding integer coefficients is at most \(kH'/(2R+1)\). Projection to the circle cannot increase total variation, and \((\sqrt a-\sqrt b)^2\le |a-b|\). As both square-root vectors are nonnegative and normalized, their squared distance is at most 2 on the remaining displacements. Consequently
\[
                   \delta(c)^2\le 2D\big(\eta+kH'/(2R+1)\big).
\]
The context \(s\) now supplies the explicit list \(s+\operatorname{supp}\nu\) for the checkpoint value. The list costs at most \((2R+1)^k\), independent of \(p\). Several isolated displacement modes of arbitrarily large angular separation can thus preserve an occupied aggregate without dividing its amplitude by the number of modes.

**Acquisition with unknown generators.** Fix a prospective rank \(k\), integer height \(H\ge1\), tail \(\eta\), and tolerance \(\tau>0\). Assume only that some affine progression of rank at most \(k\) and this height captures \(1-\eta\) of the right marginal. Sample the marginal, with no native conditions. In the analysis assign one bounded coefficient tuple to each inlier, and fix one inlier as anchor \(d_0\) (all \(d_i\) in the following paragraph denote observed scalar readings). The differences of the coefficient tuples have entries bounded by \(2H\). If these have rational row rank \(k'\ge1\), fix \(k'\) coordinate columns of full rank. Pick \(k'\) rows maximizing the absolute minor \(\Delta\) on those columns. Every inlier difference is a rational combination of the pivot differences with coefficients \(a_j/\Delta\), where \(|a_j|\le\Delta\), by Cramer's rule and the maximal choice. Equality on the chosen columns implies equality on the full row span. Thus
\[
       \Delta(d-d_0)=\sum_{j=1}^{k'} a_j(d_j-d_0) \pmod p,\qquad
              1\le\Delta\le H'=\left\lceil(2H\sqrt{\max(1,k)})^k\right\rceil .
\]
If \(p>H'\), enumerate anchor and pivot sample indices, \(k'\le k\), and the integers \(\Delta\) in this range. Each candidate is the progression of height \(H'\) with center \(d_0\) and generators \((d_j-d_0)/\Delta\). Include singleton anchors to cover rank zero. Select one with largest empirical mass; among the enumerated candidates one contains every sampled inlier. There are at most \((k+1)p^{k+1}\) progressions of rank at most \(k\) at the fixed enlarged height, across the *entire* population, so \(O(\tau^{-2}((k+1)\log(2p)+\log((k+1)/\zeta)))\) samples give uniform mass error at most \(\tau\). Apply the same bound to the original fixed progression, or include its height in the union bound. With probability \(1-\zeta\) the learned progression covers at least \(1-\eta-2\tau\). In the trivial case that the sample contains no inliers the assertion is used only when the promised lower bound exceeds the sampling tolerance. For \(p\le H'\) the entire scalar circle is already an affordable list when \(\log H'\) is polylogarithmic.

Membership can be priced by explicit enumeration of \((2H'+1)^{k'}\) coefficient tuples, including coincidences. The pivot trials and the final seed of width \(R\) are quasipolynomial when \(k,\log H,\log D,\log(1/\tau)\), and the logarithm of the requested inverse transport tolerance are polylogarithmic in the input size. The hypotheses and the achieved right-marginal tail use only a right packet that the input specifies. A held-out tail estimate or the joint defect price (1) gives a direct certificate at the declared confidence. For a complete preselected schedule, a pending window can use a common direction bank covering its subsequent segments, enlarging \(R\) to pay their total transport errors. The measured joint budget in (2) still applies. Broad displacement laws and an initially negligible native return remain possible.

### A dissociated stretch forces a wide common seed

There is a quantitative limit on this approach to a long arm. Suppose \(m\) fair binary score increments take the values \(0,a_i\), and all \(2^m\) subset sums are distinct. Consider the translated-offset register with a unit seed \(\alpha\) on at most \(K\) possible scalar offsets. Put \(P_i=(I+\tau_{a_i})/2\). The positive contractions \(P_i^\dagger P_i\) commute. Therefore
\[
  1-\tfrac14\sum_i\|\tau_{a_i}\alpha-\alpha\|^2
     \ \le\ \|\textstyle\prod_i P_i\,\alpha\|^2
     \ \le\ K/2^m .
\]
The lower bound follows from \(1-\prod(1-t_i)\le\sum t_i\) on the common spectrum. The upper bound is Young's convolution inequality: the uniform law on the subset sums has \(\ell_2\) norm \(2^{-m/2}\) and \(\|\alpha\|_1\le\sqrt K\).

These fair steps have a conventional unitary implementation with one recycled two-state Hadamard coin, starting at a known score and basis coin. Every prefix has distinct path scores; conditional on a previous path coin the new token is fair. For any proposed drift \(c_i\), the actual single-step squared defect on the unwindowed prefix is the mean of \(\|\tau_{-c_i}\alpha-\alpha\|^2\) and \(\|\tau_{a_i-c_i}\alpha-\alpha\|^2\). One can see this by expanding in the two orthogonal output coin tokens and integrating the prefix frequencies after the shift of character in (1). Their combined mean is at least \(\|\tau_{a_i}\alpha-\alpha\|^2/4\). Hence \(K\ge 2^m(1-\sum_i\delta_i^2)\) for this input walk. All bounds permit prime-dependent seeds and drifts.

Allowing a new normalized ideal shape \(\alpha_i\) for the same scalar record at every step gives a related bound with summed defects. In the additive-translation convention in which the two candidate output shapes are \(\alpha_{i-1},\tau_{a_i}\alpha_{i-1}\), the mean squared discrepancy to \(\alpha_i\) exceeds \(\|P_i\alpha_{i-1}-\alpha_i\|^2\) by convexity. A reversed shift convention replaces every \(a_i\) by its negative and preserves the count; prespecified drift translations commute and can be absorbed into the seeds. Telescoping the contractions gives
\[
                 1-\sum_i\delta_i
                      \ \le\ \|\textstyle\prod_i P_i\alpha_0\|
                      \ \le\ \sqrt{|\operatorname{supp}\alpha_0|/2^m}.
\]
This bounds transport of one persistent earlier record whose ideal endpoint is a translated seed. At the native prime any \(m<\mu\) distinct coordinate increments \(a_i=\omega^{j_i}\) have distinct subset sums, since a collision would give a nonzero native word of squared length at most \(m\). Linear \(m\) occur on most hard split primes by the ordinary norm-incidence lower bound on \(\mu\). [Linear lower bound on the native minimum](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

## Classical selection of the right-marginal windows

The input computations for the multi-arc and progression choices need not sample a physical quantum trajectory. For the law \(w\) above, the CDF \(F(b)=\Pr[\ell(d)\le b]\) in the written cyclic order is an average of squared coined output probabilities on one interval. Sum the Dirichlet two-copy estimator over the initial and terminal coin indices and divide by \(D\). Unused score components are recorded but ignored, using their common Fourier characters as in that estimator. This prices \(F(b)\) classically to additive \(\varepsilon\), with polynomial overhead in \(D,\log |G|,1/\varepsilon\) and the Fourier matrix costs. [Two-copy interval price](COINED_HALF_PACKET_JOIN.md#a-classical-price-for-the-joint-return-on-a-whole-interval)

For \(j=1,\ldots,m\), binary-search the quantile \(j/m\). With CDF values each accurate to \(\varepsilon\), use the usual estimated-threshold decisions, beginning with the exact endpoints \(F(-1)=0,\ F(Q-1)=1\). The returned \(q_j\) obeys \(F(q_j)\ge j/m-\varepsilon\) and \(F(q_j-1)\le j/m+\varepsilon\), by the final bracketing decisions; ties may be resolved either way. Fix simultaneous confidence over \(O(m\log Q)\) adaptive probes. The equal-weight empirical list of \(q_j\)'s has Kolmogorov distance at most \(\varepsilon+1/m\) from the true law: \(j/m<F(x)-\varepsilon\) forces \(q_j\le x\), and \(j/m>F(x)+\varepsilon\) forces \(q_j>x\). Consequently its mass differs by at most \(2K(\varepsilon+1/m)\) on any union of \(K\) cyclic arcs, including any \(K\)-point set. A crossing of the origin uses the total mass 1 at the wrap.

Use \(2K(\varepsilon+1/m)\le\tau\) with \(K\) the desired number of arcs, or \(K=(2H'+1)^k\) for the progression. Run the same arc optimization or maximal-minor search on the written list. Though an individual approximate quantile may have zero actual mass, uniform comparison with all the candidate sets gives the same coverage guarantee. The cost is quasipolynomial in the same parameter regime. For a seed of support \(K_s\) the spectral distribution for (1) can also be sampled classically: compute its Fourier amplitude by summing the \(K_s\) entries, then use a uniform frequency proposal and the bound \(|\hat\alpha(h)|^2\le K_s\). Plancherel gives expected at most \(K_s\) proposals. This prices window calibration and the scalar disturbance checks before preparing any true physical endpoint.

## A converse covering arbitrary partially localized offset states

The search over progression-shaped windows is complete, with quantitative loss, against a much larger benchmark. Fix a scalar checkpoint reading \(b(d)=\ell(d)\). Allow two wholly unknown normalized offset states \(\alpha,\beta'\) on the circle, even with phases and a retained vector amplitude at an offset. Assume only that some \(K\) offsets contain mass at least \(\theta>0\) in \(\alpha\). The total support may be much larger. Suppose the right-only disturbance is small:
\[
             \mathbb E_{d\sim w}\|\tau_{b(d)}\alpha-\beta'\|^2
                            \le \epsilon^2 .                         \tag{4}
\]
This is an operational benchmark. Start at score zero with a uniformly random coin and compare the two transcript constructions on that probe. Orthogonality of distinct final scores, and averaging the input coin, gives exactly (4), up to reversing the common offset convention. It allows a new output shape and any drift folded into that shape.

Put \(m=\lceil\log_2(64K/\theta^2)\rceil+1\). Call a reading good when \(\|\tau_{b(d)}\alpha-\beta'\|^2\le\theta/(4m)\); the omitted mass is at most \(4m\epsilon^2/\theta\). For any two good observations with readings \(x,y\), their difference satisfies \(\|\tau_{x-y}\alpha-\alpha\|^2\le\theta/m\). Fix any good anchor \(y\). If \(m\) differences from the good readings to \(y\) were dissociated, the product inequality in the preceding section would give \(\|\prod P_i\alpha\|^2\ge 1-\theta/4\). Split \(\alpha\) on the \(K\) heavy addresses and their complement. Young's inequality on the first part and contraction on the second give
\[
                 \|\textstyle\prod P_i\alpha\|
                 \le \sqrt{K/2^m}+\sqrt{1-\theta}
                 \le 1-3\theta/8 .
\]
This contradicts the lower bound also for arbitrarily small positive \(\theta\). Vector-valued amplitudes obey the same Young bound by using their pointwise norms.

A maximal dissociated set of good differences from \(y\) therefore has at most \(m-1\) elements. Every other good difference is a signed ternary sum of this set: failure of dissociation upon adjoining a new element gives a relation in which its own coefficient is \(1\) or \(-1\). Thus all good readings form a subset of an affine ternary progression of cardinality at most \(3^{m-1}\). The identical argument holds on any sample, using only empirical inliers and any one of them as anchor.

The algorithm needs neither offset state, the heavy addresses, nor the inlier labels. Form the classical CDF quantile list above with uniform mass accuracy \(\tau\) on all sets of cardinality at most \(3^{m-1}\). Enumerate one anchor and up to \(m-1\) generator observations in that list. For each choice use the differences from the anchor as generators and score the resulting affine **height-one** progression. If (4) holds and its omitted-mass bound plus \(\tau\) is less than one, the empirical inliers are nonempty and one tested progression contains all of them. Uniform comparison with both the true good subset and the selected progression gives a captured right mass at least
\[
                          1-4m\epsilon^2/\theta-2\tau .              \tag{5}
\]
One can instead use independent physical right samples and a finite-class uniform estimate over affine ternary progression candidates, together with the ordinary single-set estimate on a fixed genuine inlier set. Costs are quasipolynomial for polylogarithmic \(\log K,\log(1/\theta),\log(1/\epsilon),\log(1/\tau)\) in the input bit size. In particular enumerating at most \(m\) entries of a quasipolynomial list, and at most \(3^{m-1}\) points per progression, has that price.

Conversely, failing to find the empirical coverage forced by this proof rules out **every** pair of offset states satisfying (4) and the specified localization, at the declared confidence of the CDF estimates. On success, use the product box on the learned differences at \(H'=1\). Bound (3) gives every Fourier-flat left source a new explicitly priceable displacement defect with
\[
             \delta^2\le 2D\big(4m\epsilon^2/\theta+2\tau+
                                          (m-1)/(2R+1)\big).
\]
This either acquires a small-list context or excludes an entire family of proposed state preparations on the right-only benchmark. A favorable cancellation specific to a single incoming left coin state can evade that benchmark. Neither branch proves an alternative native witness on unrestricted inputs.

## Applying the converse on the actual left packet by a fair turnaround

The benchmark (4) can be realized directly on an arbitrary Fourier-flat coined left prefix. Insert one uniform member \(V\) of an orthogonal unitary Weyl basis \(V_1,\dots,V_{D^2}\) of the coin at the checkpoint. The same chosen \(V\) acts on all scores and is used once here. Use arbitrary input and output offset seed states \(\alpha,\beta'\), with \(V_\alpha\) writing \(s=\ell(x)-z\) at amplitude \(\alpha(z)\) and \(\tau_d\alpha(z)=\alpha(z-d)\). Then
\[
 \mathbb E_V
 \left\|(U\otimes I)V_\alpha(V\psi)
                  -V_{\beta'}U(V\psi)\right\|^2
       =\mathbb E_{d\sim w}\|\tau_{b(d)}\alpha-\beta'\|^2              \tag{6}
\]
To verify the identity, expand both offset seeds in offset frequencies \(k\). At each \(h,k\) the coin vector in the squared error is \(V\hat\psi(h+a_k)\), of norm one. Twirling its rank-one matrix gives exactly \(I/D\). Applying Parseval in \(h\) to the difference of the two Fourier matrices leaves \(\|U_d\|_{\rm F}^2/D\) times the squared offset-frequency discrepancy, and summing \(k\) gives (6). A known drift can be folded into \(\beta'\). The same proof works with multiplicities in the transcript representation by retaining the ancillary coefficient vectors at each \(k\).

Let \(P(V)\) be the unwindowed return of the eligible event, with the remainder of the circuit fixed. Its projected output vector is linear in the entries of \(V\). Every unitary \(V\) expands in the Weyl basis with coefficient squared sum 1, by Hilbert–Schmidt orthogonality and \(\|V\|_{\rm F}^2=D\). Hence
\[
             \mathbb E_V P(V)\ \ge\ D^{-2}\sup_{V\ {\rm unitary}}P(V).
\]
This bound includes superposition of different parents at an eligible output. Treating the Weyl trial index as an orthogonal record, the reverse triangle inequality applies to the averaged marked and unmarked vectors as before. In particular a small mean squared defect from (6) transfers the fair-family return that the experiment actually uses, and the previously acquired product box has **averaged** squared error at most \(2(4m\epsilon^2/\theta+2\tau+(m-1)/(2R+1))\), with no coin-dimension loss. Conversely failure of the ternary fit at the prescribed parameters excludes the corresponding localized pair of offset states on this very mixture, even if the left and right packets have different physical laws.

For independent turnarounds at \(s\) checkpoints, with each chosen matrix appearing once, the unmarked return averaged on the product Weyl bank is at least the best fixed tuple's return divided by \(\prod_{j=1}^s D_j^2\), by the same expansion in the tensor-product basis. Conditioned on earlier choices the next fresh twirl still gives (6) for a Fourier-flat unmarked prefix. Apply the norm telescoping in the direct sum over all independent choices, using the square roots of the mean squared defects. A polylogarithmic number of polynomial-dimensional turns keeps the comparison factor quasipolynomial. Reusing one unknown coin coherently in the prefix and then twirling that same dependent coin at the cut would not justify (6).

## An arbitrary list-decodable reporter on randomized score locations

One can characterize a broader benchmark without assuming the unknown initial state has scalar-offset form, any symmetry, or known support. Let \(G\) be any written finite abelian score group. Allow arbitrary normalized vectors \(a_x,b_x\) as the records before and after a right segment. Suppose a measurement on \(a_x\) and an arbitrary decoding algorithm return at most \(K\) score candidates, including \(x\) with probability at least \(\theta\) averaged over uniform \(x\). Also suppose
\[
              \mathbb E_{x\ {\rm uniform},\,d\sim w}
                        \|a_x-b_{x+d}\|^2\le\epsilon^2 .               \tag{7}
\]
These need not be the same records at distinct absolute locations. Formula (7) is the mean squared marking error for a uniformly randomly translated score-origin experiment with the mixed coin. A measurement on mixed preparations can be incorporated when the corresponding coherent preparations and the norm promise (7) are supplied.

For the proof take \(\alpha_x=|G|^{-1/2}\sum_g |g\rangle a_{g+x}\) and \(\beta_x\) constructed from \(b\) likewise. These vectors are translates of \(\alpha_0,\beta_0\) by the regular shift \(R_x\) of the \(g\)-register (with reversed ket shift). A decoder can measure \(g\), apply the original procedure, and subtract \(g\) from its list. It has the same success probability, at least \(\theta\), for **every** \(x\). The mean squared distance between \(\alpha_0\) and \(R_d\beta_0\) is (7). Equivalently \(-d\) applied to \(\alpha_0\) is close to \(\beta_0\), as in (4). Reflecting the score differences only reflects the learned progression.

Here is the replacement for the support-size upper bound in the dissociation argument. For a finite set \(S\) of \(M\) distinct translations, write \(E_s\) for the POVM effect that the \(K\)-list contains \(s\). Then \(0\preceq E_s\preceq I\), \(\sum_{s\in S}E_s\preceq K I\), and \(\langle\alpha_s,E_s\alpha_s\rangle\ge\theta\). Splitting the average into \(\sqrt{E_s}\alpha_s\) and \((I-\sqrt{E_s})\alpha_s\) gives
\[
           \left\|M^{-1}\sum_{s\in S}\alpha_s\right\|
                         \le\sqrt{K/M}+\sqrt{1-\theta}.               \tag{8}
\]
For the first term the block row of operators \([\sqrt{E_s}]_{s\in S}\) has squared norm \(\|\sum_sE_s\|\le K\), and the column of the unit input vectors has norm \(\sqrt M\). The second term uses \((I-\sqrt{E_s})^2\preceq I-E_s\). This argument does not identify the decoder or estimate its individual effects.

Take \(S\) to be all subset sums of \(m\) dissociated good differences. Inequality (8) contradicts the earlier lower estimate for the product of the \(m\) translation averages, with exactly the same choice \(m=\lceil\log_2(64K/\theta^2)\rceil+1\). All consequences of the ternary converse through (5) follow. Thus a failure of the input progression search rules out **every** \(K\)-list-decodable initial reporter with the declared uniform-location disturbance and decoding parameters, even when its representation and measurement are unknown. On success the explicit product-box reporter is implementable and needs neither the original representation nor its decoder. A reporter tailored to a rare collection of prime-score locations need not meet (7). Nor does uniform-location success by itself certify a large baseline native return.

The constructive acquisition also works on a product of cyclic groups. With physical sampling, use the same anchor and up to \(m-1\) sample differences; at most \(|G|^m\) affine ternary progressions enter the union bound. For a purely classical calibration put \(H_0=3^{m-1}\). Build a list of all vector scores of \(w\)-mass at least \(\tau/H_0\). At a coordinate prefix, price the probability of its already fixed coordinate equalities jointly with an interval of the next coordinate, ignoring the unqueried components. The two-copy AP price has a single logarithmic interval factor; each additional exact equality is a uniform character with absolute weight one. Binary-search recursively through the subintervals, keeping a subinterval only if its certified upper bound exceeds the pruning threshold. For example use a threshold \(\tau/(2H_0)\) on estimated mass and uniform error \(\tau/(8H_0)\). Every heavy prefix survives; each kept disjoint subinterval at a given level has actual probability at least \(3\tau/(8H_0)\), so at most \(8H_0/(3\tau)\) survive across all fixed earlier prefixes there. The total depth is bounded by the sum of the cyclic-coordinate bit lengths. A simultaneous confidence bound covers the resultant capped number of adaptive queries. At terminal vector keys re-estimate their weights accurately enough that the sum of all recorded absolute errors is at most \(\tau\). On *any* set of at most \(H_0\) points the omitted light mass is at most \(\tau\); the weighted list thus approximates its true mass within \(2\tau\). Enumerate the candidate anchors and generators from this list and optimize their written mass, changing the tolerance constants in (5) accordingly. This avoids a vector CDF and is independent of the group's cardinality at fixed bit length. The argument requires a bounded matrix evaluator of the right packet at every product-group character. Ordinary addition, inverses, and comparison of the written score labels suffice for the ternary-span search, so no field division is involved.

The uniform-location benchmark is itself an actual fair trial on any Fourier-flat left prefix. At the checkpoint translate the score by one uniform \(g\in G\) and choose a uniform Weyl coin \(V\), independently. Apply the unchanged translation-invariant physical segment and subtract \(g\) before original native detection. In the unmarked circuit the translation commutes through the segment and its removal is exact, so the comparison to the best turnaround still only pays \(D^2\). For the marking error, the averaged checkpoint density matrix is exactly \(I_{G}\otimes I_D/(|G|D)\): the translation average kills cross terms between distinct score characters, the diagonal coin block at each character has trace \(1/|G|\) by Fourier flatness, and the Weyl average makes that block scalar. The squared difference of the marked and ideal isometries is linear in the input density matrix. Evaluating it on the maximally mixed score and coin gives exactly (7), by summing the orthogonal final displacements of each fixed input score. Original coordinates are restored by the known translation, including in any decoded list. Thus the measured cost-or-exclusion conclusion applies to this specified input-chosen experiment on the actual left source, without a cardinality loss in \(G\). The reporters in (7) are fixed independently of the private gauge. A reporter that undoes the random translation internally to exploit rare absolute locations changes this benchmark.
