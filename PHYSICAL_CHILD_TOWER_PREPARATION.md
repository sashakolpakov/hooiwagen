# Preparing a tower path by sampling one physical child

At each node split the physical coordinates in two. A left word \(u\) and right word \(v\) meet the inherited constraints exactly when their computed keys agree, \(a(u)=c(v)\). Write \(l_r,h_r\) for the two multiplicities. The parent count is \(N=\sum_r l_rh_r\). The right key includes the inherited target. For example, at a coefficient shell with target \(t\bmod p\) and energy \(e\), use
\[
 a(u)=(\sigma_L(u),q_L(u)),\qquad
 c(v)=(t-\sigma_R(v),e-q_R(v)).
\]
The children can range over all words through \(e\). This handles every energy split at once. Integer lifts of the native key may instead require a carry arm or an extra grade and its cost. The split must preserve the actual quadratic constraint for these keys to apply. More general tower metrics require their own priced interfaces.

Choose a real function \(P\) of the shared key. Suppose each child can prepare physical words with probabilities
\[
 \Pr_L(u)=e^{P(a(u))}/Z_L,\qquad
 \Pr_R(v)=e^{-P(c(v))}/Z_R,\qquad T=Z_L Z_R .
\]
These preparations are before the two children have been matched. They can use different physical orders. Polynomial tilts of integral additive keys can be learned by separate child moment transfers. The zero tilt only requires the unjoined child preparations. For a general modular key the cost of evaluating its tilted child partitions and preparing the two physical states is a hypothesis. [Child partition algorithms and their assumptions](SHARED_KEY_TILT_PREPARATION.md)

## One decoder call after the residue is known

Suppose both individual normalizers can be priced and, given a key, both children can count and uniformly index their lifts on the specified grade. A trial chooses a fair direction bit. In the left direction it prepares \(u\), computes \(r=a(u)\), and prepares one of the \(h_r\) right lifts uniformly. An empty fiber flags failure. The right direction interchanges the children. This uses no query on a **prefix of a numerical key**. It asks for the two counts at a key already read from a physical word and prepares one opposite-side lift.

For a particular true pair with key \(r\) the proposal probability, with the direction bit retained, summed over its two values, is
\[
       Q_r=\frac12\left(\frac{e^{P(r)}}{Z_L h_r}
                        +\frac{e^{-P(r)}}{Z_R l_r}\right)
           \ge \frac{1}{\sqrt{T\,l_rh_r}} .
\]
Let \(H_0\) be an upper bound for \(\sqrt{l_rh_r}\) on common keys. Accept the pair with probability \(1/(H_0\sqrt{T}\,Q_r)\). Each accepted pair now has exactly the same probability, so the success probability is \(N/(H_0\sqrt T)\). For coherent preparation use positive amplitudes and reversible arithmetic. Conditioned on the pair, the direction amplitudes are the square roots of the two terms defining \(Q_r\), normalized. Both components are computable from the pair. A two-dimensional rotation erases that direction qubit, and the remaining scratch and key can be uncomputed from the pair. This proves uniform preparation on success. Numerical errors and amplification must be budgeted at the promised success probability. The construction is a two-proposal application of coherent rejection sampling. [Ozols, Roetteler and Roland](https://arxiv.org/abs/1103.2774)

Even one available named-key decoder suffices for witness production. Suppose the left child can be sampled and the right can return any lift on a set of common keys \(G\). Set \(S_G=\sum_{r\in G}\sqrt{l_rh_r}\). Cauchy–Schwarz gives \(\Pr_L(a(u)\in G)\ge S_G^2/T\), since the right tilted key probabilities sum to at most one on \(G\). The accessible left sample reveals which right call to make. This bound allows \(G\) to be unknown with arbitrarily many elements.

## A repeatable cut learned from marginal data

Let \(p_r=l_re^{P(r)}/Z_L,\ q_r=h_re^{-P(r)}/Z_R\), let \(\pi_r=(p_r+q_r)/2\), and put \(F=\sum_r\sqrt{p_r q_r}=S/\sqrt T\), where \(S=\sum_r\sqrt{l_rh_r}\) is invariant under the tilt. A fair draw from the two physical children samples \(\pi\). If counts are available at sampled keys, the bounded statistic \(2\sqrt{p_rq_r}/(p_r+q_r)\) has expectation \(F\). Thus a gap between two proposed affinity thresholds \(a<b\) is distinguishable with \(O((b-a)^{-2}\log(1/\eta))\) named-key probes at error probability \(\eta\), in addition to the sampler and arithmetic costs. There is no summation over all keys. Under a shared-fiber bound \(H_0\), \(F\ge\delta\) gives one-join uniform preparation success at least \(\delta/H_0\).

For a bounded reading \(v(r)\in[-1,1]\), compute its signed marginal difference \(d=\mathbb E_p v-\mathbb E_q v\). No joint pairs enter this quantity. Replacing \(P\) by \(P-\alpha v\) gives
\[
       \log T(P-\alpha v)-\log T(P)
       =\log\mathbb E_p e^{-\alpha v}+\log\mathbb E_q e^{\alpha v}
       \le -\alpha d+\alpha^2.
\]
Indeed the second derivative of each log moment is a tilted variance bounded by one. With the sign of \(v\) chosen so that \(d\ge c>0\), the step \(\alpha=c/2\) decreases \(\log T\) by at least \(c^2/4\). It preserves every true pair and increases its affinity lower bound from the same normalizers. At \(T<1\) the arm is empty. At an occupied arm \(T\ge S^2\ge1\). Starting from zero tilt with \(T\le M\), at most \(1+4\log(M)/c^2\) such steps are possible before emptiness is established or no further such step exists. The normalizer inequality can be checked with numerical intervals, e.g. by using margins \(d\ge c\) and a stopping threshold \(\log T<-1/4\), at the price of an additional \(O(1/c^2)\) steps.

There is an explicit reading with a gap whenever affinity is small. On the support of \(\pi\) let \(b(r)=(p_r-q_r)/(p_r+q_r)\). Then
\[
      \mathbb E_p b-\mathbb E_q b
        =\sum_r\frac{(p_r-q_r)^2}{p_r+q_r}
        \ge \sum_r(\sqrt{p_r}-\sqrt{q_r})^2=2(1-F).
\]
The symbol \(b(r)\) is also the conditional expectation of the side label \(+1\) or \(-1\) in a fair mixture sample. If a permitted bounded feature \(v\) approximates \(b\) with \(\|v-b\|_{L^2(\pi)}\le\epsilon\), then its marginal difference is at least \(2(1-F)-2\epsilon\) by Cauchy–Schwarz and \(|b|\le1\). The approximation is required only on the *present two physical marginal distributions*. For a finite input bank the best signed difference can be obtained by pricing each marginal mean, or estimated simultaneously from labeled samples with \(O(c^{-2}\log(2J/\eta))\) samples for \(J\) readings and constant multiples of error \(c\). With sampling, keep separate margins for selection and for the proved step. Neither approach needs the values of \(b(r)\) or a training set of matching pairs.

For example, fix \(\delta\le1/2\). If every reached tilt with \(F<\delta\) has a priced feature with error at most \(1/4\) above, the procedure either certifies an empty arm or reaches \(F\ge\delta\) within \(O(1+\log M)\) iterations. Use the best bank gap and stop on small gap, or verify the improved normalizers and try the named-key preparation at every step. The latter needs no exact comparison at \(F=\delta\). If the differences are computed with absolute error \(1/16\), a stop at measured maximum below \(3/8\) implies that no gap at least \(1/2\) was present, whereas every accepted gap is at least \(5/16\). These constants leave room for the strict inequalities.

For the total cost it matters that accumulated tilts remain priceable. One sufficient input model uses a fixed number \(m\) of bounded, scaled additive readings, common on true keys, and a bank of polynomial features of degree at most \(D\), each with a written bound on its range and coefficient bits. The new tilt is a **sum** of at most \(O(1+\log M)\) of these polynomials with bounded coefficients. Its degree is still \(D\), and its numerical sup norm grows only linearly in the iteration count. The two partition functions, the bank means and all physical-prefix probabilities can each be evaluated from a Taylor polynomial and the \(m\)-reading moment transfer on the corresponding unjoined child. The moment order is \(O(D(1+\log M+t))\) for \(t\) requested accuracy bits at constant gap, including path-count precision. This avoids multiplying a new tensor for every past cut. Polylogarithmic \(m\), quasipolynomially bounded degrees, moment inventory, bit lengths, bank size and child graphs give a quasipolynomial total cost. This model is meaningful for raw keys at fixed carries or for separately constructible common readings of modular keys. If the best reading is an arbitrary function that is only evaluable at named keys, pricing the next tilted sampler remains an additional task.

**Large coefficients and many jointly additive features.** There is an input algorithm for preparing near-optimally tilted physical children even when the best coefficients have huge numerical magnitude. Let \(w(r)\) be a vector of common features which, on each of the two child DAGs, is the sum of written rational edge increments. This requires one jointly usable graph per side. Nodes can include an input-priced finite transducer. The feature dimension and bit heights count toward the input size. For the linear tilt \(P=\theta\cdot w\), solve the rational entropy LP with the two unit flows subject to equal feature means. With \(m_0\) total edges, \(J\ge 2m_0/\epsilon\) tangent intervals give entropy upper approximants satisfying \(H_i\le\widetilde H_i\) and total error at most \(\epsilon\) uniformly on pairs of flows. [Tangent inequalities and proof](SHARED_KEY_TILT_PREPARATION.md)

If equal means are infeasible, no true pair exists. Otherwise take from an optimal rational LP dual solution the multipliers \(\theta\) for equal means, with sign chosen for the left tilt. These are actual sampler coefficients. To check this, temporarily drop the equal-means equations and add \(\theta\cdot(\mathbb E_Lw-\mathbb E_Rw)\) to the objective. All the other dual inequalities remain a certificate that the relaxed supremum with the approximate entropies is at most the original dual optimum \(\widehat E\). Replacing the approximate entropies by the true ones only lowers that supremum. Its value is \(\log T(\theta)\) by the Gibbs variational identity on each separate DAG. The maximum true equal-means entropy equals \(\inf_\xi\log T(\xi)\), and the uniform tangent error gives
\[
                \log T(\theta)\le\widehat E
                        \le\inf_\xi\log T(\xi)+\epsilon .
\]
A basic dual optimum after the usual redundancy removals has polynomial coefficient bit length by the determinant bound for rational LPs. The graph and LP costs are polynomial in the written input and \(1/\epsilon\). This includes cases where the infimum of the true log partition product occurs only as parameters diverge.

Prepare the children with these multipliers by backward log partition recursion. For the outgoing scores \(s_j=\theta\cdot w_j+\log Z_{\rm child}\) with the proper tilt sign, compute \(m+\log\sum_j e^{s_j-m}\), \(m=\max_j s_j\). Remove infeasible edges first. All exponentials have nonpositive arguments. Terms below the requested absolute tolerance divided by the fanout can be dropped, since the largest term is one. The log sum is 1-Lipschitz in the sup norm of its inputs, so errors add along the path depth; working to the requested number of bits plus guard bits for depth, fanout and arithmetic suffices. These same scores give the conditional transitions for sampling or reversible rotations. This charges only the bit lengths of large additive scores, plus the precision required for the intended probability or state accuracy. On either child one common-feature vector can therefore be much wider than the usual moment dictionary. The missing property is still how well the two feature-weighted physical laws agree on keys of true completions.

## Recursing without a named-key decoder

At an internal node choose a fair direction, sample that entire child from its tilted *unjoined* distribution, and compute the key. Recurse only on the opposite child, with the induced exact target. At a small leaf count and uniformly unrank the completions, or flag failure. A trial visits one chain of nodes. Assume a written upper bound on the cost of every attempted step, including steps on infeasible targets. A numerical solver can be timed out and return failure, provided the following bound is applied on trajectories where it attains its prescribed proposal law. For simplicity the theorem below assumes all specified samplers are available, with failure at an empty child. The split and tilt may be selected from the input afresh at each visited node, before the direction is chosen.

Here is a sufficient condition that involves no unknown minimizing key and no prefix count oracle. Fix any successful physical word \(f\). Run only the direction coins in the analysis, forcing each sampled half to equal the corresponding part of \(f\). This defines a random **chain of true residual targets**. At each node \(v\), use the actual two unjoined normalizers \(T_v=Z_{L,v} Z_{R,v}\). Let \(N_b\ge1\) be the exact number of completions at its terminal leaf. Define
\[
       C(f)=\mathbb E_{\rm directions}\left[
                \sum_{v\ {\rm internal\ on\ chain}}\tfrac12\log T_v
                      +\log N_b \right] .
\]
For every set \(\mathcal A\) of wanted physical words the physical trial satisfies
\[
         \Pr(\mathcal A)\ \ge\ \sum_{f\in\mathcal A}e^{-C(f)}
         \ \ge\ |\mathcal A|\,e^{-\mathbb E_{f\ {\rm uniform\ in}\ \mathcal A} C(f)} .
\]
The second inequality is for nonempty \(\mathcal A\). The same bound holds if the sampler also generates other words that are verified separately.

**Proof.** Freeze the direction coins. The probability assigned to this one \(f\) is the product of its revealed physical-word probabilities followed by \(1/N_b\). At a visited node its next negative log probability is either \(\log Z_{L,v}-P_v(r)\) or \(\log Z_{R,v}+P_v(r)\). Both readings of \(f\) give the same \(r\). In the auxiliary process \(f\) is fixed from the outset and the next coin is fair given the previous coins. Its conditional expected contribution is \(\tfrac12\log T_v\). The opposite child may have quite different costs in the two directions. Iterated expectation accounts for both. This proves that the mean negative log probability along the two orientations and all descendants is \(C(f)\). Jensen's inequality bounds the average probability from below by \(e^{-C(f)}\). Sum over the disjoint full words and apply Jensen again.

In particular the trial has inverse-quasipolynomial mass on the desired set when
\[
       \mathbb E_{f\ {\rm uniform\ in}\ \mathcal A} C(f)-\log|\mathcal A|
                            = O(\operatorname{polylog} n).
\]
This is a bound on *excess* normalization. Exponential \(T_v\), exponentially many shared residues, and even expensive-looking costs on individual true chains are consistent with it. All other sampled targets may fail, with the same fixed per-step resource cap. For a balanced tower the trial depth is \(O(\log n)\). If the bound holds for the minimum set, repetitions followed by checking the original metric give a minimum with bounded error at quasipolynomial total cost. The procedure never evaluates \(C(f)\) on a supplied minimum. If implementing a coherent proposal, the direction coins may be retained in their own register and the chain can be reconstructed from those coins and the physical outputs on the accepted part. The bound here gives mass on the minimum subspace. The uniform-state conclusion of the one-join theorem has the stronger named-lift hypotheses above.

One can also write the normalization loss as a sum of nonnegative local quantities when \(\mathcal A\) is the full occupied query. At a node let \(w_r=l_rh_r/N_v\) under its uniform true completions. The mean of the two relative entropies from the true revealed-half marginals to the two proposals is
\[
             d_v=\log(\sqrt{T_v}/N_v)+\tfrac12\sum_r w_r\log(l_rh_r).
\]
The last term is the expected log count of the unrevealed child on a uniform true path with a fair direction. Thus the intermediate log counts cancel on summation, leaving precisely \(\mathbb E C(f)-\log N_{\rm root}\). For fixed true records minimizing \(T_v\) minimizes this local loss even when the multiplicities and true marginal laws are unknown. If all occupied keys have the same product \(l_rh_r\), the loss is just \(\log(\sqrt{T_v}/\sum_r\sqrt{l_rh_r})\). This shows explicitly how the number of matched keys can drop out of the preparation cost. The geometric overlap of two separately normalized samples also occurs in bridge sampling. [Meng and Wong](https://www3.stat.sinica.edu.tw/statistica/j6n4/j6n43/j6n43.htm)

For an ideal coherent circuit of depth \(D\) in chain steps, uniform operator errors \(\epsilon/D\) at those controlled steps give state error at most \(\epsilon\) by telescoping. A randomized sampler only needs the corresponding uniform total variation error bound. At success probability \(s\), error \(o(s)\) in total variation suffices before ordinary verification and repetition. Real arithmetic, leaf solves and any attempts to determine the energy threshold remain part of the price. On an empty threshold the overlap inequality is vacuous. An optimization algorithm can instead retain the least verified output when it has a promised success bound on the first shell and a charged schedule reaching that shell.

## Erasing the tower path and preparing a nearly uniform shell

There are at most \(2^D\) possible direction histories. For a balanced tower this is polynomial in \(n\). For a *given output word* \(f\) compute its proposal probability \(Q(f)\) exactly in the real-arithmetic model, or to the required precision, by following every forced-\(f\) direction history. Each term is a product of the direction probabilities, the selected physical probabilities already displayed, and the terminal \(1/N_b\). Unused coins can be padded to depth \(D\). This computation needs no count of the wanted set. Freeze any sampler-selection seeds, and use clean positive-amplitude preparations in a canonical physical-word register. Individual log normalizers and leaf probabilities must be priceable. The same requirements apply to every history in the probability evaluation.

On an accepted \(f\), uncompute the other history data given \(f\) and the direction bits. Their remaining amplitudes are \(\sqrt{w_j(f)/Q(f)}\), where \(w_j(f)\) is the computed joint probability of \(f\) and history \(j\). The inverse of preparation of this explicit vector clears the history register. Thus the accepted part is the **pure physical state with unnormalized amplitudes \(\sqrt{Q(f)}\)**. This step is applied only on positive-weight outcomes. Positive-amplitude conditional preparations were used throughout. Sampling an unrecorded random orientation and tracing out its choice would generally give a different state.

Let \(\mathcal A\) be a nonempty verifiable shell of unknown size \(N\le M\), and assume a written bound \(\Delta_0\ge \mathbb E_{\mathcal A} C(f)-\log N\). The preceding preparation gives the **nearly uniform pure shell state** without knowing \(N\). For \(0<\epsilon\le1/4\) choose the dyadic constant
\[
 t=2^{-\lceil(\Delta_0+1)/(\epsilon\log 2)\rceil}.
\]
At least \((1-\epsilon)N\) shell words have \(Q(f)\ge t/N\). Indeed \(-\log Q(f)\le C(f)\) by Jensen. Under uniform \(f\in\mathcal A\), \(\mathbb E(NQ)\le1\), since the proposal has total mass at most one. Hence \(\mathbb E(\log(NQ))_+\le1\) by the tail integral and Markov's inequality. It follows that \(\mathbb E(-\log(NQ))_+\le\Delta_0+1\). A second use of Markov's inequality gives the stated tail bound.

For a dyadic \(c\), attenuate the accepted amplitude by \(\min(1,\sqrt{c/Q(f)})\). The joint success is
\[
                    Z(c)=\sum_{f\in\mathcal A}\min(Q(f),c).
\]
Choose \(c\) without a shell count. Try dyadics in increasing order, starting at \(2^{-\lceil\log_2(2M/t)\rceil}\) and ending at one. Estimate each success probability to absolute error \(t/32\) and use the first estimate at least \(t/4\). At the largest dyadic \(c_*\le t/N\) we have \(c_*>t/(2N)\) and \(Z(c_*)\ge(1-\epsilon)Nc_*>3t/8\) for \(\epsilon\le1/4\). With simultaneous confidence \(1-\eta\) the chosen cap therefore satisfies \(c\le c_*\) and \(Z(c)\ge7t/32\). Ordinary Bernoulli estimates take \(O(t^{-2}\log(J/\eta))\) trials per cap for \(J=O(1+\log M+\log(1/t))\) caps. Reprepare the clipped state at the chosen cap and herald success.

Set \(a_f=\min(Q(f),c)/c\). At least \((1-\epsilon)N\) values are one. Since \(\sqrt{a_f}\ge a_f\), the squared overlap of the normalized physical state with the uniform shell state is at least
\[
                 \frac{(\sum_f a_f)^2}{N\sum_f a_f}
                  =\frac{Z(c)}{Nc}\ge1-\epsilon .
\]
For finite precision, log probabilities can be summed by a largest-term subtraction, including for the \(2^D\) history weights. Terms exactly zero are omitted. Ratios for the history rotations and the clipping flag use differences of log probabilities, with large negative log ratios truncated at the allocated amplitude tolerance. Assume the individual log probabilities have chargeable bit lengths and controlled additive-error evaluations. Uniform operator error \(o(t\sqrt\epsilon)\) per assembled trial, with the cap tests budgeted to keep a fixed fraction of their margins, preserves the claimed order of the infidelity and success probability. All precision costs and unsuccessful trials enter the running time.

Retain the calibrated cap as a classical output and reuse it for preparation. The ideal heralded state for that recorded cap is pure. The probability of a cap outside the fidelity guarantee is at most \(\eta\); the probability estimates must include numerical bias in their error budgets. Thus a polylogarithmic **average** excess across the original shell gives quasipolynomial preparation to any fixed requested infidelity, and more generally when \((\Delta_0+1)/\epsilon\) is polylogarithmic and the local costs meet their bound. Large intermediate populations and very small proposal weights on a small fraction of the shell are allowed. This average hypothesis alone gives the explicit accuracy dependence above. The missing uniform assertion is an input-derived bound on this excess on all first shells, or a preserving arithmetic cut at affordable total cost when the excess is large.
