# Preparing distinct labels of a joint tower window

Suppose two children have to share a residue. A choice of that residue may have many witnesses in one child and a single witness in the other. We can prepare a coherent state with nearly equal amplitudes on the distinct shared labels even when the number of full witnesses at a label is unknown. The construction uses joint feasibility on a hash bucket. For bounded affine integer charts with convex quadratic inequalities the extra hash test is linear and uses one extra integer variable.

## Feasibility and the labels to be prepared

Let \(S\subset[0,M)\cap\mathbb Z\) be the image of the admissible joint assignments under a visible label map. Labels can be tuples of bounded integer coordinates: a mixed-radix encoding is affine and injective on the box. Include every original congruence that the prepared state is to enforce in the joint system. A window may be a union of overlapping charts.

We use the following operation. Given a specified hash and bucket, return the least **visible label** in the bucket with a feasible joint assignment, or an empty flag. This operation never asks for a fiber count. For affine labels it follows from feasibility with extra linear constraints, by binary search on the label. A union of \(C\) supplied charts costs at most \(C\) separate searches per call. With a label fixed, a canonical compatible lift can similarly be found by lexicographic minimization of its bounded coordinates. When the full energy is a convex quadratic in the chart variables, it can be minimized **within that label** before lexicographic tie-breaking. The lift must be a function of the visible label alone.

For a bounded chart in \(d\) integer variables, impose all linear congruences by an affine integer-lattice basis change or by explicitly charging each extra quotient coordinate. Positive semidefinite quadratic bounds stay convex under this substitution. Feasibility with additional affine inequalities is available in \(2^{O(d\log(d+2))}\operatorname{poly}(S_{\rm in})\) bit operations for bounded systems of this type, where \(S_{\rm in}\) includes the written bounds, charts and coefficients. Reversible simulation gives a controlled circuit. This is a sufficient application; the construction below also applies to a different implementation of the same bucket operation at its actual cost. [Hildebrand and Köppe, bounded quasiconvex integer minimization](https://arxiv.org/abs/1006.4661)

## A hash bucket costs one integer wrap

Take \(Q=2^w\ge64\max(1,M)\), with the least such \(w\), and \(K\mid Q\) a power of two. Choose \(a\) uniformly odd modulo \(Q\) and \(b\) uniformly modulo \(Q\), independently. With \(T=Q/K\), put
\[
 h(x)=\left\lfloor\frac{[ax+b]_Q}{T}\right\rfloor .
\]
All residues here are least nonnegative. Requiring \(h(x)=j\) adds
\[
 jT\le ax+b-Qv\le (j+1)T-1
\]
for one bounded integer \(v\). For distinct labels \(x,y\), the probability of a bucket collision is at most \(2/K\). Indeed \(a(x-y)\) is uniform on residues having the same two-adic valuation \(s\) as \(x-y\). A collision requires cyclic distance strictly below \(T\). When \(2^s\ge T\) there are no such nonzero residues. Otherwise the residues at that distance make up at most \(2T/Q\) of this valuation class. For a single label the bucket is uniform.

Write \(N=|S|>0\). One ordinary feasibility call detects an empty set. Choose \(4N\le K=O(N)\) as follows without knowing \(N\). For an independent uniform bucket \(j\), its occupancy probability \(p_K\) obeys
\[
 \frac{\lambda}{1+2\lambda}\le p_K\le\lambda,\qquad \lambda=N/K .
\]
The population \(X\) has mean \(\lambda\) and second moment at most \(\lambda+2\lambda^2\), by the collision bound and the uniform bucket choice. Probe \(K=1,2,4,\ldots\) with fresh independent hash/bucket pairs. Estimate \(p_K\) to additive \(1/32\) with simultaneous failure at most \(\delta\) in \(O(w\log(w/\delta))\) total calls. Stop at the first estimate at most \(1/8\). At this stop \(\lambda\le5/22\), and the previous scale gives \(K<64N/3\). A stop exists by \(K=Q\) on the calibration success event. A fixed cutoff and explicit failure flag keep the worst-case number of calls bounded.

## Erasing the hashes at high precision

For a fixed \(x\in S\), write \(a_x\) for the probability that the bucket routine returns \(x\) in \(h(x)\). Isolation from all other labels suffices, hence \(a_x\ge1-2(N-1)/K\ge1/2\). This estimate does not use the number of completions of \(x\).

1. Prepare \(L\) independent uniform hashes coherently, a uniform table index \(i\in\{1,\ldots,L\}\), and a uniform bucket \(j\in\{0,\ldots,K-1\}\). Compute the canonical label \(x\) returned by table \(i\) at \(j\).
2. Flag success precisely when \(x\) exists and \(i\) is the **first** table that returns \(x\) in its bucket \(h_i(x)\). Earlier tables are checked by the same joint feasibility circuit. Copy the label and erase the solver workspace by reversibility.
3. On the successful branch recompute the first successful table and its bucket from the hash tuple and \(x\). This clears both choice registers. Each surviving pair (hash tuple, \(x\)) now has exactly one preimage of the same amplitude.

Define
\[
 \gamma=\frac1N\sum_{x\in S}\big[1-(1-a_x)^L\big]\ \ge\ 1-2^{-L}.
\]
The heralding probability is **exactly** \(N\gamma/(LK)\). The normalized accepted state is uniform on the surviving pairs. Its squared overlap with the product of the original uniform hash state and the desired uniform state on \(S\) is exactly \(\gamma\). Reverse the hash preparation to clear those registers up to trace error \(2^{-L/2}\). A subsequent reversible conditional-lift circuit can replace the labels by physical outputs when the label is recoverable from that output, or retain them as tags otherwise. The probability of any winning subset \(W\subseteq S\) before synthesis error is at least \((1-2^{-L})|W|/N\). The statement covers a one-witness minimum even when the other labels have arbitrarily many completions.

Taking \(L=\max(1,\lceil2\log_2(2/\epsilon)\rceil)\) gives a preparation with work polynomial in \(\log(1/\epsilon)\), times the bucket cost and a polynomial in \(w\). For a heralded preparation, \(O(L\log(1/\delta))\) independent attempts suffice once calibrated. For a coherent preparation with an inverse, fixed-point amplification uses the known lower bound \(3\gamma/(64L)\), replacing \(\gamma\) there by \(1-2^{-L}\). Reversible hash tests, membership bits and rotation synthesis are charged. Calibration can be done classically once for a fixed chart; the failure probability is accounted for separately. [Fixed-point amplitude amplification](https://arxiv.org/abs/1409.3305)

## Putting the child energies into the initial amplitudes

Let \(c(r)\) be the least **summed** energy of a feasible pair at shared label \(r\), with integer energies in \([0,B]\). Choose an integer \(b\ge1\). Make a second coordinate \(t\) visible in the projected label and admit \((r,t)\) when some feasible pair at \(r\) has energy \(e\) with
\[
                  0\le t<2^{b(B-e)}.
\]
This is a union of \(B+1\) joint systems: for each threshold \(s=0,\ldots,B\), impose \(e\le s\) and \(t<2^{b(B-s)}\). The exponent is a known constant in each system. Pack \(x=2^{bB}r+t\) before applying the hash. The bucket remains two linear inequalities with one integer wrap. The exact set of admissible tags at \(r\) is \([0,2^{b(B-c(r))})\), irrespective of how many pairs witness it.

Uniform preparation of these **distinct** labels therefore prepares the desired energy weights without knowing the minimum in advance. Reversibly compute \(c(r)\) at the fixed label. On the ideal state the low \(b(B-c(r))\) tag bits are exactly in the uniform product state; controlled Hadamards clear them. Uncompute the cost and append a canonical minimum-energy completion within that label. The resulting ideal physical state has squared amplitudes
\[
                 \Pr(r)=\frac{2^{-b c(r)}}{\sum_{s\in S}2^{-b c(s)}} .
\]
The trace error of the projected preparation carries through the unitaries. With \(g\) minimum-energy labels, integer spacing gives ground probability at least \(g/[g+(N-g)2^{-b}]\), before this error. In particular \(b=\lceil\log_2 M\rceil+s\) with \(s\ge0\) and \(b\ge1\) gives probability at least \(1/(1+2^{-s})\). A large number of labels of higher energy or of witnesses for one such label does not dilute this prepared state. The preliminary circuit uses \(bB\) tag bits and up to \(B+1\) threshold tests per bucket; this is affordable at a polynomial numerical cap.

When \(B\) is large in binary, the same joint threshold oracle can first find the lowest window energy \(m\) with \(O(\log(B+1))\) decisions. For a specified trace-error allowance \(0<\epsilon_0<1\), use
\[
 k=\min\left\{B-m,\ \left\lfloor\frac{\log_2(M/\epsilon_0^2)}b\right\rfloor\right\}.
\]
Drop energies above \(m+k\). Their Gibbs probability is at most \(M2^{-b(k+1)}\le\epsilon_0^2\) when the cap truncates anything. The normalized remaining pure state is within trace distance \(\epsilon_0\) of the original Gibbs state. Tags for retained costs need only \(bk\) bits by using \(m+k\) in place of \(B\). The number of threshold systems falls to \(k+1\). The preliminary minimization is an explicit cost in this version. If the sole objective is one minimizing word of a supplied full-energy chart, the same threshold tests with witness recovery already solve it.

This preparation can also use a cheap surrogate for the remaining energy. The probability formula then uses the surrogate, and the probability at the true minimum must be checked against the physical cost. Separate energy thresholds applied to the same tag produce the maximum of the two child costs in the exponent. To obtain their sum requires joint feasibility, or trying all individual budget splits at each summed threshold and charging the corresponding join.

## What the joint preparation buys on a tower

Both child window systems, equality of their visible residues with the original scalar factors, and the bucket test can be imposed in one integer feasibility problem when the joint dimension is affordable. In that case \(N\) counts **only shared labels**. The cost has no factor for the ratio of separate to shared labels. With only two separate interval solvers, a shared-bucket test has a different cost depending on how often the solvers return compatible witnesses. The first-table method also improves the precision dependence in that setting when each fixed shared label is returned with constant probability by a random table at its own bucket. [Separate interval solvers](SHARED_BUCKET_STATE.md)

A whole sequence of windows can use one such preparation if the joint feasibility systems, their number and their dimension can be bounded across the sequence. If the original remaining energy test is outside the joint system, a further search costs a factor of order \(\sqrt{N/|W|}\) when \(W\ne\varnothing\), with verification and error amplification charged. A uniform bound would require an input construction controlling that ratio and the joint feasibility price on at least one minimum-preserving sequence. The fact that the unprepared shell contains many incompatible residues has no bearing on this ratio.

## Exact probability replay

On the previously studied \(n=8,p=337,\omega=191\) input, give each four-coordinate child squared-energy cap \(n\) and require a nonzero shared label. Take \(K=2048\) from the input bound \(N\le p-1\), and use four hashes. The two caps are imposed before measuring the original energy. Once given a label, select the least-energy left and right completions and break ties lexicographically. The finite replay implements bucket queries by scanning the ordinary left ball and solving for the right constant coefficient. It uses no precomputed table of shared labels.

An independent check after sampling found 304 feasible physical pairs, 256 distinct labels and 16 labels attaining the original minimum six. Counting all odd multipliers and the valid shifts at each label gives squared overlap \(0.999991292603\) with the ideal uniform-label product state. The heralding probability is \(0.031249728\), and the conditional minimum probability is \(0.062499953\). The uniform-label value is \(1/16\). The 64 measured samples in the classical simulation used 2,001 bucket calls and 38,967 right tail tests. A separate degree-four run at \(p=17\) acquired \(K=64\) by occupancy calibration before auditing the eight distinct labels. The replay checks the probabilities of the circuit by exact rational arithmetic; it does not implement quantum gates. [Replay](../code/experiments/projected_window_state.py)

At degree four, prime 17 and parent cap seven, eight labels cost five and eight cost seven after canonical completion. One cold bit per energy unit raises the ideal minimum probability from \(1/2\) to \(4/5\). At four hash tables, exact arithmetic gives conditional minimum probability \(0.799993762215\) and heralding probability \(0.039061269506\). A second run prices intervals of up to \(2^{160}\) tags by Euclidean floor sums. It found a minimum branch in five proposals. The large run verifies each returned key by interval arithmetic. [Cold-state replay](../code/experiments/cold_window_state.py)

When joint feasibility is expensive, the children can also share a random interval and optimize separately, or infer which labels to complete by matching expected values of input features. Their measured overlap and their costs are given in the [priority preparation](TOWER_PRIORITY_PREPARATION.md) and [direct projected-price source](STATE_PREPARATION.md#pricing-the-opposite-child-before-choosing-a-residue).
