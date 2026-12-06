# One preparation family for all additive tilts on a tower

Fix an input-described, finite, acyclic sum-product grammar. Each alternative at a node has at most two child occurrences. A complete derivation selects an alternative at every reached occurrence. Let \(S\) cover the written nodes, alternatives and coefficient bit sizes, let \(W\ge1\) bound the alternatives per node, let \(h\) be the longest dependency path in nodes, and let \(n_0\) bound the number of occurrences in any complete derivation. A balanced physical tower has \(h=O(\log n)\) and ordinarily \(n_0=O(n)\). For a shared sub-DAG, charge all occurrences in the unfolded derivation. Remove unproductive alternatives and handle empty roots first.

Let the local log weight of an alternative \(a\) at node \(v\) be
\[
                L_{va}(\theta)=c_{va}+\langle F_{va},\theta\rangle ,
                 \qquad \theta\in\mathbb R^d .
\]
The vectors \(F_{va}\) are exact rationals. Fixed offsets can be rational or have a priced upper approximation to a requested additive precision. The distribution \(P_\theta\) on complete derivations has probabilities proportional to the exponential of the sum of their local log weights. Isolated words, multiplicities, grade pins and other restrictions are those of the written grammar. If several derivations emit the same physical word, pushforward preserves the probability inequalities below. A clean coherent state on distinct physical words then requires the corresponding history erasure.

**Theorem.** For any \(0<\varepsilon\le1\), construct at most
\[
 \left(2+S W^2\,\mathrm{poly}\bigl(n_0,W,1/\varepsilon\bigr)\right)^{O(dh+h)}
                                                                  \tag{1}
\]
input-specified samplers. For every real \(\theta\) one of them, \(Q\), simultaneously satisfies
\[
                    Q(x)\ \ge\ e^{-\varepsilon}P_\theta(x)
             \qquad\text{for every complete derivation }x.        \tag{2}
\]
The bank, its probabilities, and the choices at every node can be computed within (1) times polynomial bit arithmetic, with bit lengths from the input, \(\log(1/\varepsilon)\), and the written grammar and derivation bounds. The magnitude of \(\theta\) is unrestricted. The result is useful when only a tiny portion of a Gibbs law passes the original physical verifier, since (2) controls that portion relatively.

## Building the cells in control space

Work from leaves toward roots. Partition control space into rational polyhedral cells. On each cell already processed, keep a rational affine upper approximation \(A_u(\theta)\) to the true log partition at every processed node. Start with no constraints. Use a positive rational step \(\eta\le\varepsilon/(16n_0)\), of comparable size, and a multiple \(T\) of \(\eta\) with \(We^{-T}\le\eta\) and \(T=O(1+\log(W/\eta))\). An integer or power-of-two upper bound obtained from bit lengths also suffices. Round the fixed offsets upward with error at most \(\eta\), if necessary.

At a new node set
\[
 S_a(\theta)=L^+_{va}(\theta)+\sum_{\text{child occurrences }u\text{ of }a}A_u(\theta).
\]
All \(S_a\) are affine on the current outer cell. Refine it simultaneously at all nodes of the new depth by the rational hyperplanes on which a pairwise gap \(S_a-S_b\) equals a grid value between \(-T\) and \(T\), including zero. In every resulting cell \(M=\max_a S_a\) is affine. For each alternative the clipped gap \(S_a-M\) rounded **upward** to the grid is a fixed \(j_a\in[-T,0]\). A gap below \(-T\) uses \(j_a=-T\). Every tie and threshold is covered by enumerating faces of the arrangement, with a fixed tie rule. Rational arrangements in \(d\) variables and their feasible faces in a specified rational cell have \((1+J)^{O(d+1)}\) enumeration cost for \(J\) input hyperplanes. This follows, for example, by incremental face splitting and rational linear feasibility, bounding the total faces by counting intersections and chambers on them.

Choose a cell-constant positive rational \(b_a\) with \(e^{j_a}\le b_a\le e^\eta e^{j_a}\). Set \(Z^+=\sum_a b_a\), \(Q_v(a)=b_a/Z^+\), and \(A_v=M+c_v\) with rational \(c_v\in[\log Z^+,\log Z^++\eta]\). All numerical exponentials are on a bounded scalar range; their rational enclosures require polynomial bit cost in \(T,\log(1/\eta),\log W\). The potentially unbounded \(M\) is kept as an exact affine function. Use shared dyadic denominator grids for constants and enclosures if needed. A stored slope is a sum over at most \(n_0\) original rational feature vectors; likewise log-offset bit growth is polynomial after this rounding.

Per outer cell there are at most \(O(SW^2(1+T/\eta))\) new hyperplanes at any depth. Splitting an already written cell only requires the locally affine formulas there. Multiplying this number of possible refinements over the \(h\) levels gives (1). It is unnecessary to take a global arrangement of all hyperplanes generated in unrelated cells. Fixed hard gates comparing written affine functions of the same controls can be included by cutting on their thresholds; after those cuts use the active productive alternatives in that cell. Charge extra written gates and propagate emptiness up the tree.

The same proof covers written polynomial log weights in the controls of degree \(g\), with exact rational coefficients outside the constant term. On each current region, \(S_a,M,A_v\) are polynomials of degree at most \(g\). At a refinement enumerate the realizable sign patterns of the new gap polynomials together with the constraints defining the current region, and retain the extensions of its existing signs. One region may be disconnected since all subsequent symbolic choices depend only on the recorded signs. The path to a region has accumulated at most \(O(hSW^2(1+T/\eta))\) tests, plus any written polynomial gates. Real sign-condition sampling including zeros costs \((1+gJ)^{O(d+1)}\) at a step with \(J\) such tests, with the usual coefficient bit costs. Total work still multiplies over only \(h\) refinements. This permits, for example, a one-parameter polynomial curve of energy tilts of polynomial degree without paying for one independent control per coefficient. [Real sign-condition sampling, Theorem 2.15](https://www.math.purdue.edu/~sbasu/raag_survey2011_final.pdf#page=11)

## Pointwise probability and tensor cost

Put \(z=\sum_a e^{S_a-M}\ge1\). Upward rounding and tail clipping give
\[
 z\ \le\ Z^+\ \le\ e^{2\eta}z+e^\eta W e^{-T}
                      \ \le\ e^{3\eta}z .
\]
The last inequality follows from \(W e^{-T}\le\eta\) and \(1+\eta\le e^\eta\). Consequently the new log-sum-exp adds at most \(4\eta\) of error beyond the approximate child scores, plus at most \(\eta\) for a local base offset. Induction using monotonicity and the maximum additive error of the child alternatives gives
\[
       0\le A_v-\log Z_v(\theta)\le 5\eta\, n_v ,
\]
where \(n_v\) is the maximum derivation size below \(v\), counting \(v\). Unbounded parameters do not affect this error. Moreover
\[
                     Q_v(a)\ge
       \exp\!\left(L_{va}(\theta)+\sum_u A_u(\theta)-A_v(\theta)\right).
\]
Multiply over a derivation. Every nonroot occurrence's \(A_u\) cancels at its parent. At the root this gives \(Q(x)\ge\exp(\sum L_{va}(\theta)-A_{\rm root})\), which proves (2) with slack. Thus one menu works on every input path, including paths of arbitrarily small probability. Limits of tilts on exposed faces are covered as well: any convergent sequence of distributions has a subsequence using one of the finitely many samplers, and (2) passes to the limit.

The same partition can process both child grammars and any written finite collection of proposals, using their total size. Distinct controls on different sources contribute their combined dimension. If a subsequent test uses \(t\) independent draws with the same controls, select **one** menu entry for the entire tensor, and set the construction tolerance to \(\varepsilon=1/t\). For any helpful control, every tagged \(t\)-record event then has probability at least \(e^{-1}\) times its probability under that control when using its cell. Guessing a cell uniformly costs one factor of the bank size, or try all cells. This covers arbitrary correlations in the test of the *sampled records* and requires no prescribed target or bound on the sign or height of the optimal tilt. Coherent preparation follows by writing a uniform cell index and using its rational conditional probabilities in reversible child rotations. Gate precision and any final original metric computation are separate costs. An efficiently computed local verifier can always be applied classically to the samples.

In particular, if **any** tilt of these child features achieves inverse-quasipolynomial overlap on the single-shared-site balanced allocations of some minimum, the random-child tensor recovers a minimum in quasipolynomial total time at logarithmic depth and polylogarithmic parameter dimension. The tilt and the minimizing word are both unknown to the algorithm. The same conclusion applies to the noisy common affine cloud theorem whenever its sampler and slice parameters have the stated bounds. Optimizing an upper meeting cost on a shared scalar key is another use of log-linear tilts. That optimization estimates a different quantity. [Random-side physical readout](RANDOM_SIDE_TOWER_TENSORS.md) · [Shared-key tilt and entropy](SHARED_KEY_TILT_PREPARATION.md)

The theorem covers a written feature family, including arbitrary controls on it. A worst-case preparation would also need to prove that such a family on an affordable tower has a successful member, or obtain a preserving physical cut after ruling the family out. Marginal feature counts alone do not establish that coverage.
