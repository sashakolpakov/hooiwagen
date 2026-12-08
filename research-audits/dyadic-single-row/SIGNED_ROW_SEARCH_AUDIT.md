# Signed-row search: coverage, cost, and the affine boundary

Alexander Kolpakov

The [signed-row algorithm](SIGNED_ROW_BASIS_SEARCH.md) recovers the entire first shell from a supplied diagonally dominant Gram. Its proof and finite construction pass the independent checks below. It does not give a uniform quasipolynomial algorithm on arbitrary marked inputs. The [affine MaxCut reduction](AFFINE_SIGNED_DOMINANCE_LIMIT.md) and [prior audit](SIGNED_DOMINANCE_PRIOR.md) delimit the conclusion. No numerical experiment was repeated.

## Coverage and finite work

For integral rows, capacities and a lower form \(Q=\sum_e c_e a_e^{\mathsf T}a_e\preceq G\), a packing of full-rank row bases with masses \(p_B\) and total mass \(s\) satisfies
\[
 \sum_Bp_B\|A_Bx\|^2\le q_G(x).
\]
Each shortest integer vector therefore has integer squared reading norm at most \(\mu/s\) in some supported basis. This concerns squared readings, not just support size, and needs no ternary truncation theorem.

A signed-edge-and-pin flat of rank deficit \(m\) has \(m\) disjoint signed-component kernel axes, each of energy at least \(\mu\). An outside row contributes at most four times its capacity to their summed energies. Thus \(m\mu\le4c(E\setminus F)\) and optimal packing mass \(\nu\ge\mu/4\). Pins, unbalanced components and inconsistent internal edges are included. A packing with \(s>4\nu/5\) suffices through reading grade four, since the average is strictly below five and grades are integers. Enumerating at most four unit readings or a single reading of magnitude two, solving exactly, rejecting fractional and zero answers, and repricing recovers every minimum.

The canonical three-edge example \(M(x_1-x_2)^2+M(x_2-x_3)^2+c(x_1+x_3)^2\), with \(M>4c>0\), has unique basis mass \(c\) and minimum \(4c\). The constant is sharp. After processing reading grades through \(k\), an incumbent \(b<(k+1)s\) certifies the entire first shell, including ties.

The finite price-update construction also checks. At trial \(\theta\), deletion loses less than \(\theta/32\) capacity; if \(\nu\ge33\theta/32\), closure of remaining deficient flats proves retained strength at least \(\theta\). Retained normalized capacities satisfy \(a'_e\ge1/(32E)\). For \(\eta=1/(1024E)\), each update has \(\eta/a'_e\le1/32\). Total price after \(T\) steps is at most \(E e^{\eta T}\), while a row used \(m_e\) times has price at least \(\exp(32\eta m_e/(33a'_e))\). The stated \(T=32768E\lceil\log_2(2E)\rceil\) gives \(m_e/T\le(33/32)^2a'_e\). A successful trial therefore has verified mass at least \((32/33)^2\theta\). Trial spacing guarantees acceptance before \(\theta\) falls below \((32/33)^2\nu\); earlier acceptance only improves this bound. The accepted mass exceeds \(4\nu/5\).

Trials, rational price bit lengths and supported bases are polynomially bounded. There are \(O(D^4)\) readings per basis. Failed trials, fractional candidates, duplicate answers, zeros and exact repricing are included. These are proved work bounds, not measured success rates. The arbitrary-Gram comparison \(G\preceq A\preceq\kappa G\) yields sufficient grade \(\lfloor5\kappa\rfloor\) and cost \(D^{O(\kappa)}\operatorname{poly}(\beta)\); no uniform small \(\kappa\) is proved.

## Trace lists and affine strides

Every nonzero integral row has dual squared length at least \(\mu^\#\), so
\[
 D\ge\operatorname{tr}(G^{-1}Q)
 \ge\mu^\#\sum_e c_e\ge D\mu^\#s.
\]
Thus \(s\le1/\mu^\#\), even with every trace-recovered row and an optimal packing. On self-dual inputs with \(\mu=\Omega(D)\), the average-based grade bound is \(\Omega(D^2)\). A particular winner could have much smaller readings in a specially acquired basis; this inequality does not rule out acquiring one by another method.

The [affine signed-subset operation](SIGNED_ROW_AFFINE_AND_NONLINEAR.md) is a genuine supplier from a supplied guard and row basis. Choose the least \(t\) with \(N_t=2^t\binom Dt\ge2H\). Then \(N_t\le4DH\). Conditional resampling within labels in \(M^\#/L^\#\) has nonzero-difference probability at least one half and expected energy at most \((2t/D)\sum_i\|v_i\|^2\). Explicit same-label differences therefore include a dual word of energy at most \(4t\sum_i\|v_i\|^2/D\), or \(4t/s\) for a least-trace packed basis.

A safe exact implementation bound is \(O((DH)^2\operatorname{poly}(D,\beta))\) bit operations, including row-Gram setup, Smith-coordinate labels and difference pricing. The quadratic shorthand suppresses dimension factors. For quasipolynomial \(H\), \(t=O(1+\log H/\log D)\). The affine offset is unused. This operation neither acquires a minimum-bearing class nor gives a uniform approximation without a lower bound on \(s\); for general lattices it returns a dual word only.

## Affine boundary and prior

The separate MaxCut reduction has dyadic degree \(O(v^3)\), polynomial bit cost, no prime-supply assumption, and free ring rank one. Its supplied invariant Gram is strictly diagonally dominant. Exact parity clamping proves
\[
 \operatorname{dist}_G(t,\mathbb Z^N)^2
 =\frac{(2m+1)v+2m}{4}-\operatorname{MaxCut}(H).
\]
On the same inputs, the unshifted first shell is exactly the \(2N\) signed coordinate axes of energy \(2m+1\). The hardness concerns arbitrary affine targets, not first SVP or selected minimum-bearing classes. The metric is supplied, not the ordinary coefficient metric on the ring itself. NP-hardness does not unconditionally exclude a quantum quasipolynomial solver; such an all-target solver would also solve MaxCut in that time.

Cong, Xu and Zhao's cogirth-strength theorem already implies full-shell recovery with reading bound eight. The direct component proof sharpens it to four. The prior audit distinguishes unsigned min-cut and totally unimodular zonotopal CVP results; no unverified Fuchs attribution is used. The unrestricted original target remains unresolved.

## Classical sparse fractions from a supplied incumbent

The [classical binomial-pivot theorem](CLASSICAL_BINOMIAL_PIVOT.md) gives an actual operation: return a word of at most half the incumbent energy, or the exact optimum among fractions with an s-site numerator and arbitrary-height rational binomial denominator. Cost is n^O(s) 2^O(s²) poly(beta). The gain over the earlier [general sparse-fraction search](SPARSE_INCUMBENT_FRACTIONS.md) is classical preparation for this smaller denominator family, not the first height-independent fraction search.

The section-index bound, cyclic binomial quotient and auxiliary-polynomial inequalities check. For several sites, inactive cancellation must be applied to delta times x, where delta is the saturated-section index. Gauss's lemma and the dominant-end coefficient recurrence make the canceled terms integral with the permitted supports. Subtracting them leaves an integral word on the active lower-field lines; its energy is not assumed small. The annihilator therefore gives equation (4) without an omitted factor. With h active lines and u the smallest site count, hu is at most s. The exponent saving is at least 3m/(8u), while the logarithmic prefactor is O(h²mu+s²+log(m+1)); their ratio is O(s²). Large active sections use polynomial-time LLL and normal forms; exact SVP/CVP is confined to dimension at most 9s. The rational relation test enforces true family membership. No finite replay was duplicated.

The binomial-chain obstruction uses the ordinary coefficient cube and a nonunit trinomial incumbent. All rational binomial fractions have uniform valuations at the chosen reciprocal prime sites; a winning multiplier does not. Logarithmically many reciprocal trinomials nevertheless express that multiplier, with polynomial coefficient bit length. The localization and norm identities have earlier repo antecedents. This is a move-set distinction, not an SVP lower bound. Half-cost restarts have polynomially many stages, but coverage of a global winner need not persist after changing the incumbent; neither termination nor the restricted optimum certifies unrestricted shortestness.

## Wall bisection and its first overshoot

[Lehmer metric walls](LEHMER_METRIC_WALLS.md) passes independent audit. The reference must stay fixed during bisection. If its fraction family contains a winner in the next open chamber, strict improvement is exactly t>t*: the covered entering word beats the reference forever afterwards by linearity. Either an exact family optimum or an outside-family half-cost word correctly answers each probe.

After common integer scaling, endpoint row-sum bound C and reference cap B bound relevant endpoint grades by BC^D, hence intersection denominators by 2BC^D. Polynomially many bisections isolate the wall. A final probe within C^-D/16, before another distinct intersection, puts every nonzero word above 7/8 of the wall minimum and the reference below 9/8 of it. Half-cost output is impossible there; the exact family optimum is a global right-hand winner by coverage. No wall parameter is needed by earlier calls. The finite replay was not rerun; it supplies coverage for that specific path and its orthogonal extensions only.

The [signed-row first-wall algorithm](PRICED_FIRST_SHELL_WALL.md) also checks. Padding is positively homogeneous and convex, so pre-wall comparators are controlled by the prefix endpoints. After a negative probe a, an overshoot s in [a,2a] has the inherited signed diagonally dominant comparator

    G_s <= 2 A(G_a) <= 2 K G_s.

Retain it through all bisections. This avoids charging a remote endpoint past the first positive probe. Complete-shell queries include endpoint-only ties. The resulting D^O(K) operation can avoid a large initial near-shell list, but it proves no uniform small K.
