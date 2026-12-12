# One conditional bit: proof audit and the cost of producing it

Alexander Kolpakov

The [global parity reduction](GLOBAL_THETA_PARITY_BIT.md) passes the independent mathematical audit. It applies to every source in the original fixed-rank marked dyadic SVP problem, after the existing one-row compiler. It does **not** provide a quasipolynomial implementation of its conditional-bit oracle. The bit is easy to read from a word, and its conditional bias is constant, while producing the relevant distribution remains an optimization problem.

## The audited reduction

For a source coefficient graph with integral squared minimum \(\mu\), append a sentinel lane \(y\) with source metric
\[
 E(y,u)=S\|y\|^2+2\|Gu\|^2,\qquad S=2B+1.
\]
If \(\mu\le B\), every minimum has \(y=0\). If \(\mu\ge B+1\), every minimum has \(u=0\) and \(y\) a signed monomial. Consequently the parity of the **sum of the coefficients** of \(y\) distinguishes the cases. The constant coefficient alone would not: most signed monomial rotations have zero constant coefficient.

The alternating rounded factors in the primary proof have prescribed entries modulo the full ring \(2R\), not just modulo its residue field. Their cleared product is \(\operatorname{diag}(I,0)\) modulo \(2R\). The final fixed row operation therefore preserves \(y\) in the first physical lane coefficient by coefficient. The top minor is a unit modulo \(2R\), hence modulo every power of two. Together with the exact determinant this proves equality with the recovered one-row graph, rather than merely containment in it. The real scalar roots define a target matrix and can be enclosed rationally; the rounded unitriangular product itself has exact determinant one.

Let \(e=\min_{z\ne0}E(z)\), so \(1\le e\le S\). With relative operator error \(\varepsilon\le1/[100(S+2)]\), a chosen source minimizer has physical energy at most \(\lambda(1+\varepsilon)^2e\). A source word at grade \(e+t\), \(t\ge1\), has energy at least \(\lambda(1-\varepsilon)^2(e+t)\). Their difference is at least \(\lambda t/2\). Packing in the source metric bounds the number of words through \(e+t\) by
\[
 (1+2\sqrt{1+t/e})^D\le4^{Dt}.
\]
Thus \(\lambda\ge4D+16\) bounds the total weight of all higher source grades, relative to that one minimizer, by \(1/255\). This includes arbitrarily large words. All source minimizers have the same bit, so changes in their relative weights do not matter.

The required oracle distinguishes conditional probabilities below \(1/100\) and above \(99/100\). Constant statistical accuracy and logarithmically many independent repetitions suffice. With such a bounded-error oracle, the existing value-to-search reduction yields bounded-error search after budgeting error across its calls. Checking that an output belongs to the lattice does not, by itself, make its claimed optimality zero-error.

The frozen [classical replay](global-sentinel-replay/AUDIT.md) tests actual rounded graphs at source thresholds below, equal to, and above the true minimum. It verifies parity transport, determinant/index, exact rational metric bounds, and the resulting global separation. An [independent replay](../../../code/research-audits/dyadic-single-row/global-sentinel-replay/root-replay.json) reproduced every non-timing field: 16,875 augmented-box candidates, 192 full coefficient-parity tests, and winning bits \(1,0,0\) at cutoffs \(3,4,5\). It does not evaluate a quantum state or implement the conditional sampler.

## Prior and the normalization cost

Sampling a sufficiently narrow centered Gaussian **with zero removed** was already known to be polynomial-time equivalent to exact SVP: see Stephens-Davidowitz, [*Discrete Gaussian Sampling Reduces to CVP and SVP*, §1.2, footnote 2](https://arxiv.org/pdf/1506.07490#page=5). That prior equivalence uses selectable width and returns a word. Here the additional construction fixes the nome, confines the query to canonical dyadic graphs, and needs only one fixed physical bit with constant conditional accuracy.

Write
\[
 Z_+=\sum_{v\ne0}2^{-q(v)},\qquad
 \beta=\frac{Z_+}{1+Z_+}.
\]
An ordinary centered draw is nonzero with probability \(\beta\). Always returning zero has total-variation error exactly \(\beta\), so a constant-error centered sampler need reveal nothing on these inputs. Rejection requires \(1/\beta\) draws on average. With reversible state preparation and its inverse, standard [amplitude amplification](https://arxiv.org/abs/quant-ph/0005055) uses order \(1/\sqrt{\beta}\) calls.

For copies of a coherent centered state
\[
 |\psi\rangle=\sqrt{1-\beta}\,|0\rangle+\sqrt\beta\,|\eta\rangle,
 \qquad \langle0|\eta\rangle=0,
\]
the trace distance of \(k\) copies from the all-zero state is
\(\sqrt{1-(1-\beta)^k}\le\sqrt{k\beta}\). This prices observations from those copies; it is not a lower bound on computation using the written graph.

The [leading-exponent bound](LEADING_THETA_EXPONENT.md) gives \(Z_+\le2^{-\mu_{\rm out}+3D}\). Rejection and ordinary amplification can therefore be enormous even though the requested conditional bit is almost deterministic. Written bit length and numerical \(\mu_{\rm out}\) must not be interchanged.

There is an equally explicit cancellation in ordinary character readout. Let \(Z=1+Z_+\), and \(C=\sum_v(-1)^{\phi(v)}2^{-q(v)}\), where \(\phi(0)=0\). Then
\[
 p=\frac{Z-C}{2(Z-1)}
   =\frac{1-C/Z}{2\beta}.
\]
Estimating the centered character \(C/Z\) to ordinary constant additive accuracy does not estimate \(p\). This particular ratio computation needs errors on the scale of \(\beta\). A direct computation of \(p\) could avoid this cancellation, but none follows from writing the ratio.

## An exact price for two whole-block conditional updates

Consider any product of two centered weighted blocks \(Y,U\), with positive masses
\[
 a=\sum_{y\ne0}w_Y(y),\qquad b=\sum_{u\ne0}w_U(u),
 \qquad w_Y(0)=w_U(0)=1.
\]
Condition on \((y,u)\ne(0,0)\). Form the mathematical heat-bath updates which resample each entire block conditioned on the other.

Resample \(U\) and then \(Y\). The indicator of \(Y\) being nonzero is a two-state Markov chain with transition probabilities
\[
 P_{0,1}=\frac{a}{1+a},\qquad
 P_{1,0}=\frac{b}{(1+a)(1+b)}.
\]
Its nonconstant eigenvalue is exactly
\[
 \gamma=\frac1{(1+a)(1+b)}.
\]
The conditional correlation has rank two: every nonzero value of one block induces the same conditional law on the other block. Hence the squared nontrivial principal cosine between the two Gibbs conditional-projection spaces is \(\gamma\). The two-update spectral gap is
\[
 1-\gamma=\frac{a+b+ab}{1+a+b+ab}=\beta,
\]
precisely the nonzero probability in the unconditioned product.

On the sum of the two projection spaces, the product of their reflections has a nontrivial eigenphase \(2\arcsin\sqrt\beta\). A generic bounded spectral filter implementing the full stationary projector must resolve that phase, costing order \(1/\sqrt\beta\) conditional reflections. The common orthogonal complement must first be excluded; the reflection product is also the identity there.

This is a price for alternating updates and full stationary projection. It is not a lower bound for every bit-measurement circuit, for a particular starting state with negligible amplitude on the slow mode, or for a changing-temperature procedure.

**An addressable conditional-preparation oracle is stronger.** If the entire source block can be prepared at a deliberately chosen sentinel label \(y=0\), one obtains a nonzero source Gaussian directly. At sufficiently low temperature this already solves the source problem. Thus the small gap must not be advertised as a lower bound on the number of calls to such an oracle. That high-dimensional conditional preparation is precisely an unpriced resource; the repository's priced integer-line preparations do not supply it.

## The small gap persists on actual rounded universal outputs

The exact calculation above uses a product law. Its gap consequence also holds on actual compiled graphs, where rounding destroys independence.

Let the original graph modulus be \(Q\), so \(\mu\le Q^2\) from its explicit output-axis word. Strengthen the compiler accuracy to
\[
 \varepsilon\le\frac1{100(S+2Q^2+2)},\qquad \lambda\ge4D+16.
\]
This still costs only polynomial written bits and imposes no source promise. Write \(\alpha=(1-\varepsilon)^2\), \(\kappa=(1+\varepsilon)^2\). The physical metric obeys \(\lambda\alpha E\le q\le\lambda\kappa E\) everywhere.

The three frozen matrices also pass these stricter exact rational inequalities without changing a single rounded coefficient; the [additional arithmetic check](../../../code/research-audits/dyadic-single-row/global-sentinel-replay/root-strong-rounding.json) records the positive principal minors. This verifies the strengthened hypothesis on those fixtures, separately from their original protocol.

For an integral lattice of dimension \(d\), squared minimum \(m\ge1\), and inverse temperature \(t\ge2d+1\),
\[
 \sum_{v\ne0}2^{-tq(v)}\le4^d2^{-tm}.
\]
The first shell has at most \(3^d\) points by packing. The grade-\(m+j\) contribution for \(j\ge1\), divided by \(2^{-tm}\), is bounded by \(4^{dj}2^{-tj}\); its sum is at most one.

Let \(A,B,C\) denote the actual physical masses of \(y\ne0,u=0\), \(y=0,u\ne0\), and \(y\ne0,u\ne0\). The two source block minima are \(S\) and \(2\mu\). Bounding \(C\) by the product of the two source partition bounds and lower-bounding each pure sector by one witness gives
\[
 \begin{split}
 C/A&\le4^D2^{-\lambda[\alpha(2\mu)-4\varepsilon S]},\\
 C/B&\le4^D2^{-\lambda[\alpha S-8\varepsilon\mu]}.
 \end{split}
\]
The strengthened accuracy makes the bracketed quantities at least \(\mu\) and \(S/2\). Since \(\mu\ge1\) and \(S\ge3\),
\[
 C/A,\ C/B\le2^{2D-\lambda}.
\]

Under the punctured physical law, the two zero-occupancy indicators have squared correlation
\[
 \frac{AB}{(A+C)(B+C)}.
\]
They are test functions for the two conditional-expectation spaces. The supremum nonconstant squared principal cosine is at least this value. Consequently the two-block heat-bath gap is at most
\[
 1-\frac{AB}{(A+C)(B+C)}
 \le C/A+C/B\le2^{2D+1-\lambda}.
\]
The Rayleigh argument also applies to the infinite state space; it does not presume that the extremal spectral value is an eigenvalue.

This is a statement about an actual strengthened universal compiler, allowing every original source. It excludes a uniform large-gap argument for these two partitions, even if their updates could be performed for free. Different partitions, deliberately selected conditional labels, joint transitions, and observable-specific operations remain possible.

## A bit-specific obstruction with a cheap joint repair

The separate [two-lane transport control](TWO_LANE_THERMAL_PARITY.md) makes a stronger operational distinction than a stationary spectral gap alone. Its actual graph has physical basis
\[
 M=\begin{pmatrix}s&s+3\\s&3-s\end{pmatrix},\qquad
 Q=2s^2,\quad H=(3-s)/(s+3)\pmod Q,
\]
for a sufficiently large dyadic \(s\). The first physical coefficient-sum bit is \(y(1)\bmod2\). The \(x\)-axis roots have squared energy \(2s^2\), the \(y\)-axis roots \(2s^2+18\), and all other nonzero words have coefficient energy at least two. The Gram lower bound \(E\ge(2s^2-6s)(\|x\|^2+\|y\|^2)\) separates those other words.

At inverse temperature \(1/s\), the punctured law assigns almost half its mass to the wrong, odd roots. At inverse temperature one their mass is below \(2^{-18}+2^{-s}\). A complete update of either one free lane cannot move directly between the two root axes. From a root its exit probability is at most \(2^{-s}\), uniformly over temperatures at least \(1/s\). Thus even adapting the lane and temperature does not move the observed bit quickly by these classical updates.

The coherent statement follows from the same geometry. If \(\Pi\) projects to the odd roots and \(P\) is either conditional Gibbs projector, the orthogonal fiber decomposition gives \(\|(1-\Pi)P\Pi\|\le2^{-s/2}\). Each conditional reflection changes the probability of \(\Pi\) by at most \(2^{1-s/2}\). Starting at the stated intermediate square-root law, any circuit of these controlled reflections and gates preserving \(\Pi\) needs order \(2^{s/2}\) reflections to reproduce the cold bit to constant accuracy. Postselection has to be charged separately.

On the **same input**, swapping \((x,y)\) with \((y,x)\) pairs the two competing roots. A two-point heat bath at the cold temperature sets their odds to \(1:2^{18}\) in one polynomial-bit operation. The exceptional nonroot mass is negligible. This is a priced positive repair on an explicit easy family, not an unrestricted acquisition algorithm. It shows why neither an expensive schedule nor a slow coordinate-update chain is a lower bound for arbitrary graph-guided moves.

Extending that repair by invertible \(R\)-linear changes alone does not give general coverage. In the primary theorem's separate content control, \(Q=16\), \(H=1+8(X^{n/8}-1)\), and the physical minimum is eight. Its free-coordinate minima have content ideal \((2,1-X^{n/8})=\pi^{n/8}R\), although their integer coordinates have gcd one. At sentinel cutoff eight, the true minimum has bit zero; the smallest unit-content words are instead the bit-one sentinel roots. The two normalized laws therefore give opposite bits. This checks the need to distinguish ordinary integer primitivity from unit module content. The example itself is easy; the conclusion concerns the restricted moves and replacement distribution.

## Reconcile with the existing cooling work

The repository already supplies a uniform nonzero finite-box state, a polynomial-length temperature grid, and a product of ideal adjacent-state overlaps at least \(7/8\). The entropy argument in [*Annealing by projections onto physical fibers*](../../NAMED_FIBER_ANNEALING.md) charges numerical heights through their bit lengths. That note also prices coherent conditional preparation on integer-line fibers. The missing operation is the implementable projection or thermal response, not the existence of the grid.

[*Cooling route*](../../COOLING_ROUTE.md) proves that diagonal energy filters without intervening redistribution preserve the total successful shortest-vector weight; their normalization factors telescope. [*Total cooling bound*](../../TOTAL_COOLING_BOUND.md) separately charges restoration success and the probability of occupying a minimum-bearing coset. None licenses free conditioning.

The next useful operation must move probability between competing words or sectors using the actual input. It need not prepare the whole Gibbs state. A bit-specific argument is acceptable if it prices its initial state, actual transitions, accumulated error, and final bias. Naming another ratio or cooling schedule does not supply that operation.
