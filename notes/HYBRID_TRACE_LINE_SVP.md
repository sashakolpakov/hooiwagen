# Computing the whole short ball by searching for values and lines

[Reference chapter on short cyclotomic balls](../manuscripts/reference/main.pdf#nameddest=ref:cyclotomic-balls) · [Source and certificate](../references/manuscript-editions/2026-12-12-layout/hybrid-trace-line/hybrid-trace-line-source.zip)

**Theorem.** Let \(n\) be a power of two. Let \(G\) be any positive integral Gram matrix of a rank-one lattice over \(R=\mathbb Z[\zeta_{2n}]\), supplied together with the matrix for multiplication by \(\zeta_{2n}\). Put \(g=(\det G)^{1/n}\) and fix the rational number
\[
                            C=1.733615 .
\]
A bounded-error quantum algorithm lists every nonzero word of squared length at most \(Cg\) in \(n^{O(\log n)}\operatorname{poly}(\beta)\) time, where \(\beta\) is the input bit length. When the squared minimum is at most \(Cg\) this gives exact SVP and every minimizing vector. The algorithm allows every ideal class and every invariant metric. The earlier optimized ordinary trace guarantee reaches every fixed constant below \(c_*=1.73361051698464779\ldots\). The numerical gain of about \(4.48\cdot10^{-6}\) is small. The proof identifies a second algorithm that succeeds where the scalar argument attains equality. The limiting scalar constant and its unique optimizing distribution are classical in the Schur–Siegel–Smyth trace problem. The algorithmic ingredient here is the half-degree line search and its uniform combination with value recovery. [Orloski, Talebizadeh Sardari and Smith, Corollary 1.4](https://arxiv.org/html/2401.03252v3) A separate shifted trace bound reaches 1.7342 under an additional cap membership hypothesis. [Earlier trace theorem](TRACE_BOUND_EXACT_SVP.md) · [Optimized constant](research-audits/original-target-2026-12-05/continuation/TRACE_CONSTANT_PARAMETER_AUDIT.md) · [Shifted hypothesis](SHIFTED_TRACE_BOUND_EXACT_SVP.md)

## The two searches

Recover rank-one ideal coordinates \((I,\alpha)\) by rational linear algebra. For any nonzero word let \(b=\alpha x\bar x\), so its squared energy is \(q(x)=\operatorname{av}(b)\), the average over field embeddings. The fractional ideal \(V=\alpha I\bar I\) has norm scale \(g\). Write \(X=b_\sigma/g\) for a uniformly chosen embedding and \(X'\) for an independent sample. Its law \(\mu\) satisfies
\[
       \mathbb EX\le C,\qquad \mathbb E\log X\ge0 .
\]
The latter follows from the integrality of the ideal \((b)/V\). Two functionals on laws with these moments govern the search:
\[
   E(\mu)=\mathbb E\log|X-X'|,\qquad
   J(\mu)=\mathbb E\log\max(X,X').
\]
Every finite empirical law has energy minus infinity. Uniform running time requires one fixed collection of tests covering all degrees and all possible limits of these laws.

A scalar test returns field values \(b\) as roots of a polynomial from a canonical filtration. The next section proves that every law of negative energy has a neighborhood on which a fixed scalar metric succeeds. A line test lists half-degree subspaces containing the original word, using the same filtration on a different module. It succeeds whenever \(J(\mu)\) is below \(\log2\) with fixed slack. In the line test write \(T=\log b_\sigma\), \(S=T-\log b_{\sigma\tau}\), where \(\tau(\zeta)=-\zeta\). With independent copies, \(\mathbb E|S-S'|\le2\mathbb E|T-T'|\). The moving part of the ideal of the word ratio \(x/\tau x\) has norm \(D\le N((x)/I)\). Hence
\[
       (2/n)\log D+\tfrac14\mathbb E|S-S'|
       \le \mathbb ET-\log g+\tfrac12\mathbb E|T-T'|=J(\mu).
\]
This uses no assumption about the dependence of two Galois partners. The line lemma gives a bounded menu of rational polynomial metrics whenever the left side is strictly below \(\log2\). Each retained linear root gives a saturated half-degree child. The affine module modulo two is constructed before knowing any shortest word or its cofactor. [Line lemma and its complexity](PROJECTIVE_RATIO_NORM_DESCENT.md)

## Why the tests cover every law

For the earlier maximizing parameter \(u=0.3144808694\ldots\), put \(\lambda=(1+u)/c_*\). The Laguerre determinant bound controls the functional \(E(\mu)-\lambda\mathbb EX+u\mathbb E\log X\). Its equilibrium measure \(\rho\) is the rescaled Marchenko–Pastur law with shape \(1/(1+u)\) and mean \(c_*\). If \(D_0=-E(\mu-\rho)\) is the squared Fourier energy distance, the variational inequality gives
\[
                    D_0+E(\mu)\le \lambda(C-c_*).
\]
The deduction uses the ordinary Laguerre inequalities and the explicit Cauchy transform of the equilibrium density. This equilibrium law enters through a deterministic extremal problem; the input need not be random. [Proof of the inequality](HYBRID_TRACE_EQUILIBRIUM.md) · [Historical source for the Laguerre equilibrium measure](https://maths.ucd.ie/~noconnell/pubs/cmos19.pdf#page=24)

Outward-rounded integration gives \(0.687971<J(\rho)<0.688040<\log2-1/200\). Keep the nonnegative equilibrium potential gap \(Q(x)\) in the preceding inequality, so \(D_0+E(\mu)+\mathbb E Q(X)\le\lambda(C-c_*)\). Above 9 its derivative is at least \(2/x\), as follows from the explicit transform. Hence \(2\log^+(x/9)\le Q(x)\). Averaging the signed measure \(\mu-\rho\) over planar rotations contracts its energy norm. The logarithmic potential of a uniform circle of radius 9 is \(\log\max(9,|x|)\). Testing against the radialized equilibrium measure minus this circle gives, when \(E(\mu)\ge-10^{-8}\),
\[
 J(\mu)\le J(\rho)+2\sqrt{S(\log9-J(\rho))}+S,\qquad S=\lambda(C-c_*)+10^{-8}.
\]
At the stated rational cap the right side is below \(\log2-1/2500\). Thus every feasible law either has strictly negative scalar energy or satisfies the line criterion with a uniform margin. No independence of Galois partners was used. [Stability bound](HYBRID_TRACE_STABILITY.md) · [Interval-arithmetic certificate](../code/experiments/marchenko_pastur_max_log.py)

## A finite, effective collection of scalar metrics

Fix a law \(\mu\) of negative energy, allowing atoms and unbounded support. For \(\epsilon>0\), let \(\nu\) be its convolution with the uniform law on \([0,\epsilon]\). Then
\[
    \limsup_{\epsilon\downarrow0}
       \{2E(\mu,\nu)-E(\nu)\}\le E(\mu),
\]
where the mixed energy uses independent samples. Indeed, at a difference \(t=x-x'\), the averaged kernels \(\mathbb E\log|t-\epsilon U|\) and \(\mathbb E\log|t+\epsilon(U-U')|\), for independent uniform unit-interval variables, both differ from \(\log\max(|t|,\epsilon)\) by a bounded absolute constant. This follows by rescaling for \(|t|\le2\epsilon\), using bounded densities, and by direct comparison outside. Twice the first kernel minus the second tends to \(\log|t|\), including minus infinity at zero. An integrable upper bound is a constant plus \(\log(1+x+x')\). Reverse Fatou proves the claim.

Choose a fixed \(\epsilon\) making the difference negative. Take independent nodes \(a_1,\ldots,a_d\) of law \(\nu\), set \(P_i(t)=\prod_{j\ne i}(t-a_j)\) and \(\Delta=\prod_{i<j}|a_i-a_j|\). The normalized scalar metric making these polynomials orthonormal succeeds whenever
\[
           -d^{-1}\log\Delta+\int\log\|(P_i(t))_{i=1}^d\|_2\,d\mu(t)<0.       \tag{1}
\]
The determinant follows by evaluating these polynomials at the nodes. The local norms on a fractional ideal and the direction of the determinant inequality are those in the repository interpolation lemma. In expectation the first term is \(-(d-1)E(\nu)/2\). The second is at most \(d E(\mu,\nu)+O(\log(d+1)+|\log\epsilon|+1)\): omit the nearest node from the product, and bound the expected positive part of the negative log of its distance by integrating \(\min(1,2d t/\epsilon)\) at distance \(t\). Thus for some fixed \(d\) there is a tuple of distinct nodes giving (1). Small perturbations preserve it, so rational nodes suffice. For such a tuple the integrand is continuous, bounded below and grows only logarithmically at infinity. Its expectation is continuous under weak convergence on the mean-bounded class. [Scalar metric, local determinant and rational scaling](UNEQUAL_FILTER_HIDDEN_SVP.md)

The laws on \([0,\infty)\) with first moment at most \(C\) and log moment at least zero form a compact set in the weak topology. The mean bound gives tightness. The log moment is upper semicontinuous there, by truncating at zero and controlling the positive tail by the mean. The same argument for the product law gives upper semicontinuity of \(J\). The strict line test and the open sets (1) therefore have a finite subcover, with uniform positive slack after decreasing the margins if necessary.

Here is an effective offline way to obtain a valid collection, so the runtime has no hidden advice about the lattice. Enumerate finite rational node menus, dyadic positive margins, and grids of increasing precision. Accept a menu only upon certifying that no law can fail all its tests. For this certificate clip \(X\) to \([\eta,R_0]\) and round to a rational grid. The mean of the resulting atomic law is at most \(C+\eta+\text{mesh}\). Upper clipping decreases the log moment by at most \(C/(eR_0)\) and decreases the max-log expectation by at most \(2C/(eR_0)\), by \(\log(x/R_0)\le x/(eR_0)\) on the tail. Lower clipping only increases these two statistics. Bound the logarithmic change from interior rounding using \(\text{mesh}/\eta\). The scalar integrands in (1) are computable continuous functions. Their rounding errors on a compact interval can be enclosed by rational intervals for their derivatives. Their tail errors are uniformly small by the mean bound and logarithmic growth, including the change from replacing a tail sample by \(R_0\). In particular one can use rational relaxations with total error tending to zero.

On the finite probability simplex the first moment, log moment and scalar objectives are linear in the masses, and the max-log expectation is quadratic. Use rational outward enclosures and real quantifier elimination to reject the existence of a distribution meeting all the relaxed failure inequalities. This check is sound on arbitrary inputs. For the strict finite cover it terminates: otherwise, increasingly fine atomic counterexamples have a weak limit of mean at most \(C\); upper semicontinuity preserves the lower failure bounds on the log statistics and continuity preserves the scalar failure bounds. This contradicts the cover with slack. The dovetailed search has a finite cost independent of \(n,\beta\). No practical bound for that constant is asserted. To use a rational field scale in (1), approximate \(g\) with fixed relative precision. For each finite tuple, \(t(d/dt)\log\|(P_i(t))\|\) is bounded on \([0,\infty)\): the sum of squares has no real zero and the logarithmic derivative has a finite limit at infinity. A computable bound on it and the finite degree control both the change in the integrand and the scalar determinant. Use part of the certified slack.

## Recursion, verification, and a limitation

At each node with field degree \(m\), keep the original physical cap. For each scalar polynomial returned, factor over the field, check total positivity and membership in \(V\) (the cofactor \((b)/V\) need only be integral), and call prescribed-norm completion only for a verified scalar with normalized cofactor at most \(C<2\). Every scalar within the physical cap satisfies this condition by arithmetic-geometric mean. The completion lists all realizing words with bounded error. Also generate each saturated child from the line tests. Every sublattice of a rank-one marked lattice has normalized covolume at least that of its parent: its first canonical filtration term is scalar-stable, and the scalar acts irreducibly. Hence every true child satisfies \(g_{\rm child}\ge g_{\rm parent}\), so the **same cap still lies in the proved range**. In a child recompute its own ideal, metric and tests. Distinct words may use different branches. At Gaussian degree the rank is two over the integers and exact enumeration finishes. Test each returned word in the original Gram and remove duplicates. [Completion below two](DYADIC_NORM_COMPLETION.md) · [Physical recursion and height control](BINARY_FORM_DESCENT.md)

At each step the number of rational metrics, their ranks, degrees and algebraic branching limits are absolute constants. The tree thus has polynomially many vertices in \(n\), and depth at most \(\log_2 n\). Use \(O(\log^2(2n))\) independent repetitions per bounded-error call, retaining unions of lists; even allowing distinct outputs on each repeat gives at most \((O(\log^2(2n)))^{O(\log n)}\) attempted nodes. Equivalently, bound each subroutine's list size and boost agreement for its canonical output. All surviving coordinate descriptions can be refreshed in the original lattice. Discard a child whose squared determinant scale exceeds the cap, since a word there has \(q\ge g_{\rm child}\) by rank-one semistability. An integral scaling of the original Gram, the cap and the resulting determinant bound control the bit length of an LLL-reduced basis of each retained intersection by a fixed polynomial in the original size. Bound and charge spurious outputs by the per-call budget. These are the same bit controls as in binary-form descent. The scalar calculations and fixed-rank quantum calls therefore take the claimed time for the whole tree. The outer error bound concerns completeness of the output list.

There is a simple limit to this style of fixed first-stage list. In the ordinary coefficient lattice \(R\), take the words \(1+\zeta^j\) for odd \(1\le j<n\). At cap 2 their Hermitian values \(2+\zeta^j+\zeta^{-j}\) are pairwise distinct. Their half-degree lines are also pairwise distinct, because the relative ratios \((1+\zeta^j)/(1-\zeta^j)\) are distinct. Any first-stage cover of these words by literal values and literal lines has at least \(n/2\) entries in total. This bounds this specific constant-list argument. The coefficient lattice itself has an elementary decoder, and a quasipolynomial algorithm can afford polynomial-size menus. For general rank-one lattices the squared minimum can be of order \(ng\), far outside the theorem. [Large-minimum classes](IDEAL_CLASS_MINIMUM.md)

There is a nearer limit if one uses only the two sufficient *marginal* tests. For an equilibrium draw X of law ρ, set Y=1.0513(X−0.00977)/(1+0.01476X). This is positive and strictly increasing throughout the support. In the notation Y=k(X+t)/(1+sX), its logarithmic energy equals log(k(1−st))+E(ρ)−2 E log(1+sX), by subtracting two transformed samples. Here E(ρ)=0. Outward-rounded integrals give mean below 1.734768, mean log above 0.000085, logarithmic energy above 0.000106, and expected log-maximum above 0.693223, exceeding log 2. Thus the two marginal tests alone do not cover every feasible law at 1.734768. This is a probability example; the actual line test uses the joint Galois pairing, and the example need not be realized by a lattice. [Interval certificate](../code/experiments/hybrid_trace_marginal_limit.py)

The moving-cofactor argument also gives a different sufficient condition along the whole tower. The cost depends on the change of cofactor at each halving, and a prescribed-value computation can finish even for large total cofactors. [Value tower](RELATIVE_COFACTOR_VALUE_DESCENT.md) · [Prescribed values](ASYMMETRIC_COFACTOR_PHASE_COMPLETION.md)

The paired product supplements the two tests on actual hidden metrics with minimum-to-determinant ratio above 1.90. [Construction and recovery](PAIRED_SPECTRUM_PRODUCT_SVP.md)
