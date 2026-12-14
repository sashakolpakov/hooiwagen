# Exact congruence minimization with totally unimodular fibers

Alexander Kolpakov

Consider integer coefficient vectors \(x\in\mathbb Z^D\) with squared energy \(\sum_i g_i(x_i-c_i)^2\), for positive rational \(g_i\) and rational \(c_i\). A system of integral inequalities
\[
                      Uv\le b+Vz,\qquad z\in\mathbb Z^k                 \tag{1}
\]
uses \(x\) as selected coordinates of \(v\). Assume \(U\) is totally unimodular, so all its square subdeterminants belong to \(\{0,1,-1\}\). The coefficients of \(V\) may have arbitrary binary length. Integral coordinate bounds can be appended to \(U\). For the minimization result the integral lifts must give the requested physical feasible set through a known incumbent, or suffice to retain a winner and exclude every false cheaper or tied answer. The cost includes the written formulation.

One can return an actual minimum in \(2^{O(k\log(2+k))}\operatorname{poly}(\text{written bits})\) time. The calculation optimizes all coupled equations in (1), for all values of the integer parameters. The homogeneous nonzero condition costs \(2D\) coordinate branches. The affine TU-dimension literature uses few integer variables and totally unimodular systems to reformulate integer linear programs. Here the objective is the physical quadratic energy. [Bader, Hildebrand, Weismantel and Zenklusen](https://arxiv.org/abs/1508.02940)

## Pricing the square exactly

Use the feasible energy to bound each physical coordinate by a polynomial-bit integer interval. Replace \(f(t)=g(t-c)^2\) by its linear interpolation between consecutive integers. It suffices to represent the interpolation \(F\) of \(t^2\) on \([0,2^a]\), after an integer translation and an affine correction for the shift and \(c\). Let \(R=2^{a-1}\). For \(0\le t\le2R\),
\[
                  F(t)=2Rt-R^2+F(|t-R|).
\]
Both sides are linear on each unit interval and agree at its endpoints. The epigraph on \([0,2R]\) is obtained from that on \([0,R]\) by choosing \(0\le u\le R\) with \(u\ge t-R,\ u\ge R-t\) and adding \(2Rt-R^2\) to the epigraph height at \(u\). This is exact since \(F\) is increasing there. The base is \(F(t)=t\) on \([0,1]\). This gives \(O(a+1)\) continuous linear constraints and variables with polynomial bit length. It is the dyadic reflection construction for the sampled parabola. [Bogomolov, Fiorini, Maksimenko and Pashkovich, Section 3.1](https://arxiv.org/pdf/1401.8138#page=3)

Keep only \(z\) integral in the resulting mixed-integer linear program. At any integer \(z\) and feasible real \(v\), intersect the original fiber with \(\lfloor v\rfloor\le v'\le\lceil v\rceil\). The right-hand side is integral and adjoining unit rows preserves total unimodularity, so this bounded nonempty polytope has integral vertices. The interpolated energy is affine on the cell. A linear program minimizing that affine function on the cell returns an integral optimal vertex, of energy at most the starting interpolated energy. The reflection variables are continuous epigraph auxiliaries outside the original fiber. Conversely every original integer solution has its exact energy in the formulation. Thus solving the explicit mixed-integer program and rounding within its cell gives an attaining word. To exclude the origin use the branches \(x_i\ge1\) and \(x_i\le-1\). The running time follows from mixed-integer linear programming parameterized by the number of integer variables, with polynomial dependence on the continuous description. [Lenstra, Section 5](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf#page=11) · [Bredereck et al., Theorem 1](https://www.mimuw.edu.pl/~ps219737/papers/mixed_ilp.pdf#page=5)

## Acquiring a formulation from the written congruence

Write the integral checks as \(Ax=b+\operatorname{diag}(m_j)h\) for positive moduli \(m_j\) and \(h\in\mathbb Z^t\). In the homogeneous coefficient metric any input lattice basis supplies an incumbent \(B\). A systematic graph also has the explicit modulus axes. Enclose \(a_jx\) on the physical cap in \([-\sqrt{B}\|a_j\|,\sqrt{B}\|a_j\|]\). For a shifted diagonal metric use center \(a_jc\) and radius \((B\sum_i a_{ji}^2/g_i)^{1/2}\). Integer endpoints use exact comparisons. A row with only one possible wrap \(h_j\) is fixed to that integer. An empty range certifies infeasibility on the cap.

For a chosen set \(F\) of physical columns, test total unimodularity of \(A_{\bar F}\). In the original integral equalities, including the fixed wraps, use Smith and Hermite normal forms to compute the attained affine lattice of pairs
\[
                             (x_F,h)=u_0+Tz .
\]
Take a lattice basis of its direction as the columns of \(T\), so \(k\) is its ordinary rank. Incompatibility makes the cap empty. Substitute this pair in the equations. To keep \(x_F\) explicit for pricing, put back its unit-row equations to its values in \(u_0+Tz\). Substitute \(x_F\) on the right of every other row. The continuous-variable matrix now consists of \(A_{\bar F}\) and an identity block, with each equality represented by its two signs. It is totally unimodular. At integral \(z\), an integral solution of this fiber satisfies the original checks. Every word on the original cap has a lift into the constructed system. This computes one optimum including the winning wrap. Polynomial-time TU recognition and all integer matrix operations charge the binary input. [Truemper's decomposition algorithm](https://doi.org/10.1016/0095-8956(90)90030-4)

For a budget \(f\), try the \(\sum_{i\le f}\binom Di\) sets of size at most \(f\). One can measure their \(k\)'s before optimization and take the least one among successful tests. Thus \(f\log(2D)+k\log(2+k)=O_r(\log^2 n)\) suffices for the requested time at fixed ring rank, independently of the numerical moduli. Fixing all physical columns as parameters gives a fallback. This test uses the given equations. Additional row presentations or extended formulations may give a smaller \(k\).

In the homogeneous integer squared metric the cost can be measured at the true winning grade even when it is unknown. A nonzero row stays fixed to wrap zero exactly while \(B<m_j^2/\|a_j\|^2\) in the row test. Zero rows can be removed. Up to the public incumbent there are at most \(t+1\) different fixed-row sets. Run each regime at its largest integral grade, capped by the incumbent, and retain the least verified result. Empty regimes can be skipped. For a fixed column budget one can visit these formulations in order of increasing measured \(k\) and stop at the first feasible cap. At that cap the calculation minimizes the original energy over every word through the cap, so its answer is globally shortest. This prices all trials up through the \(k\) of the regime containing \(\mu\), even if later wraps become independent.

A finite implementation control compared the reflected-square mixed-integer objective with exhaustive exact minima on 24 four-coordinate instances in the box \([-4,4]^4\), each with two modular checks and one exceptional column. It included signed nonzero branches, quarter-integral centers and positive integer weights. All optimal values agreed. The bit-complexity result uses exact rational mixed-integer optimization.

## Few exceptional columns at one modulus

Suppose the actual checks have the form \(H_0x+Ay=d\bmod m\), with \(N\) coordinates altogether, \(k\) exceptional coordinates \(y\), and \(H_0\) TU. At a fixed multiple of the homogeneous minimum the polynomial-size distribution of regular information sets supplies \(O(\log(2N))\) total squared integer correction on one such set, even before \(y\) fixes the syndrome. Indeed the homogeneous regular minimum at \(y=0\) and every modulus axis give incumbents, so the cap is at most a fixed multiple of both the regular minimum and \(m^2\min_iw_i\). Bounded verified distortion of the diagonal metric only changes that multiple. [Modular origin and affine lists](../../REGULAR_LATTICE_SEARCH.md#a-modular-check-at-the-origin-and-at-a-rational-center)

After fixing the information coordinates, let \(B\) be the complementary square unit minor on independent rows \(R\). The pivot residues are \(v-Pu\bmod m\), with \(u=y\bmod m\) in \([0,m)^k\) and \(P=B^{-1}A_R\bmod m\). Check that the centered entries of \(P\) have magnitude at most \(K\) on **every information set used**. The nearest lifts to the target change their rounding integers on \(O(N(1+kK))\) hyperplanes of this cube. On each face the lifts are affine in \(u\). Try all progression shifts of bounded squared sum, impose the remaining original congruences by integer normal forms and price the resulting rank-at-most-\(k\) section by the reflected-square program above (use rational squared linear forms for a dense Gram). Bisect the \(u\)-intervals with this exact feasibility test to list all ties. Separation by the homogeneous minimum bounds the hits in each section by \((1+2\sqrt C)^k\) at physical cap \(C\mu\). The deterministic bit time is \(\exp(O(\log^2(2N)))[2+Nk(K+1)]^{O(k)}\operatorname{poly}(\text{input bits})\) at fixed cap ratio and distortion. This covers \(k=O(\log N)\), \(K=\operatorname{poly}(N)\) with arbitrary binary modulus. Unknown exceptional positions cost a further \((N+1)^{O(k)}\) trials. All congruences, cap comparisons and returned words use the input coordinates.

## How many integer variables a centered formulation needs

Let \(L\subset\mathbb Z^D\) have squared coefficient minimum \(\mu>D\). Suppose the real feasible set of (1), relaxing its parameters, is centrally symmetric about an integral feasible pair \((v_0,z_0)\) projecting to the physical origin. Assume every integral feasible point of physical grade \(1,\ldots,\mu-1\) would have to be a word of \(L\). Then the **entire real physical projection has dimension at most \(k\)**.

Indeed, given \(d>k\) independent physical projections \(w_j\) with lifts \((v_j,z_j)\), take a nontrivial real dependence among the \(z_j-z_0\). The corresponding physical sum is nonzero. By symmetry and convexity one can scale the sum of the lifted differences by an arbitrarily small positive constant and add the center. This gives a feasible point in the fiber \(z_0\) with nonzero physical projection strictly inside \((-1,1)^D\). Its floor/ceiling cell has integral vertices. At least one vertex has a nonzero physical projection because their convex hull contains this point. Every such projected vertex has coefficients in \(\{-1,0,1\}\) and energy at most \(D\). This contradicts soundness. The same proof works if just the specified lifts and their reflections about the center are feasible. Symmetry of the physical projection alone does not guarantee such a pairing.

In the negacyclic field of degree \(n\), the first \(n\) rotations of any nonzero word are linearly independent over \(\mathbb Q\). A single centered formulation retaining the signed orbit of even one winner therefore needs \(k\ge n\) when \(\mu>D\). This occurs on actual rank-two dyadic graphs, for example the [native graphs with \(Q=n^2\)](NATIVE_GRAPH_HALF_PROJECTIONS.md), whose minimum exceeds \(nQ/(\pi e)\) with probability \(1-O(n^{-3/2})\). The statement concerns physical-coordinate formulations. A dense change of variables can change the physical energy of cell rounding.

There is also a bound for a union of centered formulations that covers the whole ball of squared radius \(C\mu\). Each branch lies in a real subspace of dimension at most its own \(k\). A volume comparison in that subspace bounds its genuine words on the ball by \((1+2\sqrt C)^k\). On the same high-minimum event, the native graph has exponentially many words through \(5\mu\). Average the count in translates of the ball of radius \(\sqrt{5\mu}/2\), then subtract one point in a translate attaining at least the average. The resulting count is at least
\[
           \frac{\pi^n(5\mu/4)^n}{n!Q^n}
             \ \ge\ (1+o(1))\frac{(5/4)^n}{\sqrt{2\pi n}}.
\]
Complete coverage must pay for these words in the sum of the branch bounds, even at polynomial numerical modulus.

## A sparse minimum follows from the existence of a centered formulation

There is a stronger consequence even when the formulation itself is unavailable. Let \(D=O_r(n)\), use the squared coefficient metric, and suppose a centered formulation sound through \(\mu-1\) contains one complete winning orbit. If \(k\le(1-\delta)n\) for a fixed \(\delta>0\), the following input-only algorithm returns a shortest word in \(2^{O_{r,\delta}(\log^2 n)}\operatorname{poly}(\beta)\). Enumerate all integer vectors by increasing squared energy and test the original congruence, stopping at the first nonzero member. The existence of the formulation bounds the grade reached by this search.

To see the bound, take the rows tight at the center in (1), with continuous-variable matrix \(U_0\). The kernel of the active joint equations is the tangent space at the center. All other inequalities have positive slack, so every tangent direction is feasible for a sufficiently small step of either sign. Central symmetry makes all tight rows equalities throughout the branch. In the fiber at \(z_0\) the physical tangent space \(W\) is the coordinate projection of \(\ker_{\mathbb R}U_0\). Its dimension \(d\) is at least \(n-k\). Indeed the joint tangent space projects onto all \(n\) independent rotations, and intersecting it with zero parameter displacement has codimension at most \(k\).

The subspace \(W\) is the kernel of a totally unimodular matrix on the \(D\) physical columns. To eliminate the auxiliary columns, choose independent auxiliary columns spanning them, and an equal number of pivot rows with determinant \(1\) or \(-1\). Use the pivot to eliminate these columns, and retain the Schur complement on the other rows and physical columns. Its minors are bordered minors of \(U_0\) divided by the pivot determinant. Its kernel is precisely \(W\). This is contraction in the represented regular matroid.

Let \(g\) be the minimum support size of a nonzero vector in \(W\), equivalently the girth of this matroid. A vector with support of size \(g\) lifts to a tangent displacement. Scale it to have physical coordinates strictly between \(-1\) and \(1\), and take a small step at the fixed parameter. As in the cell argument, a nonzero integral physical projection occurs, supported on those \(g\) coordinates and with grade at most \(g\). Soundness through the last empty grade gives \(\mu\le g\). For regular matroids of nullity \(d\ge1\) the explicit circuit bound gives
\[
                       \mu\le g\le 168D\,\frac{\ln(d+1)}{d}
                           \le 168D\,\frac{\ln(n-k+1)}{n-k}.
\]
The last inequality uses \(k<n\). The girth bound has also been derived from a circuit basis of logarithmic element congestion. [Chandrasekaran, Chekuri and Zhu, Theorem 8](https://arxiv.org/pdf/2610.33918#page=34) · [Knauer, Theorem 1.5](https://arxiv.org/pdf/2609.02080#page=3)

At the stated \(k\), the grade is \(O_{r,\delta}(\log n)\). Every vector through integer grade \(G\) has \(\ell_1\) norm at most \(G\), hence is a sum of at most \(G\) signed coordinate vectors. Searching all these possibilities and charging all smaller grades costs \((2D+1)^{O(G)}\operatorname{poly}(\beta)\). The algorithm includes coefficients of magnitude greater than one. It needs no lift, oracle or certificate of the hypothesis. Conversely, an input surviving this low-grade search cannot admit a centered formulation with those parameters retaining a whole winning orbit. For a fixed number \(b\) of centered branches that together cover the rotations, the same argument works if their total parameter count is at most \((1-\delta)n\). The physical spaces together span at least \(n\) dimensions, so some fixed-parameter tangent has dimension at least \(\delta n/b\). For one physical track \(D=n\) there is another consequence at small \(k\). The contracted matroid has rank at most \(k\). A simple regular matroid of rank \(k\) has at most \(k(k+1)/2\) elements by Heller's bound. Thus if \(n>k(k+1)/2\), a loop or parallel pair forces \(\mu\le2\). [Heller bound and girth](https://arxiv.org/pdf/2610.33918#page=35)

## Asymmetric formulations near the first minimum

Consider any branch of (1) sound through grade \(\mu-1\). Let \(0\le\epsilon<1/4\) and \((1-4\epsilon)\mu>D\). Two distinct nonantipodal lattice words \(u,w\) of grade at most \((1+\epsilon)\mu\) cannot have lifts with the same parameter parity. Otherwise their midpoint has integral parameters and physical coordinate \(p=(u+w)/2\). The nonzero lattice words \(u+w\) and \(u-w\) give
\[
     \|p\|^2\ge\mu/4,\qquad
     \|p\|^2\le(3/4+\epsilon)\mu .
\]
The squared norm interpolant at this half-integral point exceeds its squared norm by at most \(D/4\). Some integral vertex of its TU cell therefore has energy below \(\mu\). Every vertex is physically nonzero since its physical distance from \(p\) is at most \(\sqrt D/2<\sqrt\mu/2\). This contradicts soundness. A union with parameter counts \(k_j\) can represent at most \(\sum_j2^{k_j}\) unordered sign pairs from this shell. Cell rounding supplies the quantitative loss \(D/4\) in this application of the mixed-integer midpoint argument. [Lubin, Vielma and Zadik, Midpoint Lemma](https://arxiv.org/pdf/1706.05135#page=12)

This applies to actual rank-two graphs at a vanishing relative excess above the minimum. The [near-first prime-panel construction](NEAR_FIRST_NORM_DIVISIBILITY.md) gives a polynomial-bit integral ideal with \(2^s\) distinct norm-divisibility patterns at \(q(x)\le(1+n^{-1+\eta})\mu(I)\) and \(q(x)\le n\), for fixed \(0<\eta<1\) and \(s=n^{\Omega(1)}\) along its dyadic degrees. Each pattern gives a different sign pair. Apply the [dyadic graph lift](../../DYADIC_GRAPH_LIFT.md) directly to this coefficient ideal with \(B=n\). Its map \(x\mapsto(x,(aI+E)x)\) is injective. Its cost lies between \((K-\Delta)q(x)\) and \((K+\Delta)q(x)\), where \(K=1+a^2\), \(\Delta\le2an+n^2\) and \(a\ge16n(n+2)\). The graph minimum is at least \((K-\Delta)\mu(I)\) and exceeds \(D=2n\) by a factor tending to infinity. All the lifted patterns have relative squared cost at most \((1+n^{-1+\eta})(K+\Delta)/(K-\Delta)=1+O(n^{-1+\eta})\). The source construction supplies the stated property with probability \(1-o(1)\). Covering these words requires \(\sum_j2^{k_j}\ge2^s\), including for asymmetric branches chosen from the whole graph.

Winner-only acquisition has a different requirement. For example the unary input \(M R\) has known positive first words \(M e_i\) in its coefficient metric. A single asymmetric formulation uses \(\lceil\log_2 D\rceil\) binary parameters to select among them. More generally for a written finite menu of words \(w_a\), pad it by repetitions to a power of two. For each index \(a\) and each physical coordinate impose
\[
           |x_i-w_{a,i}|\le C\,d_{\rm Ham}(z,a),\qquad z\in[0,1]^k,
\]
where \(C\) bounds every coordinate difference in the menu and the Hamming expression is affine for a fixed binary \(a\). At integer \(z=a\) the output is exactly \(w_a\). The physical rows are signed unit rows. The construction costs at least the written menu size. Finding one minimum-bearing asymmetric branch or family for a general input is still open.

## Rotation of a winner and affine updates of parameter parities

There is a separate test when a single branch retains one signed winning orbit and the **parities of chosen parameter lifts** follow one affine update over \(\mathbb F_2\). The branch can be asymmetric. Let \(w_j=J^jw\) for a shortest word \(w\), with \(s_j=z_j\bmod2\) for its lifts, \(s_{j+1}=As_j+b\), and \(s_{2n}=s_0\). These hypotheses allow different actual integer parameters at a repeated parity.

If \(k<n/2\), augment by a constant coordinate so the affine update is a linear map \(T\) on \(k+1\le n/2\) binary coordinates. For the initial augmented state \(v\), \((T-I)^{2n}v=0\) because \(T^{2n}v=v\) and \(2n\) is dyadic. The cyclic subspace generated by \(v\) has dimension at most \(k+1\), hence \((T-I)^{n/2}v=0\). It follows that \(s_{n/2}=s_0\). Thus \(w\) and \(Iw\), \(I=J^{n/2}\), have a feasible midpoint with integer parameters.

In the physical coefficient chart the quarter-turn acts by \((a,b)\mapsto(-b,a)\) on half-track pairs. In particular
\[
         \|w+Iw\|_\infty=\|w-Iw\|_\infty
              =\max_{\text{half-track pairs }(a,b)}(|a|+|b|).
\]
If that maximum is at least two, every cell rounding of \((w+Iw)/2\) is physically nonzero. Moreover its interpolated energy is strictly below \(\mu\). Indeed the loss from the mean of the two equal endpoint energies to the interpolated midpoint is
\[
          \tfrac14\bigl(\|w-Iw\|^2-\#\{i:w_i-(Iw)_i\text{ odd}\}\bigr)>0 .
\]
TU rounding gives a contradiction to soundness through grade \(\mu-1\). Hence \(k\ge n/2\) whenever the winning word has even one such pair. This applies on **every** [one-delay compiler output](ONE_DELAY_DYADIC_FIRST_MINIMUM.md), since every coefficient of its winning first input track is nonzero. It uses neither a large minimum assumption nor completeness on other winning or near-winning orbits.

Short binary orientation data can still be computed if one allows nonlinear evolution of the data under rotation. The [signed-root transversal](../../SIGNED_ROOT_TRANSVERSAL.md) chooses a primitive local coordinate and reads its coefficients at powers of two in the \(1-X\) basis. Successive dyadic rotations toggle these bits triangularly. A final sign reading modulo four gives a unique representative per orbit. Its polynomial preparation is available on the original inputs. The remaining arithmetic task is minimizing in the retained affine slices. The affine-update test alone does not price that task.
