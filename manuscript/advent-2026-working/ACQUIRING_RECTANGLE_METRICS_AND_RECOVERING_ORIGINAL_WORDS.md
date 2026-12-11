# Acquiring rectangle metrics and recovering original words

Alexander Kolpakov — Advent 2026

Working Chapter 45, 11 December 2026.

[Chapter 44](ELLIPSE_METRICS_AND_EXACT_ENERGY_SEARCH.md) turned a specified ellipse metric into an equation on an original energy cap. This chapter removes the need to supply the coefficient metric when the local enclosures are rectangles. For a fixed polynomial degree, an exact classical procedure constructs one number-field metric whose ordinary determinant is within any written relative margin of the best value allowed by those same rectangles. Its conservative determinant test is monotone in the original energy, so the algorithm can search for the largest passing original grade before constructing the final equation.

At degree two the local optimization becomes elementary. Symmetry reduces its infinitely many evaluation inequalities to four tests. The optimizer then has a closed formula involving at most one quadratic square root. An exact Gaussian-integer example passes the acquired-metric test while every enclosing metric from the standard degree-two Chebyshev factory, with its standard evaluation factor three, fails the same determinant test.

The rectangle is still an enclosure supplied or acquired from the actual source. Optimizing its metric does not show that some first-bearing rectangle passes on every input. The theorem below states the quantitative coverage condition, and every construction retains it. The new metric acquisition, energy search and root filtering are classical. The final strict canonical prefix uses the fully developed quantum filtration algorithm of [Chapter 31](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md).

## 1. Original words, scalar coordinates and the theorem

Let
\[
 K=\mathbb Q(\eta),\qquad \eta=\zeta_{2N},\qquad
 R=\mathbb Z[\eta],\qquad N\ge2\text{ dyadic}.
 \tag{45.1}
\]
Keep three dimensions distinct. The original lattice has ordinary dimension \(d\). The scalar coordinate field has degree \(N\). Polynomials of degree at most \(T\) have native coefficient rank \(u=T+1\), hence ordinary coefficient dimension \(Nu\).

The input is an actual rational lattice \(L\), its original positive rational quadratic form \(q\), and an injective rational map \(Y:L\otimes\mathbb Q\longrightarrow K\), with an exact inverse on its image. A fractional ideal can use \(Y(x)=x\). An arbitrary ordinary lattice can use the scalar packing of Chapters 43–44. An attained affine source \(p+L_0\), with its offset retained, is also allowed; in that case \(d\) denotes its positive dimension. On an affine source, \(Y\) may equivalently be specified as an injective rational affine map in its actual integer coordinates, with its constant term retained. A zero-dimensional source is checked directly. We write \(\mathcal S\) for whichever actual source is being used.

Fix a written chamber and let \(C_U\) be its closed reference body through original energy \(U\). Exact final filters may impose the original half-open boundary convention. Fix a center \(z\in K\) before varying \(U\). At each conjugate pair of embeddings, acquire rational widths satisfying
\[
 \sigma(Y(C_U)-z)\subseteq
 [-A_\sigma(U),A_\sigma(U)]
       +i[-B_\sigma(U),B_\sigma(U)].
 \tag{45.2}
\]
The widths are nondecreasing in \(U\), are the same at conjugate places, and have written pre-energy bounds
\[
 0<a_0\le A_\sigma(U)\le A_{\max},\qquad
 0<b_0\le B_\sigma(U)\le B_{\max}.
 \tag{45.3}
\]
Their numerical values may be very large or small; their binary encodings are charged.

Fix the numerical degree \(T\ge1\). The coefficient module is
\[
 \Lambda=\{P\in K[X]:\deg P\le T,\ P(Y(\mathcal S))\subseteq R\}.
 \tag{45.4}
\]
It is integral on the entire source. No integrality module defined only by an unknown finite shell is an input.

**Metric-acquisition and recovery theorem.** Given the preceding data and rational \(0<\theta\le1/4\), there is a deterministic classical procedure that computes a rational monotone bound \(D(U)\). For every tested energy,
\[
                 D_*(U)\le D(U)\le(1+\theta)D_*(U),
 \tag{45.5}
\]
where \(D_*(U)\) is the infimum ordinary determinant of the actual coefficient lattice over all compatible positive Hermitian metrics with evaluation norm at most one on the whole rectangles (45.2). When \(D(U)<1\), the procedure constructs such a compatible metric with actual ordinary determinant at most \(D(U)\).

The strict canonical prefix of this metric produces a nonzero polynomial vanishing on every actual source word in \(C_U\). Complete classical field-root filtering recovers every nonzero protected word satisfying the original filters. A fixed monotone implementation finds the largest passing original grade using polynomially many binary comparisons and at most one final prefix call per chamber. Thus, if a member of a fully charged chamber bank satisfies
\[
                    D_*(\mu)<\frac1{1+\theta}
 \tag{45.6}
\]
at an original first's grade \(\mu\), processing that bank recovers an original first with the declared filtration confidence.

The comparison is over the same entire rectangles, degree and actual coefficient module. A metric that is valid only on a smaller physical subset need not be feasible in this comparison.

## 2. Acquiring the source-integral module and rectangle data

For completeness, the additive-source construction of (45.4) has a finite exact description. Write the affine source, including the linear case, as
\[
 \mathcal S=p+\sum_{j=1}^d\mathbb Z b_j.
\]
For any polynomial of degree at most \(T\), multivariate Newton differences give
\[
 P(Y(\mathcal S))\subseteq R
 \quad\Longleftrightarrow\quad
 P\!\left(Y\!\left(p+\sum_j\alpha_jb_j\right)\right)\in R
 \quad
 (\alpha_j\ge0,\ |\alpha|\le T).
 \tag{45.7}
\]
Indeed the forward differences are integral combinations of these simplex values. Conversely the Newton expansion uses products of integer-valued binomial polynomials, including at negative integer arguments. There are \(\binom{d+T}{T}\) conditions. Denominator clearing and integer HNF acquire their full solution lattice and its multiplication-by-\(\eta\) action.

The module is full and discrete. Denominator clearing first supplies a full submodule of valid coefficient vectors. For discreteness, select a nonzero source direction \(b_j\). The \(T+1\) distinct field elements \(Y(p+kb_j)\), \(0\le k\le T\), give an invertible Vandermonde evaluation matrix. Requiring those values to lie in \(R\) bounds the coefficient set inside a full lattice. Multiplying a valid polynomial by any element of \(R\) preserves output integrality, even when \(Y(\mathcal S)\) is not an ideal.

For a unary ideal, the native q-ordering construction developed in Chapter 44 improves acquisition to polynomial time in \(N,T\) and the source height. The more general simplex bound will be retained for additive and affine sources. Their actual index is computed from their acquired basis; an ideal index formula is not substituted for it.

Use the fixed coefficient basis
\[
       \Phi(X)=(1,X-z,\ldots,(X-z)^T)^{\mathsf T}.
 \tag{45.8}
\]
For a compatible positive coefficient matrix \(H\), the ordinary squared norm is
\[
 q_H(a)=\frac1N\operatorname{Tr}_{K/\mathbb Q}
                    (\overline a^{\mathsf T}Ha).
\]
In particular the coefficient power basis of \(R\) is orthonormal for \(q_0(x)=\operatorname{Tr}(x\bar x)/N\). Let \(K_\Lambda>0\) be the exact rational determinant of the normalized-trace Gram on an actual ordinary \(\mathbb Z\)-basis of \(\Lambda\), when the Hermitian coefficient matrix in (45.8) is the identity. It is an ordinary determinant in dimension \(Nu\), not its normalized root.

The rectangle hypotheses also have an input-only implementation for the cap bodies of Chapter 44. Minimize \(q\) on the written rational box, obtaining its exact rational minimizer \(p_*\), and set \(z=Y(p_*)\). Approximate the real and imaginary embedding functionals by rational forms with a certified uniform error on that box. Fix positive support grids and upper bounds before varying energy. For each signed functional, rational convex quadratic feasibility decides whether its value can reach a given grid point subject to \(q(x)\le U\). Binary search gives the largest feasible grid point; add one grid step and the approximation allowance. The maxima of the two signed bounds give (45.2).

This construction handles equality conservatively, has positive grid floors as in (45.3), and remains monotone as the cap expands. Its cost depends on the written accuracy and coordinate bounds. It does not enumerate the numerical reciprocal of a narrow width. Empty and tangent bodies are separated before the positive-volume metric calculation.

## 3. Evaluation norms and a compact local optimization problem

For one local rectangle, put \(v(w)=(1,w,\ldots,w^T)^{\mathsf T}\). If the coefficient vector of \(P\) is \(a\), then \(P(z+w)=a^{\mathsf T}v(w)\). A positive Hermitian matrix \(H\) gives coefficient norm \(a^*Ha\). With \(Q=H^{-1}\), Cauchy–Schwarz gives the exact evaluation bound
\[
 |a^{\mathsf T}v(w)|^2
 \le (a^*Ha)\bigl(v(w)^{\mathsf T}Q\overline{v(w)}\bigr).
 \tag{45.9}
\]
The transpose and conjugation order in this formula will be used throughout.

At a place \(\sigma\), define
\[
 m_\sigma(U)=\min\{\det H:
       H>0,\ v(w)^{\mathsf T}H^{-1}\overline{v(w)}\le1
       \text{ on its rectangle}\}.
 \tag{45.10}
\]
Equivalently, maximize \(\det Q\) under linear evaluation inequalities in \(Q\). The optimizer is not supplied. We first obtain explicit rational bounds ensuring that it exists in a compact positive set.

Choose \(u\) distinct rational real nodes \(t_0,\ldots,t_T\) in \([-a_0,a_0]\), and form
\[
 V=(v(t_0),\ldots,v(t_T)),\qquad
 M=\max\{1,\ u\,\operatorname{tr}((VV^{\mathsf T})^{-1})\}.
 \tag{45.11}
\]
Every feasible \(Q\ge0\) satisfies
\[
 \operatorname{tr}(QVV^{\mathsf T})
     =\sum_{j=0}^T v(t_j)^{\mathsf T}Qv(t_j)\le u,
 \qquad Q\le MI.
 \tag{45.12}
\]
To see the second implication, the least eigenvalue of \(VV^{\mathsf T}\) is at least \(1/\operatorname{tr}((VV^{\mathsf T})^{-1})\). Its trace pairing with \(Q\) therefore bounds \(\operatorname{tr}Q\), hence every eigenvalue of \(Q\).

There is also one positive matrix feasible uniformly in every rectangle. Set
\[
 R_*=1+A_{\max}+B_{\max},\qquad
 Q_0=\operatorname{diag}\left(\frac1{uR_*^{2j}}\right)_{j=0}^T,
 \qquad
 \ell=\det Q_0=u^{-u}R_*^{-T(T+1)}.
 \tag{45.13}
\]
Since \(|w|\le A_{\max}+B_{\max}<R_*\), each of the \(u\) summands in its evaluation norm is at most \(1/u\). The feasible semidefinite set inside \(0\le Q\le MI\) is closed and bounded. Its determinant maximum is attained and is at least \(\ell>0\), so every maximizer is positive definite.

If its other eigenvalues are at most \(M\), its least eigenvalue is at least \(\ell/M^{u-1}\). Consequently, with
\[
                    \delta=\frac{\ell}{2M^{u-1}},
 \tag{45.14}
\]
the optimum is unchanged by imposing
\[
                         \delta I\le Q\le MI.
 \tag{45.15}
\]
The node matrices and numbers \(M,\ell,\delta\) have bit length polynomial in \(T\) and the rectangle data. The lower eigenvalue may be tiny, but its logarithm has a written bound. This is the conditioning estimate needed for finite rational extraction.

## 4. Exact decisions at general fixed degree

For a positive rational trial value \(r\), ask whether
\[
 \begin{split}
 \exists\,Q=Q^*:\quad&
       \delta I\le Q\le MI,\qquad \det Q\ge1/r,\\
 &\forall(a,b)\in[-A,A]\times[-B,B],\quad
 v(a+ib)^{\mathsf T}Q\overline{v(a+ib)}\le1.
 \end{split}
 \tag{45.16}
\]
A Hermitian \(u\times u\) matrix has \(u^2\) real coordinates. Write the two semidefinite inequalities through all principal minors; their \(2^u\) count is charged. After positive denominator clearing, (45.16) is a formula over integers with two quantifier blocks, of sizes \(u^2\) and \(2\), polynomial degree \(O(T)\), and \(\exp(O(T))\) defining polynomials.

The fixed-block quantifier-elimination theorem gives a deterministic decision cost
\[
                 \exp(\operatorname{poly}(T))
                         \operatorname{poly}(\text{written bits}),
 \tag{45.17}
\]
with a fixed exponent on the coefficient-bit factor. The operative result is [Basu's survey, September 4, 2014 version, Section 2.5.2, Theorem 2.27](https://www.math.purdue.edu/~sbasu/raag_survey2011_final-sep4-2014.pdf#page=16). Its block-dependent arithmetic bound and linear input-bit bound on intermediate integers give (45.17) for these two blocks. Adding rational coordinate-box inequalities for \(Q\) preserves the same structure.

This is an exact rational decision method, including equality and feasible sets with boundary or smaller dimension. There is no numerical positive-definite optimization oracle in (45.16). At degree two, Section 11 will replace this general decision step by elementary quadratic arithmetic.

## 5. A determinant grid represented by its binary index

The eigenvalue and feasible-point bounds imply
\[
                   M^{-u}\le m_\sigma(U)\le\ell^{-1}.
 \tag{45.18}
\]
Choose a written integer \(E\), polynomial numerically in the relevant bit lengths, so that \(2^{-E}<M^{-u}\) and \(\ell^{-1}<2^E\). Fix a precision integer \(p\ge1\). Consider the ordered grid
\[
 r_{e,j}=2^e(1+j/2^p),\qquad
 -E\le e\le E,\quad 0\le j<2^p.
 \tag{45.19}
\]
It is never enumerated. Its index is \((e+E)2^p+j\), with \(O(\log(E+1)+p)\) bits. A value has \(O(E+p)\) bits. Consecutive ratios, including the transition between consecutive exponents, are at most \(1+2^{-p}\).

Decision (45.16) is false exactly below \(m_\sigma(U)\) and true at or above it. Binary search therefore returns its first feasible grid value \(r_\sigma(U)\), with
\[
 m_\sigma(U)\le r_\sigma(U)
                    \le(1+2^{-p})m_\sigma(U).
 \tag{45.20}
\]
Only \(O(\log(E+1)+p)\) exact decisions are used. Large precision does not produce \(2^p\) trials.

As \(U\) increases, the rectangle expands and its feasible set of inverse metrics decreases. Hence \(m_\sigma(U)\) is nondecreasing. The grid was fixed beforehand, so \(r_\sigma(U)\) is also nondecreasing. This argument does not require an optimizer matrix to change monotonically or continuously.

## 6. Rational witnesses, then one compatible field matrix

We construct local matrices only after choosing the final energy. At its feasible threshold \(r_\sigma\), restrict every real coordinate of \(Q\) to \([-M,M]\). Bisect a coordinate interval and retain a closed half for which (45.16), with all current restrictions, is feasible. If necessary test both halves. Their union is the previous interval, so one works.

After finitely many such decisions the nested coordinate box is small and still contains a common feasible matrix \(Q_\sigma^*\). Its rational midpoint is close to that one matrix. In particular, the separate coordinate refinements are not selecting incompatible witnesses. We know
\[
 \delta I\le Q_\sigma^*\le MI,\qquad
                   \det Q_\sigma^*\ge1/r_\sigma.
 \tag{45.21}
\]
For \(0<\epsilon<1/4\), coordinate widths \(\epsilon\delta/(4u)\) suffice to make the Hermitian midpoint's operator error at most \(\epsilon\delta/2\). The bit cost is polynomial in \(\log(1/\epsilon)\), \(\log(1/\delta)\) and the existing heights.

Choose the computed rational midpoint matrix for each conjugate pair, and mirror it by complex conjugation. The corresponding feasible witnesses can also be mirrored because the rectangles are conjugation-symmetric. The next step turns these rational target matrices into one matrix over \(K\); it never asks for exact coordinates of the unknown witnesses \(Q_\sigma^*\).

For a single entry, write the computed, conjugate-symmetric rational midpoint entries as \(q_k^{\mathrm{mid}}\), at embeddings \(\eta\mapsto\eta^{2k+1}\). Their inverse Fourier coefficients are real:
\[
       c_j^*=\frac1N\sum_{k=0}^{N-1}
                     q_k^{\mathrm{mid}}\eta^{-(2k+1)j},
                   \qquad 0\le j<N.
 \tag{45.22}
\]
Approximate each coefficient by a rational number within \(\epsilon\delta/(16Nu)\), including certified root-of-unity evaluation in that allowance. The resulting field element has local entry error at most \(\epsilon\delta/(16u)\). Perform this for every entry, and replace the field matrix by its Hermitian part if needed. Hermitian symmetrization does not enlarge the operator-error bound.

Together with the local midpoint error, this gives one exactly written \(K\)-Hermitian matrix \(\widehat Q\) satisfying
\[
 (1-\epsilon)Q_\sigma^*
       \le \sigma(\widehat Q)
       \le (1+\epsilon)Q_\sigma^*
                     \quad\text{at every place}.
 \tag{45.23}
\]
Indeed an absolute operator error at most \(\epsilon\delta\) is at most \(\epsilon Q_\sigma^*\) in Loewner order by (45.21). All precision estimates use separate certified intervals and rational coefficients. No field containing independent local optimizer radicals is formed.

Set
\[
 Q=\frac{\widehat Q}{1+\epsilon},\qquad
 H=Q^{-1},\qquad
 \kappa=\frac{1+\epsilon}{1-\epsilon}.
 \tag{45.24}
\]
Then \(H\) is positive and compatible, and
\[
 \begin{split}
 v(w)^{\mathsf T}\sigma(Q)\overline{v(w)}&\le1,\\
 \det\sigma(H)&\le\kappa^u r_\sigma
 \end{split}
 \qquad\text{on every rectangle}.
 \tag{45.25}
\]
The evaluation factor is exactly one. Approximation was followed by a downward rescaling of the inverse metric, so an unquantified approximate-feasibility error is not left in the statement.

## 7. Ordinary determinants and quantified completeness

On the actual ordinary coefficient basis, normalized-trace restriction gives
\[
       \det G_{\Lambda,H}
             =K_\Lambda\prod_\sigma\det\sigma(H).
 \tag{45.26}
\]
There are \(N\) embeddings in the product; a conjugate pair contributes twice. One way to verify (45.26) is to compare with the identity metric in the real decomposition of \(K^u\). The real determinant ratio of a complex Hermitian factor is its squared complex determinant. This is precisely the product over both embeddings. The fixed ordinary basis of \(\Lambda\) contributes the same change-of-basis determinant on both sides.

The actual source-integral coefficient index is already included in \(K_\Lambda\). The algorithm uses the rational conservative bound
\[
       D(U)=K_\Lambda\kappa^{Nu}\prod_\sigma r_\sigma(U).
 \tag{45.27}
\]
By (45.25), it bounds the actual ordinary determinant. It is rational and monotone in \(U\). Constructing the matrices is unnecessary for evaluating it.

For comparison define the analytical quantity
\[
                    D_*(U)=K_\Lambda\prod_\sigma m_\sigma(U).
 \tag{45.28}
\]
Every compatible metric with point factor one has determinant at least \(D_*(U)\), by local optimality. Conversely, simultaneous field approximation with arbitrarily small slack, as in Section 6, approaches the independent local optima. Thus (45.28) is the infimum over compatible field metrics. It need not be attained by a field matrix, and the algorithm need not multiply algebraic representations of its individual factors.

For rational \(0<\theta\le1/4\), choose before the search
\[
             \epsilon=\frac{\theta}{16Nu},\qquad
                       2^{-p}\le\frac{\theta}{8N}.
 \tag{45.29}
\]
Since \(\log\kappa\le3\epsilon\),
\[
 1\le\frac{D(U)}{D_*(U)}
   \le\kappa^{Nu}(1+2^{-p})^N,\qquad
 \log\frac{D(U)}{D_*(U)}\le\frac{5\theta}{16}.
 \tag{45.30}
\]
The inequality \(e^{\theta/2}\le1+\theta\) in this range proves (45.5).

This is a relative margin for the ordinary determinant in dimension \(Nu\). It is not a margin for its normalized \(Nu\)-th root. The distinction matters because a fixed loss at each embedding can otherwise grow exponentially in the field degree.

More generally, suppose some compatible coefficient metric \(H_1\) has point factor \(A\) on these same rectangles. The metric \(AH_1\) has point factor one. Therefore
\[
             \det G_{\Lambda,AH_1}<\frac1{1+\theta}
 \quad\Longrightarrow\quad D(U)<1.
 \tag{45.31}
\]
For the degree-\(T\) Chebyshev construction of Chapter 44 one may take \(A=u\). This comparison is within the full rectangle constraint; it does not compare with every metric valid only on a smaller clipped cap.

The cost of the margin is polynomial in its written bits and \(\log(1/\theta)\). An exponentially small written margin is allowed. Alternatively, a supplied height bound on a passing rational-field metric gives a bound on the rational height of its ordinary Gram determinant. Any strict gap below one is then at least an explicitly bounded inverse power of two, and one may preselect \(\theta\) below that gap. Such a height bound is a quantitative promise, not a metric or a gap acquired for free.

## 8. Why the determinant produces an original equation

Suppose \(D(U)<1\), and construct \(H\) as above. The marked coefficient lattice has ordinary dimension \(Nu\) and squared normalized determinant
\[
                 g(\Lambda,H)
                       =(\det G_{\Lambda,H})^{1/(Nu)}<1.
 \tag{45.32}
\]
Its first squared canonical slope is at most this value. Hence its strict prefix consisting of successive terms of squared slope below one is nonzero.

For an actual \(x\in\mathcal S\cap C_U\), the evaluation map
\[
                    \operatorname{ev}_x:\Lambda\longrightarrow R,
                    \qquad P\longmapsto P(Y(x))
 \tag{45.33}
\]
is \(R\)-linear and integral by construction. Equation (45.25) bounds its norm at every embedding by one. The canonical contraction argument of Chapter 44 now forces it to vanish on the entire strict prefix.

Here is the argument with its arithmetic content exposed. On a semistable constituent of squared scale \(\lambda<1\), a nonzero evaluation map gives a rank-one quotient after taking its saturated kernel. Semistability bounds the quotient scale above by \(\lambda\), and the contraction bounds the scale of its image by that number. But a nonzero integral ideal in \(R\), with normalized coefficient metric, has squared scale at least one. This is a contradiction. Evaluation therefore vanishes on the first selected term, descends to the orthogonal quotient without increasing norm, and the same argument applies to every selected constituent.

Multiplication by \(\eta\) is an integral isometry on the coefficient lattice because it multiplies all coefficient entries by local scalars of modulus one. Thus this is an actual marked input for Chapter 31, including nonfree coefficient modules. The real-field implementation can have native rank \(2u\); the constant factor is included in the rank cost below.

Choose a nonzero polynomial from the returned prefix. A nonzero constant has no roots and is a paid empty branch. Otherwise classical number-field factorization lists all its linear roots in \(K\), at most \(T\). For each root, apply the exact rational inverse of \(Y\), rejecting values outside its image. Test source membership, the original chamber, the original energy and nonzeroness. Every genuine nonzero word satisfying the protected conditions appears on the resulting list.

In particular, a passing degree-\(T\) cap contains at most \(T\) actual words, counting zero if it lies there. This necessary restriction is compatible with a singleton chamber, but a singleton chamber does not imply the determinant test.

## 9. Searching the unknown original energy

All centers, support grids, positive floors, upper bounds, determinant grids and precision choices have been fixed before \(U\) varies. Consequently (45.27), rather than the synthesized matrix, provides the monotone predicate.

Clear the original grading in actual integral source coordinates. For a lattice basis matrix \(B_L\), clear \(B_L^{\mathsf T}GB_L\), not merely an ambient-coordinate Gram. For an affine source, include its offset, linear and constant terms. This yields an integer \(D_q>0\) with
\[
                         q(\mathcal S)\subseteq D_q^{-1}\mathbb Z.
 \tag{45.34}
\]
Take a genuine nonzero original incumbent of energy \(U_{\max}\). Increase \(D_q\), if needed, to clear this energy as well; this also covers an incumbent outside the current affine branch. The upper grade index \(K_{\max}=D_qU_{\max}\) is then an integer of polynomial binary length.

Let \(E\) be the exact real minimum energy on the written chamber's closed reference box or affine body. Empty caps are assigned a passing Boolean value. The tangent cap at \(E\) is assigned true as well, and its unique point is checked independently whenever \(E\le U_{\max}\). Any verified nonzero tangent word is retained even if the binary search never visits \(E\). These conventions preserve an initial passing interval.

For each member of the paid chamber bank, the algorithm is:

    Acquire the entire source-integral module Lambda and K_Lambda.
    Fix the center, support rules, matrix bounds, determinant grid and margin.
    Compute the actual original grade denominator and incumbent index.
    Check the real tangent point independently, retaining any valid nonzero word.
    Define Pass(k):
        U := k / D_q.
        If the cap is empty or tangent, return true.
        Acquire its monotone rectangle widths.
        Find each first feasible determinant-grid value r_sigma(U).
        Return the exact rational comparison D(U) < 1.
    Find the largest passing integer k_* in [0,K_max] by binary search.
    If its cap has positive volume:
        acquire local rational witnesses and one compatible H;
        compute the strict canonical prefix below one;
        factor a nonzero prefix polynomial;
        test every field root in the exact original source and objective.
    Retain the smallest verified nonzero original output.

There are \(O(\log(K_{\max}+1))\) energy predicates. Each local determinant threshold is itself found by binary index, so neither search scans a numerical grade range, width reciprocal or determinant mesh.

If (45.6) holds on a first-bearing chamber, its original minimum grade is a searched integer and passes. The final retained cap has at least that energy and contains the protected first. Complete filtering returns it. All unsuccessful chambers, non-source roots and zero outputs have their stated costs. Without a passing output, the algorithm may retain its original incumbent; it does not certify that incumbent to be shortest.

## 10. Degree two: symmetry turns infinitely many tests into four

Fix a rectangle \(\mathcal R=[-A,A]+i[-B,B]\), with \(A,B>0\). For every degree, feasibility is preserved by \(Q\mapsto DQD\), where \(D=\operatorname{diag}((-1)^j)\), and by \(Q\mapsto\overline Q\). These operations correspond to \(w\mapsto-w\) and \(w\mapsto\overline w\), preserve determinant, and commute. Average over their four-element group. The feasible set is convex, and concavity of \(\log\det\) shows that this average does not decrease the determinant. An optimizer can therefore be real symmetric with no interaction between even and odd degrees.

The actual coefficient module need not share those symmetries. It stays fixed in \(K_\Lambda\); the metric optimization depends on it only through that fixed factor in (45.26).

For \(T=2\), the symmetrized matrix is
\[
 Q=\begin{pmatrix}a&0&c\\0&b&0\\c&0&d_2\end{pmatrix},
 \qquad b>0,\ a>0,\ d_2>0,\ ad_2>c^2.
 \tag{45.35}
\]
The symbol \(d_2\) denotes a matrix entry, distinct from the original dimension \(d\). Put \(X=(\Re w)^2\), \(Y=(\Im w)^2\). Its evaluation polynomial is
\[
             F(X,Y)=a+b(X+Y)+d_2(X+Y)^2+2c(X-Y).
 \tag{45.36}
\]
Its Hessian is \(2d_2\begin{pmatrix}1&1\\1&1\end{pmatrix}\ge0\). Every point of a rectangle is a convex combination of its vertices, so convexity bounds its value by the largest vertex value. Conversely the vertices are present. Feasibility is therefore exactly
\[
 \begin{split}
 a&\le1,\\
 a+bA^2+d_2A^4+2cA^2&\le1,\\
 a+bB^2+d_2B^4-2cB^2&\le1,\\
 a+b(A^2+B^2)+d_2(A^2+B^2)^2+2c(A^2-B^2)&\le1,
 \end{split}
 \tag{45.37}
\]
together with positivity. The determinant is \(b(ad_2-c^2)\). The four evaluation tests alone do not enforce positivity.

This already replaces the universal rectangle block by four rational inequalities in four variables. The following formulas remove the general quantifier-elimination call altogether.

## 11. The closed degree-two optimizer

Rotate \(w\) by \(i\), if necessary, so that
\[
                         P=A^2\ge S=B^2>0.
 \tag{45.38}
\]
The rotation is a diagonal unitary coefficient change and preserves the determinant.

An optimum can be chosen with \(c\le0\). If \(c>0\), change it to \(-c\). The real and corner values in (45.37) decrease. The new imaginary value is no larger than the old real value, since \(P\ge S\). Positivity and determinant are unchanged. For \(c\le0\), the derivative of (45.36) in \(Y\) is \(b+2d_2(X+Y)-2c>0\). Only the two vertices with \(Y=S\) remain to be tested:
\[
 \begin{split}
 a+(b-2c)S+d_2S^2&\le1,\\
 a+b(P+S)+d_2(P+S)^2+2c(P-S)&\le1.
 \end{split}
 \tag{45.39}
\]

### 11.1. The corner alone determines the optimizer

The second inequality is \(\operatorname{tr}(QM_c)\le1\), where
\[
 M_c=\begin{pmatrix}
 1&0&P-S\\
 0&P+S&0\\
 P-S&0&(P+S)^2
 \end{pmatrix},
 \qquad \det M_c=4PS(P+S)>0.
 \tag{45.40}
\]
Apply arithmetic-geometric mean to the three positive eigenvalues of \(M_c^{1/2}QM_c^{1/2}\). Their sum is at most one, so their product is at most \(1/27\), with equality precisely at \(Q_c=M_c^{-1}/3\). Thus
\[
 \begin{aligned}
 a&=\frac{(P+S)^2}{12PS},&
 b&=\frac1{3(P+S)},\\
 c&=-\frac{P-S}{12PS},&
 d_2&=\frac1{12PS},\\
 \det(Q_c^{-1})&=108PS(P+S).
 \end{aligned}
 \tag{45.41}
\]
Its imaginary-vertex value is \(P/(12S)+1/3+S/[3(P+S)]\). It is at most one exactly when
\[
                          P^2-7PS-4S^2\le0.
 \tag{45.42}
\]
In that range \(Q_c\) is feasible for the full rectangle and already maximizes over the larger corner-only feasible set, proving global optimality.

### 11.2. Thin rectangles have two active constraints

Suppose \(P^2-7PS-4S^2>0\). At an optimizer with \(c\le0\), both inequalities in (45.39) are active.

First, the corner cannot be slack. If \(c<0\), increasing it slightly toward zero raises \(ad_2-c^2\) and decreases the imaginary value; a sufficiently small change preserves a slack corner. If \(c=0\), the diagonal problem under the imaginary inequality maximizes \(ab d_2\) subject to \(a+Sb+S^2d_2\le1\). Its unique stationary maximizer makes these three summands equal to \(1/3\), but then its corner value exceeds one. Every other positive diagonal point has a locally improving move before a slack corner binds.

Second, if the imaginary constraint were slack, move slightly toward \(Q_c\). Positivity and the corner bound persist by convexity, and strict concavity of log-determinant gives an increase unless the starting point is \(Q_c\). Small movement preserves the initial imaginary slack. But \(Q_c\) violates that constraint in the present range, so equality is impossible.

Subtract the two active equations and write \(r=b/d_2>0\). Straight elimination gives
\[
 \begin{split}
 c&=-\frac{d_2(r+P+2S)}2,\\
 a&=1-d_2(2Sr+PS+3S^2),\\
 C(r)&=\frac{(r+P)^2}{4}+3Sr+2PS+4S^2,\\
 \det Q&=r d_2^2(1-C(r)d_2).
 \end{split}
 \tag{45.43}
\]
Positivity is equivalent to \(d_2>0\) and \(C(r)d_2<1\). For fixed \(r\), differentiating in \(d_2\) gives the unique maximum at
\[
                      d_2=\frac2{3C(r)},\qquad
                      \det Q=\frac{4r}{27C(r)^2}.
 \tag{45.44}
\]
The last expression tends to zero at both endpoints \(r=0\) and \(r=\infty\). Its derivative has a unique positive zero:
\[
 \begin{split}
 3r^2+(2P+12S)r-(P+4S)^2&=0,\\
 r&=\frac{-(P+6S)+
       \sqrt{(P+6S)^2+3(P+4S)^2}}3.
 \end{split}
 \tag{45.45}
\]
Equations (45.43)–(45.45), with \(b=rd_2\), give a positive feasible optimizer. Its coefficient determinant is
\[
                           m(P,S)=\frac{27C(r)^2}{4r}.
 \tag{45.46}
\]
At equality in (45.42), the two formulas agree by uniqueness of the positive log-determinant optimizer.

Thus each local optimum requires at most a quadratic real extension of the rational width field. Equality against rational determinant-grid thresholds can be decided exactly. Certified approximation costs polynomially many bits even for a thin rectangle; the formula does not enumerate its width reciprocal. The algorithm still multiplies rational upper grid values, not \(N\) independently represented quadratic optima, and still applies the compatible interpolation and downward scaling of Section 6.

## 12. An exact passing example

A simple comparison matrix makes the improvement visible without evaluating the quadratic radical. For real \(A>0\), use the interpolation nodes \(-A,0,A\):
\[
 H_0=\sum_{t\in\{-A,0,A\}}v(t)v(t)^{\mathsf T}
   =\begin{pmatrix}
      3&0&2A^2\\0&2A^2&0\\2A^2&0&2A^4
     \end{pmatrix},
 \qquad \det H_0=4A^6.
 \tag{45.47}
\]
For \(z=w/A\), its dual evaluation norm is
\[
 v(w)^{\mathsf T}H_0^{-1}\overline{v(w)}
   =|L_-(z)|^2+|L_0(z)|^2+|L_+(z)|^2,
 \quad
 L_-(z)=\frac{z(z-1)}2,\quad
 L_0(z)=1-z^2,\quad
 L_+(z)=\frac{z(z+1)}2.
 \tag{45.48}
\]
These are the Lagrange coefficients of evaluation in the three-node basis. For real \(|x|\le1\),
\[
                 \sum_j|L_j(x)|^2
                         =1-\frac32x^2+\frac32x^4\le1.
 \tag{45.49}
\]
For \(z=x+iy\), \(|x|\le1\), \(|y|\le h\le1\), direct subtraction gives
\[
 |L_0(z)-L_0(x)|\le3h,\qquad
 |L_\pm(z)-L_\pm(x)|\le2h.
\]
The Euclidean norm of the three differences is below \(5h\). By the triangle inequality,
\[
 H=(1+5h)^2H_0,\qquad
 \sup_{|\Re w|\le A,\ |\Im w|\le Ah}
     v(w)^{\mathsf T}H^{-1}\overline{v(w)}\le1,
 \qquad
 \det H=4[A(1+5h)]^6.
 \tag{45.50}
\]
When \(A,h\) are rational this is already a compatible rational matrix. It is an elementary contact-design metric, within the prior optimal-design framework.

Now take the whole source \(I=\mathbb Z[i]\), original energy \(q(x)=|x|^2\), and
\[
 C=\left\{i+w:
       |\Re w|\le\frac{17}{20},\;
       |\Im w|\le\frac{17}{4000}\right\}.
 \tag{45.51}
\]
It lies in original grade at most two: the real squared part is below \(3/4\), and the imaginary squared part is below \((101/100)^2<5/4\). Its only Gaussian integer is \(i\). The center is explicit; no hidden occupied region is being acquired in this example.

The full degree-two module integral on all of \(\mathbb Z[i]\) has raw additive index two. To prove this, write \(W=X-i\) and
\[
                  P=c_0+c_1W+c_2W(W-1).
\]
Values at \(W=0,1\) force \(c_0,c_1\in R\). Values at \(W=2,i\) force \(2c_2\) and \(i(i-1)c_2\) to be integral. These coefficients generate the ideal \((1+i)\), so \(c_2\in(1+i)^{-1}R\). Conversely \(W(W-1)\) is divisible by \(1+i\) for every \(W\in R\), because \(R/(1+i)=\mathbb F_2\). Hence an actual basis is
\[
                    1,\qquad W,\qquad
                          \frac{W(W-1)}{1+i}.
 \tag{45.52}
\]
Translation by \(i\) has coefficient determinant one, and the norm of \(1+i\) is two.

Use \(A=17/20\) and \(h=1/200\) in (45.50). Then \(A(1+5h)=697/800<7/8\), and
\[
       \det H=4(697/800)^6
                 <4(7/8)^6<\frac{15}{8}.
 \tag{45.53}
\]
The last step is the exact integer comparison \(117649<122880\). On the actual module (45.52), normalized trace gives
\[
                 \det G_{\Lambda,H}
                      =\frac{(\det H)^2}{4}
                      <\frac{225}{256}<1.
 \tag{45.54}
\]
The metric has point factor one, so the strict prefix and root reader recover \(i\). More to the point, the general acquisition theorem does not need this matrix as input. With \(\theta=1/8\), comparison with it gives a conservative bound below
\[
                    (1+\theta)\frac{225}{256}
                             =\frac{2025}{2048}<1.
 \tag{45.55}
\]
This is therefore a passing example for the acquired-metric algorithm.

## 13. What the Chebyshev comparison says

Consider precisely the degree-two Chebyshev factory of Chapter 44, with its standard evaluation factor three. For shape parameter \(\rho>1\), put \(L=\rho+\rho^{-1}\ge2\), and let \(b\ne0\) be its complex scale. Its semimajor axis is \(|b|L\), and its complex coefficient determinant after absorbing the factor three is
\[
                \det(3H_{\rm Cheb})
                     =27|b|^6L^2(L^2-2)^2.
 \tag{45.56}
\]
Any enclosing ellipse for the real segment \([-A,A]\) has semimajor axis at least \(A\), whatever its center or orientation. Translations of the degree-two polynomial basis have determinant one. Thus every such metric satisfies
\[
       \det(3H_{\rm Cheb})
          \ge27A^6(1-2/L^2)^2
          \ge\frac{27}{4}A^6.
 \tag{45.57}
\]
For \(A=17/20\), \(A^2>7/10\), so \(A^6>343/1000>8/27\). The last quantity in (45.57) exceeds two. Since the actual raw index is two, the ordinary determinant test fails for every metric in this standard factor-three family enclosing (45.51).

The comparison allows arbitrary ellipse center and orientation within that factory. It does not exclude using its sharper actual point factor on the smaller rectangle, choosing another degree, using an affine recovery algorithm, or applying the previous optimal-design methods. The successful comparison metric (45.50) is itself a contact design. This is an exact separation between the stated sufficient tests on an elementary source, not a new difficult lattice family.

## 14. Costs, quantum use and prior constructions

Let \(\beta\) include the original source and form, scalar packing and inverse, chamber or affine-source data, incumbent, support grids, bounds, rational margin \(\theta\), and any supplied module description. Thus a needlessly long rational encoding of \(\theta\) is charged as well as its useful accuracy \(\log(1/\theta)\).

The coefficient module costs \(\operatorname{poly}(N,T,\beta)\) for a unary ideal by the developed q-ordering algorithm, or \((d+N+T)^{O(T+1)}\operatorname{poly}(\beta)\) by the additive-source simplex. The general local decisions, witness boxes and field synthesis cost
\[
             N\exp(\operatorname{poly}(T))\,
                  \operatorname{poly}(d,N,\beta,\log(1/\theta)),
 \tag{45.58}
\]
with a fixed exponent on written heights. The binary energy search multiplies this by a polynomial number of decisions. At degree two the closed formulas replace general quantifier elimination, with polynomial-bit rational and quadratic arithmetic.

All field coefficients, ordinary Grams and candidate roots have charged polynomial heights in their constructed descriptions. Thin widths, large original grade denominators and small written determinant margins require precision bits, not numerical-size enumeration. The actual module rank is always \(u=T+1\), regardless of the original scalar source's stability under \(R\).

The final canonical-filtration invocation retains the developed clock
\[
       \exp\!\left(O(u^4\log^2(2N)+u^8)\right)
          \operatorname{poly}(\text{acquired height},
                              \text{confidence bits}).
 \tag{45.59}
\]
At fixed degree this is strict quasipolynomial in field dimension with a fixed original-height exponent. Growing \(T\) retains both (45.58) and (45.59); a short binary description of a large degree does not make its work free. Every chamber in a larger bank multiplies the per-branch cost by its charged size.

Within the construction developed here, only the final strict-prefix step is quantum. It uses the proved marked canonical-filtration algorithm of Chapter 31, with its finite precision, original-height and confidence bounds. If a bank requires several final prefixes, each is a separate paid invocation. Any earlier quantum frame or chamber preparation is also charged separately. Classical matrix decisions, compatible interpolation, exact grade search and complete root filtering add no sampling failure. Every returned word passes the exact original filters even on a failed filtration run. The filtration confidence event guarantees completeness of the list.

The detailed analytical companions are [fixed-degree metric acquisition](../../research-audits/global-unconditional-audit-2026-12-06/ACQUIRING_OPTIMAL_FIXED_DEGREE_RECTANGLE_METRICS_AND_ORIGINAL_WORDS.md) and [degree-two metrics from four tests](../../research-audits/global-unconditional-audit-2026-12-06/DEGREE_TWO_RECTANGLE_METRICS_FROM_FOUR_TESTS.md). [Chapter 43](ORIGINAL_CARRY_CHAMBERS_AND_COMPATIBLE_POLYNOMIAL_METRICS.md) supplies actual cap and additive-source constructions; Chapter 44 supplies exact support acquisition, grading and scalar-root interfaces.

The published predecessors [automatic mixed-relation optimal design](../../research-audits/global-unconditional-audit-2026-12-06/OPTIMAL_DESIGN_FOR_AUTOMATIC_MIXED_RELATION_CAPTURE.md) and [optimal design on caps](../../research-audits/global-unconditional-audit-2026-12-06/OPTIMAL_DESIGN_ON_CAPS_AND_CONSTANT_DEGREE_CAPTURE.md) already acquire compatible all-combination metrics, use the same fixed-block real-algebraic theorem, and combine local matrices into one field metric. [Common-field whiteners](../../research-audits/global-unconditional-audit-2026-12-06/COMMON_FIELD_WHITENERS_AND_JOINT_PROJECTIVE_CELLS.md) also develop the compatibility mechanism. Those principles, as well as Lagrange interpolation and contact design, are antecedents.

The quantitative result here is the comparison within \(1+\theta\) in ordinary determinant against the entire Hermitian class on written rectangles, together with decision-only witness extraction, a fixed monotone determinant grid and complete original-word recovery. The degree-two reduction makes that local optimizer explicit. A proper small-slope constituent in an earlier design criterion can pass even when a full determinant test fails; no domination of those criteria is claimed. The remaining all-input question is whether a charged source-derived chamber bank necessarily supplies a first-bearing passing rectangle.
