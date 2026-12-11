# Polynomial-degree rectangle metrics by exact edge separation

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

The entire degree-\(T\) Hermitian class on a written complex rectangle admits a deterministic near-optimal metric supplier in time polynomial in the numerical degree \(T\), the written heights, and the requested binary accuracy. The supplier returns exact rational local matrices, then one compatible number-field metric. Its only optimization import is the rounded rational ellipsoid method; it does not assume an exact semidefinite-programming or algebraic-optimizer oracle. The original-energy search remains valid although the approximate optimizer's Boolean answers need not be monotone.

This improves the metric-acquisition cost in the preceding [fixed-degree rectangle proof](ACQUIRING_OPTIMAL_FIXED_DEGREE_RECTANGLE_METRICS_AND_ORIGINAL_WORDS.md), developed in [Chapter 45](../../manuscript/advent-2026-working/ACQUIRING_RECTANGLE_METRICS_AND_RECOVERING_ORIGINAL_WORDS.md). It leaves its actual coefficient module, original-word reader, and substantive passing-cap condition intact. It does not assert an all-input shortest-word algorithm.

## 1. Input and the precise local problem

Let \(\zeta=\zeta_{2N}\), where \(N\ge2\) is a power of two, and set \(K=\mathbb Q(\zeta)\), \(R=\mathbb Z[\zeta]\). An injective written rational map \(Y\) packs an actual ordinary lattice or affine lattice \(L\), of physical dimension \(d\ge1\), into \(K\). Its original positive rational quadratic objective is retained. Fix a center \(z\in K\), a degree \(T\ge1\), and \(u=T+1\). The coefficient basis is
\[
 \Phi(X)=(1,X-z,\ldots,(X-z)^T)^t.
 \tag{1}
\]
Acquire the actual full-source coefficient module
\[
 \Lambda=\{P\in K[X]:\deg P\le T,\ P(Y(L))\subset R\}.
 \tag{2}
\]
It is a full \(R\)-module of native rank \(u\); \(Y(L)\) need not be an ideal or a \(K\)-module. Let \(K_\Lambda>0\) be the exact rational ordinary Gram determinant on an actual \(\mathbb Z\)-basis of \(\Lambda\) when the coefficient Hermitian matrix in (1) is the identity. Acquiring (2) and performing the final canonical-prefix/root readout keep their separate, stated costs.

At each conjugate pair of places and each tested original energy \(U\), supply rational widths \(A_\sigma(U),B_\sigma(U)\) enclosing the packed physical body:
\[
 \sigma(Y(C_U)-z)\subset[-A_\sigma(U),A_\sigma(U)]
                         +i[-B_\sigma(U),B_\sigma(U)].
 \tag{3}
\]
The widths are nondecreasing in \(U\), and their fixed, pre-energy rational bounds satisfy
\[
 0<a_0\le A_\sigma(U)\le A_{\max},\qquad
 0<b_0\le B_\sigma(U)\le B_{\max}.
 \tag{4}
\]
The earlier fixed support-grid construction supplies precisely this interface, with polynomial bit cost. Empty and tangent bodies are treated separately. All quantities in (4), the center, and the support grids are fixed before searching the original grades.

For \(w\in\mathbb C\) put \(v(w)=(1,w,\ldots,w^T)^t\). A local inverse coefficient matrix \(Q\) is feasible when
\[
 Q=Q^*>0,\qquad
 \phi_Q(w):=v(w)^tQ\overline{v(w)}\le1
 \quad\hbox{throughout the rectangle.}
 \tag{5}
\]
Define
\[
 D_{\max}(A,B)=\max\det Q,\qquad m(A,B)=D_{\max}(A,B)^{-1}.
 \tag{6}
\]
The conjugations in (5) follow from coefficient norm \(a^*Ha\), polynomial \(a^tv\), and \(Q=H^{-1}\). No transpose convention is changed in the optimization.

## 2. Four exact univariate edge tests

For \(Q\succeq0\), factor \(Q=C^*C\). Then \(\phi_Q(w)=\|C\overline{v(w)}\|^2\) is a sum of squared absolute values of antiholomorphic polynomials. Its real Laplacian is nonnegative. The maximum principle makes (5) equivalent to its restriction to the four edges. Parametrize them by
\[
 w=\pm A+iBt,\qquad w=At\pm iB,\qquad -1\le t\le1.
 \tag{7}
\]
Each \(\phi_Q(w(t))-1\) is a real rational polynomial of degree at most \(2T\), linear in the real coordinates of \(Q\). Its coefficient heights are polynomial in \(T\), the rectangle heights, and the height of \(Q\).

There is a deterministic polynomial-bit exact test for whether any of these four polynomials is positive somewhere on \([-1,1]\). If it is, the test also returns a rational \(t\) with a strict positive value. Clear positive denominators, remove repeated factors by polynomial gcd, and isolate the real roots together with the endpoints \(-1,1\). Signs are constant between consecutive roots. Rational samples from the intervening intervals and the two endpoints decide the condition; an identically zero polynomial is accepted.

The required samples have polynomial bit length. A square-free integer polynomial of degree \(s\) and coefficient height at most \(H\) has roots of modulus at most \(1+H\). Its nonzero integer discriminant bounds every distinct-root distance below by \(2^{-\operatorname{poly}(s,\log(2H))}\). Applying this also after adjoining \(t^2-1\) separates the endpoints. Sturm subdivision retains only intervals containing roots, so polynomially many levels and polynomially many occupied intervals suffice. Square-free extraction and subresultant computations have polynomial bit cost. A primary detailed bit analysis, including repeated roots, is Emiris–Mourrain–Tsigaridas, Sections 4–6 of [Real Algebraic Numbers: Complexity Analysis and Experimentation](https://who.paris.inria.fr/Elias.Tsigaridas/files/emt-lncs-2006.pdf).

A violating point gives the rational linear cut
\[
 \phi_X(w(t))\le1.
 \tag{8}
\]
It is valid for every feasible \(X\) and strictly violated by the queried \(Q\). No algebraic point enters subsequent arithmetic, no numerical edge mesh is enumerated, and no multivariable quantifier elimination with \(u^2\) unknown matrix entries occurs.

## 3. Explicit compact bounds and a fixed coordinate norm

Choose \(u\) distinct rational numbers \(t_j\) in \([-a_0,a_0]\), and write \(V=(v(t_0),\ldots,v(t_T))\). It is an invertible rational Vandermonde matrix. Set
\[
 M=\max\{1,u\,\operatorname{tr}((VV^t)^{-1})\},\qquad
 R_*=1+A_{\max}+B_{\max},
\]
\[
 Q_0=\operatorname{diag}\left(\frac1{uR_*^{2j}}\right)_{j=0}^T,\qquad
 \ell=\det Q_0=u^{-u}R_*^{-T(T+1)},\qquad
 \lambda_*=\frac{\ell}{M^{u-1}}.
 \tag{9}
\]
The constraints at the \(t_j\) give \(\operatorname{tr}(QVV^t)\le u\), hence every feasible positive semidefinite matrix satisfies \(Q\preceq MI\). The matrix \(Q_0\) is feasible on every rectangle. Maximizing determinant over the compact positive semidefinite feasible closure gives an attained optimum \(Q^*\) with
\[
 \ell\le\det Q^*\le M^u,\qquad
 \lambda_{\min}(Q^*)\ge\lambda_*.
 \tag{10}
\]
In particular the optimizer is positive definite. The same lower eigenvalue bound holds for \(Q_0\), since it is feasible, has determinant \(\ell\), and is bounded above by \(MI\).

Use \(m_0=u^2\) real coordinates: real diagonal entries, and the real and imaginary parts above the diagonal. A coordinate perturbation \(e\) changes the matrix by \(E\) with
\[
 \|E\|_{\rm op}\le\|E\|_{\rm F}\le2\|e\|_2.
 \tag{11}
\]
Put \(\delta=\lambda_*/8\). We optimize within the compact convex body
\[
 {\cal K}=\{Q:\delta I\preceq Q\preceq2MI,\ \phi_Q\le1
                \hbox{ on the rectangle}\}.
 \tag{12}
\]
It has the same optimum as (6), and contains \(Q_0\) and every optimizer. Every member lies in the coordinate ball of radius \(R_{\rm out}=4uM\) about zero. The extra factor two in the upper matrix bound gives interior room; the rectangle constraints already imply \(Q\preceq MI\).

Every rational quantity in (9)–(12) has polynomial bit length in \(T\) and the written widths. A tiny width or small \(\ell\) is charged through its binary length, not its numerical reciprocal.

## 4. Rational separation for determinant superlevel sets

For a positive rational trial \(t\), let
\[
 {\cal K}_t=\{Q\in{\cal K}:\det Q\ge t\}.
 \tag{13}
\]
This is convex because \(\log\det\) is concave on positive definite matrices. The following oracle returns either an exact feasible rational point or a rational central cut containing all of \({\cal K}_t\).

First test the two matrix bounds in (12). Rational symmetric elimination, applied also to the usual realification of a Hermitian matrix, either verifies positive semidefiniteness or supplies a rational vector witnessing a negative quadratic value. That vector gives a valid linear matrix-inequality cut. Fraction-free elimination and witness heights are polynomial; no principal-minor enumeration is required.

Next perform the four exact tests of Section 2. A violation gives (8). If these tests pass, \(Q\in{\cal K}\), so its inverse and determinant are well-defined rational numbers. If \(\det Q\ge t\), return \(Q\). Otherwise every \(X\in{\cal K}_t\) satisfies
\[
 \det(Q^{-1/2}XQ^{-1/2})>1,\qquad
 \operatorname{tr}(Q^{-1}X)>u
 \tag{14}
\]
by arithmetic–geometric mean. Hence the rational central half-space
\[
 \operatorname{tr}(Q^{-1}X)\ge u
 \tag{15}
\]
contains \({\cal K}_t\), and its boundary passes through \(Q\). No square roots or logarithms are computed: (14) proves validity of a cut whose coefficients come from the rational inverse.

The earlier separating cuts can also be weakened to central cuts through the query. Their coefficients, after rational normalization, have polynomial bit length in the query and fixed input. If the target body is empty, the same cuts remain valid. Equality in an edge constraint or determinant threshold is tested exactly.

## 5. Interior radius below the optimum

Fix rational \(0<\eta\le1/4\). All radii below are fixed independently of the determinant trial and of any unknown optimizer. Put
\[
 a=\frac{\eta}{4u},\qquad L_{\rm ev}=uR_*^{2T},\qquad
 h=\min\left\{\frac a{4L_{\rm ev}},
                 \frac{a\lambda_*}{4},\frac M4\right\}.
 \tag{16}
\]
At an optimum \(Q^*\), consider \(Q_s=(1-a)Q^*\). A coordinate perturbation of norm at most \(h\) has matrix operator norm at most \(2h\), so throughout the rectangle
\[
 \phi_{Q_s+E}\le1-a+2hL_{\rm ev}\le1-a/2.
 \tag{17}
\]
Also \(Q_s+E\succ\delta I\) and \(Q_s+E\prec2MI\). More precisely,
\[
 Q_s+E\succeq(1-3a/2)Q^*,
\]
because \(2h\le a\lambda_*/2\) and \(Q^*\succeq\lambda_*I\). Therefore
\[
 \det(Q_s+E)\ge(1-3a/2)^uD_{\max}
       \ge(1-3\eta/8)D_{\max}>(1-\eta)D_{\max}.
 \tag{18}
\]
The middle inequality is Bernoulli's inequality. Thus whenever \(t\le(1-\eta)D_{\max}\), the target body \({\cal K}_t\) contains a full coordinate ball of radius \(h\).

Its center need not be known. Its radius is known, and \(\log(1/h)\) is polynomial in \(T\), the written heights and \(\log(1/\eta)\). This scaling argument does not require a supplied optimizer or separation of active constraints.

## 6. The bounded rational ellipsoid primitive

We use this consequence of the rounded central-cut ellipsoid method: for a convex set inside a written rational ball of radius \(R_{\rm out}\), with an oracle returning either an exact rational member or a valid rational central cut, a bounded run returns a member or reports that the set contains no radius-\(h\) ball.

Start with the enclosing ball and make the oracle cuts. Rational outward-rounded updates preserve containment and decrease volume by a fixed factor \(\exp(-c/m_0)\) per step, for an absolute \(c>0\). After \(O(m_0^2\log(2R_{\rm out}/h))\) steps, continued containment of a radius-\(h\) ball contradicts the volume bound. Rounding precision, centers, shape matrices and arithmetic have polynomial bit size. These are the containment, volume and rounding statements in Lemmas 2.1–2.3 and the bit argument following Theorem 3.1 of Grötschel–Lovász–Schrijver, [The ellipsoid method and its consequences in combinatorial optimization](https://ir.cwi.nl/pub/10046/10046D.pdf), printed pages 173–177.

Only this rounded-ellipsoid engine is imported. No known inner-ball center is needed here: until a member is found, every cut preserves the whole target, and the volume argument uses only the possible ball's existence and radius. The failure result is not a decision of exact emptiness.

Apply it to (13), using (16). The resulting procedure \(\operatorname{Try}(t)\) obeys
\[
 \begin{array}{ll}
 {\rm YES}:&\text{an exact rational }Q\in{\cal K},\quad\det Q\ge t,\\
 {\rm FAIL}:&t>(1-\eta)D_{\max}.
 \end{array}
 \tag{19}
\]
The second line follows from (18). Each call costs polynomially many bit operations in \(T\), the rectangle heights, the height of \(t\), and \(\log(1/\eta)\). The rounded engine fixes query precision polynomially in \(m_0,\log R_{\rm out},\log(1/h)\) and the input size. The oracle at those bounded-height centers has polynomial output length. Normalizing its nonzero rational cuts before updates prevents an uncontrolled recursive increase in center precision.

## 7. Near-optimal matrices without exact threshold decisions

Initialize \({\tt lo}=\ell\), storing the exact witness \(Q_0\), and \({\tt hi}=M^u\). Bisect the rational interval. At midpoint \(t\), a YES replaces the lower endpoint and stored witness; a FAIL replaces the upper endpoint. Stop when
\[
 {\tt hi}-{\tt lo}\le\eta\ell.
 \tag{20}
\]
The lower endpoint always has an exact feasible witness, while the upper endpoint always exceeds \((1-\eta)D_{\max}\), initially by (10) and subsequently by (19). The returned matrix satisfies
\[
 \delta I\preceq Q_{\rm loc}\preceq2MI,\quad
 \phi_{Q_{\rm loc}}\le1,\quad
 (1-2\eta)D_{\max}\le\det Q_{\rm loc}\le D_{\max}.
 \tag{21}
\]
Indeed the final lower endpoint exceeds \((1-\eta)D_{\max}-\eta\ell\), and \(\ell\le D_{\max}\). The query count is
\[
 O\!\left(\log\frac{2M^u}{\eta\ell}\right).
 \tag{22}
\]
Midpoints have polynomial-size binary denominators. Neither \(1/\ell\) nor \(1/\eta\) is enumerated. This search does not assume that YES/FAIL answers are monotone near the optimum. Fix deterministic elementary arithmetic and root-isolation tie-breaking to make the whole supplier deterministic.

## 8. One compatible field metric and an exact determinant certificate

Choose rational \(0<\theta\le1/4\), and use
\[
 \eta=\frac{\theta}{32N},\qquad
 \epsilon=\frac{\theta}{32Nu},\qquad
 \kappa=\frac{1+\epsilon}{1-\epsilon}.
 \tag{23}
\]
Run the local supplier at one place in each conjugate pair, and mirror its output to the conjugate place. The rectangle is conjugation-symmetric, so this is valid. Put
\[
 r_\sigma=(\det Q_{\sigma,\rm loc})^{-1}.
 \tag{24}
\]
These are exact positive rationals, and (21) gives
\[
 m_\sigma\le r_\sigma\le\frac{m_\sigma}{1-2\eta}.
 \tag{25}
\]

Simultaneously approximate the local matrices by one \(K\)-Hermitian matrix \(\widehat Q\), with operator error at most \(\epsilon\delta\) at every embedding. Apply inverse Fourier interpolation to each conjugate-compatible entry array at the roots \(\zeta^{2j+1}\), round the resulting real power-basis coefficients rationally, and Hermitian-symmetrize. Certified root-of-unity approximations are included in the error. Entry coefficient precision \(O(\epsilon\delta/(Nu))\), with a fixed additional safety factor, suffices. The bit count is polynomial in \(N,T\), the written heights and \(\log(1/\theta)\). Independent algebraic optimizers and their field compositum are never constructed.

Set
\[
 Q=\widehat Q/(1+\epsilon),\qquad H=Q^{-1}.
 \tag{26}
\]
Since \(Q_{\sigma,\rm loc}\succeq\delta I\),
\[
 \kappa^{-1}Q_{\sigma,\rm loc}\preceq\sigma(Q)
      \preceq Q_{\sigma,\rm loc},\qquad
 \phi_{\sigma(Q)}\le1,\qquad
 \det\sigma(H)\le\kappa^u r_\sigma.
 \tag{27}
\]
Thus the actual field metric has exact point factor one on every rectangle.

Define the exact rational conservative certificate
\[
 {\cal D}(U)=K_\Lambda\,\kappa^{Nu}\prod_\sigma r_\sigma(U),
 \tag{28}
\]
with all \(N\) embeddings in the product. Let
\[
 {\cal D}_*(U)=K_\Lambda\prod_\sigma m_\sigma(U).
 \tag{29}
\]
This is the infimum ordinary determinant of compatible point-factor-one metrics on the same full rectangles: independent local optima give one inequality, and arbitrarily accurate common-field interpolation gives the other. The normalized-trace determinant identity and (25)–(27) imply
\[
 \det G_{\Lambda,H}\le{\cal D}(U),\qquad
 {\cal D}_*(U)\le{\cal D}(U)\le(1+\theta){\cal D}_*(U).
 \tag{30}
\]
For the last bound, \(\log\kappa\le3\epsilon\), \(-\log(1-2\eta)\le4\eta\), and hence
\[
 \log\frac{{\cal D}}{{\cal D}_*}
 \le3Nu\epsilon+4N\eta=\frac{7\theta}{32}<\frac\theta2.
\]
Also \(e^{\theta/2}\le1+\theta\) in the stated range. All powers and products actually used in (28) are rational and have polynomial bit length.

## 9. Robust search over original grades

The optimum \({\cal D}_*(U)\) is nondecreasing, because the rectangles expand. The computed certificate \({\cal D}(U)\) is not asserted to be monotone. It nevertheless supports the required original-word search.

Clear original quadratic grade denominators in an actual integer basis of \(L\), including affine offset and constant terms when present. Thus source grades lie in \(D_q^{-1}\mathbb Z\). Supply an original nonzero incumbent of rational energy \(U_{\max}\). Before forming any grade index or searching, enlarge \(D_q\) to \(\operatorname{lcm}(D_q,\operatorname{denominator}(U_{\max}))\). This preserves the source grade inclusion even when the incumbent lies outside the current affine branch, and gives the integer upper index \(K_{\max}=D_qU_{\max}\) of polynomial binary length.

At grade \(k\le K_{\max}\), declare YES when a positive-volume body's exact certificate (28) is below one, storing its local rational matrices. Declare YES also for an empty body or at a tangent grade. The unique real tangent minimizer is independently tested once for source membership, chamber membership and nonzero status whenever it lies within the incumbent cap. A constant empty chamber is discarded directly. These are the preceding original-cap search's conventions.

Bisect the integer interval with lower endpoint \(0\), declared YES, and upper endpoint \(K_{\max}+1\), a sentinel NO. At each actual midpoint replace the lower endpoint on YES and the upper endpoint on NO. Stop at consecutive integers. Store the witness at the final positive-volume lower endpoint; if it is zero or tangent, use the direct test instead.

Suppose this written chamber contains an original first of grade index \(k_\mu\), and
\[
 {\cal D}_*(\mu)<\frac1{1+\theta}.
 \tag{31}
\]
Every actual query \(k\le k_\mu\) then returns YES: either its body is empty/tangent, or (30) and monotonicity of \({\cal D}_*\) imply \({\cal D}(k/D_q)<1\). Every encountered NO therefore lies strictly above \(k_\mu\). The invariant \({\tt hi}>k_\mu\) holds initially and persists. At termination,
\[
 {\tt lo}={\tt hi}-1\ge k_\mu.
 \tag{32}
\]
The lower endpoint is a valid YES. If positive-volume, its stored metric passes and its body contains the first; if tangent, the direct test supplies that first. Fluctuations of the approximate test above \(\mu\) are harmless. The algorithm need not find the largest passing grade.

There are polynomially many grade queries. Synthesize the field metric and invoke the canonical-prefix reader only once at the final positive-volume YES. No binary-high numerical grade scan and no exact comparison of an unknown algebraic optimum with one are needed.

## 10. Complete original roots and total costs

If (28) is below one, the actual ordinary coefficient Gram has determinant below one, and every evaluation at a protected word is integral with local operator norm at most one. The already proved strict-prefix evaluation contraction gives a nonzero canonical prefix vanishing on every source word in the cap. This applies to the complete prefix through its semistable quotients, not just to individual short coefficient vectors.

Take a nonzero polynomial in the prefix, list all its field roots, invert \(Y\) exactly, and test original membership, the chamber and the original quadratic bound. Discard zero for shortest-word comparison. Constants, rootless polynomials and empty inverse fibers are paid false branches. A passing cap contains at most \(T\) source words, counting zero if present; the output lists all nonzero protected words. A paid bank of chambers is processed in full, and its least verified nonzero output is exact whenever (31) holds in one first-bearing chamber.

For a supplied actual module, local metrics, support queries, original-grade search and field synthesis cost
\[
 \operatorname{poly}(d,N,T,\beta,\log(1/\theta)),
 \tag{33}
\]
with a fixed exponent on all written heights. Here \(\beta\) includes the written rational \(\theta\), support grid, incumbent, maps, module description and original data. The additional accuracy dependence is logarithmic; a long rational encoding is charged even if its numerical value is simple.

Actual module acquisition remains separate: native unary \(q\)-ordering costs \(\operatorname{poly}(N,T,\beta)\); arbitrary additive sources retain the ordinary Newton-simplex bound \((d+N+T)^{O(T+1)}\operatorname{poly}(\beta)\). The final canonical call has native rank \(u\) over degree \(N\), with existing cost
\[
 \exp\!\bigl(O(u^4\log^2(2N)+u^8)\bigr)
       \operatorname{poly}(\text{acquired height},\log(1/\delta_{\rm fail})).
 \tag{34}
\]
Field-root and original checks are charged at their actual sizes. Improvement (33) does not make (34), or arbitrary additive module acquisition, polynomial in growing \(T\).

## 11. Conditioned extension to other fixed-dimensional domains

The ellipsoid proof needs only rational central separation for \(\phi_Q(t)\le1\), explicit polynomial-height compact bounds, a feasible positive \(Q_0\), and a written bound for \(\|v(t)\|^2\). It does not require a rectangle after these data are available.

The following is a conditioned corollary, not an assertion about arbitrary implicit projections. Suppose the physical feature domain is a written compact semialgebraic set in a fixed number \(k\) of real variables, with polynomial features and a written finite description. Assume the compact and conditioning data above have been acquired. For a fixed rational query \(Q\), exact real-algebraic sampling decides whether
\[
 t\in S,\qquad v(t)^tQ\overline{v(t)}>1
 \tag{35}
\]
has a solution, and supplies an algebraic witness when it does. At fixed \(k\), its cost and the witness degree/heights are polynomial in the numerical feature degree, description length and coefficient bit size. The matrix entries are fixed coefficients, not additional quantified variables. For coefficients in one written ordered real number field, retain its primitive element and isolating interval as one additional variable; its degree is charged and no cross-call compositum is formed. These are the fixed-dimensional sampling and bit bounds used in the prior optimal-design work; see Sections 2.2 and 2.5 of [Basu's September 2014 survey](https://www.math.purdue.edu/~sbasu/raag_survey2011_final-sep4-2014.pdf).

An algebraic witness must still yield a valid rational cut. Write its evaluation functional as \(a\cdot X\), with \(a\cdot Q=1+\Delta\), \(\Delta>0\). Algebraic value isolation supplies a positive rational lower bound on \(\Delta\) with polynomial bits. Equivalently, a polynomial-height equation for this nonzero algebraic number and the root bound for its reciprocal give such a bound. Test the written outer coordinate ball first. For remaining queries and all feasible matrices \(\|X\|_2\le R_{\rm out}\). Approximate \(a\) rationally by \(\widetilde a\), with a rational error allowance
\[
 \|\widetilde a-a\|_2\le\varepsilon_a,\qquad
 2R_{\rm out}\varepsilon_a<\Delta.
\]
Then
\[
 \widetilde a\cdot X\le1+R_{\rm out}\varepsilon_a
 \tag{36}
\]
is valid for every feasible \(X\) and strictly violated at the query \(Q\). Its central weakening is the required rational cut. Polynomial algebraic separation bounds pay for this precision; tiny positive violation is not silently treated as constant.

Thus the same near-optimal metric and robust energy-search conclusions hold for these fixed-dimensional, explicitly conditioned domains, with polynomial numerical-degree cost. Full feature rank, acquisition of conditioning bounds, and the exact written-domain representation remain hypotheses. Weak membership alone, or a projection still requiring an unbounded number of quantified physical variables, is not covered.

## 12. Attribution and work record

The preceding [rectangle supplier](ACQUIRING_OPTIMAL_FIXED_DEGREE_RECTANGLE_METRICS_AND_ORIGINAL_WORDS.md) and [closed degree-two processor](DEGREE_TWO_RECTANGLE_METRICS_FROM_FOUR_TESTS.md) are unchanged. The published [optimal design on caps](OPTIMAL_DESIGN_ON_CAPS_AND_CONSTANT_DEGREE_CAPTURE.md) and [automatic mixed-relation optimal design](OPTIMAL_DESIGN_FOR_AUTOMATIC_MIXED_RELATION_CAPTURE.md) already establish compatible all-combination design processing and fixed-dimensional real-algebraic methods. No novelty is claimed for optimization–separation equivalence, the subharmonic maximum principle, univariate positivity algorithms, or the general design viewpoint.

The result proved here is the explicit polynomial-in-degree rational separation implementation, its determinant-superlevel interior ball and fixed-height weak-feasibility clock, and robust original-grade search under a uniform determinant margin. It supplies a metric within the entire written local class. It does not prove that any first-bearing cap passes, supply a hidden occupied chamber, or infer a finite first-shell module.

This proof was derived analytically. Primary-source text and the frozen predecessor were read; no mathematical program, numerical experiment, test, build, repository edit or Git mutation was performed.
