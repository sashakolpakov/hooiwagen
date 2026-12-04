# Choosing embedding weights for a phase cut

This note gives a fitted cut, a certificate that all weights fail at a specified center, and a separate minimum-preserving cut from an overbudget native intersection.

In a named right-hand fiber \(b_0+I\) let \(b\in F=\mathbb Q(Y)\) have coefficient energy \(q(b)=\|b\|^2\le e\). The degree \(m\) is a power of two and \(Y^m=-1\). Take \(N\ge2\) distinct written anchors \(c_j\in b_0+I\). A phase menu at anchor \(j\) contains every \(v/\bar v\) for \(v=b-c_j\ne0\) whose conjugation-asymmetric numerator ideal relative to \(I\) has norm at most \(W_j\). Put \(t_j=(W_j NI)^{2/m}\). After testing the anchors and the exact two-phase divisions without success, all covered anchors of any affordable word belong to one of the listed affine \(F^+\)-lines through pairs of anchors. Write \(\mathcal L\) for these lines. Their incidences and the phase trials are computed in the original lattice. [Two-phase construction](PROJECTIVE_CM_PHASE_CUTS.md)

## A rational optimization at any proposed center

Let \(z\) be a rational trial center in the coefficient ball. Choose a positive semidefinite symmetric matrix \(A_j\) from the real linear span of the multiplication matrices of \(F^+\) on \(F\). Its eigenvalues are its embedding weights (each complex place counts twice). Define \(q_A(y)=y^{\mathsf T}Ay\). For every uncovered anchor, AM–GM gives
\[
         q_{A_j}(b-c_j)\ge t_j\det(A_j)^{1/m}.
\]
Indeed \(D=(b-c_j)I^{-1}\) is integral and \(ND\) bounds the norm of the numerator of \(D/\bar D\). For singular \(A_j\) the right side is zero.

Impose \(A=\sum_j A_j\preceq{\bf1}\) and \(0\le\lambda_j\le t_j\det(A_j)^{1/m}\). Then
\[
      \sum_j q_{A_j}(b-c_j)\ \ge\ H,\qquad
      H=\min_{\ell\in\mathcal L}\sum_{j:c_j\notin\ell}\lambda_j .
\]
For given matrices the left side has the following affine upper bound on the entire original ball:
\[
 U_z(b)=e-2\langle({\bf1}-A)z,b\rangle+q_{{\bf1}-A}(z)
           -2\sum_j\langle A_jc_j,b\rangle+\sum_jq_{A_j}(c_j).
\]
Use \(q(b)\le e\) and expand \(q_{{\bf1}-A}(b-z)\ge0\). At the trial point this gives
\[
        U_z(z)=e-q(z)+\sum_j q_{A_j}(c_j-z).
\]
Optimize \(H-U_z(z)\) over all matrices and masses at once. A positive value gives the explicit cut \(U_z(b)\ge H\). The phase searches may wait until a positive certificate is obtained and then need only use anchors of positive mass. If one of their pairs returns a genuine affordable completion, the search has a word. Otherwise their failure proves the cut. All written subpools are included by setting unused matrices and masses to zero.

Before normalization the coefficient of the original ball constraint can be any \(s\ge\lambda_{\max}(A)\). Divide all weights, masses, and \(s\) by \(s>0\). At the trial point the tangent bound pays exactly the shared unused energy \(e-q(z)\). No candidate weight grid is needed.

## Bit cost at a specified margin

For rational-coordinate \(I,e,c_j,z\), integer \(W_j\ge1\), and rational \(0<\epsilon\le1\), a rational certificate is obtainable in polynomial time in the written pool, field dimension, input bit length and \(\log(1/\epsilon)\) whenever the normalized optimal margin is at least \(\epsilon\). Failure at the specified precision gives no claim about a smaller positive margin.

Use the real-cyclotomic power-basis coefficients of each multiplication matrix as coordinates, or any rational basis of the same real symmetric algebra with polynomial-height conversion. The conditions \(A_j\succeq0,\ {\bf1}-\sum A_j\succeq0\) admit rational separation by symmetric elimination. For the determinant condition use the rational comparison
\[
                 \lambda_j^m\le (W_jNI)^2\det A_j .
\]
At a violating positive definite rational \(A_j=V\), find a rational \(r\) strictly between \(t_j\det(V)^{1/m}\) and the violating \(\lambda_j\). Every feasible matrix \(U\) with associated mass \(\lambda\) satisfies
\[
             \lambda\le(r/m)\operatorname{tr}(V^{-1}U).
\]
This follows by AM–GM on \(V^{-1/2}UV^{-1/2}\). At a violating singular \(V\succeq0\), replace \(V\) in the tangent formula by \(V+\delta{\bf1}\) with positive dyadic \(\delta\) small enough that the powered comparison still fails. The normalized trace at the query is at most one, so this rational inequality still separates. The gap in the powered rational comparison is either zero or at least the reciprocal of its denominator. Expanding \(\det(V+\delta{\bf1})\) and bounding its rational coefficients bounds the required bisection and perturbation bit counts polynomially in the dimensions and query bit size.

Finally require every line inequality \(\sum_{j:c_j\notin\ell}\lambda_j-U_z(z)\ge\epsilon/2\). Matrix entries are bounded by one; \(\lambda_j\le\max(1,(W_jNI)^2)\). A strictly interior point of the structural constraints is \(A_j={\bf1}/(4N)\) with the same positive rational mass at each anchor, chosen between \(s_0/(32N)\) and \(s_0/(16N)\) for \(s_0=\min(1,\min_j(W_jNI)^2)\). Around this point a ball of radius \(2^{-\operatorname{poly}(S)}\) stays structurally feasible: control each matrix perturbation in operator norm by \(1/(8N)\), and vary the masses by less than half their common value. The real field basis and its multiplication matrices have polynomial conversion bit cost and norm bounds of polynomial bit height. Here \(S\) includes the written optimization problem. Given an optimal margin of at least \(\epsilon\), mix an optimizer with this structural ball in a fraction of order \(\epsilon/(1+M)\), where \(M\) bounds the absolute values of the affine objectives on the outer box. With a sufficiently small explicit constant, the resulting ball satisfies every margin inequality at \(\epsilon/2\). Its logarithmic inverse radius is polynomial in the input and precision. Rational ellipsoid feasibility with the separation routines above therefore suffices. Verify the matrices, masses and inequalities exactly before using the cut. [Ellipsoid feasibility with a separation oracle](https://www.cs.princeton.edu/~hy2/teaching/fall25-cos521/notes/ellipsoid.pdf)

## When every choice of weights passes

Use one coordinate per complex place, with equal weights in each arithmetic mean. Write \(D_{j\sigma}=|\sigma(c_j-z)|^2\) and \(s=e-q(z)\). The optimum has no positive separating margin exactly when there are a probability mixture of lines, with incidence probabilities \(\pi_j\), and numbers \(v_\sigma\ge0\) such that
\[
 \operatorname{mean}_\sigma v_\sigma\le s,\qquad
 \operatorname{GM}_\sigma(D_{j\sigma}+v_\sigma)\ \ge\ t_j(1-\pi_j)
 \quad\text{for every }j.
\]
Here \(\operatorname{GM}\) denotes the geometric mean with a zero factor allowed. This gives a test for failure of the entire fitted family on the written anchors.

To see the equivalence, allow weights \(w_{j\sigma}\ge0\) with \(\sum_jw_{j\sigma}\le1\). For a given \((\pi,v)\) use the payoff
\[
 \sum_j t_j(1-\pi_j)\operatorname{GM}_\sigma(w_{j\sigma})
 -\operatorname{mean}_\sigma\sum_j w_{j\sigma}(D_{j\sigma}+v_\sigma).
\]
Its maximum is zero exactly when every displayed geometric-mean inequality holds. AM–GM proves one direction. For the converse use weights proportional to reciprocals of \(D_{j\sigma}+v_\sigma+\epsilon\) on a violating anchor, and let \(\epsilon\) decrease until the strict violation is detected. Minimizing the payoff at fixed \(w\) chooses a maximum-weight line and charges \(s\max_\sigma\sum_j w_{j\sigma}\) for the slack. The finite-dimensional compact convex minimax theorem interchanges the extrema, since the payoff is continuous, concave in the weights and affine in \((\pi,v)\). Any strictly positive payoff can be scaled to \(\max_\sigma\sum_jw_{j\sigma}=1\), where the slack charge agrees with the normalized fitted program. The real multiplication algebra allows every real embedding tuple. A strict witness can also be approximated by rational coordinates inside the normalized feasible set.

In particular \(s\ge\max_jt_j\) protects the entire inner ball even if every embedding weight can be learned. Take \(v_\sigma=s\) at every place and any line mixture. The degree-eight replay gives a point nearer the boundary which passes the entire fitted family and which a phase-defect inequality separates. At the native scale \(\log p=(\log 2)n/4+o(n)\), \(m=n/2\), \(NI=p\) and \(\log W_j=\operatorname{polylog} n\), the threshold is \(2+o(1)\).

For a positive cut of margin \(d=H-U_z(z)>0\) and nonzero gradient \(g=\nabla U_z\), project the trial \(z\) to the supporting hyperplane in a written positive metric \(M\). Its squared distance to every affordable word decreases by at least \(d^2/(g^{\mathsf T}M^{-1}g)\). Expand the two squared distances and use \(U_z(b)\ge H\). A zero gradient with positive margin proves emptiness. Repeating this step needs a lower bound on the normalized margins or a different source of progress when the optimum margin vanishes.

## Transferring a phase defect back into the original lattice

There is also an inequality specific to a globally shortest mixed native word. Use the coefficient metric at the conductor edge, with \(q(f)=q(a)+q(b)\) for \(f=a+Xb\), and \(I=\{u:Xu\in P\}\). The original prime lattice is \(P\). Fix the left component \(a\) and take \(c\) in the compatible right coset. For a written phase put \(L_h(z)=z-h\bar z\). Any nonzero written multiplier \(d\) with \(dL_h(I)\subseteq I\) yields the following disjunction on a global minimum:
\[
 L_h(b-c)=0\quad\text{or}\quad
 q\bigl(dL_h(b-c)\bigr)\ge q(a)+q(b).
\]
Indeed \(XdL_h(b-c)\) is an original native word. Check the multiplier condition by applying the map to an integer basis of \(I\). For instance if \(h\bar I=I\mathfrak b/\bar{\mathfrak b}\) for an integral ideal \(\mathfrak b\), the integer \(d=N\mathfrak b\) works since \(d\in\bar{\mathfrak b}\). With large multipliers the resulting unscaled bound may be weak.

Suppose a failed division supplies an integral intersection \(y\) in the compatible right coset above its budget. Then \(X(b-y)\ne0\) is native, giving the affine cut
\[
                 2\langle y,b\rangle\ \le\ q(y)-q(a).
\]
It holds without knowing the value of the original minimum and preserves every globally minimizing completion with this left component. For pruning at a general decision threshold, the separate image-ideal bound holds on every affordable completion. In the degree-eight example it gives the stronger inequality. The actual global minimum is three, while every nonzero pure right word has integral energy at least \(\lceil\sqrt{17}\rceil=5\). The new minimum comparison makes no additional gain there.

The native chord and dense dyadic calculations have different consequences for iteration. On the degree-eight example the discrete cut removes two distinct fractional points that survive the fitted norm test. Within the larger box of individually affordable integer digits, the discrete cut also excludes a native candidate of energy three, and the intersection cut excludes another of energy four. The right budget is two. In the dense dyadic family parity is already known, and any global halfspace preserving all minima deletes at most one wrong sign corner. Neither calculation bounds the number of cuts needed on an arbitrary original prime input. [Native weighted chord](WEIGHTED_NATIVE_PHASE_CHORD.md) · [Discrete phase gaps and native centers](NATIVE_PHASE_DEFECT_GAPS.md) · [Dense dyadic cut and midpoint bound](WEIGHTED_DYADIC_PHASE_CUT.md)

## One cut for a whole polyhedral cell

Suppose a previous transfer has returned a nonempty bounded rational polytope \(P_0\) of trial points in the right ball. Coordinates fixed by earlier moves can be equalities. The anchors, norm thresholds and incidence lines are the same throughout the cell. If **every** point in \(P_0\) violates some fitted cut, then **one** weight choice and **one** affine cut reject the entire cell. No enumeration of its vertices or candidate integral suffixes is needed.

For a feasible pair of matrix and mass tuples \(w=(A_j,\lambda_j)_j\) set
\[
 G(w,z)=H(w)-e+q(z)-\sum_j q_{A_j}(c_j-z).
\]
Its dependence on \(z\) is convex with Hessian \(2({\bf1}-\sum_j A_j)\). It is continuous and concave in \(w\), including the minimum over the incidence lines. Compact convex minimax gives
\[
 \min_{z\in P_0}\max_w G(w,z)=\max_w\min_{z\in P_0}G(w,z).
\]
The common value is positive by compactness if every point violates a fitted cut. At a maximizing \(w\), take a minimizer \(z_*\) of its quadratic on \(P_0\). The first-order condition gives \(\nabla_z G(w,z_*)\cdot(z-z_*)\ge0\) throughout the cell. This gradient equals minus the gradient of the affine majorant \(U_{z_*}\) in its argument. Hence \(H(w)-U_{z_*}(z)\ge G(w,z_*)>0\) throughout the cell. Every affordable original completion obeys the opposite inequality after its positively weighted phase trials have failed.

For a requested margin \(\epsilon\), search over the same rational matrix/mass body as before. To separate the new constraints \(G(w,z)\ge\epsilon/2\) for all \(z\in P_0\), minimize one rational convex quadratic over the supplied rational polytope, choose a minimum-mass complement of an incidence line and use its violated affine inequality in the variables \(w\). Rational convex quadratic programming has polynomial bit complexity and permits an exact rational minimizer. The structural-ball argument in the pointwise proof carries through with a uniform bound on the affine objectives over \(P_0\). Thus the bit cost is polynomial also in the cell description and \(\log(1/\epsilon)\) when the optimum is at least \(\epsilon\). At the final rational witness recheck the minimizing quadratic and the affine separation. This cost concerns a written cell; obtaining all relevant cells remains an obligation. [Kozlov, Tarasov and Khachiyan on convex quadratic programming](https://www.sciencedirect.com/science/article/pii/0041555380900981)

There is a compact description of the exact real survivor as well. Replace \(v_\sigma\) in the no-cut test above by \(V_\sigma-|\sigma z|^2\). The conditions become
\[
 V_\sigma\ge|\sigma z|^2,\qquad \operatorname{mean}V_\sigma\le e,\qquad
 \operatorname{GM}_\sigma\!\left(V_\sigma-2\Re(\overline{\sigma c_j}\,\sigma z)+|\sigma c_j|^2\right)
 \ge t_j(1-\pi_j).
\]
All quantities inside the geometric means are nonnegative. These constraints are jointly convex in the cell coordinates \(z\), the lifted variables \(V\), and the line mixture. In rational multiplication matrices the first condition is the Schur complement \(V-M_z^{\mathsf T}M_z\succeq0\); the geometric mean is the determinant root of the corresponding nonnegative real multiplication matrix. In particular, an exposed cell intersecting the protected inner ball cannot be excluded in its entirety by this fitted family alone.
