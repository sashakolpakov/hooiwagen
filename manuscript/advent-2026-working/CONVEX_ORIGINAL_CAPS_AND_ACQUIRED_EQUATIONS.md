# From convex original caps to acquired equations

Alexander Kolpakov — Advent 2026

Working Chapter 46, 11 December 2026.

[Chapter 45](ACQUIRING_RECTANGLE_METRICS_AND_RECOVERING_ORIGINAL_WORDS.md) acquired a coefficient metric on a written rectangle and used a passing determinant to recover original words. This chapter makes two improvements. First, metric acquisition on rectangles can be polynomial in the numerical polynomial degree: exact edge tests and rational ellipsoid cuts replace quantifier elimination over all matrix entries. Second, the rectangle can be replaced by the actual image of an arbitrary written convex original cap. A small outer polygon represents that image closely enough for every metric in the chosen polynomial class at once.

The construction keeps every original linear inequality and the original quadratic objective. It does not require a short list of inequalities that already describes the projection. Its geometric part uses support optimization with actual feasible rational lifts, and its metric part returns one compatible number-field matrix with an exact evaluation bound.

What remains conditional is the determinant needed for an equation. The procedure acquires a metric near the best value in the entire stated class on the actual projected cap. It does not prove that this best value is below one on every shortest-word input. The final canonical-prefix step is quantum; all new support, polygon, matrix and energy-search steps are deterministic classical algorithms.

## 1. The actual source and the metric-acquisition theorem

Let
\[
 K=\mathbb Q(\zeta),\qquad \zeta=\zeta_{2N},\qquad
 R=\mathbb Z[\zeta],\qquad N\ge2\text{ a power of two}.
 \tag{46.1}
\]
An actual rational lattice or affine lattice \(\mathcal S\) has ordinary coordinate dimension \(d\). Its source points have written integer coordinates, and its real affine span is identified with \(\mathbb R^d\). The positive original quadratic objective is
\[
 q(x)=E_{\rm aff}+(x-p_{\rm aff})^{\mathsf T}
                       G(x-p_{\rm aff}),\qquad G>0,
 \tag{46.2}
\]
with rational data and \(E_{\rm aff}\ge0\). A written rational affine packing \(Y\) maps these coordinates injectively into \(K\), with an exact inverse on its rational image. For a unary ideal this can be the original field coordinate. The general scalar packing from Chapters 43–45 also applies.

The physical cap is
\[
 C_U=P\cap\{x:q(x)\le U\},
 \tag{46.3}
\]
where \(P\) is a written rational polytope. Rational affine-hull constraints are incorporated into the source first; empty or zero-dimensional branches are checked directly. Henceforth \(d\ge1\) and \(P\) has interior in these coordinates. A rational box containing the whole incumbent ellipsoid can be added, so we may assume that \(P\) is bounded.

Fix a field center \(z\in K\), a numerical degree \(T\ge1\), and \(u=T+1\), before varying \(U\). Use the coefficient basis
\[
 \Phi(X)=(1,X-z,\ldots,(X-z)^T)^{\mathsf T}
\]
and the full-source module
\[
 \Lambda=\{P_0\in K[X]:\deg P_0\le T,\
                         P_0(Y(\mathcal S))\subseteq R\}.
 \tag{46.4}
\]
This is an \(R\)-module of native rank \(u\), even when the packed source is only an additive subgroup. Its ordinary dimension is \(Nu\), not \(du\). No module defined only by the unknown finite cap words is assumed.

Let \(K_\Lambda\) be the exact rational ordinary Gram determinant of \(\Lambda\) for coefficient matrix \(I\), using normalized trace. For a compatible \(K\)-Hermitian matrix \(H>0\), coefficient norm is
\[
 q_H(a)=\frac1N\operatorname{Tr}_{K/\mathbb Q}
                    (\overline a^{\mathsf T}Ha).
\]
At a complex embedding put
\[
 K_\sigma(U)=\sigma(Y(C_U)-z),\qquad
 v(w)=(1,w,\ldots,w^T)^{\mathsf T}.
 \tag{46.5}
\]
The set \(K_\sigma(U)\) is a compact convex planar body or a nontrivial segment whenever \(C_U\) has positive volume. The evaluation convention is
\[
 |a^{\mathsf T}v(w)|^2
 \le (a^*Ha)\,
             v(w)^{\mathsf T}H^{-1}\overline{v(w)}.
 \tag{46.6}
\]

Define \(D_*(U)\) to be the infimum ordinary determinant on \(\Lambda\), over compatible positive metrics for which the second factor in (46.6) is at most one on every exact image \(K_\sigma(U)\).

**Acquisition theorem.** For a written rational \(0<\theta\le1/4\), the classical procedure below returns a compatible metric and an exact rational certificate \(D(U)\) such that
\[
 \det G_{\Lambda,H}\le D(U),\qquad
 D_*(U)\le D(U)\le(1+\theta)D_*(U).
 \tag{46.7}
\]
For a supplied \(\Lambda\), its cost is polynomial in \(d,N,T\), the written heights and the numerical reciprocal \(1/\theta\). On written rectangles, the corresponding metric-acquisition cost is polynomial in \(\log(1/\theta)\) instead. Both statements retain a fixed exponent on the separate original-height factor.

A passing certificate \(D(U)<1\) supplies a complete original-word reader through that cap. With a paid chamber bank, the sufficient first-word condition is
\[
 D_*(\mu)<\frac1{1+\theta}
 \tag{46.8}
\]
on at least one first-bearing member at its original first grade \(\mu\). The algorithm searches grades by binary length and invokes the canonical-prefix reader only at its final passing cap. It does not assume that the approximating polygons or computed certificates are monotone.

## 2. Source formation and conditioning before the energy search

Chapter 45 gives the complete construction of (46.4). In actual affine integer coordinates, a degree-\(T\) polynomial is integral on the whole source exactly when it is integral at the Newton simplex
\[
 p+\sum_{j=1}^d\alpha_jb_j,\qquad
 \alpha_j\ge0,\quad \sum_j\alpha_j\le T.
 \tag{46.9}
\]
Forward differences prove necessity and sufficiency, including negative integer arguments. HNF after denominator clearing acquires the full solution module. Its cost is
\[
 (d+N+T)^{O(T+1)}\operatorname{poly}(\beta),
 \tag{46.10}
\]
or \(\operatorname{poly}(N,T,\beta)\) for a unary ideal by the developed native q-ordering construction. Here and below \(\beta\) charges the actual written source and maps. These costs are separate from metric acquisition.

Take a genuine nonzero original incumbent of energy \(U_{\max}\). Clear the quadratic grading in actual integer source coordinates, including affine linear and constant terms, and also clear \(U_{\max}\). This gives
\[
 q(\mathcal S)\subseteq D_q^{-1}\mathbb Z,\qquad
 K_{\max}=D_qU_{\max}\in\mathbb Z.
 \tag{46.11}
\]
The bit length of \(K_{\max}\) is polynomial; its numerical value need not be.

Exact rational convex quadratic minimization on \(P\) gives its unique minimizer \(p\) and value \(E=q(p)\). The standard rational linear and convex quadratic algorithms used in Chapter 44 have polynomial bit cost. Rationality and height bounds can also be seen from the linear optimality equations on the attained active face. Check \(p\) directly for original membership whenever \(E\le U_{\max}\). Below \(E\) the cap is empty; at \(E\) it is the single point \(p\).

The first possible source grade strictly above \(E\) is
\[
 U_0=\frac{\lfloor D_qE\rfloor+1}{D_q}.
 \tag{46.12}
\]
If \(U_0>U_{\max}\), only the direct tangent test remains. Otherwise we acquire a physical inner ball valid at every subsequent grade.

Rational linear programming supplies \(b\) and \(r_P>0\) with \(B(b,r_P)\subset P\). For example, in each row inequality use its rational \(\ell_1\) norm to bound its Euclidean norm and maximize an inscribed radius, capped at one. Full interior makes that radius positive. Put
\[
 \Delta_0=U_0-E,\quad
 \lambda=\min\left\{\frac12,
       \frac{\Delta_0}{4(1+q(b)+q(p))}\right\},\quad
 c=(1-\lambda)p+\lambda b.
 \tag{46.13}
\]
Convexity gives \(q(c)\le E+\Delta_0/4\), and \(B(c,\lambda r_P)\subset P\). Write \(q(x)=x^{\mathsf T}Gx+2g^{\mathsf T}x+q_{\rm const}\). With rational \(A\ge\|G\|_{\rm op}\) and \(C\ge\|Gc+g\|\), take
\[
 r_0=\min\left\{\frac{\lambda r_P}{2},
              \frac{\Delta_0}{8(1+C+A)},1\right\}.
 \tag{46.14}
\]
For \(\|h\|\le r_0\), the increase in \(q\) is at most \(2Cr_0+Ar_0^2\le\Delta_0/4\). Thus \(B(c,r_0)\) lies inside \(C_{U_0}\), and hence in every \(C_U\) with \(U\ge U_0\).

Positive definiteness and the incumbent give a rational outer ball about \(c\). For example \(\lambda_{\min}(G)\ge\det G/(\operatorname{tr}G)^{d-1}\) bounds the incumbent ellipsoid. Choose a dyadic upper bound on its radius and on its distance from \(c\). Every radius and inverse radius has polynomial logarithmic height. A very thin cap is therefore charged by precision bits, not supplied through an unknown condition number.

## 3. A bounded feasibility engine

We use one standard convex-optimization engine, with its arithmetic contract exposed. Let a convex target in \(\mathbb R^m\) lie in a written rational outer ball of radius \(R\). Suppose that at any rational query an oracle either returns exact membership or a rational central half-space containing the target.

The outward-rounded ellipsoid algorithm preserves containment and decreases volume by a factor \(\exp(-c/m)\) per cut, for an absolute \(c>0\). Consequently, after
\[
 O\!\left(m^2\log\frac{2R}{r}\right)
 \tag{46.15}
\]
iterations, it either has returned an exact rational member or can conclude that the target contains no Euclidean ball of radius \(r\). All center and shape-matrix precisions are polynomial in the displayed logarithms and the input size; rational cuts are normalized before updates. The center of a possible inner ball need not be known.

This is the containment, volume and bit-rounding content of Lemmas 2.1–2.3 and the argument following Theorem 3.1 in [Grötschel–Lovász–Schrijver, The ellipsoid method and its consequences in combinatorial optimization](https://ir.cwi.nl/pub/10046/10046D.pdf), printed pages 173–177. We use its bounded radius-ball conclusion, not a nonexistent general exact-feasibility oracle for thin convex sets.

The physical cap has an exact rational separation oracle. Test its linear inequalities and its quadratic bound. If \(q(x)>U\), convexity gives the valid cut
\[
 \nabla q(x)\cdot(y-x)\le U-q(x)<0
                      \qquad(y\in C_U).
 \tag{46.16}
\]
Linear superlevel constraints can be added without changing this interface. These cuts and the common balls from Section 2 are sufficient for the support algorithm next.

## 4. Actual rational support points and enclosing support values

Let a nonempty rational convex body satisfy
\[
 B(b,\rho)\subset C\subset B(b,R),\qquad 0<\rho\le R,
 \tag{46.17}
\]
with exact rational separation. For a rational objective \(\ell(y)=a\cdot y+a_0\), choose rational \(C_a\ge\|a\|\). A constant objective returns \(b\). Given rational tolerance \(\tau>0\), put
\[
 \lambda_s=\min\left\{\frac14,
                    \frac{\tau}{8(1+C_aR)}\right\}.
 \tag{46.18}
\]
Let \(h=\max_C\ell\) and let \(y_*\) be an analysis-only maximizer. Convexity puts the ball
\[
 B((1-\lambda_s)y_*+\lambda_s b,\lambda_s\rho)
                                                        \subset C.
\]
On this whole ball,
\[
 \ell(y)\ge h-\lambda_s C_aR-\lambda_s\rho C_a
                                      \ge h-\tau/4.
 \tag{46.19}
\]
Thus every superlevel target \(C\cap\{\ell\ge t\}\) with \(t\le h-\tau/2\) contains a ball of the known radius \(\lambda_s\rho\).

Run the bounded feasibility engine with that radius. Success returns an actual rational feasible point; failure implies \(t>h-\tau/2\). Start with lower value \(\ell(b)\), storing \(b\), and upper value \(\ell(b)+C_aR\). Bisect: on success retain the point and raise the lower endpoint; on failure lower the upper endpoint. Stop when their difference is at most \(\tau/2\). The upper endpoint always exceeds \(h-\tau/2\), so the returned point \(y\) obeys
\[
 y\in C\text{ exactly},\qquad \ell(y)>h-\tau.
 \tag{46.20}
\]
Answers in the narrow unresolved zone need not be monotone. The invariant, rather than exact feasibility there, proves (46.20). The cost is polynomial in written sizes and \(\log(1/\tau)\); neither \(R/\rho\) nor \(1/\tau\) is enumerated.

Now allow the objective coefficients to lie in one ordered real number field. Approximate the objective uniformly on the written outer ball to error \(\tau/8\) by a rational one. Optimize that approximation to additive error \(\tau/4\). The returned physical point is still rational and exactly feasible, while its true objective is at least \(h-\tau/2\). Compute a rational upper approximation to its true value with error at most \(\tau/4\), then add \(\tau/2\). The resulting rational support bound \(\beta_\ell\) satisfies
\[
 h\le\beta_\ell\le h+3\tau/4.
 \tag{46.21}
\]
All algebraic evaluations use one isolated embedding, with polynomial bit precision. We have both objects needed below: an actual near-support physical lift, and a certified upper support value.

## 5. Relative image balls and an attained triangle

At one representative of a conjugate pair, write the real and imaginary reading as
\[
 F(x)=Dx+a,\qquad D:\mathbb R^d\longrightarrow\mathbb R^2.
 \tag{46.22}
\]
Its coefficients lie in the one ordered real field \(\sigma(K^+)\). Exact field rank tests distinguish a planar image from a segment. The rank cannot be zero: a nonzero rational source direction has a nonzero field image, and its value cannot vanish at an embedding.

A rational upper singular-value bound and positive lower bound for the nonzero singular values turn (46.17) into relative image balls. In rank two use \(DD^{\mathsf T}\): a positive lower bound for its determinant divided by an upper bound for its trace bounds the smaller eigenvalue. Rank one uses its nonzero direction. Exact field operations, root isolation and dyadic square-root bounds give polynomial logarithmic height. Hence write
\[
 B(a_K,r)\subset K\subset B(a_K,R_K),\qquad r>0,
 \tag{46.23}
\]
in its affine image space, with rational radii. The center may be field-valued.

Assume first that the image is planar. Acquire extrema in the four coordinate directions to additive error \(r/100\). If \(w_i\) is the true width and \(W_i\) the attained width, then
\[
 w_i-2r/100\le W_i\le w_i.
\]
Choose the larger attained width \(W\), with actual image endpoints \(q_0,q_1\). Since \(\max_iw_i\ge2r\),
\[
 W\ge0.99\max_iw_i,\qquad
 \operatorname{diam}(K)\le\sqrt2\max_iw_i<2W.
 \tag{46.24}
\]
Put \(d_0=q_1-q_0\), \(L_0=\|d_0\|\). Thus \(r<L_0\le2R_K\) and \(\operatorname{diam}(K)<2L_0\). The computation uses \(L_0^2\), not an adjoined square root.

The affine functional
\[
 \nu(v)=\frac{\det(d_0,v)}{L_0^2}
\]
has \(H_\nu=\max_{q\in K}|\nu(q-q_0)|\ge r/L_0\ge r/(2R_K)\). Two support calls to error \(r/(100R_K)\) give an actual image point \(q_2\) such that
\[
 |\nu(q_2-q_0)|\ge49H_\nu/50>H_\nu/2.
 \tag{46.25}
\]
With \(e_0=q_2-q_0\), write \(q=q_0+a'd_0+b'e_0\). The determinant formula gives \(|b'|\le2\), and then
\[
 |a'|L_0\le\|q-q_0\|+|b'|\|e_0\|\le6L_0.
\]
Convexity puts the standard triangle with vertices \((0,0),(1,0),(0,1)\) in the transformed body. Around \(c_\triangle=(1/3,1/3)\),
\[
 B(c_\triangle,1/8)\subset K'
                         \subset B(c_\triangle,16).
 \tag{46.26}
\]
Both constants are deliberately loose.

The chart is well conditioned in the required bit sense:
\[
 |\det(d_0,e_0)|\ge rL_0/2>r^2/2.
 \tag{46.27}
\]
Its columns have norm at most \(2R_K\), so inversion needs polynomial logarithmic precision in the original image-ball bounds. All chart operations stay in the same ordered field. Its vertices are images of actual rational feasible physical points; a nonempty triangle is not guessed from support estimates alone.

## 6. A finite outer polygon and exact segment handling

Translate the chart by \(c_\triangle\), so \(B(0,1/8)\subset K_0\subset B(0,16)\). For rational \(0<\delta\le1/4\), take a rational unit-direction net with mesh at most
\[
 \tau_{\rm net}=\delta/2048.
\]
For example, sample the rational parametrization
\[
 \left(\frac{1-t^2}{1+t^2},\frac{2t}{1+t^2}\right),
 \qquad -1\le t\le1,
 \tag{46.28}
\]
and its negative at rational spacing small enough for the desired mesh. Its derivative has norm at most two. Include the coordinate directions. There are \(O(1/\delta)\) directions with logarithmic coordinate heights.

For each direction \(v\), acquire a rational support upper bound
\[
 h_{K_0}(v)\le\beta_v\le h_{K_0}(v)+\varepsilon_{\rm net},
 \qquad \varepsilon_{\rm net}\le\delta/2048.
 \tag{46.29}
\]
Let \(P_0=\bigcap_v\{x:v\cdot x\le\beta_v\}\). It contains \(K_0\). A net direction near \(x/\|x\|\) bounds \(\|x\|\le32\) for \(x\in P_0\). For any unit \(u\), choose a net vector within \(\tau_{\rm net}\). Then
\[
 \begin{aligned}
 u\cdot x
 &\le h_{K_0}(v)+\varepsilon_{\rm net}+32\tau_{\rm net}\\
 &\le h_{K_0}(u)+\varepsilon_{\rm net}+48\tau_{\rm net}\\
 &\le h_{K_0}(u)+\delta/8
 \le(1+\delta)h_{K_0}(u).
 \end{aligned}
 \tag{46.30}
\]
The last inequality uses the inner radius \(1/8\). Support functions characterize containment, so \(K_0\subset P_0\subset(1+\delta)K_0\). Map back to obtain
\[
 K_\sigma(U)\subset P_\sigma(U)
 \subset c_\sigma+(1+\delta)(K_\sigma(U)-c_\sigma),
 \qquad c_\sigma\in K_\sigma(U).
 \tag{46.31}
\]
The center is the image of the actual triangle barycenter. Pairwise line intersections, with exact feasibility tests, find the polygon vertices in polynomial time. The normalized polygon is rational; after mapping back its edges lie in the same ordered field.

For a segment, keep its exact affine line. Its relative inner ball gives a positive lower bound \(r_t\) for its half-length in a chosen scalar coordinate. Approximate its two endpoints from inside to error \(r_t/100\), obtaining attained gap \(W\ge1.98r_t\). Normalize the attained endpoints to \(0,1\). The true interval contains \([0,1]\) and lies in \([-1/198,1+1/198]\). Around \(1/2\) it has inner radius \(1/2\). Outer endpoint bounds to error at most \(\delta/4\) therefore give the one-dimensional version of (46.31). No artificial transverse thickness is introduced.

Construct each enclosure at one representative of a complex-conjugate pair and mirror it. Mirror the local metric matrices later as well. This makes the interpolation data compatible without relying on coincident independent tie-breaking.

Real affine rounding is only a geometric device. It need not be complex-linear and is not a change of the polynomial coefficient field or module. All polynomial evaluations below use the original \(w=\sigma(Y(x)-z)\).

## 7. One extrapolation bound for every metric

Suppose a real polynomial \(g\) of degree at most \(m\) has \(|g|\le1\) on \([-1,1]\). Then
\[
 |g(x)|\le T_m(x)\qquad(x\ge1).
 \tag{46.32}
\]
To prove the normalization, use the nodes \(s_i=\cos(i\pi/m)\), in descending order. For \(x>1\), the corresponding Lagrange basis \(L_i(x)\) has sign \((-1)^i\). Since \(T_m(s_i)=(-1)^i\),
\[
 T_m(x)=\sum_i(-1)^iL_i(x)=\sum_i|L_i(x)|.
\]
Interpolation and \(|g(s_i)|\le1\) prove (46.32); the endpoint follows by continuity.

Let \(Q\succeq0\) be feasible with point factor one on a convex set \(K\), and let \(P\) satisfy (46.31) about \(c\in K\). For \(y=c+(1+\delta)(x-c)\), \(x\in K\), the real polynomial
\[
 p(t)=v(c+t(x-c))^{\mathsf T}Q
                           \overline{v(c+t(x-c))}
\]
has degree at most \(2T\), and \(0\le p(t)\le1\) on \([0,1]\). Convexity supplies that whole segment even when \(K\) is asymmetric. Rescaling (46.32) gives the uniform bound
\[
 \sup_P\phi_Q\le C_\delta,\qquad
 \phi_Q(w)=v(w)^{\mathsf T}Q\overline{v(w)},\qquad
 C_\delta=T_{2T}(1+2\delta).
 \tag{46.33}
\]
This holds for every feasible \(Q\), independently of its eigenvalues or coefficient sizes.

The useful quantitative estimate is
\[
 \log C_\delta\le8T^2\delta.
 \tag{46.34}
\]
Indeed \(T_m(x)=\cosh(m\,\operatorname{arcosh}x)\) for \(x\ge1\),
\[
 \operatorname{arcosh}(1+2\delta)\le2\sqrt\delta,
 \qquad
 \log\cosh t=\int_0^t\tanh s\,ds\le t^2/2.
\]
Thus the required padding is linear, rather than quadratic, in the desired determinant accuracy. This inequality also applies to segments and allows different centers at different places and grades.

## 8. Coefficient conditioning fixed at the first positive grade

We next acquire the metric on an enclosure, rather than presuming one. All matrix bounds must be fixed before the energy search.

Use the physical inner ball \(B(c,r_0)\) from Section 2. Choose \(u\) distinct rational \(t_j\in[-r_0/2,r_0/2]\) and one rational coordinate direction \(e_1\). The field elements
\[
 z_j=Y(c+t_je_1)-z,\qquad
 V=(v(z_0),\ldots,v(z_T))
 \tag{46.35}
\]
are distinct, because the linear part \(Y_{\rm lin}(e_1)\) is nonzero. The Vandermonde matrix is invertible in \(K\) and at every embedding. These are actual real cap points, not necessarily lattice points, and they remain in all caps subsequently searched.

For any positive \(Q\) feasible on an enclosing image,
\[
 \sum_jv(\sigma z_j)^{\mathsf T}Q\overline{v(\sigma z_j)}
       =\operatorname{tr}\!\left(Q\,\sigma(\overline V V^{\mathsf T})\right)
       \le u.
 \tag{46.36}
\]
The conjugation is important. A rational house bound on
\[
 u\,\operatorname{tr}\!\left(
               (\overline V V^{\mathsf T})^{-1}\right)\in K^+
\]
gives a common rational \(M\ge1\) with \(Q\preceq MI\). A house bound may be obtained by summing absolute power-basis coefficients; no algebraic maximum is needed.

Let \(R_{\rm img}\) bound every actual incumbent image in modulus. Equation (46.31), with its center in the image, bounds every polygon by \((1+2\delta)R_{\rm img}\). Fix a rational \(R_*\ge1\) exceeding this bound. Define
\[
 Q_0=\operatorname{diag}\left(\frac1{uR_*^{2j}}\right)_{j=0}^T,
 \quad
 \ell=\det Q_0=u^{-u}R_*^{-T(T+1)},\quad
 \lambda_*=\frac{\ell}{M^{u-1}}.
 \tag{46.37}
\]
The matrix \(Q_0\) is feasible everywhere. The local determinant maximum over the compact positive semidefinite feasible set is attained, is at least \(\ell\), and has least eigenvalue at least \(\lambda_*\). The same bound holds for \(Q_0\). Thus imposing
\[
 \gamma I\preceq Q\preceq2MI,\qquad
 \gamma=\lambda_*/8,
 \tag{46.38}
\]
does not change the optimum. The extra room in the upper bound will make an interior-ball estimate simple.

All these numbers have polynomial bit height in \(d,N,T\) and the original data. In particular the common matrix conditioning comes from actual cap points and remains valid for every acquired polygon, even when its chart changes with energy. For a written rectangle one can instead use \(u\) rational real nodes inside a fixed positive width floor; this is the simpler conditioning construction of Chapter 45.

## 9. Exact edge separation with rational matrix cuts

For \(Q\succeq0\), write \(Q=C^*C\). Then
\[
 \phi_Q(w)=\|C\overline{v(w)}\|^2
\]
is a sum of squared absolute antiholomorphic polynomials, so it is subharmonic. Its maximum on a planar polygon occurs on the boundary. On each edge its affine real parametrization makes \(\phi_Q-1\) a real polynomial of degree at most \(2T\). A segment is tested on its whole one-dimensional interval.

For rational edges, exact square-free extraction and real-root isolation decide whether this polynomial is positive anywhere. Signs are constant between consecutive roots; include the interval endpoints. If a strict violation exists, a rational parameter with positive value can be found. Its bit size is polynomial: the discriminant of a square-free integer polynomial, together with a root-modulus bound, gives an inverse-exponential lower bound on distinct-root separation in the coefficient bit size and degree. Sturm subdivision visits polynomially many occupied intervals. See Sections 4–6 of [Emiris–Mourrain–Tsigaridas, Real Algebraic Numbers: Complexity Analysis and Experimentation](https://who.paris.inria.fr/Elias.Tsigaridas/files/emt-lncs-2006.pdf).

Edges transported from the geometric chart have coefficients in one ordered real field. Retain its primitive element, minimal polynomial and isolating interval. Exact sign sampling then has only one edge variable and this one field parameter. The query matrix is fixed rational data, not a block of quantified variables. Fixed-dimensional real-algebraic methods therefore have polynomial numerical-degree, field-degree and bit cost here; their sampling and bit interfaces are developed in [Basu's September 2014 survey, Sections 2.2 and 2.5](https://www.math.purdue.edu/~sbasu/raag_survey2011_final-sep4-2014.pdf).

An algebraic violating point must still produce a rational cut. In the \(u^2\) real coordinates of a Hermitian matrix, write its evaluation as \(a\cdot X\), with
\[
 a\cdot Q=1+\Delta,\qquad \Delta>0.
\]
The algebraic witness has polynomial degree and height. Value isolation, or a root bound for the reciprocal of the nonzero number \(\Delta\), gives a positive rational lower bound with polynomial bits. Test an outer coordinate ball \(\|X\|\le R_Q\) first. Approximate \(a\) rationally with error allowance
\[
 \|\widetilde a-a\|\le\varepsilon_a,\qquad
                       2R_Q\varepsilon_a<\Delta.
\]
Then the rational inequality
\[
 \widetilde a\cdot X\le1+R_Q\varepsilon_a
 \tag{46.39}
\]
holds for every feasible matrix and is violated at \(Q\). Its central weakening is a valid ellipsoid cut. This explicitly pays for small positive violations; there is no implicit algebraic separation oracle of unbounded precision.

The matrix bounds (46.38) are tested by rational symmetric elimination, using realification for Hermitian matrices. A failure supplies a rational negative quadratic witness, hence a linear cut. Fraction-free elimination has polynomial bit cost; it does not enumerate all principal minors.

## 10. Determinant cuts and a guaranteed interior ball

Fix one polygon or segment and let \(D_{\max}\) be its maximum \(\det Q\) under the point bound. For a rational determinant threshold \(t>0\), consider
\[
 {\cal A}_t=\{Q:\gamma I\preceq Q\preceq2MI,\
                       \phi_Q\le1,\ \det Q\ge t\}.
 \tag{46.40}
\]
It is convex by concavity of \(\log\det\). First apply the exact matrix and edge tests. If they pass and \(\det Q\ge t\), we have an exact rational member. If instead \(\det Q<t\), every \(X\in{\cal A}_t\) satisfies
\[
 \det(Q^{-1/2}XQ^{-1/2})>1,\qquad
                       \operatorname{tr}(Q^{-1}X)>u.
\]
Arithmetic–geometric mean therefore gives the rational central cut
\[
                       \operatorname{tr}(Q^{-1}X)\ge u.
 \tag{46.41}
\]
Only the rational inverse is computed. Neither logarithms nor matrix square roots enter the algorithm.

Use the \(m_0=u^2\) real matrix coordinates consisting of diagonal entries and real and imaginary parts above the diagonal. Coordinate error \(e\) gives a matrix error \(E\) with \(\|E\|_{\rm op}\le2\|e\|\). For rational \(0<\eta\le1/4\), put
\[
 a=\frac{\eta}{4u},\qquad L_{\rm ev}=uR_*^{2T},\qquad
 r_Q=\min\left\{\frac a{4L_{\rm ev}},
                   \frac{a\lambda_*}{4},\frac M4\right\}.
 \tag{46.42}
\]
Let \(Q^*\) be an analysis-only optimum, and consider \(Q_s=(1-a)Q^*\). Every coordinate perturbation of norm at most \(r_Q\) obeys
\[
 \phi_{Q_s+E}\le1-a+2r_QL_{\rm ev}\le1-a/2,
\]
and stays strictly within the matrix bounds. Moreover
\[
 Q_s+E\succeq(1-3a/2)Q^*,
\]
so Bernoulli's inequality gives
\[
 \det(Q_s+E)\ge(1-3a/2)^uD_{\max}
                \ge(1-3\eta/8)D_{\max}
                >(1-\eta)D_{\max}.
 \tag{46.43}
\]
Thus every threshold \(t\le(1-\eta)D_{\max}\) has a full coordinate ball of the known radius \(r_Q\) inside \({\cal A}_t\). Its center is not required. All radius logarithms are polynomially bounded.

The feasible matrices lie in a coordinate ball of radius \(4uM\). Apply the bounded engine of Section 3 with this radius and (46.42). It returns either
\[
 \begin{array}{ll}
 {\rm YES}:&Q\text{ rational, exactly feasible, }\det Q\ge t,\\
 {\rm FAIL}:&t>(1-\eta)D_{\max}.
 \end{array}
 \tag{46.44}
\]
Each call makes \(O(u^4\log(8uM/r_Q))\) cuts, with polynomial bit precision. A FAIL is not claimed to decide emptiness near the optimum.

Start determinant bisection with lower value \(\ell\), storing \(Q_0\), and upper value \(M^u\). On YES raise the lower endpoint and store its matrix; on FAIL lower the upper endpoint. Stop when the interval width is at most \(\eta\ell\). The upper endpoint always exceeds \((1-\eta)D_{\max}\), while the lower endpoint has an actual feasible witness. Consequently
\[
 (1-2\eta)D_{\max}\le\det Q_{\rm loc}\le D_{\max}.
 \tag{46.45}
\]
The number of threshold calls is \(O(\log(2M^u/(\eta\ell)))\). It is polynomial in written heights, not in \(1/\ell\). No monotonicity of the unresolved YES/FAIL zone is needed.

This proves the polynomial-degree rectangle improvement already: a rectangle has four edges, so the entire local supplier has cost polynomial in \(T\), the heights and \(\log(1/\eta)\). The same statement holds for a polygon with its number of edges and coefficient-field degree charged.

## 11. One field matrix and the ordinary determinant

The local optimizers have so far been independent Hermitian matrices. They must now be assembled into one matrix over \(K\). Choose one representative of each conjugate pair of embeddings throughout the geometric and local optimization steps, and mirror its polygon and matrix at the other embedding.

Let \(m_\sigma^P=1/D_{\max,\sigma}\) be the best local coefficient determinant on the acquired polygon. For an internal rational accuracy \(0<\vartheta\le1/4\), use
\[
 \eta=\frac{\vartheta}{32N},\qquad
 \epsilon=\frac{\vartheta}{32Nu},\qquad
 \kappa=\frac{1+\epsilon}{1-\epsilon}.
 \tag{46.46}
\]
The preceding algorithm gives exact rational local matrices \(Q_{\sigma,\mathrm{loc}}\), with
\[
 m_\sigma^P\le r_\sigma:=(\det Q_{\sigma,\mathrm{loc}})^{-1}
       \le \frac{m_\sigma^P}{1-2\eta}.
 \tag{46.47}
\]

The archimedean interpolation is explicit. If an entry has desired values \(q_k\) at \(\zeta\mapsto\zeta^{2k+1}\), its power coefficients are
\[
 c_j=\frac1N\sum_{k=0}^{N-1}q_k\zeta^{-(2k+1)j},
                  \qquad 0\le j<N.
 \tag{46.48}
\]
The conjugacy conditions make these coefficients real. Approximate them by rational numbers, including the root-of-unity evaluations, to error at most a fixed small multiple of \(\epsilon\gamma/(Nu)\). Hermitian symmetrization then gives one \(\widehat Q\in K^{u\times u}\) with operator error at most \(\epsilon\gamma\) at every place. Use a common lower \(\gamma\) from Section 8. Since each local matrix is at least \(\gamma I\),
\[
 (1-\epsilon)Q_{\sigma,\mathrm{loc}}
 \preceq\sigma(\widehat Q)
 \preceq(1+\epsilon)Q_{\sigma,\mathrm{loc}}.
\]
Set
\[
 Q=\frac{\widehat Q}{1+\epsilon},\qquad H=Q^{-1}.
 \tag{46.49}
\]
This is positive, and its evaluation factor is at most one on every polygon. Its exact field entries have polynomial height. Moreover
\(\det\sigma(H)\le\kappa^u r_\sigma\).

Ordinary determinants multiply over **all** \(N\) embeddings, counting both members of a conjugate pair:
\[
 \det G_{\Lambda,H}
       =K_\Lambda\prod_\sigma\det\sigma(H).
 \tag{46.50}
\]
There is no physical-dimension exponent in this formula. Put
\[
 D_P^*=K_\Lambda\prod_\sigma m_\sigma^P,\qquad
 D_P=K_\Lambda\kappa^{Nu}\prod_\sigma r_\sigma.
 \tag{46.51}
\]
The first number is also the infimum over compatible field matrices: one direction is immediate, and the reverse follows by the interpolation and downward scaling above with arbitrarily small positive error. Thus compatibility does not introduce a hidden gap between independent local optima and the compatible infimum. The second number is an exact rational certificate. Equations (46.46)–(46.50) give
\[
 \det G_{\Lambda,H}\le D_P,\qquad
 D_P^*\le D_P\le(1+\vartheta)D_P^*.
 \tag{46.52}
\]
Indeed the logarithm of the extra factor is at most
\(3Nu\epsilon+4N\eta=7\vartheta/32<\vartheta/2\), and
\(e^{\vartheta/2}\le1+\vartheta\) in this range.

Now compare the acquired polygons with the actual images. The uniform inequality of Section 7 applies to every feasible matrix, including an optimal one. If \(Q\) is feasible on \(K_\sigma(U)\), then \(Q/C_\delta\) is feasible on \(P_\sigma(U)\). Consequently
\[
 D_*(U)\le D_P^*(U)\le C_\delta^{Nu}D_*(U).
 \tag{46.53}
\]
For the accuracy \(\theta\) in the theorem choose
\[
 \delta=\frac{\theta}{32NuT^2},\qquad
 \vartheta=\theta/4.
 \tag{46.54}
\]
Since \(\log C_\delta\le8T^2\delta\), the final certificate satisfies
\[
 \begin{split}
 D_*(U)\le D(U):=D_P(U)
 &\le(1+\theta/4)e^{\theta/4}D_*(U)\\
 &\le e^{\theta/2}D_*(U)
 \le(1+\theta)D_*(U).
 \end{split}
 \tag{46.55}
\]
The metric itself already has point factor one. The factor \(C_\delta\) is used to compare optimal values, not to assume a further unverified evaluation bound.

The number of polygon edges is \(O(NuT^2/\theta)\) per place under the elementary net construction. Every optimization and interpolation operation is polynomial in that number and the written heights. This proves (46.7), with numerical \(1/\theta\) charged. For a written rectangle the polygon approximation is omitted, giving logarithmic accuracy dependence.

## 12. Searching original grades without scanning their numerical values

The exact image optimum is nondecreasing in \(U\): enlarging the cap only adds evaluation constraints. The certificates produced by rounded optimizers and changing polygon charts need not be monotone. A stronger-margin argument is sufficient.

At a positive-volume grade declare YES precisely when the exact rational certificate \(D(U)\) is below one. Store the local matrices for each YES. Use YES as a convention for an empty or tangent cap, after performing the exact direct tangent check described in Section 2. This convention is for grade search only; it does not manufacture a polynomial equation on an empty body.

Suppose a branch contains a nonzero original first \(x_*\), of grade \(\mu=k_*/D_q\), and satisfies (46.8). For every queried positive-volume grade \(U\le\mu\),
\[
 D(U)\le(1+\theta)D_*(U)
       \le(1+\theta)D_*(\mu)<1.
 \tag{46.56}
\]
Thus every query at or below the true grade returns YES. This conclusion holds regardless of the optimizer's behavior above that grade.

Use integer endpoints \(\mathrm{lo}=0\) and
\(\mathrm{hi}=K_{\max}+1\), with the latter a formal NO sentinel. At an interior midpoint raise \(\mathrm{lo}\) on YES and lower \(\mathrm{hi}\) on NO. Every actual NO lies above \(k_*\), so the invariant is \(\mathrm{hi}>k_*\). At termination,
\[
 \mathrm{lo}=\mathrm{hi}-1\ge k_*.
 \tag{46.57}
\]
The final YES therefore contains the first. If the first is the real tangent point it was already checked; otherwise the final YES is a positive-volume cap with stored feasible matrices. There are \(O(\log(2+K_{\max}))\) queries. The algorithm does not claim to locate the largest passing grade.

This is an instance of a useful distinction. Exact monotonicity belongs to the underlying best-value function. The algorithm uses an approximation with a uniform factor and a margin at the unknown target. That margin makes all lower queries reliable, which is enough for bisection. No numerical scan of binary-high grades is introduced.

A branch without the stated margin is still processed on the same clock. It may yield no passing cap, or valid words that do not include a first. A bank is charged by its actual size; the completeness promise is that at least one member contains a first and passes the margin. Formation of a chamber bank and passage of the metric test are separate hypotheses.

## 13. From the acquired metric to all original words in the cap

It remains to explain why the determinant test gives a complete reader, rather than merely an attractive coefficient norm.

For the final passing cap, (46.49) supplies an actual rational marked lattice \((\Lambda,q_H)\) with ordinary determinant below one. Its average normalized squared slope is below one, so the complete canonical filtration has a nonzero strict prefix consisting of all slopes below one. The algorithm of [Chapter 31](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) computes that prefix, with its developed bounded correct-output or recognized-failure contract. Multiplication by \(\zeta\) is an integral isometry of the coefficient lattice; uniqueness of the canonical filtration makes the prefix an \(R\)-submodule. The real-field implementation uses the corresponding restriction of scalars, changing the native rank by at most a factor two.

Fix any original word \(x\) in the processed cap. Evaluation is the actual integral map
\[
 \operatorname{ev}_x:\Lambda\longrightarrow R,\qquad
                  P_0\longmapsto P_0(Y(x)).
 \tag{46.58}
\]
It is a contraction at every archimedean place by (46.6). A nonzero image is an integral ideal of \(R\), whose normalized squared scale in the standard output metric is at least one.

Here is why this forces the **whole** strict prefix to vanish. On its first semistable piece of squared slope \(\lambda<1\), a nonzero evaluation image would be a rank-one quotient. Semistability and the determinant identity for a saturated kernel imply that the quotient's normalized squared scale is at most \(\lambda\). The contraction can only decrease its determinant when it is mapped to the output ideal. That would give a nonzero integral ideal of scale below one, a contradiction. Evaluation therefore kills this first piece. It descends through its orthogonal quotient, with the same contraction bound, and the argument repeats on each subsequent piece of slope below one. This is the complete-prefix evaluation argument developed in Chapters 43–45; it does not assume that separately short coefficient vectors span the prefix.

Choose a nonzero polynomial \(P_0\) from the acquired prefix. It has degree at most \(T\) and vanishes on every original word in the cap. List its complete set of roots in \(K\), using exact number-field polynomial algorithms with the degree, field degree and coefficient heights charged. There are at most \(T\) distinct roots. For each root apply the exact rational inverse of \(Y\), and test
\[
 x\in\mathcal S,\qquad x\in P,\qquad 0<q(x)\le U.
 \tag{46.59}
\]
Reject roots outside the packing image, nonmembers and the original zero word. The test \(q(x)>0\) expresses that last condition in an affine coordinate chart, whose coordinate origin need not be the original zero. A nonzero constant polynomial has no roots and is a fully paid empty branch. The surviving list contains every nonzero original word in the cap and contains only genuine original cap words. The cardinality bound before discarding zero is still \(T\).

The reader is complete on the successful canonical-filtration event. Every reported word is independently verified by (46.59), even when a preceding randomized step misses its completeness event. Evaluate the exact original objective on all reported words and retain the least value. Under (46.8) on one first-bearing branch, that value is the true original minimum. Every tied minimum in a processed passing cap is retained; a complete global tie list requires the corresponding coverage and passing promise for all ties.

The coefficient rank is \(u=T+1\). Using the conservative established canonical-filtration bound, the final call has cost
\[
 \exp\!\left(O\!\left(u^4\log^2(2N)+u^8\right)\right)
       \operatorname{poly}\bigl(\text{acquired written height},
                                \log(1/\delta_{\rm fail})\bigr).
 \tag{46.60}
\]
The field-root and inverse-source operations have their established polynomial cost in numerical degrees and written heights. The module-acquisition cost (46.10) is separate. There is one final canonical call per processed chamber, not one at each grade query. If earlier preprocessing or a bank uses random or quantum steps, charge their confidence budgets separately; allocate the final filtration failure over the bounded bank. No favorable branch is postselected without its probability being paid.

## 14. A non-tangent same-cap comparison

A small Gaussian example shows that keeping the full convex shape can matter even in degree one. It is a geometric control, not a hard-family shortest-word theorem.

Take \(R=\mathbb Z[i]\), original objective \(q(x)=|x|^2\), field center \(z=1\), and \(T=1\). Write \(w=x-1=s+it\), and impose the rational octagon
\[
 |s|,|t|\le\frac37,\qquad |s+t|,|s-t|\le\frac35.
 \tag{46.61}
\]
Its vertices have coordinate magnitudes \(15/35\) and \(6/35\). It contains the centered disk of squared radius \(9/50\), and is contained in the centered disk of squared radius
\[
 R_{\rm out}^2=\frac{261}{1225}.
 \tag{46.62}
\]
The original incumbent \(x=2\) has grade four. On this entire octagon,
\[
 \max q(x)=\frac{2536}{1225}<4,
 \qquad
 \min_{x\in P}q(x)=\frac{16}{49}<1.
 \tag{46.63}
\]
Thus \(C_4\) is exactly the octagon, and the first word is not a tangent point. The only Gaussian integer in it is \(x=1\): its real part must lie in \([4/7,10/7]\) and its imaginary part in \([-3/7,3/7]\).

For the coefficient basis \((1,w)\), take
\[
 H=\operatorname{diag}\left(2,\frac{522}{1225}\right).
 \tag{46.64}
\]
Its evaluation factor is
\[
 \frac12+\frac{|w|^2}{2R_{\rm out}^2}\le1.
\]
The degree-one integer-valued coefficient module is the ordinary Gaussian coefficient module, with baseline determinant one. Therefore
\[
 \det G_{\Lambda,H}
       =\left(\frac{1044}{1225}\right)^2,\qquad
 \frac54\left(\frac{1044}{1225}\right)^2<1.
 \tag{46.65}
\]
The full-shape supplier passes with accuracy \(\theta=1/4\).

Compare this with **any** enclosing rectangle at this same cap, allowing arbitrary center and orientation. Since the octagon contains a centered disk of radius \(r=\sqrt{9/50}\), both half-widths \(A,B\) of that rectangle are at least \(r\). Translation of the degree-one polynomial basis has determinant one, and rotation has determinant of modulus one. In centered rectangle coordinates, reflection averaging reduces an optimal inverse metric to \(\operatorname{diag}(a,b)\). Feasibility is exactly
\(a+b(A^2+B^2)\le1\). Maximizing \(ab\) gives the best local coefficient determinant
\[
 4(A^2+B^2)\ge8r^2=\frac{36}{25}>1.
 \tag{46.66}
\]
Thus no degree-one point-factor-one metric on an enclosing rectangle at \(U=4\) passes. This does not assert failure of every rectangle at other grades. The example can be solved directly without quantum computation; its purpose is to distinguish the newly acquired full-shape class from its rectangle relaxation.

## 15. Costs, attribution and the remaining condition

The inputs to every complexity statement include the actual rational source, the original Gram, all linear inequalities, packing and inverse maps, the field center, the numerical degree and the written rational accuracy. Physical dimension \(d\), field degree \(N\), coefficient rank \(u=T+1\), and the number of written inequalities play different roles and have been kept separate.

For a supplied coefficient module, all support, polygon, edge, matrix and grade-search operations cost
\[
 \operatorname{poly}\bigl(d,N,T,1/\theta,\beta\bigr),
 \tag{46.67}
\]
with a fixed exponent on original written height. The rectangle metric supplier has instead polynomial dependence on \(\log(1/\theta)\). A rational \(\theta\) may have a short encoding and a huge reciprocal: the general-projection statement charges its numerical reciprocal, not merely its encoding. For fixed or inverse-polynomial accuracy this is a polynomial classical formation cost. Scalar-packing module formation retains (46.10); the native unary module has its better polynomial-degree acquisition. The final quantum cost is (46.60), and all bounded banks and repeated confidence budgets multiply or add as explicitly stated.

The full-class optimum here means the class of compatible univariate coefficient metrics with point factor one on each exact complex image. It does not mean an unrestricted metric using additional cap correlations, a coefficient module known only on the finite first shell, or an automatically passing metric. Every original cap is eligible for acquisition; minimum recovery still requires the stated determinant margin.

Several ingredients have established predecessors. The general compatible optimal-design viewpoint and constant-degree capture appear in [Optimal design on caps and constant-degree capture](../../research-audits/global-unconditional-audit-2026-12-06/OPTIMAL_DESIGN_ON_CAPS_AND_CONSTANT_DEGREE_CAPTURE.md) and [Optimal design for automatic mixed-relation capture](../../research-audits/global-unconditional-audit-2026-12-06/OPTIMAL_DESIGN_FOR_AUTOMATIC_MIXED_RELATION_CAPTURE.md). [Actual angular sectors: compact moments and a valid equation gate](../../research-audits/global-unconditional-audit-2026-12-06/ACTUAL_ANGULAR_SECTOR_MOMENTS_AND_QUANTUM_EQUATION_GATES.md), Section 4, already uses radial Chebyshev extrapolation from an inner ball, with a coarse \((5/\rho)^T\) conditioning bound. This chapter does not introduce that method. Its additional quantitative composition is a relative-dilation approximation of the exact projected body, a uniform bound for every feasible \(Q\), and a controlled near-optimal **ordinary** determinant after common-field synthesis.

The support construction uses the standard rounded ellipsoid theorem cited in Section 3, while Section 9 uses polynomial-time real-root isolation and fixed-dimensional algebraic sampling. The integral module, complete canonical-prefix evaluation lemma and fully priced original root reader are developed in [Chapter 45](ACQUIRING_RECTANGLE_METRICS_AND_RECOVERING_ORIGINAL_WORDS.md). The passage from an original cap to an acquired equation is therefore concrete: form the actual module, acquire the actual projected shape, optimize and certify its compatible metric, and test the resulting determinant. Whether a given high-minimum source passes that final test remains a separate mathematical question.


