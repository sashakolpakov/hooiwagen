# Paired cube limits for enriched physical Schur fits

At a rounded-overflow chart, let \(f=x+y\) be the actual physical word and \(\Delta\) its additive raw difference. Allow the full fit to use every nuisance term \(\Delta^j P_j(x,y)\) for \(1\le j\le d\), with the physical polynomials of degree at most \(L\). The target can be a linear physical reading, the entire physical vector, or a constant affine separator. No separability condition on \(P_j\) is needed in this obstruction. We use the actual empty block-sign charts of the earlier construction. This extends their lower bounds to enriched nuisance dictionaries and to the real-field norm of the vector source. [Actual overflow cubes](SCHUR_DIFFERENCE_CUBE_LIMIT.md) · [Vector source and field-profile readout](OVERFLOW_VECTOR_SOURCE.md)

## A weighted raising map on the physical signs

On the chart cube write \(f=U\epsilon\), with disjoint block directions as the columns of \(U\), \(\epsilon\in\{-1,1\}^s\), and \(X=\Delta/H=\sum_i b_i\epsilon_i\), where \(\beta\le|b_i|\le1\) for some common normalization \(H\) and \(\beta>0\). Restriction to the cube makes every original physical coordinate linear in these signs. Hence the enriched correction is \(XG(\epsilon)\) for some Boolean polynomial of degree at most \(D=d+L-1\). It suffices to allow **all** such \(G\), even when they do not extend to the written nuisance form on the full chart. Use normalized uniform \(L^2\) on the cube.

For \(k\)-fold Walsh monomials, multiplication by \(X\) has a raising part \(U_b\) sending order \(k\) to \(k+1\) and its adjoint \(D_b\) lowering the order. The relation \(\epsilon_i^2=1\) gives this directly. The coefficients of \(U_b g\) at a set \(S\) are \(\sum_{i\in S} b_i g(S\setminus\{i\})\). Conjugating by the diagonal products \(\prod_{i\in S} b_i\) turns \(U_b\) into the ordinary Boolean raising map. On order \(k\) the unweighted commutator satisfies \(D_1U_1-U_1D_1=(s-2k)I\), by canceling the terms that remove and add distinct sites. Thus the unweighted singular values are at least \(\sqrt{s-2k}\) for \(k<s/2\), and

\[
                        \|U_b g\|_2\ge \beta^{k+1}\sqrt{s-2k}\,\|g\|_2 .
\]

For \(F=c+a\cdot\epsilon+XG\), its top order \(D+1\) is \(U_b G_D\) if \(D\ge1\). Bound \(G_D\) by this inequality, subtract \(XG_D\), and repeat down through order one. Each subtraction costs at most a factor \(1+s\beta^{-(k+1)}\) in the upper bound for the remaining norm, using \(|X|\le s\). The last residual is \(c+(a+G_0b)\cdot\epsilon\). For \(D<s/2\) this gives

\[
 |c|^2+\operatorname{dist}(a,\mathbb C b)^2
         \le (Cs/\beta)^{O((D+1)^2)}\|F\|_2^2 .                \tag{1}
\]

This proof is valid for complex targets as well as real ones. For real data the target line can be taken real. In particular any fixed or polylogarithmic enrichment \(L\) preserves the exponential lower loss and the \(O(\ell)\) cut-rank bounds from the dense chart construction, including the argument for adaptive affine-coordinate gauges on the same measured source.

## A larger degree range from a common scale band

The exact weighted commutator on order \(k\) is diagonal, with entry at \(S\) equal to

\[
                  \sum_i b_i^2-2\sum_{i\in S} b_i^2 .
\]

As before, terms on distinct indices cancel. A dyadic magnitude band among all \(s\) raw coefficients contains \(r\ge s/(1+\lceil\log_2(1/\beta)\rceil)\) indices. Rescale the whole \(X\) by the top magnitude of this band, so its coefficients inside the band lie in absolute value between \(1/2\) and \(1\). Coefficients outside are at most \(1/\beta\). Freeze the outside signs for the analysis. The within-band raw form is now \(\delta+\sum b_i\epsilon_i\), with \(|\delta|\le s/\beta\), and the affine target is \(c+a_{\mathrm{out}}\cdot\epsilon_{\mathrm{out}}+a_{\mathrm{in}}\cdot\epsilon_{\mathrm{in}}\).

For \(k\le r/16\), the within-band commutator gives a singular-value lower bound \(\sqrt{r/8}\) on \(U_b\), with a constant independent of \(\beta\). Descend the top orders on this slice as above. At each subtraction use \(|X|\le 2s/\beta\). For \(D\le r/16\) the slice has affine-row distance at most \((Cs/\beta)^D\|F\|_{2,\mathrm{in}}\) from the line through \((\delta,b_{\mathrm{in}})\). The constant offset does not affect the raising map.

Choose one scalar \(\lambda_0\), the orthogonal projection coefficient of \(a_{\mathrm{in}}\) on \(b_{\mathrm{in}}\), independent of the outside signs. On any slice, its best line coefficient differs from \(\lambda_0\) by at most the slice distance divided by \(\|b_{\mathrm{in}}\|\). The intercept therefore misses \(\lambda_0\delta\) by at most \(1+|\delta|/\|b_{\mathrm{in}}\|\) times the same slice distance. Average its square over the outside signs. Parseval for that affine expression bounds \(|c|^2+\|a_{\mathrm{out}}-\lambda_0 b_{\mathrm{out}}\|^2\), and its in-band counterpart was already controlled. Returning to the original scale of the raw line, the result is

\[
 |c|^2+\operatorname{dist}(a,\mathbb C b)^2
                \le (Cs/\beta)^{2(D+1)}\|F\|_2^2,\qquad D\le r/16 .     \tag{2}
\]

The measured chart retains all outside signs. Slicing serves the lower-bound proof. For the actual native blocks with \(s=\Theta(n/\ell)\) and \(\log(1/\beta)=O(\ell+\log n)\), a sufficiently small fixed constant times \(s/(\ell+\log n)\) is an admissible total degree \(D\) for exponential loss and exponentially small permitted transverse row norm. This extends to order \(n/\log n\) at a fixed rounded scale. Higher degrees or changing the physical paired source remain distinct routes.

## Lower bound for every spectral exclusion from the vector fit

Write \(V=\sum vv^{\mathsf T}\) for the physical covariance of any fitted vector \(v=f+XG\) on the whole chart. If a scalar bound above is \(|c|^2+\operatorname{dist}(a,\mathbb C b)^2\le A^2\|F\|_2^2\), apply it to \(u\cdot v\) for every \(u\). The whole chart contains the cube with unit multiplicity, so

\[
               V\succeq 2^s A^{-2} U\Pi_{b^\perp}U^{\mathsf T}.
\]

The cube energy is \(B=\sum_i q(w_i)\), with disjoint physical blocks \(w_i\). Thus \(\operatorname{tr} V/B\ge 2^s A^{-2}(1-\max_i q(w_i)/B)\). The same conclusion holds if other charts contribute additional nonnegative covariance.

Pick two consecutive block supports lying within the same short physical interval of length below \(n/2\). The word \(F_*=w_i\bar w_j-\bar w_iw_j\) is a nonzero integral field element. The two terms have opposite ranges of Laurent exponents, separated after negacyclic reduction, and each product is nonzero in the field. At any primitive complex embedding \(\rho\), let \(w(\rho)=(w_k(\rho))_k\). For any real raw line \(\mathbb R b\),

\[
                 \|\Pi_{b^\perp} w(\rho)\|^2
                          \ge \frac{|F_*(\rho)|^2}{8\ell^2} .
\]

To see this on the two chosen coordinates, write their complex vector in an orthonormal real basis whose first vector is their restricted raw line. Its oriented area \(|\operatorname{Im}(w_i(\rho)\overline{w_j(\rho)})|\) is at most its length times the norm of the perpendicular component. Its length is at most \(\sqrt2\ell\); the restriction has perpendicular distance no greater than the full-vector distance. The area is half of \(|F_*(\rho)|\).

Average the physical \(V\) by all signed rotations and divide by two, as in the vector profile count. The normalized Fourier vector at \(\rho\) divides every physical evaluation by \(\sqrt n\). Therefore the real-field profile \(W\) of this traced upper covariance obeys

\[
             W(\rho)\ge \frac{2^s A^{-2}}{16n\ell^2}\,|F_*(\rho)|^2 .
\]

The product of \(|F_*(\rho)|^2\) over one representative of each conjugate pair is the nonzero absolute integer norm of \(F_*\), hence at least one. It follows that \(N_{K^+}(W)^{2/n}\ge 2^s A^{-2}/(16n\ell^2)\). On the written empty dense charts this is exponential in \(s\) throughout the degree range above with suitably small constant. The prime threshold \(p^{2/n}\) for excluding all native profiles is constant in the hard interval. Consequently both measured trace and measured field norm can exceed their native exclusion thresholds on this same empty chart, even after optimization over the enriched dictionary. Direct arithmetic tests using other statistics of the measured profile remain available.

## Exact finite profile certificate with quadratic enrichment

For \(D\le3\) and a linear physical target, project the fit to odd Walsh orders. In \(XG\), only the even part of \(G\) then contributes, with orders zero and two. Put \(S=\sum_i b_i^2\) and \(M=\max_i b_i^2\). If \(S>4M\), the norm of \(U_b G_2\) is at least \(\sqrt{S-4M}\|G_2\|\) by the weighted commutator. The norm of \(D_bG_2\) is at most \(\sqrt{2S}\|G_2\|\). Indeed, its \(i\)-th output is the inner product of the vector of coefficients of the pairs containing \(i\) with the other weights \(b_j\), and every pair appears twice. At first order this gives

\[
  \operatorname{dist}(a,\mathbb C b)
       \le \|F_1\|+\sqrt{2S/(S-4M)}\,\|F_3\|,
\]

so one can take \(A^{-2}=(S-4M)/(3S-4M)\) in the covariance lower bound. This covers both discrepancy degree two and physical nuisance degree two, since their total Boolean \(G\)-degree is at most three.

The check uses \(n=64\), \(p=105312291668557186697918027683670432318895095400549111254310978049\) and \(\omega=100565021806602599317774497773751139014431395937064296644601994449\). It selects the first twelve sites of each half with centered row magnitude at least \(p/4\). The corresponding unit sign cube lies in an actual scale-one first overflow at cap 24, with width 25, midpoint grade 12, terminal tick zero and raw target zero. Both signs at every selected site lead to the same stored state, which checks all \(2^{24}\) physical sign paths without enumeration. The norm bound certifies that the original grade is empty and that distinct cube words have distinct residues. The covariance factor above exceeds \(0.2696744\). The normalized vector mass is at least \(4{,}335{,}870\), and the real-profile norm mean is at least \(4418.34\), compared to the native threshold \(p^{2/n}\) of about \(107.63\). The threshold comparison is checked with exact rational powers. The prime is of larger height than the hard interval and has its own inexpensive norm rejection. [Finite replay](../code/experiments/enriched_schur_cube_limit.py)
