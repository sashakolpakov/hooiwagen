# Read a positive prefix after a failed signed angular fit

Work on one paid rounded chart. The physical path and its raw target are fixed as in TARGETED_POLYNOMIAL_PREFIX.md. Write \(\delta\) for the normalized integer discrepancy, \(v(f,\delta)\) for its priced fixed fitted vector, and
\[
                 C_\pi=\sum_{x\succeq\pi}(1-\delta(x)^2)
                             v(x)v(x)^{\mathsf T}/e .
\]
For follow-up tests, [stacked discrepancy marks](STACKED_GUARD_READOUT.md) select a higher-degree scalar filter or recover simultaneous support equations. [All-depth limits](SIGNED_PREFIX_CUBE_LIMITS.md) give an occupied chart on which the squared response fails at every depth.

Every positive signed contribution certifies \(\delta=0\), hence an original path. The guard vanishes at \(\delta=\pm1\). A positive direction in \(C_\pi\) gives the ordinary additive signed descent. Suppose instead that the full root matrix \(C=C_{\varnothing}\) is negative semidefinite. A failure at the root does not require discarding the fitted vector or increasing its fitting degree.

## Scalar prefix concentration

Fix any rational angular direction and let \(w(x)\) be its signed scalar weight. Write \(T_\pi=\sum_{x\succeq \pi}w(x)\). For a chosen depth \(r\), compute
\[
                     Q_\pi=\sum_{\eta\succeq\pi,\ |\eta|=r} T_\eta^2 .
\]
If \(T_\pi\le0\) and \(Q_\pi>T_\pi^2\), a descendant prefix has positive mass. In fact if all children have nonpositive mass, then \(\sum_c T_c^2\le T_\pi^2\) while \(Q_\pi=\sum_cQ_c\). Some child inherits the strict inequality. If one child has positive mass, signed descent from that child yields an original path. The strict inequality cannot persist at a depth-\(r\) prefix with \(T_\eta\le0\), because there \(Q_\eta=T_\eta^2\). This locates a positive prefix without materializing the set of prefixes at depth \(r\). The same proof works with any positive even power in place of two.

The root inequality is measured rather than inferred from an unpriced gap. It can succeed when the original signed mass is strictly negative.

## A simultaneous matrix response

There is a stronger criterion that does not choose an angular direction in advance. Set \(E=-C\succeq0\), and use \(M=(E+\varepsilon I)^{-1}\) for a written rational \(\varepsilon>0\). If \(E\) is positive definite, take \(\varepsilon=0\). Price
\[
                  Q_\pi=\sum_{\eta\succeq\pi,\ |\eta|=r} C_\eta M C_\eta.
\]
If all depth-\(r\) signed matrices are negative semidefinite, their negatives \(F_\eta=-C_\eta\) satisfy \(0\preceq F_\eta\preceq E\). Then \(F_\eta M F_\eta\preceq F_\eta\), by conjugating the inequality \(F_\eta\preceq E+\varepsilon I\). Consequently \(Q_{\varnothing}\preceq E\). A positive direction of \(Q_{\varnothing}-E\) is a certificate that the fine prefixes are more informative than the failed root.

To find a target, descend the additive operator \(Q_\pi+C_\pi\) with positive-inertia tests. Prefer any child whose signed \(C_c\) already has a positive direction, directly followed by ordinary signed descent. Otherwise a child inherits a positive direction of \(Q_c+C_c\) because those operators sum to the parent's operator. At depth \(r\) the remaining case has \(F_\eta=-C_\eta\succeq0\) but \(F_\eta M F_\eta\npreceq F_\eta\). It follows that \(F_\eta\npreceq E+\varepsilon I\). Therefore the complement of that one literal prefix has signed matrix
\[
                          C-C_\eta=F_\eta-E
\]
with a positive direction. Reject that prefix and price the complement by the same tape with a prefix comparator or subtraction of its aggregate. A positive direction at the complement root yields one original path. Each step costs one depth's outgoing alphabet of exact matrix queries, and only one fine prefix is removed.

For positive definite \(E\), Cauchy–Schwarz gives
\[
  (u^{\mathsf T}C_\eta u)^2
    \le (u^{\mathsf T}Eu)\,u^{\mathsf T} C_\eta E^{-1} C_\eta u .
\]
Thus any successful scalar square test implies positivity of the matrix response. The converse fails even when every scalar direction is allowed. In dimension two let \(E=I\) and take four losses
\[
   F_\eta=\tfrac14 I\pm \tfrac12 Z,
   \quad \tfrac14 I\pm \tfrac12 X,
   \qquad Z=\operatorname{diag}(1,-1),\quad
              X=\begin{pmatrix}0&1\\1&0\end{pmatrix}.
\]
They sum to \(I\). For every unit \(u\), the four squared scalar losses sum to \(3/4\), since \((u^{\mathsf T}Zu)^2+(u^{\mathsf T}Xu)^2=1\). In contrast \(\sum_\eta F_\eta^2=(5/4)I\). This exact synthetic control distinguishes the matrix and scalar certificates; it asserts no native chart distribution.

## Acquire the regularization from the measured kernel

A singular root loss \(E\) does not require an unspecified small \(\varepsilon\). Let \(P_0\) be the rational orthogonal projector onto \(\ker E\), and price the same response with \(M=P_0\). Write \(L=\sum_\eta C_\eta P_0 C_\eta\). This is positive semidefinite. If \(L_{ii}>0\), choose \(\varepsilon=L_{ii}/(1+E_{ii})\). Since \((E+\varepsilon I)^{-1}\succeq P_0/\varepsilon\), the resulting response has \((Q-E)_{ii}\ge1\). This gives a positive certificate with a written rational inverse, with no precision search.

If \(L=0\), every \(C_\eta\) kills \(\ker E\). At full physical depth this itself supplies exact native zero rows. On their common complement \(E\) is positive definite, so use the ordinary inverse there, equivalently the rational pseudoinverse of \(E\) in the original coordinates. The measured nonpositive full response then yields the ellipsoid \(f\in\operatorname{im}E\), \(f^{\mathsf T}E^+f\le e\). This branch drops the regularization term in the integer-row test. Both decisions use the same polynomial response contraction with a different constant middle matrix.

## Price the response on one marked graph

The two-copy interpretation of \(Q_\pi\) pairs independent suffixes after a common prefix. A deterministic physical chart admits a cheaper contraction. For each depth-\(r\) graph state, use the already cached scalar or matrix signed suffix marks to write \(T_\eta\) or \(C_\eta\) as a polynomial in the physical prefix marks and its additive accumulated score. Piecewise charts are treated at their actual bridge and terminal. Indeed, a marker term with physical monomial \(m\) and score power \(k\) splits \(m\) into its sites before and after \(r\). Its conditional column is the fixed prefix monomial times
\[
             \sum_{j=0}^k\binom kj \delta_{\mathrm{prefix}}^{k-j}
                                  \mathcal M_{{\mathrm{suffix}},j},
\]
with the written terminal target included in the prefix score. At that boundary square the scalar polynomial, or form the exact matrix product \(C_\eta M C_\eta\). Transfer the resulting polynomial backwards along the single prefix graph by substituting the actual digit and translating the score on each edge. This sums over all prefixes without listing them. Evaluate the cached polynomial on pinned prefix digits and score to obtain \(Q_\pi\). Relative to the original fixed marker, the construction uses at most twice its physical and score orders. The number of multiplied marker terms, graph arcs and rational bit sizes is charged. No second state copy is needed on this deterministic chart.

At depth \(r=n\), the boundary polynomial is simply the square or matrix product of the leaf marker. This case can instead reuse the original suffix algorithm with the doubled orders. For a shallow wanted depth, the cached prefix response prices all its queried subprefixes.

A separate exact-null technique avoids doubling physical degree. If \(C\) has a rational null direction \(u\) whose signed weights are nonzero somewhere, then \(T_{\varnothing}=0\). Encode the unique chart records by distinct radix exponents and contract \(\sum_x w(x)t^{\operatorname{key}(x)}\) on the same marked graph. The exponent is additive and the extra complex character is replaced by finite-field evaluation. Clear a written common denominator. A good characteristic and a field with size at least twice the exponent degree make a random evaluation nonzero with constant probability. The exponent bound and coefficient magnitudes enter only by bit length. A polynomial-size bank of small characteristics can ensure one survives a nonzero coefficient, and unramified field extensions supply the required evaluation size. Keep one successful evaluation fixed while following a child of nonzero evaluated polynomial. At the first nonzero ordinary signed mass, the parent has mass zero, so some child including possibly a sibling is positive. Signed descent finishes. Multiple identical physical records must be distinguished by their address or combined with the same sign before this argument applies.

## A paid sparse categorical refinement

An alternative to searching prefixes is to use the failed fit to acquire a new piecewise predictor. Set \(a(x)=\delta(x)^2-1\) and freeze the original fitted vector \(v\), whose unnormalized positive loss is \(E\). On a finite paid physical partition into disjoint cells \(B\), add the nuisance vector \(c_B\delta\,\mathbf1_B\). This vanishes on genuine words. Define
\[
           q_B=\sum_{x\in B}a(x)\delta(x)^2,\qquad
           b_B=\sum_{x\in B}a(x)\delta(x)v(x).
\]
Here \(q_B\ge0\), and \(q_B=0\) implies \(b_B=0\), because \(\delta=0\) kills the genuine terms and all other summands are nonnegative except for vector signs in \(b_B\). If \(q_B>0\), the optimum is \(c_B=-b_B/q_B\) and removes \(b_Bb_B^{\mathsf T}/q_B\) from the loss. The indicators are disjoint, so the full improvement is the sum of these rank-one blocks and no cross-cell covariance is required. One or two literal physical digits give a finite partition that is priced by existing marked moments and simple pins. Its indicators can exceed the old dictionary's polynomial degree without expanding that dictionary. If the measured gain makes the signed fit positive, direct descent works. If it gives a useful null, the preceding response tests can open a prefix. This selection is exact but does not force a useful partition on every input.

## Native scalar control

[Exact replay](../code/experiments/signed_prefix_mass_refinement.py) uses the published chart implementation at revision 3339f37. At \(n=16,p=641,\omega=160,e=4\), the chart with terminal \((4,1)\), bridge \((2,64)\) and raw target zero has population eight and a negative semidefinite full signed angular Gram for the degree-one physical bank. In its fifth physical coordinate, \(T=-1.3149714\). The paid depth-eight squared-prefix statistic is \(Q=1.9159713\), a ratio \(Q/T^2=1.10804\). The resulting positive-prefix descent returns the verified original word \((1,0,0,0,1,0,0,0,0,0,0,-1,0,1,0,0)\), checked against all 96 original minima by an independent half join. In this fixture the first child scan already finds a positive prefix once the chart is opened. The control establishes a positive certificate from a measured failed chart and accounts for all earlier tests. It does not assert that this particular chart requires depth eight for its actual readout. At \(p=337\) the same restricted bank did not find a successful response among the tested failed charts.

## Higher spectral prefix responses

At a fixed depth \(r\), choose rational SPD \(M\), for example \((-C+\varepsilon I)^{-1}\), and regard \(A_\eta=M^{1/2}C_\eta M^{1/2}\) as a symmetric matrix. One never computes the square root. The cached boundary polynomial gives exact moments
\[
             a_k=\sum_{|\eta|=r}\operatorname{tr}((MC_\eta)^k)
                 =\sum_{|\eta|=r}\operatorname{tr}(A_\eta^k).
\]
Instantiate the matrix product at each boundary state as a polynomial, then transfer it backwards on the single prefix graph. Its physical and raw score orders are multiplied by \(k\). At pinned earlier prefixes it still sums the same terminal spectral quantity over their continuations. This cost is polynomial in the expanded marker size and written bit lengths at each tested order, and quasipolynomial if the expanded degrees remain polylogarithmic.

The signed test with a polynomial \(q\) of degree \(d\) uses the Hankel matrix \([a_{i+j+1}]_{0\le i,j\le d}\). A rational positive direction gives a charge
\[
                    \operatorname{tr}(A_\eta q(A_\eta)^2)
\]
on each depth-\(r\) prefix. Its positive aggregate descends additively to a positive prefix using these cached traces. At that boundary a positive charge implies a positive eigenvalue of \(A_\eta\), so \(C_\eta\) supplies an exact angular direction and ordinary signed descent gives an original word. This avoids guessing an orientation and can expose a positive prefix even when second-moment tests fail.

If the union of the negative spectra of the \(A_\eta\) contains at most \(d\) distinct values and at least one matrix has a positive eigenvalue, a product of linear factors at these distinct negative values gives a positive degree-\(d\) charge. The roots are not supplied. Rational Hankel elimination detects the strict positive witness. Degrees can be tested in order. Positive eigenvalues can be arbitrarily numerous or small, and zero eigenvalues cause no charge.

A scalar specialization uses \(a_k=\sum_\eta T_\eta^k\). If the entire attained scalar support is small, a flat positive moment Hankel matrix instead learns its annihilating polynomial. Its actual roots are rational, so interpolate a \(0/1\) indicator for the positive roots to compute all positive-prefix counts. Prefix preparation followed by one deterministic signed lift per positive prefix creates distinct original words and erases the prefix from the physical output. It prepares one native word per positive prefix, with no claim that this includes the entire grade.

## Native matrix control

[Exact matrix replay](../code/experiments/signed_matrix_electrical_control.py) uses the chart discovered by the preceding scalar control. It first compresses the actual unguarded fitted covariance to its rank-three range. The compressed signed root remains negative semidefinite. With \(\varepsilon=2^{-24}\) and boundary depth eight, exact polynomial multiplication and rational congruence produce a positive matrix response of \(0.893466941\) in the returned witness direction. The marked response uses 10 matrix graph arc contractions and 729 polynomial terms after the original tape; finding and pricing the chart, unguarded rank and suffixes are counted separately. Nineteen exact matrix prefix prices return the same original energy-four word, which is checked independently. The positioning of the chart comes from the earlier paid all-candidate scalar scan; the matrix replay does not pick a fitted direction from the native word.

## A physical cut when the full-depth response fails

Use the electrical response at full physical depth \(r=n\). If it is not positive, the measured relation is \(Q\preceq E\). Put \(M=(E+\varepsilon I)^{-1}\). For each leaf \(x\) let \(A_x=M^{1/2}C_xM^{1/2}\). Then
\[
         \sum_x A_x^2 = M^{1/2}Q M^{1/2}\preceq I.
\]
Each summand is positive semidefinite. For a genuine leaf, \(C_x=ff^{\mathsf T}/e\), so the nonzero eigenvalue of \(A_x\) is \(f^{\mathsf T}Mf/e\) and is at most one. This supplies an actual signed-loss ellipsoid on every native word in the chart,
\[
          f^{\mathsf T}(E+\varepsilon I)^{-1} f\le e.
\]
If only a span of fitted output coordinates was used, the same ellipsoid holds for the indicated actual physical readings. Thus for any integral row \(b\), if \(e\,b^{\mathsf T}(E+\varepsilon I)b<1\) then \(b^{\mathsf T}f=0\). It follows from Cauchy–Schwarz and integrality. A known row step larger than one gives the corresponding squared threshold. Every vector in \(\ker E\) is an exact homogeneous constraint even without the regularization slack, since \(Q\preceq E\) forces \(C_xb=0\) separately at every leaf. Include the constant physical feature \(1\) among the marked outputs to apply the same argument to signed affine rows.

The cuts are physical coordinate or original integer lattice constraints. They can be saturated by HNF or intersected with previously fixed chart rows before rebuilding. They are distinct from the unguarded Gram inequalities, since the signed root loss can be much smaller, but that loss is only a valid ellipsoid after the response test. A positive full-depth response returns a target by the earlier descent. A nonpositive response always supplies the proved ellipsoid and supplies a strict cut whenever a measured integer row or kernel passes the test. This does not guarantee such a row on every chart.

## A nonnegative source from a failed full-depth response

The same measured failure \(Q_{\varnothing}\preceq E\) gives a normalized readout option even if no tested integer row passes the affine cutoff. Keep the nonnegative leaf weight
\[
                 w(x)=\operatorname{tr}(M C_x M C_x).
\]
Its physical prefix price is \(\operatorname{tr}(M Q_\pi)\), so the already paid response suffices. Its total is at most \(\operatorname{tr}(ME)\le n\), whereas a genuine leaf has weight \((f^{\mathsf T}Mf/e)^2\). For a rational \(\widehat L\ge\lambda_{\max}(E+\varepsilon I)\), this genuine weight is at least \(\widehat L^{-2}\), since \(\|f\|^2=e\). Hence retaining prefixes at threshold \(\widehat L^{-2}\) gives an exact readout with at most \(n\widehat L^2\) active prefixes per layer. This is useful when the signed loss is spectrally small enough and the response has been priced. No upper bound of this strength for every native input is known.

## Cached sparse predictor control

[The direct two-site replay](../code/experiments/signed_categorical_predictor_control.py) starts from the same failed chart at \(p=641\). It finds that all 16 one-site partitions fail. The first passing two-site partition uses sites 0 and 4, with actual selected digits \((1,1)\). Its signed value is \(0.840887442\), and 17 prefix prices recover one independently checked native word. The direct trial pays 122 pattern queries across 20 sets of positions and 58,574 marked arc updates.

The [cached replay](../code/experiments/signed_categorical_cached_control.py) uses the same exact choices and pays the same 122 pattern queries. It first removes graph arcs outside the fixed bridge/terminal chart, leaving 22 arcs. The quantities \(q_B,b_B\) need only the individual fit's physical order, so reuse unconditional forward and backward first-order marked tables. A first pinned digit uses the corresponding forward prefix, and each first pin is propagated only once to all later sites. At a second pin, gate that site's arcs and contract the remaining cached suffix. Only a finally selected positive piece requires a full squared-marker tape. This reduces the total full marked arc updates to 2,241, with instead 82 cached pin arc updates and 1,240 first-order conditional moment prices. The final signed value, first selected cell and 17-prefix verified word agree exactly with the direct trial.

## Native ellipsoid-cut audit

[Full-response affine checks](../code/experiments/signed_failed_ellipsoid_cuts.py) test plausible coordinate rows identified by the exact signed loss before pricing the full response. At prime 337, seven tested failed charts pass the nonpositive response test and obtain seven physical zero coordinates whose unguarded covariance was at least one. At prime 641, seven such charts obtain nine zero coordinates, with 1,529 matrix graph arc contractions and 13,126 response terms. The independent native join finds that these selected charts are empty. These runs verify the arithmetic and cost of the cut and make no assertion of a populated-chart example. At prime 47809 the degree-one coordinate screening on this particular first overflow proposes no such row. The populated prime-641 chart above instead exits through a positive matrix response.
