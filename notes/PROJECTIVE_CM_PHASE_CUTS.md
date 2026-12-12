# Two induced conjugations select a conductor line

At one edge of the conductor tower write a word as \(x=(a,b)\in F^2\), where \(F=\mathbb Q(Y)\), \(Y=\zeta_{2m}\), \(m\ge2\) is a power of two, and \(S=\mathbb Z[Y]\). The rank-two \(S\)-lattice \(M\) and its positive, scalar-invariant metric are given. Two conjugations can identify the \(F\)-line of a shortest word even when neither acts on \(M\) by isometries. Each candidate line gives the child \(M\cap V\) with the exact original metric and membership. The original conductor theorem instead recognizes an isometry of the full input and proves preservation once that test succeeds. [Original isometry test](CONDUCTOR_FOLD.md)

## Acquiring one conjugation

For a nonzero scalar \(z\) write \(\phi(z)=z/\bar z\), where the bar is complex conjugation. Choose \(A\in{\rm GL}_2(F)\) from a written input menu. Denote the two coordinates of \(Ax\) by \(u,v\). Include both kernel lines \(u=0\) and \(v=0\) as direct trials. Otherwise put \(r=u/v\). Its phase is invariant under arbitrary common scaling of \(x\).

Choose a fractional ideal \(T\) from an input menu for \((r)\). One available choice is the ratio of the two image ideals \(A_1(M)/A_2(M)\), computed by integer linear algebra. Let \(D=(r)/T\). A sufficient hypothesis on the unknown ratio is
\[
             N\big(\operatorname{num}(D/\bar D)\big)\le W .
\]
Here the numerator and denominator of a fractional ideal are integral and coprime. The conjugation-invariant part of \(D\) can be arbitrarily large. Since \(\overline{D/\bar D}=(D/\bar D)^{-1}\), its denominator is the conjugate of its numerator. Try all integral ideals \(B\) of norm at most \(W\), or a written list containing the required numerator. For each, construct \(H=(T/\bar T)(B/\bar B)\). Then \(H\bar H=S\). The prescribed-generator algorithm on \((S,H,1)\) either finds \(z\) with \((z)=H,\ z\bar z=1\), or rejects the trial. All such generators are \(zY^j\), \(0\le j<2m\), since their quotients are integral units with every conjugate of absolute value one. This procedure lists \(\rho=\phi(r)\) without a generator of \((r)\), its real-unit factor, or its norm. For the finite search through \(W\), factor \(Y^m+1\) modulo the rational primes through \(W\) and form the primes above them in the monogenic order \(S\). Deterministic factorization polynomial in the value of the small prime suffices. Enumerate products of at most \(\lfloor\log_2 W\rfloor\) prime ideals, discarding any product above the norm cap. All tests together take \((2mW)^{O(1+\log W)}\) times a polynomial in the written input size. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373)

For each returned \(\rho\), define
\[
       C=A^{-1}{\rm diag}(\rho,1)\bar A,\qquad S_C(x)=C\bar x .
\]
We have \(C\bar C=1\). For \(uv\ne0\), the projective point \([x]\) is fixed by \(S_C\) exactly when \(\phi(u/v)=\rho\). The constraint concerns the direction, so both arms retain their original lengths.

## The integral cut

For two trials \(C_1,C_2\) fixing the same projective point, the linear matrix \(C_1\bar C_2\) preserves its line. If that matrix is nonscalar, it has at most two \(F\)-eigenlines. Factor its characteristic polynomial over \(F\) and for each \(F\)-eigenvalue intersect its eigenspace with \(M\) by HNF. This includes a repeated eigenvalue of a nonscalar matrix. When the matrix is scalar, this pair supplies no dimension reduction. The kernel and eigenline trials halve the rational dimension. If a shortest word satisfies two listed phases with nonscalar product, minimization over the children preserves the original minimum.

For the native prime \(p\) even one phase can give an independent congruence. Write \(\theta=\omega^2\) and \(\mathfrak q=(p,Y-\theta)\), with \(\mathfrak q\ne\bar{\mathfrak q}\). In the native coefficient metric a mixed minimum has \((a(\theta),b(\theta))\ne(0,0)\), since otherwise either pure arm would be a shorter native word. Let \(h=(1,\omega)\) modulo \(\mathfrak q\). Scale \(C\) by a power of \(p\) so that its entries are integral at \(\mathfrak q\) and at least one is a unit there. From \(x\wedge C\bar x=0\), the reduction of \(C\bar x\) lies in the line spanned by the nonzero reduction of \(x\), even if the second vector vanishes there. Thus
\[
          (hC)\binom{a(\theta^{-1})}{b(\theta^{-1})}=0\pmod p .
\]
If \(hC\ne0\) modulo \(\mathfrak q\), the new row and the original row together give index \(p^2\) in \(S^2\), by CRT at the two distinct primes. On the already selected saturated \(F\)-line of the mixed minimum the original row is automatic. [Line index calculation](BALANCED_NATIVE_LINE_TRANSFER.md)

## Three projections

Use \(a,b,a+\gamma b\), with a written nonzero \(\gamma\). Zero values give immediate lines. Otherwise, if
\[
     s=\phi(b/a),\qquad t=\phi((a+\gamma b)/a),
\]
the exact equation on the two original coordinates is
\[
             (1-t)a+(\gamma-t\bar\gamma/s)b=0 .
\]
This follows by multiplying the defining equation for \(t\) and substituting \(\overline{b/a}=(b/a)/s\). On a compatible nonzero triple the row vanishes identically exactly when \(\gamma b/a\) is real. For any mixed word, \(\gamma=1,i\) cannot both have that degeneracy. Each choice still needs phases for its own third reading. Equivalently, acquire the three individual phases \(h_1,h_2,h_3\) and set \(s=h_2/h_1,\ t=h_3/h_1\). Ratios can have a smaller ideal discrepancy because common factors cancel.

For a mixed native target and \(\mathfrak q\)-unit phases, at places where \(\gamma,\bar\gamma\) are integral, the prime determines the third local phase by the following identity.
\[
        h_3(\theta)=
        \frac{\gamma(\theta)-\omega}
             {\bar\gamma(\theta)/h_2(\theta)-\omega/h_1(\theta)} .
\]
Indeed \(a(\theta)=-\omega b(\theta)\) with \(b(\theta)\ne0\), and the phase equations hold on the two conjugate evaluations. Look up all tried third phases at the resulting residue, then use the exact field equation on each surviving triple. A zero denominator and nonzero numerator rejects the triple. If both vanish, or any of the reduction hypotheses fails, retain the unrestricted field trials.

This test covers **every mixed native minimum whose two halves are signed binomials on two distinct coefficient sites each**. Try all signed monomials \(\gamma\) and all torsion phases. Each binomial has torsion phase, since for \(a=A(1+Y^u)\) with \(A\) a signed monomial, \(\phi(a)=A^2Y^u\). Fix a term of \(a\) and cancel it against either term of \(b\) by choosing \(\gamma\). Each resulting nonzero sum is a signed binomial or a multiple of a monomial. The two choices of \(\gamma\) differ by a nonreal root of unity since the terms of \(b\) have distinct sites. At least one has \(\gamma b/a\) nonreal; it gives a nonzero third sum and a nonzero linear equation.

The torsion-only search has an energy limitation. With \(\gamma,s,t\) all roots of unity, a nonzero compatible row gives the integral native word
\[
                 (a',b')=(t\bar\gamma/s-\gamma,\,1-t).
\]
Indeed it lies on the acquired line, and it satisfies the native check because that line contains the target, which is primitive at \(\mathfrak q\). Each component has energy at most two, except when opposite roots at the same site give a doubled monomial of energy four. Doubling both would give \(t=-1,\ s=\bar\gamma/\gamma\), and the native row would require \(\omega=\gamma(\theta)\), impossible for a signed lower-field monomial. Hence every such torsion-only hit gives a word of energy at most six. Acquired nontorsion phases permit higher energy. [Finite searches with torsion and an asymmetric prime ideal](PROJECTIVE_CM_PHASE_REPLAY.md)

## Completion after fixing a partial word

Suppose the partial word and its compatible affine lattice are known, and the remaining physical block is one unknown field element \(b\in F\). Its rational dimension \(m\) can be large. Take two written offsets \(c,d\in F\) and acquire phases of \(b-c,b-d\) by the same ideal test. Also test the two offsets themselves for a zero reading. One candidate \(\rho=\phi(b-c)\) restricts \(b\) to the affine space
\[
              b-\rho\bar b=c-\rho\bar c .
\]
Its direction has degree \(m/2\) over \(\mathbb Q\): the ratios of any two nonzero homogeneous solutions belong to \(F^+\), and \(1+\rho\) is a solution for \(\rho\ne-1\), while \(i\) works for \(\rho=-1\). Intersect this affine space with the original completion lattice. A second reading \(\tau=\phi(b-d)\) with \(\rho\ne\tau\) gives the **entire** complementary word by one field division,
\[
              \bar b=(d-\tau\bar d-c+\rho\bar c)/(\rho-\tau).
\]
Check the result in the genuine affine lattice and objective. This price depends on the two phase lists and field arithmetic. It applies to a named partial with one complementary field coordinate at any degree, even if enumerating that coordinate's affordable words is expensive. For several remaining field coordinates, the same calculation fixes only the measured projection. All unmeasured coordinates still need to be priced. No bound on the two phase lists follows from the energy of an arbitrary omitted partial.

### Choosing two completed anchors before learning the target

Let the remaining coordinate range over a named affine coset \(b_0+I\) of a fractional \(S\)-ideal. Take \(N\ge2\) distinct input anchors \(c_j\) in this coset, so \(b-c_j\in I\). Try a pair uniformly without replacement and include both anchors among the trial words. If \(b\) is covered by the phase menus of \(H\) anchors, counting equality with an anchor as coverage, the pair has two covered entries with probability \(H(H-1)/(N(N-1))\). This applies before either partner is chosen. On that event distinct phases recover \(b\) by the division above. For equal phases of nonzero differences, \((b-c_i)/(c_j-c_i)\in F^+\). Thus the pair always supplies a target or a genuine half-dimensional cut. Its affine line \(c_i+(c_j-c_i)F^+\) can be tried even when both phase lists are empty. Exhausting a written pool costs at most \(\binom N2\) pair prices.

A second computable statistic distinguishes direct recovery from the half-dimensional case. Let \(K\) be the largest number of input anchors on one affine \(F^+\)-line. Count the anchors on the line of every pair, testing whether a quotient is real. This takes \(O(N^3)\) field operations. For a fixed target, at most \(K-1\) other anchors can give the same nonzero-difference phase as a fixed one. A pair that includes the target itself gives it directly. Therefore the probability of direct recovery is at least \(H(H-K)/(N(N-1))\) whenever \(H>K\).

There is an input-computable sufficient lower bound for \(H\). For each anchor choose a positive embedding weight \(w_j\), conjugation-invariant, with geometric mean \(G_j\). Use the complete unmatched-ideal search through \(W_j\) relative to \(T=I\). Define
\[
   E_j(b)=m^{-1}\sum_\sigma w_{j,\sigma}|\sigma(b-c_j)|^2,\qquad
   t_j=G_j(W_j N I)^{2/m}.
\]
For \(e=b-c_j\ne0\), the ideal \(D=(e)I^{-1}\) is integral, so
\[
   N\operatorname{num}(D/\bar D)\le ND
       = |N e|/N I\le (E_j(b)/G_j)^{m/2}/N I.
\]
Consequently \(E_j(b)\le t_j\) suffices for coverage. If \(\sum_j E_j(b)/t_j\le N-H_0\) on the possible completions, at least \(H_0\) anchors cover each of them. For an ellipsoid \(q_0(b)\le B\), a checkable certificate is a scalar \(\lambda\ge0\) for which the quadratic polynomial
\[
       N-H_0-\sum_j E_j(b)/t_j-\lambda(B-q_0(b))
\]
has a positive semidefinite homogenized matrix. Rational weights from \(F^+\), a rational \(\lambda\) and certified rational lower bounds for the \(t_j\) give an exact conservative test. For fixed rational thresholds and quadratics, this one-variable matrix inequality can also be decided by testing where all coefficients in the variable \(z\) of \(\det(zI+M(\lambda))\) are nonnegative, using univariate real-root isolation. Here \(M(\lambda)\) denotes the displayed homogenized matrix. This gives a premeasurement bound on selecting a target or a preserving cut. Pricing the remaining real affine line and obtaining \(H_0\ge2\) on a general input are separate costs. With unweighted norm budgets, every nonzero difference already costs at least \(\mu(I)\). If \(\mu(I)>(W_j NI)^{2/m}\), this energy certificate cannot cover a distinct anchor, although its actual asymmetric divisor can still be small.

At \(n=8,p=241,\omega=111\), two completed anchors of total energies 24 and 67 recover the unique affordable right half at residue 202 with its left half fixed. The unshifted menu has no hit on that same fiber. The full search tries 240 input pairs of completed anchors and 13,440 exact phase solves. It finds all 16 minima of energy five. They form one signed rotation orbit, already reached by LLL. This is a strict improvement on the named fiber. The fixture was selected after screening. The experiment uses the exact two-phase division, without claiming the sufficient ellipsoid certificate holds. [Translated phase replay](../code/experiments/translated_native_phase_fiber.py)

### A cut after an unsuccessful search

The same test can return linear inequalities on the **original** remaining coordinate. Fix its cap \(q(b)\le e\) in the unweighted coefficient metric and use the preceding unweighted thresholds \(t_j\). First test all anchors and all distinct-phase divisions, including original affine membership and cost. If no affordable word was returned, then for any remaining affordable \(b\) all covered anchors lie on a single affine \(F^+\)-line through \(b\). Indeed, two different such lines would give distinct phases and the division would have returned \(b\).

Compute all affine \(F^+\)-lines determined by pairs of anchors. A set of zero or one covered anchors is contained in some such line as well. For at least one of these input lines \(\ell\), every \(c_j\notin\ell\) is uncovered, and hence \(q(b-c_j)>t_j\). It follows that every surviving \(b\) belongs to the union of the following at most \(\binom N2\) polyhedra, one per \(\ell\):
\[
              2\langle c_j,b\rangle < e+q(c_j)-t_j
                       \qquad(c_j\notin\ell).
\]
Expanding the square gives the inequality even when \(q(b)<e\). Rational lower bounds on \(t_j\) give rational cuts. For every \(j\) the weaker inequality \(2\langle c_j,b\rangle\le e+q(c_j)\) holds throughout the ball.

An alternative to branching over these polyhedra uses one LP. At a trial center \(b'\), ask for \(\lambda_\ell\ge0\) of sum one with
\[
     2\langle c_j,b'\rangle\le e+q(c_j)
           -t_j\Big(1-\sum_{\ell\ni c_j}\lambda_\ell\Big)
                      \qquad(1\le j\le N).
\]
Each remaining affordable word passes, by taking a point mass on a line containing its covered anchors. Infeasibility yields a separating linear inequality by LP duality. This tests for a preserving cut even when none of the equal-phase real affine lines has been priced. If all those lines were also priced and failed, at most one anchor is covered and the LP can use singleton column sets instead. The tests cost polynomially many operations in the written pool and its phase lists, apart from optional real-line pricing. They can be applied again in a restricted domain as long as each probe checks its current constraints. The argument gives no guarantee on the volume removed or the number of rounds needed on a general input.

For any written pool of at least two distinct anchors, the LP also searches all its subpools for free. A line of the full pool restricted to a smaller pool either agrees there with an input line of the smaller pool, or contains at most one of its anchors, which can be assigned to a line through that anchor. Thus full-pool feasibility implies feasibility on every subpool of size at least two. One may test the LP at a proposed center **before** any phase division. When it fails, take the nonzero-weight anchors in a separating dual certificate and test their pairs. A hit gives an actual affordable completion. Exhaustion makes the dual inequality valid for all remaining completions. This prices a solution or a cut if any subpool separates that proposed center, with no search over subsets. The pool itself and all nonzero-weight pair prices still count toward the complexity.

A strict LP cut inside the original ball also exposes a short **homogeneous** word. Put \(t_*=\max_j t_j\). If the LP fails at \(q(b')\le e\), some two distinct anchors satisfy
\[
                         0<q(c_i-c_j)<2t_* .
\]
To prove this, write \(E'_j=e+q(c_j)-2\langle c_j,b'\rangle\). The possible vectors dominated coordinatewise by a convex combination of input-line indicators form a downward-closed polyhedron. Separation of the vector with entries \(1-E'_j/t_j\) gives nonnegative weights \(w_j\) of sum one with \(\sum w_j E'_j/t_j<1-M\), where \(M\) is the maximum weight of one input line. Each \(E'_j\ge q(c_j-b')\ge0\). Thus the variance of an anchor drawn with weights \(w_j\) is below \(t_*(1-M)\). Two independent draws have mean squared difference twice this variance and are distinct with probability \(1-\sum_j w_j^2\ge1-M\), since every anchor belongs to an input line. At least one distinct pair has the stated energy. Its difference is in \(I\), so checking all pairs actually finds such a word. If \(I\) is the native kernel of the remaining physical block, this is an original native word on that block. In fact a failure yields two \(F^+\)-independent differences below the same bound. For any fixed \(F^+\)-direction, partition the anchors by its parallel affine lines. Every occupied part is contained in one input line or is a singleton, hence has weight at most \(M\). Two draws are in different parts with probability at least \(1-M\). The same expectation bound supplies a short difference outside the fixed direction. Apply this with the direction of the first short difference. In particular, for \(\mu(I)\ge2t_*\) the LP passes every real center in the ball. In the native interval \(2^{n/4}\le p<2^{1+n/4}\), the original right ideal has \(m=n/2,\ NI=p\). For \(\log W_j=\operatorname{polylog}(n)\) the unweighted thresholds are at most \(2+o(1)\). Also \(\mu(I)\ge\mu(P)\), by embedding a pure right word in the native lattice. Hence on any native family with \(\mu(P)=\Omega(n)\), the LP eventually passes **every** real center in every such right-hand ball, for any number of distinct anchors. This bound is specific to the unweighted norm-based threshold. Direct recovery from actual phases can still succeed when the discarded conjugate-balanced factor is large. [Dense native family](ODD_DUAL_TRANSFERENCE_BOUNDARY.md)

The two short differences can share an anchor and obey their individual thresholds. Put \(u_i=w_i/t_i\), \(S_0=\sum_i u_i\). The weighted variance identity gives
\[
\frac1{S_0}\sum_{i<j}u_i u_j q(c_i-c_j)\le\sum_i u_i q(c_i-b')<1-M .
\]
Call a pair far when \(q(c_i-c_j)\ge t_i+t_j\). If each anchor and its near neighbors lay on one input line, the far neighbors of each \(i\) would have total \(w\)-weight at least \(1-M\). The far pairs alone would then contribute at least \(S_0^{-1}\sum_i u_i\sum_{j\ {\rm far\ from}\ i}w_j\ge1-M\), a contradiction. Thus some anchor has two near neighbors in distinct real-subfield directions. A scan of the given pool finds both.

The cut can strictly separate an interior center while retaining actual completions. A small Gaussian example uses \(b\in1+4\mathbb Z[i]\), \(e=9\), anchors \(5,9,9+4i\), and budgets \(W=(16,16,4)\). The thresholds are \(256,256,64\). The only affordable words are \(1,-3\); their first two differences are real. Dividing the third differences by \(4\) gives \(-2-i\) and \(-3-i=(-1-i)(2-i)\), respectively. The unmatched numerator has norm five in both cases, so neither affordable word has two distinct covered phases. No anchor is affordable. At the real center \(b'=299/100\) inside the ball, the first two LP rows force at least \(1-1007/6400\) of the line mass onto the real line. The third anchor lies off that line and requires \(1182/6400\) of mass. Summing the three normalized LP constraints gives the explicit cut \(50\operatorname{Re} b+16\operatorname{Im} b\le146\). The LP rejects this center with a gap of \(7/256\), while both genuine completions satisfy the unpriced real line. This is an affine Gaussian control, outside the dense native regime.

The cut also works with the original split prime on a fixed physical branch. Take \(n=4,p=17,\omega=8\), and \(\theta=\omega^2=-4\bmod17\). Fix the left half \(a=1-2i\). The native condition on \(b=x+iy\) is \(x-4y\equiv1\bmod17\), or \(b\in1+(4+i)\mathbb Z[i]\). Through \(q(b)\le10\), the only completions are \(1\) and \(-3-i\). Take \(c_1=5+i,c_2=9+2i,c_3=8+6i\), all native completions, and again use \(W=(16,16,4)\). With \(\pi=4+i\), the first two differences from either affordable word are real multiples of \(\pi\). The third differences divided by \(\pi\) are again \(-2-i,-3-i\), each with unmatched norm five. Thus exhausting distinct phases finds no affordable word.

Here \(t=(272,272,68)\). At \(b'=3+i/2\), the ball test gives \(q(b')=37/4<10\), and the point lies on the **same exact lifted prime row** \(x-4y=1\) as both genuine completions. Its upper costs \(E'_j\) are \(5,39,56\). The normalized demands sum to \(2+1/68\), but each input line contains only two anchors. The resulting halfspace
\[
                       92x+54y\le299
\]
holds at both affordable integral completions. Its left side equals \(303\) at the trial center. It also removes the integral trial \(3+i\) of energy ten, which has the wrong prime residue. The center is the midpoint of \(3\) and \(3+i\), both affordable integers, so it also passes the convex hull of the ambient affordable integer words before the native row is imposed. The anchors and budgets in these small controls were constructed to test strict separation. This gives an actual cut after failure and no uniform lower bound on its size.

At degree eight a failed search cuts a slice of the **global minimum shell**. Take \(p=17,\omega=3,Y=X^2\), fix \(a=-Y\), and write the right half as \(b=\sum_{j=0}^3 b_jY^j\). The right cap is two and its residue is three on the centered row \(h=(1,-8,-4,-2)\). Take the compatible anchors with energies five through thirteen. Among the 48 such anchors use the five largest values of \(c_3-c_1\), breaking ties by ascending coefficient tuple. Use \(W=8\) for all five. The native lower ideal \(I=(2+Y^3)\) has norm 17. Only the conjugation-fixed dyadic prime can occur at norm at most eight, so the complete phase menu consists of the eight rotations of \((2+Y^3)/(2+\bar Y^3)\).

All ten pairs of anchors fail the distinct-phase division. No three of the five anchors lie on one real-subfield line. Consequently at least three are uncovered for each remaining affordable word, and the uniform-weight inequality gives
\[
   72+4b_0+20b_1+4b_2-20b_3\ \ge\ 3\sqrt{136}.
\]
The left side is divisible by four on integral words, giving the cut
\[
                      -b_0-5b_1-b_2+5b_3\le9 .
\]
The trial center \((-2,-7,0,12)/10\) has energy \(197/100\) and satisfies the exact row \(h\cdot b=3\). It violates even the unrounded inequality, whose left side there is \(166/5\). The two genuine completions \((-1,0,-1,0)\) and \((1,0,0,-1)\) both satisfy that same exact row and survive. Their original energy, including the left half, is three. No word of energy one or two is native since the signed monomial residues at the eight distinct coefficient sites are all distinct and nonzero. This particular degree-eight center has \(b_3=1.2\) and would also be removed by the coordinate bound \(|b_3|\le1\) on integral words. The degree-four midpoint above tests the stronger ambient integer hull. This finite input and the anchor order were chosen during exploration. [Complete phase-pair, cut and physical-shell replay](../code/experiments/native_failed_phase_cut.py)

A second set of five anchors on that same minimum shell separates a point in the ambient **integer hull**. The point
\[
 b'=(1,0,-2/3,1/3)=\tfrac23(1,0,-1,0)+\tfrac13(1,0,0,1)
\]
is a convex combination of two integral energy-two words, and \(h\cdot b'=3\). The replay sorts 35 positive-deficit input anchors with energies between three and fifteen by their distance bound at this center, breaking ties lexicographically. It uses the one-based ranks \(1,13,19,20,23\) found in the exploratory scan. Again all 560 unequal-phase solves fail and no input line has three anchors. With \(v=(9,1,-7,7)\) the inequality becomes \(66-2v\cdot b\ge3\sqrt{136}\), or \(v\cdot b\le15\) for integer words. Here \(v\cdot b'=16\), which fails even before rounding. Both actual native minimum completions satisfy the cut. The full-pool LP above can use this certificate without guessing the five ranks. It may instead find a native word when testing additional pairs.

## Repetition and bit cost

Price the kernel and eigenlines in the original lattice. Given an integral objective and an upper bound \(B_0\) from any input nonzero vector, prune a rank-one child if its squared normalized determinant exceeds \(B_0\). Rank-one semistability in the restricted invariant metric makes this safe. Refresh the basis in the original metric after each cut. Retained Gram determinants are at most \(B_0^{\dim L}\); LLL and the inverse of the original Gram give polynomial bit bounds in the original coordinates. A nonzero refreshed basis vector identifies the child's rational span with its scalar field. Powers of the given scalar action supply the coordinate change by one polynomial-size linear solve. The next conductor restriction again has rank two. At degree two, minimize the original form over the actual binary lattice. [Semistability and basis-height proof](BINARY_FORM_DESCENT.md)

Suppose each node produces its written probe and ideal menus within quasipolynomial time and polynomial bit height, and \(\log W\) is bounded by a fixed polynomial in the logarithm of the original input size. Each step, including failed hypotheses and line construction, then costs quasipolynomial time. Multiplying the bounds over at most \(\log_2 n\) levels still costs quasipolynomial time. The coverage hypothesis concerns **one path**: a shortest word must have a zero probe or two compatible conjugations with nonscalar product at each nonterminal edge of that path. Each level can use different guides. On a miss the best verified child word gives an upper bound. A universal source of the second conjugation, or of a small asymmetric-ideal budget for a dense native minimum, remains open.
