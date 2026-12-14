# Distance to a polarized subfield extension

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\), put \(R=O_K\), and fix a standard subfield \(E=\mathbb Q(\zeta_{2b})\) of degree \(b\ge2\) dividing \(n\). A cyclic field chart of a written unary marked Gram gives an ideal \(I\) and its totally positive weight \(\alpha\), with \(q_\alpha(x)=\operatorname{Tr}(\alpha x\bar x)/n\). Call \(cE\), \(c\ne0\), polarized if \(\alpha c\bar c\in E\). It parametrizes the full \(K\)-ideals \(C=c A R\) for fractional \(O_E\)-ideals \(A\). A change of cyclic chart transports the weight and ideals together.

Given fractional ideals \(P\subseteq V\), put \(l_Q=v_Q(V)\), \(u_Q=v_Q(P)\) at each finite prime \(Q\) of \(K\). Define the integer distance product
\[
 {\cal D}(C)=\prod_Q(NQ)^{\operatorname{dist}(v_Q C,[l_Q,u_Q])}.
\]
It equals one precisely on the stated interval. Fix a rational \(1<T<2\,3^{8/27}\). Given an integer threshold \(Y\ge1\) satisfying
\[
                         [V:P]\,Y^4\le T^{2n},                         \tag{1}
\]
a bounded-error quantum algorithm returns **all polarized lines** having some \(C\) with \({\cal D}(C)\le Y\), together with **one minimizing base ideal on each line**, in \(2^{O_T(\log^2(2n))}\operatorname{poly}(\beta)\) bit time for complete input length \(\beta\). It decides emptiness at this threshold with the same success probability. A nonempty list gives the unrestricted least distance to the interval. Taking \(P=V=I\) uses only the marked Gram, the tested subfield and the distance cutoff. One can take the largest integer \(Y\) permitted by (1) using integer powering.

For exact containment, \(Y=1\), a top-field coefficient list works for every subfield at any fixed \([V:P]^{2/n}\). [Polarized lines at fixed interval width](POLARIZED_IDEAL_INTERVALS_FROM_TRACE_PROFILES.md#the-ideal-interval) The observation in the headless research dialogue, round 95, that a single equation pays the sum of out-of-interval valuation errors initiated this extension. The steps below recover each relevant scalar line, preserve the bound through ramified restriction and optimize the remaining ideal. [Containing intervals](DESCENT_BETWEEN_TWO_IDEAL_BOUNDS.md) · [Four-place interpolation](FOUR_PLACE_INTERPOLATION_FOR_HIDDEN_TOWER_DEFECTS.md) · [Common-threshold rounding](ROUNDING_VALUATIONS_TO_LIST_NORM_ONE_PHASES.md)

## The cost of missing a valuation interval

Write \(w=\log[V:P]/n\) and \(\delta=\log{\cal D}(C)/n\). Condition (1) gives \(w/2+2\delta\le\log T\) on each requested witness. At a node in a standard field \(F\) of degree \(t>b\), let \(l_p,u_p\) be integral endpoint valuations, and \(\alpha'\) the current weight. Write \(w'\) for their normalized width, \(\delta'\) for the normalized miss of a hidden extension \(vA O_F\), and \(\tau\) for the involution fixing the next half field. For \(a=v/\tau v\) put
\[
 h=\tau(\alpha')/\alpha',\qquad l^a_p=l_p-u_{\tau p},\qquad u^a_p=u_p-l_{\tau p}.
\]
Then \(a\tau a=1,\ a\bar a=h\). The quotient interval has normalized width \(W=2w'\). Its normalized miss \(\Delta\) at \((a)\) is at most \(2\delta'\), by the triangle inequality at \(p,\tau p\). Hence \(W/4+\Delta\le\log T\) on a qualifying trial. At a \(\tau\)-fixed prime \(v_p(a)=0\). Replacing its interval by \([0,0]\) decreases or preserves both width and miss. We do this at the dyadic prime and at the primes over 3 and the reading prime when these are fixed. The symmetry \(l^a_p=-u^a_{\tau p}\) persists. Write \(A_0\) for the fractional ideal with valuations \(l^a_p\), and \(J\) for the integral width ideal with valuations \(u^a_p-l^a_p\). With the tightened \(W\), \(\log NA_0=-tW/2\).

For even \(k\) use coefficient ideal \(A_0^{-i}J^{-\min(i,k/2)}\) in degree \(i\). At a prime with endpoints \(l,u\) the monomial evaluated at valuation \(v_0\) has order at least \(i(v_0-l)-\min(i,k/2)(u-l)\). On the first half its slope in \(i\) is \(v_0-u\), on the second it is \(v_0-l\). Its minimum for every integral \(v_0\) is therefore
\[
              \tfrac{k}{2}\big(v_0-u-\operatorname{dist}(v_0,[l,u])\big).       \tag{2}
\]
Take the mean coefficient order over \(0\le i\le k\), subtract (2), sum with log prime norms, and use \(|N_{F/\mathbb Q}a|=1\). This gives \(t\{k(k+2)W/[8(k+1)]+k\Delta/2\}\), however many primes miss their intervals.

For \(t\ge8\) use \(\sigma(\zeta_{2t})=\zeta_{2t}^3\) and \(s\) successive variables for \(a,\ldots,\sigma^{s-1}a\), of separate degree \(k\). Their coefficient ideals multiply and their order bounds add also on overlaps. Evaluation contracts from the normalized trace Gram with monomial squared weights \((k+1)^s\prod_{j<s}(\sigma^j h)^{i_j}\). Each place weight beyond the common factor has geometric mean one. At 2 try \(r=1,\pi/\tau\pi\) for \(a\bmod 2\), with \(\pi=1-\zeta_{2t}\). Removing the uniformizer power from \(v\) leaves a local unit on which \(\tau\) is the identity modulo 2, and \((\pi/\tau\pi)^2\equiv1\bmod2\). Use the shifted tensor basis with factors \(((X_j-\sigma^j r)/2)^{i_j}\). At every place over 3 use triangular columns
\[
 \prod_{j<s}X_j^{i_j-3d_j}\prod_{j<s-1}\big((X_j^3-X_{j+1})/3\big)^{d_j},
 \qquad d_j=\min(\lfloor i_j/3\rfloor,k-i_{j+1}),\quad d_{s-1}=0 .
\]
Here \(\tau=\sigma^{t/4}\) fixes the primes over 3. All conjugates of \(a\) are units there and Frobenius gives integral evaluations. The greatest exponent in slot \(j\) is at most \(i_j+d_{j-1}\le k\), taking \(d_{-1}=0\). Assemble the changes of basis by HNF at their own primes, with the original coefficient ideals elsewhere.

Set \(A_k=(k+1)^{-2}\sum_{i,j=0}^k\min(\lfloor i/3\rfloor,k-j)=4k/27+O(1)\). The log of the ratio of the squared normalized determinant to the lower bound for a nonzero evaluated image is at most
\[
 s\log(k+1)+s\,\frac{k(k+2)}{4(k+1)}W+sk\Delta
              -sk\log2-2(s-1)A_k\log3.                                \tag{3}
\]
The extra cost from (2) is \(sk\Delta\). Choose \(s\) such that \(T<2\,3^{8(s-1)/(27s)}\), then fixed even \(k\) making (3) negative whenever \(W/4+\Delta\le\log T\). The width term left after replacing \(k(k+2)/(k+1)\) by \(k\) is bounded uniformly since \(W\le4\log T\). A nonzero evaluation from the first semistable canonical term would have squared scale at least the evaluation-ideal lower bound, while contraction and semistability bound it by the ambient squared scale. Thus any nonzero polynomial in that term annihilates every qualifying tuple on this dyadic trial. The construction uses only the endpoints, the weight, the residue trial and the fixed constants. [Tensor indices](PRESCRIBED_NORMS_FROM_CONJUGATE_QUOTIENT_BOXES.md#interpolation-and-field-readout) · [Canonical evaluation lemma](../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration)

## Reading all quotient lines

Choose a prime \(\ell\equiv3\bmod 2t\) above \(\max(3,k,T^4)\). Scan in the class \(M+3\bmod 2M\) for the least dyadic \(M\ge\max(2t,k+1,4,T^4)\). Linnik's theorem bounds \(\ell\) numerically by \(\operatorname{poly}_T(t)\). A prime \(\mathfrak l\mid\ell\) has residue degree \(t/2\), is fixed by \(\tau\), and has Frobenius \(\sigma\). Divide the polynomial by a coefficient of least local valuation, reduce and substitute \(X_j=X^{\ell^j}\). The result is nonzero because \(k<\ell\). Factor it over the residue field and try all its at most \(k\sum_{j<s}\ell^j\) roots. The field's written size is \(O(t\log\ell)\). [Effective least prime in a progression](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/150/1/83078/on-the-least-prime-in-an-arithmetic-progression-and-estimates-for-the-zeros-of-dirichlet-l-functions)

For each residue combine it with the dyadic trial in \(r'\in A_0\) by CRT. With squared weights \(2,2h\) in the unshifted basis, the rank-two module
\[
            O_F+(2\mathfrak l A_0)^{-1}(X-r')
\]
has squared scale \((NA_0)^{-1/t}/\sqrt{\ell}=\exp(W/2)/\sqrt{\ell}\). Away from the constrained primes its evaluations lie in \(D^{-1}\), where \(v_pD=(l^a_p-v_p(a))_+\). They are integral at the constrained primes. Thus \(ND\le e^{t\Delta}\) and a nonzero evaluated image has scale at least \(\exp(-2\Delta)\). The strict inequality \(\ell>T^4\) suffices since \(W+4\Delta\le4\log T\). A polynomial from the first canonical term gives at most one field root on the trial. Verify \(a\tau a=1,\ a\bar a=h\), the residues and the tightened quotient width/miss test by exact field and ideal-norm arithmetic.

At bounded \(t\) one can enumerate every integral denominator ideal \(D\) of norm at most \(T^t\), using prime decomposition through that fixed numerical bound and products. A candidate belongs to \(D^{-1}A_0\) and has grade one in the metric \(h^{-1}\). Drop rounded trials of width \(W>4\log T\). By AM–GM every nonzero element of \(D^{-1}A_0\) then has squared grade at least \(T^{-6}\). For an integer \(s_0>2T^3\), exact CVP in every class modulo \(s_0D^{-1}A_0\) lists every point through grade one, since the class spacing exceeds the ball diameter. This includes \(t=4\), where a prime over 3 need not be fixed by \(\tau\) and the Frobenius trial is unnecessary. Test the field identities and distance for every reported root. At \(t=b\) go straight to the base-ideal calculation.

For each accepted \(a\), solve \(v=a\,\tau v\) by rational linear algebra. Each nonzero solution space is one line over the half field. Embed it back into \(K\) and refresh its representative. Repeated lines can be identified by rational row spaces.

## Restriction and exact distance on a line

At \(zF\) start again from the original \(P,V,\alpha\). Discard \(\alpha z\bar z\notin F\). For \(m=[K:F]\) form the rational endpoints
\[
 L_p=m^{-1}\sum_{Q\mid p} f(Q/p)(l_Q-v_Qz),\qquad
 U_p=m^{-1}\sum_{Q\mid p} f(Q/p)(u_Q-v_Qz).
\]
Their normalized width equals the original \(w\). Write a true extension as \(C=(z)B O_K\) for a fractional \(F\)-ideal \(B\). At \(p\), the weights \(e(Q/p)f(Q/p)/m\) sum to one. Divide the original endpoints by \(e(Q/p)\) after subtracting \(v_Qz\), then apply convexity of the two defining endpoint positive parts at \(v_pB\). The resulting normalized miss on \([L_p,U_p]\), summed over \(p\), is at most \(\delta\).

For \(j=0,\ldots,m-1\), round every endpoint with the **same** monotone map \(R_j(x)=\lfloor x\rfloor+\mathbf1_{\{x\}>j/m}\), where \(\{x\}\) is the fractional part. Its uniform mean equals \(x\) on the \(m^{-1}\mathbb Z\) grid. For integer \(v_pB\) both endpoint positive parts are affine between adjacent integers. Thus after rounding both the expected width and the expected distance are their rational counterparts. At least one trial satisfies \(w'/2+2\delta'\le w/2+2\delta\). Try all \(m\). A favorable trial may depend on the hidden line, and fresh projection from the original endpoints prevents the rounding costs from accumulating. This proves coverage of each qualifying line by induction.

At \(zE\) check polarity. For each base prime \(p\), choose an integer \(j=v_p A\) minimizing
\[
 \sum_{Q\mid p} f(Q/p)\operatorname{dist}\!\left(e(Q/p)j,
                      [l_Q-v_Q z,\,u_Q-v_Q z]\right).
\]
As a function of real \(j\) this equals, up to a constant, half the sum of distances to the two endpoints \((l_Q-v_Qz)/e(Q/p)\) and \((u_Q-v_Qz)/e(Q/p)\), each weighted by \(e(Q/p)f(Q/p)\). Take a weighted median, test its floor and ceiling, and select a minimizer. At primes outside the supports of the original endpoints and \((z)\), take zero. The factor \(\log Np\) is common within each independent minimization. Construct \(A\), verify the field condition and \({\cal D}(zAR)\), and keep precisely the qualifying lines with one closest ideal each.

## Original-coordinate height and total work

A qualifying \(C\) has \(NC\le NP\,Y\), and the denominator ideal of \(C/V\) has norm \(b_0\le Y\). Its positive integer norm clears that denominator, hence \(b_0 C\subseteq V\). The squared determinant scale is \(g_\alpha(C)=(NC)^{2/n}\operatorname{GM}(\alpha)=g_{\alpha c\bar c}(A)\) in the base metric. Minkowski's theorem supplies nonzero \(y\in cA\) of grade at most \(b\,g_\alpha(P)Y^{2/n}\). Let \(D_0\) clear \(V\)'s denominators in the original power basis, and take a rational lower bound \(a_*>0\) on the least eigenvalue of the ordinary Gram of \(q_\alpha\) on that basis. Determinant bounds give such an \(a_*\) with polynomially many bits. Choose a rational ceiling
\[
           B_0\ge\max(1,D_0Y\sqrt{b\,g_\alpha(P)Y^{2/n}/a_*}).
\]
Every true \(t\)-dimensional ancestor contains \(t\) independent integral rotations of \(D_0 b_0 y\) of coefficient length at most \(B_0\). Reject a proposed subspace if its saturated intersection with \(R\) has covolume greater than \(B_0^t\). LLL on each surviving intersection then gives a nonzero original-coordinate frame \(z\) of polynomial bit length. Recompute all local orders and metrics with that \(z\). The uniform guard bounds work also on unsuccessful branches.

Factor the written fractional ideals and refreshed principal ideals by verified quantum integer factoring on their numerators and denominators, followed by prime decomposition and ideal arithmetic. In the dyadic power basis the index is one, the odd prime factors are unramified, and the dyadic prime is explicit. The number and bit sizes of the supported primes and valuations are polynomial in the refreshed input height. HNF, CRT, finite-field root extraction, saturated intersections and comparisons by integer powers have polynomial bit cost per trial outside the fixed-rank canonical filtration calls. At fixed \(T\) each node generates \(\operatorname{poly}_T(n)\) trials, including all thresholds and rejected modular roots, through \(O(\log n)\) levels. Amplifying the bounded-error calls over the full tree gives the stated cost. Verify each reported basis and distance in the original chart. [Fixed-rank filtration and bit model](../../TRACE_BOUND_EXACT_SVP.md)

The local arithmetic replay checks 18,720 outlier-order evaluations and 900 restrictions of integral windows, including ramified fibers. In the degree-eight example take \(E=\mathbb Q(i)\), \(c=(2+\zeta+\zeta^3)/(1+\zeta^2)\), \(\alpha=1/(c\bar c)\), \(C=c(3+i)R\) and \(I=C(17,\zeta-3)\). The distance product from the singleton \(I\) to \(C\) is 17. The ideal \(\alpha I\bar I\) differs from its \(\tau\)-conjugate at the displayed split prime, whereas \(\alpha C'\bar C'\) is extended from \(E\) for every polarized extension \(C'\). Thus each polarized extension differs from \(I\) at a prime above 17, which proves the matching lower bound. The scripts test interval arithmetic and the witness obstruction. The quasipolynomial interpolation cost is a theorem about the filtration subroutine. [Exact interval checks](../../../code/research-audits/dyadic-single-row/check_polarized_interval_distance.py) · [Degree-eight replay](../../../code/research-audits/dyadic-single-row/check_ideal_interval_descent.gp)

Recovering a nearby polarized extension supplies a candidate reference lattice. Transferring its minimum to the original physical ideal requires a separately priced relation between their metric balls, as in the earlier two-inclusion application. [Transfer by a bounded multiplier](RECOVERING_HIDDEN_TOWERS_FROM_IDEAL_BOUNDS.md#complete-the-search-in-the-original-metric)

## Singleton intervals with bounded changes at each quadratic step

For \(P=V=I\), the same algorithm has a second guarantee. For a putative polarized line \(cE\), write \(K_d=\mathbb Q(\zeta_{2d})\), \(m_d=n/d\), and define, at every prime \(p\) of \(K_d\),
\[
 F_d(p)=m_d^{-1}\sum_{Q\mid p}f(Q/p)\big(v_Q I-v_Q c\big),\qquad
 V_d=\frac1d\sum_p |F_d(p)-F_d(\tau_d p)|\log Np
 \quad(d=2b,4b,\ldots,n).                                               \tag{4}
\]
Here \(\tau_d\) fixes \(K_{d/2}\). Replacing \(c\) by \(cu\) with \(u\in E^\times\) subtracts the \(\tau_d\)-invariant valuation vector of \(u\), so \(V_d\) is a function of the line. For the same fixed \(T\), there is a strict quantum quasipolynomial algorithm listing **all polarized lines with every \(V_d\le\log T\)**, together with a closest base ideal for each. The quantities in (4) and a distance cap are not needed as inputs.

On a true node \(zK_d=cK_d\) write \(c=zv\). Projection of the original singleton after dividing by \(z\) gives exactly \(F_d(p)+v_p(v)\). Shared threshold rounding commutes with integer shifts. The quotient singleton for that trial differs from \((v/\tau_d v)\) by the signed vector \(R_j(F_d(p))-R_j(F_d(\tau_d p))\). For rational grid points \(x,y\), monotonicity gives
\(\mathbb E_j|R_j(x)-R_j(y)|=|x-y|\). Thus some tried threshold has normalized quotient miss at most \(V_d\), with zero quotient width. Apply (3) and the same field readout. This reasoning only charges the current edge.

To bound the height of all lines, extend the vectors of real valuations from \(K_{d/2}\) to \(K_d\) by multiplying each coordinate by its relative ramification index. Extension preserves the normalized weighted \(\ell_1\) norm \(d^{-1}\sum |v_p|\log Np\). At split quadratic primes \(F_{d/2}\) is the mean of the two entries of \(F_d\); at an inert prime it equals the entry, and at the ramified prime extension restores that entry exactly. Hence the norm of the difference between \(F_d\) and the extension of \(F_{d/2}\) is \(V_d/2\). Telescoping to \(K\) gives
\[
 \frac1n\sum_Q |\,v_Q(I/c)-e(Q/(Q\cap E))F_b(Q\cap E)\,|\log NQ
                           \le \frac12\sum_d V_d.
\]
At every odd base prime the original valuations are integers, and a weighted median among those integers costs no more than the real center \(F_b\). At the unique dyadic base prime, rounding the center to the nearest integer adds at most \(\log2/(2b)\) to the normalized cost. Consequently a closest \(C=cAR\) satisfies
\[
               n^{-1}\log{\cal D}(C)
                  \le \tfrac12\sum_d V_d+\tfrac{\log2}{2b}.              \tag{5}
\]
If \(h_0=\log_2(n/b)\), the computable integer \(Y_*=4^{\,n(h_0+1)}\) bounds this distance product for every promised line. Use \(Y_*\) only in the original-coordinate height guard, with \(P=V=I\). It has \(O(n\log(2n))\) bits. Use the zero-width bound \(\log T\) anew in each local interpolation. At a leaf compute (4) in the recovered frame and test all inequalities exactly by integer powers, since \(m_dF_d(p)\) is integral. The node count, failed-trial cost and base-ideal minimization are as above.

### An unbounded distance from every polarized extension

Take \(E=\mathbb Q(i)\), \(\alpha=1\), and all dyadic \(d\) between \(\sqrt n\) and \(n\), for large dyadic \(n\). Choose distinct rational primes \(p_d\equiv1\bmod 2n\) of numerical size \(\operatorname{poly}(n)\). For example assign the levels distinct integers \(j=1,\ldots,h\), take dyadic \(L>h\) of size \(O(\log n)\), and search the disjoint reduced classes \(1+2nj\bmod 2nL\). The effective least-prime bound used above applies to each. Choose a prime \(P_d\mid p_d\) of \(K_d\). Put
\[
 a_d=\left\lfloor\frac{d}{8\lceil\log_2 p_d\rceil}\right\rfloor,\qquad
 I=\prod_d\big((P_d/\tau_dP_d)^{a_d}R\big).
\]
This is a fractional ideal with a polynomial-bit basis. For \(c=1\) the factor indexed by \(d\) is invariant at every higher quadratic edge. Below the active edge its averaged valuation vector is zero because its two opposite coefficients occur in a common split fiber. At that edge it contributes \(4a_d\log p_d/d<1/2\) to \(V_d\), and no other factor contributes there. Thus any fixed \(T\) with \(e^{1/2}<T<2\,3^{8/27}\) recovers the polarized line \(E\).

For every polarized extension \(C=cAR\), \(C\bar C\) is extended from \(E\). Over \(p_d\), \(I\bar I\) has orders \(+a_d,+a_d,-a_d,-a_d\) above \(P_d,\bar P_d,\tau_dP_d,\tau_d\bar P_d\). The four primes are distinct since \(p_d\) splits completely and conjugation and \(\tau_d\) are distinct at \(d\ge8\). In each opposite pair the orders of \(C\bar C\) agree within the base fiber. The normalized \(\ell_1\) distance from \(I\bar I\) to \(C\bar C\) on this rational prime is therefore at least \(4a_d\log p_d/d\). Conjugation preserves distance and multiplication adds valuation vectors, so this cost is at most twice the distance from \(I\) to \(C\) there. Taking \(C=R\) attains the lower bound at every \(p_d\). In particular
\[
                \min_{c,A}\ n^{-1}\log{\cal D}(cAR)
                     =2\sum_d a_d\log p_d/d=\Theta(\log n)
\]
over all polarized lines. The final equality uses \(p_d=\operatorname{poly}(n)\) and \(d\ge\sqrt n\), so the summands have uniform positive lower and upper bounds. This verifies a family acquired by (4) even when the best global distance exceeds every fixed normalized cutoff. Rationally rescaling the Gram to clear denominators preserves the polarity condition and every ideal distance.
