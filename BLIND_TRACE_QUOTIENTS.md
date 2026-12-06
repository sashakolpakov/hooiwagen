# Recovering short quotients from an unnamed rotation-energy certificate

At a rank-one conductor edge, a successful collection of rank-\(s\) projected-cost tests implies a short quotient of any known incumbent. If the certificate holds through the squared energy of the incumbent \(g\), every capped word has the form \(g z/c\), where \(z,c\) are integral cyclotomic polynomials of combined squared coefficient norm at most \(576s^3\). Enumerating these polynomials gives a deterministic input-only list containing every capped word. This holds for arbitrary projected metrics, coefficients and any finite number of tests. A separate trace bound limits this certificate on dense native primes. [Projected-cost construction](ROTATION_TRACE_ENERGY.md)

## Normalization and effective trits

Use squared norm \(q\) on a lattice \(L\) and the inverse metric on its integral dual \(L^*\). Write \(F\) for the current scalar field, \(m=[F:\mathbb Q]\), \(\eta\) for its scalar root of order \(R=2m\), \(D=am\) for the physical dimension, and \(k\) for the chosen residue field above 3. The tests use \(\mathbb F_9\subset k\). For the rank-one conductor edge, \(L_{\mathbb Q}\) is one-dimensional over \(K=\mathbb Q(X)\), with \(X^n=-1,\ n=2m,\ X^2=\eta\), and \(X\) preserves both the lattice and its metric.

For provider \(i\), let \(T_i\) be a list of ternary traces of \(k\)-linear covectors at this place, \(L_{0,i}=\ker T_i\) in \(L\), and \(H_i\) a rational map of rank at most \(s\). The image uses a positive definite metric \(Q_i\). Put
\[
 \Gamma_i=H_iL,\qquad \Gamma_{0,i}=H_iL_{0,i},\qquad
 E_i(v)=\sum_{j=0}^{R-1} Q_i(H_i\eta^jv).
\]
A rational projection has a lattice image in its span. The table prices the shortest element in each attained image coset, in squared norm. Since \(3L\subset L_{0,i}\), the group \(\Delta_i=\Gamma_i/\Gamma_{0,i}\) is killed by 3 and has \(\mathbb F_3\)-dimension at most \(s\). The map \(T_i(x)\mapsto H_i x\bmod\Gamma_{0,i}\) on attainable trits gives effective trace masks in a basis of \(\Delta_i\).

Let \(W_i\) be the generic basis floor of the projected-cost construction. It equals the floor after passing to the effective masks. Indeed extend the ternary projection linearly over \(\mathbb F_9\) on columns. It sends the generic code onto the new generic code, by the annihilator description of the field covectors. Each column costs exactly its image price. A cheapest image basis lifts to independent columns, and kernel columns of price zero complete a basis. Conversely, a projected spanning list contains a basis and costs are nonnegative. At most \(s\) nonzero-cost basis columns are needed. Assume an aggregate finite positive floor
\[
 W=\sum_i\alpha_iW_i>0,\qquad
 \sum_i\alpha_i E_i(v)\le Wq(v)/B\quad\text{for every real }v,\qquad \alpha_i\ge0. \tag{1}
\]
Discard providers with zero floor or weight. A strict generic energy exclusion implies (1). An exclusion solely by the number of columns does not supply this metric comparison.

## Distances in a finite lattice quotient

For full lattices \(\Gamma_0\subset\Gamma\) of dimension \(s'\le s\) and index \(I>1\), define
\[
 R_0=\max_{z\in\Gamma}\operatorname{dist}(z,\Gamma_0),\qquad
 \delta=\min_{d\in\Gamma_0^*\setminus\Gamma^*}\|d\|.
\]
Then
\[
 R_0\delta\le(2/\pi)\log(4I\,2^{s'/2}). \tag{2}
\]
Use natural logarithms. Write \(\rho_\sigma(x)=\exp(-\pi\|x\|^2/\sigma^2)\) and sum this function on sets. A translated lattice Gaussian has mass at most the centered mass by Poisson summation. The same identity gives \(\rho_{\sqrt2\sigma}(\Gamma)\le 2^{s'/2}\rho_\sigma(\Gamma)\). Thus each nontrivial coset of \(\Gamma^*\) in \(\Gamma_0^*\) at reciprocal width \(1/\sigma\) weighs at most
\[
 2^{s'/2}e^{-\pi\sigma^2\delta^2/2}\rho_{1/\sigma}(\Gamma^*).
\]
This follows by bounding half the exponent using \(\delta\) and summing the other half at wider width. Put \(\sigma\delta=r/\sigma=\sqrt{(2/\pi)\log(4I2^{s'/2})}\). In the Poisson formula for any primal coset, the trivial dual coset contributes \(\rho_\sigma(\Gamma)/I\), while the sum of all the other absolute contributions is at most one quarter of this. The entire primal mass outside radius \(r\) is at most \(\rho_\sigma(\Gamma)/(4I)\) by the same half-exponent estimate. Every primal coset contains a point in that ball, proving (2).

Apply (2) to each provider. Write \(s_i=\operatorname{rank}H_i\). Since \(I_i\le3^{s_i}\), one has \(R_i\delta_i\le2s_i\), with \(R_i\) the covering quantity in (2). Each effective generic basis column pays at most \(8R_i^2\). For a shortest detecting \(d_i\in\Gamma_{0,i}^*\setminus\Gamma_i^*\) this gives
\[
 W_i\delta_i^2\le32s_i^3,\qquad
 \ell_i=3H_i^*d_i\in L^*,\qquad
 \ell_i(w)^2\le9\delta_i^2Q_i(H_iw). \tag{3}
\]
The adjoint denotes pullback of a functional, using \(Q_i\) to identify \(d_i\) with its functional. The reduction of \(\ell_i\) modulo 3 is a nonzero effective trace mask. It vanishes modulo 3 on \(L_{0,i}\), and \(d_i\notin\Gamma_i^*\) makes it nonzero modulo 3 somewhere on \(L\).

## A rank-one conductor edge

Fix a nonzero \(g\in L\), a target \(x\in L\) with \(0<q(x)\le B\), and \(A=q(g)/B\). Average over providers with probabilities \(\alpha_iW_i/W\). By (1) and the upper scalar isometry, the expected value of
\[
 [E_i(x)+E_i(Xx)+E_i(g)+E_i(Xg)]/W_i
\]
is at most \(2(1+A)\). Select a provider meeting this inequality for the proof. Its pullback \(\ell=\ell_i\) is integral and nonzero. For \(w\in L\) define
\[
 C_\ell(w)=\sum_{j=0}^{n-1}\ell(X^{-j}w)X^j\in\mathbb Z[X]/(X^n+1).
\]
Extending rationally, \(C_\ell(Xw)=XC_\ell(w)\) by the signed wrap at \(j=0\). This is a nonzero \(K\)-linear map from the one-dimensional \(K\)-space \(L_{\mathbb Q}\) to \(K\), hence an isomorphism. The lower signed rotations of \(w\) and \(Xw\) together give all \(2n\) upper rotations. Squaring their readings counts each coefficient of \(C_\ell(w)\) twice. Summing (3) on the two full orbits gives
\[
 \|C_\ell(x)\|_{\rm coeff}^2+\|C_\ell(g)\|_{\rm coeff}^2
 \le9(1+A)W_i\delta_i^2\le288(1+A)s^3. \tag{4}
\]
Consequently \(x=g C_\ell(x)/C_\ell(g)\). The provider and the covector can differ for each target.

Enumerate all integer polynomial pairs \(z,c\) satisfying the last coefficient bound, \(c\ne0\), and compute \((z/c)g\) using the original scalar action. Test original lattice membership, nonzero status and original energy. Division is exact rational linear algebra of polynomial bit cost per pair. With \(K_0=\lceil288(1+A)s^3\rceil\), each pair needs at most \(K_0\) signed unit increments, giving cost \((4n+1)^{O(K_0+1)}\) times polynomial arithmetic. Taking \(B=q(g)\) gives \(K_0=576s^3\). Any nonzero input basis vector is an admissible incumbent. No minimum energy, provider, or robustness margin is supplied to the enumeration. Under (1) it returns the global minimum when \(B\ge\mu(L)\). Verification of returned words alone gives upper bounds when (1) is unknown. Polylogarithmic \(s\) and \(A\) give quasipolynomial work. The quotient search is a case of [anchored sparse division](SCATTERED_RESIDUE_RELATIONS.md); (1) supplies its support and coefficient budget here.

## Arbitrary fixed rank

An extra symmetry condition gives the same direct recovery at any fixed rank \(a\). Suppose supplied \(F\)-linear lattice isometries and their inverses act irreducibly over \(F\) on \(L_{\mathbb Q}\). Generate a basis of their group algebra image by closing the identity under multiplication by the generators, retaining independent words. At most \(a^2\) independent words \(U_j\) are needed, and a word basis of length at most \(a^2\) suffices. Every nonzero vector is cyclic for this algebra by irreducibility, and the dual action is irreducible as well. Consequently the \(U_jg\) contain an \(F\)-basis and for every nonzero \(F\)-valued functional \(\phi\), some \(a\) of the \(\phi U_j\) are independent.

Apply (1) to all \(U_jg,U_jx\), then choose one provider by averaging. For its detecting \(\ell_i\), the summed squared integer readings on these scalar orbits are \(O(a^2(1+A)s^3)\). Enumerate the sparse arrays. Readings on the known \(U_jg\) recover the rational covector because their orbits span the physical space. For each integral nonzero candidate \(\ell\), form the \(F\)-linear functional \(\phi(w)=\sum_{j<m}\ell(\eta^{-j}w)\eta^j\). Choose independent \(\phi U_j\); the enumerated target readings give their values and determine \(x\) by an \(F\)-linear solve. Check the original lattice and energy. At fixed \(a\) the bound has the same quasipolynomial regime as (4).

There is a separate blind hyperplane list for general rank with a relative margin. Suppose \(F\)-independent known vectors \(v_1,\ldots,v_a\in L\) span \(L_{\mathbb Q}\) over \(F\), with \(\sum_j q(v_j)\le A'B\), and the right side of (1) may be multiplied by \(1-\eta_0\) for \(0<\eta_0<1\). Put \(\epsilon=\eta_0/8\). Discard in the proof providers with \(\sum_jE_i(v_j)/W_i>A'/\epsilon\); their combined weight \(\sum\alpha_iW_i\) is at most \(\epsilon W\). Normalize each remaining metric to \(W_i=1\), absorbing its original floor into its weight. In \(\Gamma_{0,i}^*/\Gamma_i^*\) retain the span of all characters admitting a representative of norm at most \(D_1=2s\sqrt{8s}/\epsilon\), excluding the trivial character from the generating list. Let \(\Gamma_1\) be their common annihilator in \(\Gamma_i\).

If \(\Gamma_1/\Gamma_{0,i}\) is nontrivial, every character detecting it has norm greater than \(D_1\). By (2), the maximum correction in \(\Gamma_1\) to reach an assigned \(\Gamma_{0,i}\)-coset has norm at most \(2s/D_1\). For the trivial quotient the correction is zero. Thus the square root of a full bin cost exceeds the square root of its retained-bin cost by at most \(2s/D_1\). Lift a cheapest retained-code basis and complete it by columns of zero retained cost. There are at most \(8s\) readings in the effective basis. The Euclidean triangle inequality on their square roots yields \(1\le\sqrt{W_{i,\rm retained}}+\epsilon\). In original units the surviving retained generic floors sum to at least \((1-\epsilon)^3 W>(1-\eta_0)W\). A capped word outside the exceptional hyperplanes of all these providers would pay these floors under the original metrics, contradicting the margin.

Each short representative used to generate a retained character has pullback \(\ell=3H_i^*d\) with total squared integer readings on the frame orbits at most \(9D_1^2A'/\epsilon\). Enumerate these integer arrays, solve for \(\ell\), and check integrality and local trace observability. Try all subsets of at most \(s\) recovered covectors and every \(\mathbb F_9\)-combination, omitting combinations giving the zero field covector. The search includes bases from the short generating lists and therefore acquires a covering list of proper hyperplanes. Its cost is quasipolynomial when \(s,A',1/\eta_0\) are polylogarithmic, independent of the number or height of the hidden providers. The original tower prices the named children.

For a single hidden provider the canonical filtration gives a different test without a short frame. Normalize \(W_i=1\). Every short character used above has pullback of dual norm at most \(3D_1/\sqrt B\). In the observable module \(M\subseteq L^*\) of covectors reducing to a trace at the chosen place, take the dual-metric filtration prefix through this threshold. It contains every such pullback by the normalized-determinant cutoff. If its \(F\)-rank is zero, the robust provider cannot exist. If its \(F\)-rank is one, all retained field covectors are proportional: their module lies on one saturated \(F\)-line in \(M\), and its image in \(M/3L^*\) has dimension at most one over \(k\). This quotient is the local fiber, since \(M\) is the appropriate principal ternary factor times \(L^*\). A local primitive generator yields a single known hyperplane covering all capped words. A larger prefix can leave several independent directions. [Canonical filtration and local module conventions](PROJECTIVE_WINDOW_DESCENT.md)

## A native bound on projected-cost exclusion

Let \(\lambda_*=\lambda_1(L^*)\) in the original dual metric, and \(T_i=\operatorname{tr}_G(H_i^{\mathsf T}Q_iH_i)\). From (3), \(\lambda_*^2\le9\delta_i^2T_i\), since the largest eigenvalue of a positive semidefinite form is at most its trace. Therefore \(W_i\le288s^3T_i/\lambda_*^2\). The \(G\)-trace of the quadratic form \(E_i\) equals \(R T_i\) by scalar invariance. Taking traces in (1) yields the necessary condition
\[
                     B\lambda_*^2\le288s^3D/R. \tag{5}
\]
It applies to any number of weighted providers of rank at most \(s\), including different masks and physical maps.

At the native coefficient ideal \(P=(p,X-\omega)\), \(D=R=n\) for the first half-degree edge. Its coefficient dual is \(\bar P^{-1}\); hence each nonzero dual word has absolute field norm at least \(1/p\). The embedding arithmetic-geometric mean gives \(\lambda_*^2\ge p^{-2/n}\). On the hard interval \(p\asymp2^{n/4}\) this is bounded below by a positive constant. At inputs with \(\mu(P)=\Omega(n)\), (5) requires \(s=\Omega(n^{1/3})\). The linear-minimum condition holds for almost every split prime in that interval by the norm count. This limits the generic rotation-energy comparison (1). Other initial-state constructions and conditional prices have their own resource bounds. [Native minimum estimate](PROFILE_REALIZABILITY.md)
