# Acquiring a quadratic exterior cut from the original Gram

Let \(K=\mathbf Q(\zeta_{2n})\) have dyadic degree \(n\ge4\), \(R=O_K\), and let a fractional ideal \(I\) have squared norm \(q(x)=\operatorname{av}_K(\alpha x\bar x)\) for totally positive \(\alpha\). Fix the standard half \(E=\mathbf Q(\zeta^2)\), \(e=n/2\), \(\tau\zeta=-\zeta\), and \(Jx=\zeta x\). A nonscalar integral \(E\)-linear operator \(T\) passes the global area test if
\[
              A_T(v)=\frac1n\sum_{j=0}^{n-1}\|J^jv\wedge TJ^jv\|^2
                         < 3q(v)^2/4\qquad (0\ne v\in I\otimes\mathbf R).
\]

On **every** input a bounded-error quantum algorithm acquires a polynomial-size bank of physical \(E\)-lines in \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\) bit time. If any such \(T\) exists, a rotation of every shortest word lies in the bank. No operator or minimum is supplied. Searching the generated operators also decides, with the stated success probability, whether any nonscalar operator passes the strict global area test itself. If the polarized ideal \(P=\alpha I\bar I\) is \(\tau\)-invariant, an alternative deterministic polynomial-time test finds a necessary semilinear isometry and directly reduces the physical minimum to at most two half-degree SVPs. The invariant case includes all canonical unitary ideals. [Area and eigensection theorem](EXTERIOR_AREA_AND_INTEGRAL_EIGENSECTIONS.md) · [Rank-one coefficient recovery](RECOVERING_TRACE_MAPS_FROM_THE_IDENTITY_COEFFICIENT.md)

## The two coefficients

For a shortest \(w\), independent \(J^jw,TJ^jw\) have squared area at least \(3q(w)^2/4\) by the planar Hermite bound. Thus some rotation is an eigenvector with integer eigenvalue \(a\). The nonscalar hypothesis implies \(U=T-aI\) has \(E\)-rank one and ordinary rank \(e\). Scalar translation leaves the exterior map \(v^2\mapsto v\wedge Tv\) unchanged, as well as its sufficient symmetric-square test. The spherical second and fourth moment computation in the area theorem gives, with \(t=\operatorname{tr}T/n\),
\[
 \|T-tI\|_{\rm HS}^2<3(n+2)/4,\qquad
 \|T-tI\|_{\rm HS}^2=\|U\|_{\rm HS}^2-|\operatorname{tr}U|^2/n
                    \ge \tfrac12\|U\|_{\rm HS}^2 .
\]
The last inequality follows from \(|\operatorname{tr}U|\le\sqrt{e}\|U\|_{\rm HS}\).

Write \(2U(x)=zx+b\,\tau x\). Both coefficients are nonzero by the rank-one trace representation. Adding and subtracting \(U(x),\zeta^{-1}U(\zeta x)\) shows \(z\in R,\ b\in\mathfrak J=I/\tau I\). Put \(\gamma=\alpha/\tau\alpha,\ p=\gamma b\bar b\). Orthogonality of the diagonal and off-diagonal matrices on the embeddings gives
\[
      q_0(z)+\operatorname{av}_K p=2\|U\|_{\rm HS}^2/e<6(1+2/n)\le9 .
\]
Here \(q_0(z)=\operatorname{av}_K(z\bar z)\) is the integer coefficient sum of squares. Enumerate all such \(z\) by choosing at most nine nonzero coordinates of size at most three.

In the real physical space choose \(v\) supported on a single conjugate pair of complex embeddings. The involution \(\tau\) sends that pair to another pair since \(\tau\notin\{1,\mathrm{bar}\}\). For each rotation \(J^jv\), the cross output \(b\tau(J^jv)/2\) is orthogonal to the source plane and the entire diagonal output. Its squared norm divided by \(q(v)\) is \(\iota(p)/4\), where \(\iota\) is the destination embedding. The quotient is independent of \(j\). Hence
\[
                            0<\iota(p)<3\quad\text{for all }\iota.        \tag{1}
\]

## The affine completion and its list size

For each \(z\), constrain the unknown \(d=b/2\) by integrality of \(x\mapsto zx/2+d\tau x\) on an input basis of \(I\). Rational linear algebra and integer normal forms give either the empty set or an affine coset \(d_0+\mathfrak J\): the difference of two legal coefficients is exactly a multiplier carrying \(\tau I\) into \(I\). The normalized scale of \((\mathfrak J,q_\gamma)\) is one since \(N\mathfrak J=\operatorname{GM}(\gamma)=1\). By (1), every sought \(d\) satisfies \(q_\gamma(d)<3/4\). List the closed affine ball at this radius using the shifted unary list algorithm. All calls include empty cosets and failed candidates. For each returned coefficient verify the original integrality and rank-one conditions and return the physical kernel line. The bank includes \(T-aI\) for each eigenvalue needed by a winner. Testing the actual symmetric-square criterion on the candidate operators is sufficient for the stated decision. [Shifted unary ball listing](MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md)

The number of outputs per affine ball is bounded by an absolute constant. A normalized unary ideal lattice is semistable as an ordinary lattice: a proper first destabilizing space would be a rational invariant subspace of the irreducible root action. Every rank-\(s\) sublattice therefore has covolume at least one. If \(s+1\) affinely independent points lie in the ball of squared radius \(R_*=3/4\), their \(s\) differences generate such a sublattice. The squared determinant of the difference columns equals \(s+1\) times the product of the nonzero eigenvalues of the scatter matrix about the centroid. The sum of those eigenvalues is at most \((s+1)R_*\), by the minimizing property of the centroid. Thus
\[
                         1\le(s+1)((s+1)R_*/s)^s .
\]
At \(s=24\) the right side is below one, excluding 25 affinely independent points. In an affine span of dimension at most 23, ordinary disjoint half-minimum balls give at most \((1+\sqrt3)^{23}\) points, because the ambient squared minimum is at least one.

A tower with one retained winning route down standard halves admits a strict quasipolynomial search if every cut on that route has the above area witness and the terminal degree is bounded. At a degree \(s\) node the bank has \(s^{O(1)}\) lines. Over the standard halves the product of these sizes is \(2^{O(\log^2(2n))}\), which also pays for each node's strict quasipolynomial acquisition. Use the actual saturated line intersections, including failed branches. For bit control fix a public original squared incumbent \(B\) and carry each line in the original field. A viable degree \(s\) line contains \(s\) independent rotations of a word of grade \(\le B\); compare the original-coordinate covolume of its saturated section against the corresponding determinant bound. One may use the Euclidean coordinate bound \(\|w\|_2\le\sqrt{B/\lambda_{\min}(G)}\) for every rotated word in the original lattice basis. The logarithm of a rational lower bound for \(\lambda_{\min}(G)\) has polynomial size in the original input. A reduced basis of a retained integral section has polynomial bit height by its determinant bound. Recompute the scalar chart, ideal and restricted Gram from that basis and the original mark. In this way repeated restriction has polynomial original bit height, including on false trials. Minimization and root rotations take place in the original metric. If all capped words or all ties are wanted, require coverage for each of them at every required cut; the area argument gives the tied minima of each passing node. A qualifying route for one winner suffices for one original minimum. Coverage everywhere can also be certified recursively using the stronger sufficient test.

## Deciding the pure area test

For a written \(U\) the full test in this standard quadratic extension has a deterministic polynomial-bit decision. Put \(U_j=J^{-j}UJ^j\), \(j=0,1\). The operators are periodic with period two because \(J^2\) acts by a scalar in \(E\). The real physical space decomposes orthogonally over the complex-conjugate embedding pairs of \(E\) into blocks of complex dimension two. For a real unit vector in the whole space form the two real correlations \(\langle v,U_jv\rangle\) and the mean squared output length \(\sum_{j=0}^1 q(U_jv)/2\). This three-dimensional tuple is a convex combination of the corresponding tuples for its occupied single blocks, with weights equal to their squared masses. Its last coordinate minus the mean of the squares of the first two is exactly \(A_U(v)\).

If the test fails, Carathéodory's theorem reduces this particular combination to at most four of its original blocks. Each keeps its original direction with the new squared mass; distinct blocks are orthogonal, so the new tuple is attained by a real vector. Enumerate all subsets of at most four blocks. For each, test existence of a unit vector with area at least \(3/4\) by fixed-dimensional real algebraic feasibility (at most sixteen real variables, degree at most four). Use the original complex coordinates and weights; their real and imaginary coefficients lie in the common real cyclotomic field and have polynomial bit height, including under any embedding used here. This gives polynomial bit complexity in \(n,\beta\). It also works at a specified rational non-strict bound with the corresponding strict failure inequality. Scalar shifts preserve the test, so checking all acquired \(U\) decides existence; a verified passing \(U\) supplies its integer eigensections as a certified physical cover. [Quartic generalization and exact testing](QUARTIC_EXTERIOR_MAPS_FROM_AFFINE_TAP_LISTS.md)

## A second way to acquire the positive profile

Even when the content is noninvariant, \(p\) belongs to the fractional \(R\)-ideal \(\nu=P/\tau P\), of absolute norm one. To acquire every element of \(\nu\) whose conjugates are real and in \([0,3]\), set \(k=24\) and take the coefficient module \(M=\bigoplus_{i=0}^k\nu^{-i}X^i\). For its archimedean metric use the rational monic polynomials
\[
 C_0=1,\qquad C_i(X)=2(3/4)^i T_i(2X/3-1)\quad(i>0)
\]
with \(T_i\) the Chebyshev polynomial. At each embedding give the coefficients in this basis squared weights \((k+1)s_i^2\), where \(s_0=1\), \(s_i=2(3/4)^i\). Evaluation at any sought \(p\) maps \(M\) into \(R\). It contracts every archimedean norm by Cauchy–Schwarz and the bound \(|C_i|\le s_i\). The basis change is monic triangular. In the normalized coefficient metric of \(K\), \(g(R)=1\) and all finite monomial ideals have norm one, so
\[
        g(M)=(k+1)4^{k/(k+1)}(3/4)^k<1 .
\]
A nonzero evaluation on the first canonical semistable term would have a nonzero ideal image in \(R\) of squared scale at least one. Its quotient metric and semistability give scale at most \(g(M)\), a contradiction. Consequently one nonzero polynomial from the term vanishes on every target simultaneously. Factor over \(K\), retaining its at most 24 field roots and checking the interval and ideal. A nonzero constant gives an empty list on a successful filtration call. This computation has fixed module rank, rational Gram of polynomial bit height and strict quantum quasipolynomial cost. The same argument works for any fixed rational interval of length less than four, with a corresponding fixed degree. For each \(p\) satisfying (1), the prescribed-norm problem on \(\mathfrak J\) at \(p/\gamma\) has normalized cofactor norm \(\operatorname{GM}_K p<3\). Thus the named-norm solver provides an independent completion. [Canonical evaluation lemma](../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration) · [Completion at a prescribed norm](PRESCRIBED_NORMS_FROM_CONJUGATE_QUOTIENT_BOXES.md)

## Deterministic recognition on invariant content

If \(P=\tau P\), then \(\nu=R\). In this dyadic field (1) implies \(p=1\) or \(2\). A short integer polynomial also gives room at the endpoint. Put
\[
       F(X)=X(X-1)(X-2)(X-3)
            =\big((X-\tfrac32)^2-\tfrac54\big)^2-1 .
\]
On \([0,31/10]\) one has \(-1\le F(X)<1\), and \(F(X)=-1\) only when \(X^2-3X+1=0\). If a totally positive algebraic integer \(p\) has every conjugate in this interval and \(F(p)\ne0\), the nonzero integer norm of \(F(p)\) forces absolute value one at every embedding, hence \(F(p)=-1\). This would put \(\sqrt5\) in \(K\), impossible because the tower ramifies only at two. Therefore \(p\in\{1,2,3\}\), with three excluded by (1).

Even a relaxed bound \(A_T(v)\le(31/40)q(v)^2\) forces the same two values on this invariant-content source in degrees \(n\ge8\), if the nonscalar operator has an integer eigenvalue. The character plane gives \(p\le31/10\) everywhere. The centered spherical bound gives \(q_0(z-z_0)+\operatorname{av}p\le(31/10)(1+2/n)<4\), with \(z_0\) the integral constant coefficient. At \(p=3\) this forces \(z=z_0\). Then \(|Nz|^{2/n}=z_0^2=3\), impossible. The relaxed test alone does not force a shortest word into an eigensection; the original planar coverage step uses the strict \(3/4\) threshold.

Write \(D=(b)/\mathfrak J\). For \(p=1\) its norm equation \(D\bar D=(p)\) forces \(D=R\); for \(p=2\) it forces \(D=(1+i)\) since there is just one dyadic prime. Hence on a passing input there is a generator \(u\) of \(\mathfrak J\) with \(u\bar u=\tau\alpha/\alpha\), namely \(b\) or \(b/(1+i)\). Check for this generator by the deterministic polynomial prescribed-generator algorithm. If it exists, all trial \(b\) are \(u\) or \((1+i)u\) times the \(2n\) roots of unity. Together with the blockwise area test this proves deterministic polynomial bank construction and exact decision for existence. In particular the condition forces the ideal class of \(I\) to be fixed by \(\tau\). [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373#page=2)

This generator already gives a physical descent on any input passing its test. The element \(u\tau u\) is a unit in \(E\) and all its conjugates have modulus one. Rotate \(u\) to make \(u\tau u=1\): the root norms from \(K\) generate all roots of \(E\), since \(\zeta\tau\zeta=-\zeta^2\) has order \(n\) for dyadic \(n\ge4\). Solve \(u=c/\tau c\) by rational linear algebra. Now \(I/c\) is \(\tau\)-stable and \(\alpha c\bar c\) belongs to \(E\). All odd valuations of \(I/c\) extend from \(E\); only the dyadic valuation can be odd. Thus \(I=c\pi^\epsilon J_E R\), with \(\pi=1-\zeta,\ \epsilon\in\{0,1\}\) and a computable fractional ideal \(J_E\). Try the two exponents, contract \(I/(c\pi^\epsilon)\) to \(E\) by HNF, and test its extension for equality. This familiar ramified ideal descent is here forced by an unknown passing area operator. [Blind tower recovery](RECOVERING_HIDDEN_TOWERS_FROM_IDEAL_BOUNDS.md)

The two packets of \(J_E R=J_E\oplus\zeta J_E\) are orthogonal and have the same squared norm for weight \(\alpha c\bar c\). For \(\epsilon=0\) the parent minimum is \(\mu(J_E)\). For \(\epsilon=1\), membership of \(y+\zeta y'\) in \(\pi J_E R\) is equality of the two classes in \(J_E/\pi_EJ_E\), where \(\pi_E=1-\zeta^2\). This follows by reduction at two and has index two globally. Therefore the minimum is
\[
                \min\{\mu(\pi_E J_E),\,2\mu(J_E)\}.
\]
A pure shortest word in the first ideal or a pair of equal shortest packet words attains the respective grade. To list ties use all minimizing pure words and all pairs of shortest packet words of matching class at the winning grade. Return them in the original chart, including the scalar \(c\). The two actual half-field calls are still charged. An exact PARI/GP comparison at \(n=4,8,16\), with \(c=2+\zeta\) and base weight \(5+\zeta^2+\zeta^{-2}\), gave untwisted minimum five throughout and twisted minima \(10,8,8\), respectively. [Reproducible packet and coefficient checks](../../../code/research-audits/dyadic-single-row/check_trace_map_identity_profiles.gp)

## A necessary ideal class on arbitrary input weights

In degree \(n\ge16\), a passing map forces the underlying ideal to be a scalar extension from \(E\) up to a dyadic factor even if \(P\) is noninvariant. Write \(z_0\) for the constant coefficient of \(z\), and \(k=q_0(z-z_0)\). The trace of the off-diagonal semilinear map is zero. Applying the centered spherical bound before the rank estimate and using orthogonality of coefficients gives
\[
                 k+\operatorname{av}_K p<3+6/n.
\]
Rank one gives \(b\,\tau b=z\,\tau z\); hence \(p\,\tau p=|z\,\tau z|^2\) as field elements, with \(|s|^2=s\bar s\). The geometric mean of \(p\) equals \(t=|N_Kz|^{2/n}\ge1\). Thus \(k\le2\).
If \(k=2\), \(|N_Kz|<(1+6/n)^{n/2}<\exp(3)<21\). Every odd prime ideal in \(R\) has norm at least \(2n+1\), so none divides \(z\). If \(k=0\), \(t=z_0^2<3+6/n\), whence \(z=\pm1\). If \(k=1\), then \(z=z_0\pm\zeta^j\) with \(0<j<n\), and \(q_0(z)<6+12/n\) gives \(|z_0|\le2\). Equality is impossible by (1), which requires \(|\iota(z\tau z)|<3\) everywhere. At odd \(j\) the product would be \(4-\zeta^{2j}\) with a conjugate of modulus greater than three. At even \(j\) it would be \((z_0\pm\zeta^j)^2\), again with a conjugate of modulus greater than three, including at order four. The remaining possibilities are signed monomials and signed sums of two roots, whose nonzero norms are powers of two.

Consequently \((z)\) is supported at the unique dyadic prime. In the orbit-minimum ideal construction from the trace profiles, \(U_0\) is obtained by taking the minimum of the valuations of \((d_*)I\) over each \(H=\{1,\tau\}\) orbit, where \(U(x)=c_*\operatorname{Tr}_{K/E}(d_*x)\). The quotient \((d_*)I/U_0\) is integral, divides \((z)\), and is trivial at each singleton orbit. Hence this quotient is the unit ideal. The underlying ideal class extends from \(E\), since the possible extra ramified dyadic factor is principal. This necessary condition holds for every choice of the original positive metric. The metric itself need not descend in the noninvariant case. No hypothesis forcing this class condition on all unary sources is available. [Orbit-minimum proof](POLARIZED_IDEAL_INTERVALS_FROM_TRACE_PROFILES.md#the-ideal-interval)
