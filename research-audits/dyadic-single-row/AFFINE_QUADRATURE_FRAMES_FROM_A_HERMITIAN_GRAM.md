# Positive evaluation frames from a Hermitian Gram

Alexander Kolpakov · 9 December 2026

A positive Hermitian Gram of field rank \(k\ge2\) gives a physical Reed–Solomon frame on **any prescribed \(N\ge2k-1\) distinct rational sites**. The construction computes the coordinate change, positive unary metrics, and exact image lattices of all the readings. If the sites are free, it can distribute each diagonal weight within a factor \(1.1\) of equal shares at every embedding. These are deterministic polynomial-bit operations for a varying written number field. The cost of acquiring the child lists and their agreement at the source minimum enters separately. [Recognition and decoding of physical Reed–Solomon readings](RECOGNIZING_PHYSICAL_REED_SOLOMON_READINGS.md)

## From the written Gram to polynomial evaluation

Let \(E\) be totally real with its identity involution, or CM with its complex conjugation. Write \(e=[E:\mathbf Q]\) and \(\operatorname{av}=\operatorname{Tr}_{E/\mathbf Q}/e\). Take a full \(O_E\)-lattice \(M\subset E^k\) with a written additive basis. Its grade is the normalized trace of a Hermitian form positive definite at every embedding. This includes every rational positive Gram at \(E=\mathbf Q\). Restricting a dyadic cyclotomic Hermitian lattice to any such subfield gives the required form by normalized relative trace.

One may start directly with a rational bilinear Gram \(B\) and a written field action. Check \(B(av,w)=B(v,\bar a w)\) on rational bases. A field basis of the source is found by adding vectors whose \(E\)-spans increase the ordinary rank. In this chart the trace pairing recovers each Hermitian entry from \(\operatorname{av}(a h(v,w))=B(v,aw)\). Positive definiteness of the ordinary real Gram implies positivity on every archimedean summand. Exact Hermitian elimination now gives an invertible \(E\)-linear coordinate map \(x\mapsto (x_1,\ldots,x_k)\) and totally positive \(\alpha_i\in E\) with \(\bar\alpha_i=\alpha_i\) such that
\[
                     q(x)=\operatorname{av}\sum_{i=1}^k\alpha_i x_i\bar x_i .
\]
Fix distinct finite anchors \(t_1,\ldots,t_k\) in the real part of \(E\). There is a unique \(F_x\in E[T]_{<k}\) with \(F_x(t_i)=x_i\). This is an invertible coordinate change given by the usual Lagrange basis.

## Prescribed sites and positive weights

Sort the \(N\) offered rational sites. Use the sites in positions \(1,3,\ldots,2k-1\) as anchors \(t_1<\cdots<t_k\). Each open interval \((t_i,t_{i+1})\) and the region to the right of \(t_k\) contain a nonanchor. Given any particular nonanchor, complete it, using only other offered sites, to an interleaved group
\[
               t_1<s_1<t_2<s_2<\cdots<t_k<s_k .
\]
Take at most \(N-k\) groups to cover every nonanchor. Different groups may share sites.

On the \(2k\) sites \(\Xi\) in one group put
\[
                  b_\xi=\frac{1}{\prod_{\eta\in\Xi,\ \eta\ne\xi}(\xi-\eta)} .
\]
Taking the leading coefficient in Lagrange interpolation shows \(\sum_{\xi\in\Xi}b_\xi P(\xi)=0\) for every polynomial of degree at most \(2k-2\). The signs on the sorted sites alternate, negative on each anchor and positive on each new site. Apply this identity to \(P=F_x\overline{F_x}\), where conjugation acts on coefficients. At real sites it evaluates to \(F_x(\xi)\overline{F_x(\xi)}\). [Berrut and Trefethen, *Barycentric Lagrange Interpolation*](https://doi.org/10.1137/S0036144502417715)

Add a positive rational multiple of each resulting zero identity to the original diagonal identity. The multiplier may be the same \(\epsilon\) for every group. For rational sites put \(C_i=\sum_{\Xi}|b_{t_i}|\). Given rational \(0<a_i\le\min_\sigma\sigma(\alpha_i)\), the choice \(\epsilon=\min_i a_i/[2(1+C_i)]\) retains at least half the old weight at every anchor and embedding. Every other site receives a positive weight. Thus, on the exact offered sites, we obtain totally positive coefficients \(\beta_z\) satisfying
\[
                 q(x)=\sum_z q_z(F_x(z)),\qquad
                 q_z(v)=\operatorname{av}(\beta_z v\bar v).             \tag{1}
\]
Any \(k\) evaluation rows are independent by the Vandermonde determinant. This construction also applies to sites in the real part of \(E\) if the displayed interleaving holds at every embedding. In choosing \(\epsilon\), bound \(C_i\) from above at every embedding. A finite set of rational projective sites containing infinity can first be moved to the affine line by an explicit rational fractional-linear map whose pole misses the set. Prescribing \(k\) sites alone uses the initial interpolation with all weights positive. The interleaving of the offered sites alone uses \(N\ge2k\). At \(k=1\) one nonzero scalar reading suffices. The construction chooses the source coordinate change. A problem prescribing the physical rows as well has the separate recognition test in the linked note.

At the endpoint \(N=2k-1\), sort the rational sites \(u_1<\cdots<u_N\) and insert a temporary anchor \(d=u_1-\eta\). Use \(d,u_2,u_4,\ldots,u_{2k-2}\) as the old sites and the odd-numbered offered sites as the new ones. Give the temporary anchor the first diagonal coefficient \(\alpha_1\). Add the zero identity with totally positive multiplier \(\alpha_1/|b_d|\). The temporary weight becomes exactly zero. To retain positivity at every other old site \(i\), let \(\Delta\) be the smallest offered gap and \(R=1+u_N-u_1\). For \(0<\eta\le1\), cancel the common factor \(|i-d|\) in the two barycentric denominators to get
\[
                         |b_i/b_d|\le \eta R^{2k-3}/\Delta^{2k-2} .
\]
Choose a positive rational \(\eta\) so that this upper bound times \(\max_\sigma\sigma(\alpha_1)\) is at most half the smallest old diagonal coefficient over all embeddings. All remaining weights are positive, and only the prescribed sites appear in (1). The bound uses polynomially many bits. This endpoint covers the smallest possible site count for a successful unweighted homogeneous decoder over \(\mathbf Q\), as shown below.

## Balanced weights when the sites are free

For any integer \(H\ge1\) one can choose \(k(H+1)\) sites with every weight above anchor \(i\) between \(0.9\alpha_i/(H+1)\) and \(1.1\alpha_i/(H+1)\) at every embedding. Take \(t_i=i\),
\[
             D_i=\prod_{j\ne i}(i-j)^2,\qquad d_i=(\alpha_iD_i)^{-1}.
\]
Choose \(H\) distinct positive rationals \(\delta_g\) with \(\max_{i,g,\sigma}\delta_g\sigma(d_i)\le r=1/[100k(H+1)]\). For example, with rational \(U\ge1\) bounding all conjugates of the \(d_i\), take \(\delta_g=gr/(HU)\) for \(1\le g\le H\). Add the sites \(s_{ig}=i+\delta_g d_i\). They are distinct and interleave at every embedding. They belong to the real part of \(E\), and are rational whenever all the diagonal weights are rational.

At a given embedding, the absolute barycentric denominator at \(t_i\) or \(s_{ig}\) equals \(\delta_g/\sigma(\alpha_i)\) times a product of at most \(2(k-1)\) factors in \([1-r,1+r]\). Indeed the close pair contributes \(\delta_g\sigma(d_i)\). Each other anchor pair contributes \((i-j)^2\) with relative perturbations of magnitude at most \(r\), since \(|i-j|\ge1\). The reciprocal product differs from one by at most \(1/[20(H+1)]\), by \((1-r)^{-2k}\le\exp(2kr/(1-r))\). Add each group's identity with multiplier \(\delta_g/(H+1)\). Each new coefficient has relative error at most \(1/[20(H+1)]\) from its claimed equal share. After subtracting \(H\) such contributions, the remaining anchor coefficient has relative error at most \(H/[20(H+1)]\). This proves the bounds in (1). The spacing of the reading's **image lattice** can still be small.

## Exact targets, affine shifts, and bit cost

For every site compute \(J_z=F_M(z)\) as the additive span of the evaluations of an ordinary basis of \(M\), by rational denominator clearing and integer HNF. This is the exact fractional \(O_E\)-ideal because the evaluation is \(E\)-linear, nonzero and surjective over the field. The construction works for nonfree source modules and nonprincipal targets. On a rational affine translate \(c+M\) the target is \(F_c(z)+J_z\). A rational center in the quadratic objective can be subtracted first, translating both the source and the targets. Prescribed nonzero row rescalings act on the target by the same factor and divide its metric coefficient by the squared absolute value of that factor.

All frame operations take \(\operatorname{poly}(N,k,e,\beta)\) bit time, including actual image computation. Here \(\beta\) includes the field arithmetic and involution, source action and Gram, and the given sites and affine centers. Trace-pairing and Gram elimination admit determinant formulas of size polynomial in \(e,k\). They therefore have polynomial bit height, including positive pivots. For an explicit totally positive \(a\), a Cauchy bound \(U_a\ge1\) on the roots of its multiplication characteristic polynomial bounds all conjugates. Then \(|N_{E/\mathbf Q}a|/U_a^{e-1}\) is a positive rational lower bound on all of them. This supplies the bounds in both constructions without real-number conditioning assumptions. The Vandermonde denominators and all products in (1) use \(O(k)\) factors per group. Adding all groups increases bit length by at most the sum of their heights. The exact target uses the given additive lattice basis without an ideal-class or unit computation. These estimates allow \(E\) to vary and have a fixed polynomial exponent on \(\beta\).

## Pricing agreement in the supplied frame

Fix finite symbol lists \(S_z\), including all elements of their actual (possibly shifted) target of local grade at most \(B_z\). Their acquisition is charged. One direct cost per target of ordinary rank \(e\) is \(s_z^e 2^{O(e)}\operatorname{poly}(\beta)\), with \(s_z\) the least positive integer strictly exceeding \(2\sqrt{B_z/\mu(J_z,q_z)}\). Compute the homogeneous minimum by ordinary exact SVP, then take one closest point in each translate modulo \(s_zJ_z\). No affordable pair can share a translate, by the strict separation. Large normalized child radii can make this price large. [Direct physical list price and Hasse decoding](RECOGNIZING_PHYSICAL_REED_SOLOMON_READINGS.md)

The same lists can be tested with **all positive scalar reweightings** of their fixed local metrics. Introduce rational \(\lambda_z>0\) and impose the linear Gram equations \(q=\sum_z\lambda_z q_z\circ F_{\bullet}(z)\). For a desired hit count \(t\), it suffices that the sum of the \(a=N-t+1\) smallest numbers \(\lambda_z B_z\) be at least the physical cap \(B\). This can be imposed by the rational linear inequalities
\[
                 a v-\sum_z b_z\ge B,\qquad
                 b_z\ge v-\lambda_z B_z,\quad b_z\ge0
\]
with \(v\) free. Maximizing the left side over \(v,b\) gives exactly that order-statistic sum. Positive \(\lambda_z\) ensure that any actual miss exceeds its charged threshold strictly. Taking \(t=\lfloor\sqrt{(k-1)\sum_z|S_z|}\rfloor+1\), when \(t\le N\), makes a passing test sufficient for physical Reed–Solomon list recovery.

There is an exact polynomial-size LP for the corresponding score test at fixed nonnegative integral symbol scores \(a_{z,v}\). Let \(W=\sum_{z,v}a_{z,v}^2\), \(S=\lfloor\sqrt{(k-1)W}\rfloor+1\). Build a layered graph of all relaxed choices with cumulative score \(<S\). At site \(z\), a named symbol \(v\) adds score \(a_{z,v}\) and cost \(\lambda_z q_z(v)\). One outside choice adds score zero and lower cost \(\lambda_z B_z\). Record one bit for whether any outside choice has been made, and keep only reachable states. Set a potential to zero at the start and impose \(d_{\rm next}\le d_{\rm previous}+\mathrm{cost}\) on every edge. Maximize a slack \(\delta\) subject to the Gram equations, \(\lambda_z\ge\delta\), and the following terminal bounds:

* for paths using only named symbols impose \(d_{\rm end}\ge B+\delta\);
* for paths with an outside choice impose \(d_{\rm end}\ge B\).

A positive optimum certifies every affordable word scores at least \(S\). Indeed every path upper-bounds the terminal potential. An actual outside choice contributes strictly more than its modeled cost. Conversely, for a fixed positive reweighting satisfying exactly these relaxed path inequalities, shortest-path distances are feasible potentials. Strict terminal inequalities and the finitely many positive weights then allow some \(\delta>0\). Thus the LP optimizes this certificate including ties and all scalar reweightings. The nonnegative Gram equations bound each \(\lambda_z\) by testing on any basis vector with nonzero reading. The graph has \(O(NS)\) states and \(O(S\sum_z(1+|S_z|))\) edges. The score size here is numerical, and the LP has polynomial rational bit cost in these parameters. After a positive test the physical Hasse decoder recovers the polynomials and checks the original lattice and grade. Independent physical evidence covering even one optimum can also suffice for minimum search. [Learned scores on coded affine readings](../../CODED_AFFINE_TOWER_READINGS.md)

## A sharp redundancy requirement for homogeneous lists

Write \(u=|\mu(E)|\) for the number of roots of unity in the coefficient field, and \(h=k-1\). Suppose each homogeneous child list is the complete centered Hermitian ball in its image ideal. A nonzero word vanishes at at most \(h\) sites. If it hits \(t\) lists, each of its nonzero hits contributes all \(u\) distinct unit multiples in addition to the ubiquitous zero. Hence \(L=\sum_z|S_z|\ge N+u(t-h)\) when \(t>h\). The strict unweighted condition \(t^2>hL\) already forces \(t>h\) since \(L\ge N\ge k\). Using \(N\ge t\) it implies
\[
                   (t-h)(t-u h)>0,\qquad t>u(k-1).
\]
For a standard dyadic field of degree \(e\) this requires more than \(2e(k-1)\) hits even to cover one nonzero minimum. It uses the symmetry of the complete homogeneous lists and the unweighted interpolation condition.

This integer threshold is attained. Take \(N=u h+1\) distinct integer sites, a standard dyadic \(E\), and the monic polynomial \(f\) of degree \(h\) vanishing at the first \(h\) sites. Use the full-rank module \(M=O_E f+D\,O_E[T]_{<k}\), with \(D>0\) divisible by every nonzero integer \(f(z)\) at the sites and \(D^2>N\). At a zero of \(f\), use the coefficient metric on the exact target \(D O_E\) with cap zero. At any other site, use the metric \(q_0(v/f(z))\) on the exact target \(f(z)O_E\), with cap one. Let the physical grade be the sum of these \(N\) local metrics. A word outside \(E f\) is nonzero on at least one of the first \(h\) readings and costs at least \(D^2\). On \(Ef\) the integral scalar multiples are exactly \(O_E f\), since \(f\) is monic and all polynomial coefficients of \(M\) are integral. The positive minimum is \(N-h\), attained precisely on the roots of unity times \(f\), and all these words hit all \(N\) sites. Each nonzero-site list contains exactly zero and the \(u=2e\) roots times \(f(z)\). Thus \(N^2-hL=(N-h)(N-u h)>0\). The field and the physical module in this example are explicit.

Every high-minimum selfdual input therefore admits the frame (1), as every positive Hermitian input does. Returning an exact minimum by interpolation still requires a priced supplier of sufficient *actual* symbol agreement. The framed data above provide tests of this requirement. The trace constraint on energy-funded lower-dimensional readings applies independently of the choice of the sites. [Scale and dual constraints for physical readings](CAPS_FOR_INTEGRAL_LINEAR_READINGS.md)
