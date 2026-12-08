# Two quartic readings cover every shortest word

Alexander Kolpakov

Let \(n\ge4\) be a power of two. Let \(L\) be a module lattice of ring rank \(r\) and ordinary rank \(D=rn\), with rational positive definite Gram and isometric dyadic mark \(J\), where \(J^n=-I\). Put \(\eta=J^{n/4}\), \(E=\mathbb Q(\zeta_8)\) and \(O=\mathbb Z[\eta]\). Write \(\mu=\min_{0\ne x\in L}\|x\|^2\). From a bounded-width ordinary dual basis one can compute a polynomial-size list of surjective \(O\)-linear maps \(f:L\to O\). Every shortest \(w\) satisfies
\[
                     f(w)\in\{1,1-\eta\}
\]
for some map on the list. At least one shortest word satisfies \(f(w)=1\). The listed affine fibers have ordinary codimension four. Finding their least physical energy remains an affine closest-vector problem.

## The equality case of rounding four rotations

Fix a shortest word \(w\). The four vectors \(e_i=\eta^iw\), \(0\le i<4\), form a rational basis of \(Ew\), since \(X^4+1\) is irreducible. They all have squared length \(\mu\). Let \(U=Ow\) and \(S=L\cap Ew\). Call \(w\) primitive over \(O\) on its line when \(U=S\).

For \(x=\sum_i a_i e_i\in S\setminus U\), independently round each \(a_i\) to an adjacent integer with mean \(a_i\). Write \(f_i=a_i-\lfloor a_i\rfloor\). Every resulting difference is a nonzero word of \(S\). The mean-zero independent errors give
\[
 \mu\ \le\ \mathbb E\left\|x-\sum_i\widehat a_i e_i\right\|^2
       = \mu\sum_{i=0}^3 f_i(1-f_i)\ \le\ \mu .
\]
Thus every \(f_i=1/2\). Every nonzero coset of \(S/U\) is the same half-integral coset, so \([S:U]=2\) whenever \(S\ne U\). Its sixteen signed half-sums occur with positive probability and all have squared length \(\mu\). Indeed constancy on all signs also forces \(\langle e_i,e_j\rangle=0\) for \(i\ne j\), by taking the signed average against the product of signs \(i,j\).

In particular \(w'=(1+\eta+\eta^2+\eta^3)w/2=w/(1-\eta)\) is shortest and belongs to \(S\). The identity uses \(\eta^4=-1\). The field norm of \(1-\eta\) is \(\Phi_8(1)=2\), so \(U\subset Ow'\subset S\) and \([Ow':U]=2\). Hence \(Ow'=S\). In the primitive case set \(w'=w\). This proves that every shortest word either generates \(S\) or is \(1-\eta\) times a shortest generator of \(S\).

The index two occurs already in the coefficient metric on \(L=(1-\eta)\mathbb Z[\zeta_{2n}]\) for dyadic \(n\ge8\). The word \(w=1+\eta^2\) has squared length two, while every word of squared length one is a unit outside \(L\). The quartic intersection is \((1-\eta)O\), and \(w'=\eta^2+\eta^3\) generates it. In this example every integral \(O\)-linear reading of \(w\) is divisible by \(1-\eta\). The earlier sparse-window calculation exhibited the index and supplied a scaled delta reading. [Explicit quartic example](../global-unconditional-audit-2026-12-06/SPARSE_ORBIT_WINDOW_ACQUISITION.md#a-constant-sparse-pattern-requiring-scale-two)

## A deterministic list for four prescribed coefficients

Take a nonzero incumbent of squared length \(B\) and a full integral basis \(v_1,\ldots,v_D\) of the metric dual \(L^\#\), with \(\sqrt B\|v_j\|\le R\) for a known integer \(R\ge1\). Standard marked primal and dual frame acquisition followed by ordinary flag saturation gives \(R=D^{O(1)}\) in expected quantum \(D^{O_r(\log D)}\operatorname{poly}(\text{input bits})\) time. All subsequent construction is deterministic and polynomial in \(D,R\) and the written bit length. [Full chart and width bound](JOINT_COORDINATE_GRAPH_CUT.md#acquiring-a-full-chart)

For any \(y\in L^\#\) form
\[
             f_y(x)=\sum_{i=0}^3\langle x,\eta^iy\rangle\,\eta^i .
\]
Its coefficients are integral. The isometry gives \(f_y(\eta x)=\eta f_y(x)\), including the constant term \(\langle x,\eta^{-1}y\rangle=-\langle x,\eta^3y\rangle\). For the primitive shortest \(w'\) above, define the unknown \(4\)-by-\(D\) integer matrix \(V_{ij}=\langle v_j,\eta^{-i}w'\rangle\), \(0\le i<4\). All entries have absolute value at most \(R\). The four signed inverse rotations are an integral basis of the saturated sublattice \(S\). Each integer functional on \(S\) extends to \(L\) by completing its basis. Thus \(V\mathbb Z^D=\mathbb Z^4\). The required reading is \(f_y(w')=1\) for \(y=\sum_j c_jv_j\) when \(Vc=(1,0,0,0)^{\mathsf T}\).

The following list works for **every** surjective integer \(V\) of these dimensions and height. Select four pivot positions and try all integers \(1\le\delta\le16R^4\). For the correct choice, the pivot matrix \(A\) is nonsingular and \(\delta=|\det A|\), with the bound from Hadamard. The remaining columns define a surjection
\[
     (\mathbb Z/\delta)^{D-4}\ \longrightarrow\
                          \mathbb Z^4/A\mathbb Z^4 .
\]
The target group has order \(\delta\) and is annihilated by \(\delta\). Use an explicit \(1/(2\delta)\)-biased set in the domain, with representatives \(0,\ldots,\delta-1\) in each coordinate. For a trivial domain use just its zero element. By character orthogonality each specified target residue has frequency at least \(1/\delta-(\delta-1)/(2\delta^2)>0\). This follows because every nontrivial target character pulls back to a nontrivial domain character. The biased set has deterministic construction time and size polynomial in \(D,\delta\), including composite \(\delta\). [Jalan and Moshkovitz, Theorem 1](https://drops.dagstuhl.de/storage/00lipics/lipics-vol213-fsttcs2021/LIPIcs.FSTTCS.2021.24/LIPIcs.FSTTCS.2021.24.pdf#page=2)

For each sample, enumerate four integral pivot coefficients of absolute value at most \(24R^3(1+DR)\). To see that this suffices, let the nonpivot readings sum to \(s\in\mathbb Z^4\). On a hit for the residue of \(e=(1,0,0,0)^{\mathsf T}\), the correction \(A^{-1}(e-s)\) is integral. Each adjugate entry has magnitude at most \(6R^3\), and \(\|e-s\|_\infty\le1+D\delta R\), giving the stated bound. This list requires the positions and trial determinant only. It uses no entries of the unknown \(V\). The number of pivots, determinants, samples and corrections, including failed choices, is polynomial in \(D,R\). This extends the scalar unit-row construction to the saturated four-column orbit. [Scalar unit readings](ORDINARY_GRAPH_PHASE_INTERVALS.md#polynomially-many-unit-readings-covering-every-shortest-word) · [Previous sparse-window catalogue](../global-unconditional-audit-2026-12-06/DETERMINISTIC_SPARSE_WINDOW_CATALOGUE.md)

Compute each actual \(f_y\) on a written integral basis and use integer normal form to retain the maps with image \(O\). A map hitting \(f_y(w')=1\) passes because its image is an \(O\)-ideal. On this same map the original \(w\) has value \(1\) or \(1-\eta\). Normal form supplies a particular integral solution for either target and an integral kernel basis. The kernel is \(O\)-stable, has rank \(D/4-1\) over \(O\), and inherits the physical Gram. Exact minimization of each nonzero affine fiber and a comparison of the returned energies would recover the original minimum. The unit fibers alone suffice to obtain one winner. The two targets cover the whole first shell. When \(D=4\) the kernel is zero and each target fiber is a singleton. For growing \(D\) the construction prices the list and the exact fiber data, while the cost of affine minimization in those kernels remains open at the requested quasipolynomial bound.

Each complete quartic target can also be encoded in **one ordinary phase interval** through the incumbent. Choose an integer \(b>2\sqrt B\|y\|+3\) and pack the four coefficients as \(g_y(x)=\sum_{i=0}^3 b^i\langle x,\eta^iy\rangle\). All four signed digits are strictly within the balanced range on the cap. Since \(f_y\) is surjective, \(g_y\) is a primitive ordinary reading. Consequently the two quartic targets on this ball are exactly \(g_y(x)=1\) and \(g_y(x)=1-b\), respectively. The prescribed-reading interval construction applies after orienting the covector for the required sign, and \(b\) can be chosen numerically polynomial from the coefficient bounds above. On the unit-target branch the retained source data specify an affine lattice of ordinary dimension \(D-4\), even though the graph compiler used just one rational interval. [Encoding a prescribed reading by a short interval](ORDINARY_GRAPH_PHASE_INTERVALS.md#a-short-interval-prescribing-an-integral-reading)

## The actual saturation index as a reading in growing degree

Let \(m\ge2\) be any dyadic divisor of \(n\), let \(\xi=J^{n/m}\), and now write \(E=\mathbb Q(\xi)\) and \(O=\mathbb Z[\xi]\), of degree \(m\). Use \(f_y(x)=\sum_{i=0}^{m-1}\langle x,\xi^iy\rangle\xi^i\). The same signed-wrap identity gives \(f_y(sx)=s f_y(x)\) and \(f_{\bar s y}(x)=s f_y(x)\) for \(s\in O\). After the bounded-width basis acquisition above, there is a deterministic catalogue of pairs \((f_y,d)\) costing \(D^{O(m)}\operatorname{poly}(\text{written bits})\). Each shortest word \(w\) has an entry with
\[
           f_y(w)=d=[L\cap Ew:Ow]\le m^{m/2}.
\]
In particular the scalar is one for every \(w\) primitive on its \(E\)-line. This gives strict quasipolynomial total time to construct the catalogue and the corresponding affine kernels when \(m=O(\log D)\).

For fixed \(w\), the image \(C_w=\{f_y(w):y\in L^\#\}\) is an integral ideal of \(O\). Its coefficient vectors are restrictions of dual functionals to the inverse-rotation basis of \(U=Ow\). Since \(S=L\cap Ew\) is saturated in \(L\), all integral functionals on \(S\) extend to \(L\). Consequently \([O:C_w]=[S:U]=d\), by duality for the inclusion \(U\subset S\), and \(dO\subset C_w\). Hadamard gives \(\operatorname{covol}(U)\le\mu^{m/2}\). The minimum of \(S\) is \(\sqrt\mu\) in length units, so the Hermite bound \(\gamma_m\le m\) gives \(\operatorname{covol}(S)\ge(\mu/m)^{m/2}\). This proves the bound on \(d\). The sparse-window construction previously used this index to prove existence of a scaled delta reading. [Saturation-index argument](../global-unconditional-audit-2026-12-06/SPARSE_ORBIT_WINDOW_ACQUISITION.md#an-unknown-saturation-index-pays-for-a-sparse-window)

Write \(a_j=f_{v_j}(w)\). The \(a_j\) generate \(C_w\) additively because the \(v_j\) generate the full dual. Try every pivot \(i\) and every nonzero \(a\in O\) with its \(m\) power-basis coefficients in \([-R,R]\). On the right guess \(a=a_i\), and \((a)\subset C_w\). If \(N=|N_{E/\mathbb Q}(a)|\), Parseval in the dyadic power basis and arithmetic–geometric mean give \(N\le(\sqrt m R)^m\). The additive group \(O/(a)\) has order \(N\), so \(NO\subset(a)\). The maps
\[
      (\mathbb Z/N)^{mD}\longrightarrow (O/(a))^D
             \longrightarrow C_w/(a),\qquad
             (s_j)_j\longmapsto\sum_j s_j a_j\bmod(a)
\]
are onto, the first by coefficient reduction. Use a \(1/(2N)\)-biased set in the first group, or its sole element when \(N=1\). Fourier inversion as above hits the residue of \(d\), since the final group has order at most \(N\). The algorithm samples without knowing \(w,C_w,d\) or the correct pivot.

For **each** sampled coefficient block \(\tilde s_j\in O\), use the representative
\[
          s_j=\tilde s_j-a\,\operatorname{round}_{\rm coeff}(\tilde s_j/a).
\]
Rounding each rational power-basis coefficient to a nearest integer preserves the residue modulo \((a)\). Every coefficient of \(s_j/a\) has magnitude at most \(1/2\), so negacyclic multiplication by \(a\) gives \(\|s_j\|_\infty\le mR/2\). Here \(\|\cdot\|_\infty\) denotes the largest absolute power-basis coefficient. Thus the actual field reading at \(Y=\sum_j\bar s_j v_j\) obeys
\[
              b=f_Y(w)=\sum_j s_j a_j,\qquad
                         \|b\|_\infty\le Dm^2R^2/2 .
\]
This last box has a polynomial numerical side length even when \(N\) is large.

Try every integral \(b\) in this box and each \(1\le d_0\le\lfloor m^{m/2}\rfloor\). Whenever \(c=(d_0-b)/a\) belongs to \(O\), include \(y=Y+\bar c v_i\) with scalar target \(d_0\). At the correct \(b,d_0=d\), the successful sample gives \(c\in O\) and \(f_y(w)=b+ca=d\). For each candidate use integer normal form on the actual \(f_y\) to reject empty fibers or obtain a particular lift and the kernel. Proper image ideals can contain the target and are retained. Every surviving kernel has ordinary codimension \(m\) and rank \(D/m-1\) over \(O\).

The same catalogue attains the **least positive integer** that any integral reading of this particular \(w\) can take. Let \(e\mathbb Z=C_w\cap\mathbb Z\) with \(e>0\). For any integer \(t\), the ideal property gives \(t\in C_w\) exactly when \(tO\subset C_w\). Hence \(e\) is the exponent of the additive quotient \(O/C_w\), so \(e\mid d\). On the branch \(d_0=e\), character orthogonality supplies a sample attaining the residue of \(e\) modulo \((a)\); the same integral pivot correction attains \(e\) exactly. In particular \(e=1\) exactly when \(C_w=O\), or equivalently \(Ow=S\). Catalogue construction requires neither the identity of \(w\) nor the choice of its successful branch.

There are at most \(D(2R+1)^m\) pivot guesses. The biased set and its construction have cost polynomial in \(mD,N\), and the number of tested \(b,d_0\) pairs per sample is at most \((1+Dm^2R^2)^m m^{m/2}\). These bounds multiply to \(D^{O(m)}\) for \(m\le D\), \(R=D^{O(1)}\), including unsuccessful choices. Inversion of the multiplication matrix of \(a\) uses determinant of magnitude \(N\) and cofactors bounded by \((\sqrt m R)^{m-1}\). It follows that representative rounding and the integrality test are exact rational operations and that the power-basis coefficients of each correction \(c\) have \(O(m\log(2mDR))\) bits. All operations in the input module and on the actual fibers have polynomial bit overhead. As an option, multiply each retained map by \(q/d_0\), where \(q=\operatorname{lcm}(1,\ldots,\lfloor m^{m/2}\rfloor)\), to give every branch the **same** target \(q\). Its bit length is at most \(1+\lfloor m^{m/2}\rfloor\log_2(2m^{m/2})=m^{O(m)}\), within the same overall budget.

Directly guessing \(a_i\) already permits an arbitrary named field value at cost \(D^{O(m)}\). Multiplication by the integral factor \(N/a_i\) would instead give the scalar \(N\), which can be as large as \((\sqrt m R)^m\). The catalogue above attains the actual saturation index, with the unit target in the primitive case. The earlier determinant catalogue handles arbitrary sparse orbit positions through the cap. Here the whole subfield orbit supplies the ideal arithmetic and the small representatives. The remaining affine optimization still takes place in the original physical metric. [Earlier bounded-minor catalogue](../global-unconditional-audit-2026-12-06/DETERMINISTIC_SPARSE_WINDOW_CATALOGUE.md)
