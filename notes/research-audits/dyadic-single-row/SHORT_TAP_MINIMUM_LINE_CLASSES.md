# Which ideal classes can occur on all shortest lines of a short-tap graph?

Alexander Kolpakov

At fixed degree \(n\) and track rank \(r\), there is a deterministic list of at most \((1+H)^{O(r^2)}\) fractional ideal representatives with the following property. For **every** one-delay graph with a tap fraction of length at most \(H\), the saturated field line of at least one shortest vector has class in the list. The list is independent of the modulus and of every constant coefficient in the graph. It can be constructed in \((1+H)^{O(r^2)}\operatorname{poly}_r(n,\log(2+H))\) bit time. In particular, giving an algorithm free choice of a new graph presentation can still force a tap length exponential in \(n\log n\) if all output minimum lines must preserve the source class.

## A common transition table

Write \(K=\mathbb Q[X]/(X^n+1)\), \(R=\mathbb Z[X]\bmod(X^n+1)\), with \(n\ge2\) dyadic. Take \(y=(A+bXE)x\bmod Q\), where \(E=e_1e_1^{\mathsf T}\), and take integers \(d>0,c\) with \(db=c\bmod Q\) and \(\rho^2=d^2+c^2\). Use \(z=dy-cXEx\) and the local lattice \(\Lambda=\{(u,v):v=dAu\bmod Q\}\). Write \(g\) for the positive local form
\[
 g(u,v)=\|u\|^2+(\|v\|^2+c^2u_1^2)/d^2,\qquad \lambda=\mu(\Lambda,g).
\]
The one-site incumbent of grade \(d^2\lambda\) and the cross-term inequality give the **summed** bound \(\sum_i g(x_i,z_i)\le2\rho^2\lambda\) for every winner. [Proof and signed-cycle solver](SINGLE_DELAY_INTEGRATED_TRAJECTORIES.md#a-finite-local-alphabet-from-the-tap-fraction)

Let \(B=(B_x;B_z)\) be a \(g\)-LLL basis of \(\Lambda\), and use integer coordinates \(w_i=B^{-1}(x_i,z_i)\in\mathbb Z^{2r}\). In a size-reduced LLL basis of ordinary dimension \(p\), every Gram–Schmidt length is at least \(2^{-(p-1)/2}\sqrt{\lambda}\). The inverse of its unit upper triangular size-reduction matrix has row and column sums at most \((3/2)^{p-1}\), by expanding the paths of its strictly upper triangular part. Consequently \(\|w\|^2\le C_r g(Bw)/\lambda\) with \(C_r=2^{O(r)}\). All winners have
\[
                    \sum_i\|w_i\|^2\le 2C_r H^2.                         \tag{1}
\]

In these coordinates the fine graph is *exactly* one time-independent table on consecutive integer tuples. Put
\[
 T=(B_z-dAB_x)/Q,\qquad s=((db-c)/Q)e_1^{\mathsf T}B_x.
\]
Both matrices are integral. Membership is \(Tw_i-e_1s w_{i-1}=0\bmod d\) at every site, with \(w_{-1}=-w_{n-1}\). Indeed the numerator of the physical residual after multiplication by \(d\) equals \(Q(Tw_i-e_1s w_{i-1})\). Divisibility by \(dQ\) makes the recovered \(y_i\) an integer satisfying the original row. Thus a table depends only on the residues of \(T,s\) modulo \(d\). Equivalently its subgroup in \(\mathbb Z^{4r}\) contains \(d\mathbb Z^{4r}\). The transformations by \(B\) and the shear are invertible over \(K\) and carry saturated field lines isomorphically. This tap argument, including the incumbent, alphabet bound and exact path search, uses only integral divisibility. It works at every integer modulus \(Q\ge2\) written in binary. The one-delay compiler supplies the power-of-two subclass.

## One representative for each attainable array of moments

Keep the sums of all quadratic monomials in the \(4r\) coordinates of \((w_{i-1},w_i)\), using the signed predecessor in the first term. By (1), every sum and every partial sum along a winning path has absolute value at most \(4C_rH^2\). There are \(O(r^2)\) entries. The physical grade is a linear function of them, because \(x_i=B_xw_i\) and \(dy_i=B_zw_i+cEB_xw_{i-1}\).

For each \(d\le H\), each residue table and each attainable array, keep one nonzero path through (1), rounding the uniform integer budget upwards. The lexicographically first such path is a definite choice. For the actual table and moments of a winner, this representative has exactly that winner's grade under the physical quadratic form. Its saturated line class is determined by the table and path. Intersect \(Kw\) with the full table lattice by rational linear algebra and HNF. The map \(v\mapsto vw\) identifies the intersection with a fractional ideal. This calculation uses the entire table lattice, without the search cap.

The representatives can be constructed without expanding all bounded paths. Enumerate the first and last tuples as needed to enforce the signed seam, keeping the current tuple, cumulative integer moments, square budget, and a nonzero-use flag. Each step tests the row and adds its local contributions. Use a predecessor per state with consistent tie breaking. The total state, transition, table and output counts are bounded by \(2^{O(r^3)}(1+H)^{O(r^2)}\operatorname{poly}(n)\) after adjusting constants. The distinct table and moment count alone has no factor in \(n\). The written size per path and HNF calculation is polynomial in \(n,\log(2+H)\) at fixed rank. In the opening bounds, multiplicative constants depending only on \(r\) are suppressed. Duplicate classes may be returned.

## Consequence for changes of presentation

There are at least \(n^{n/4}\exp(-O(n))\) distinct classes represented by canonical unitary unary inputs of polynomial written height. For each source class consider a compilation in which **every** shortest graph word generates a saturated line with that class. The existing unary graph compilation has this property. Through its incumbent the graph is a single field line and its full intersection with that line is \(\{(qv,bv):v\in P(q)^{-1}\}\). The cyclic pencil preserved the source class. Every scalar-equivariant lattice similarity of that output also preserves its saturated minimum-line class. [Size and bit length of the source family](../../IDEAL_CLASS_MINIMUM.md) · [Exact unary graph line and source ideal](UNARY_DEGREE_ONE_DYADIC_GRAPH.md)

For \(H=\exp(\gamma_r n\log n)\) and a sufficiently small \(\gamma_r>0\), the fraction of classes in this family that can occur in such graphs with \(\rho\le H\) is \(\exp(-\Omega_r(n\log n))\), by the list count. This holds simultaneously over choices of \(A,Q,b\), including input-dependent choices. Allowing inversion or Galois conjugation of the class adds at most \(2n\) images per listed class. A decoder that changes classes, or a guarantee that only some tied minimum retains the class, needs its own coverage argument. The count concerns representation by charts with short tap fractions.

## Proper dyadic phases

The same class argument applies to the integrated search. Let \(e\mid n\), \(m=n/e\ge2\), \(O=\mathbb Z[\eta]\), \(\eta=X^m\) of degree \(e\). Write \(L=1+\sqrt{e(q_0(\ell)+q_0(f))}\) for the row height. The integral site packets belong to the lattice \(U\) obtained by adding the offsets \((Q/\delta)O\) in the last coordinate to the site lattice \(\Pi\), where \(\delta=1-\alpha^m\eta\) has norm two. Thus \(2U\subseteq\Pi\subseteq U\), both lattices are \(O\)-stable, and \(\lambda_1(U)\ge\sqrt{\lambda}/2\), with \(\lambda=\mu(\Pi)\). Every winning site has norm at most \(R_0=C e\sqrt m L^2\sqrt\lambda\) for absolute \(C\). [Integrated row, radius and seam](SINGLE_DELAY_INTEGRATED_TRAJECTORIES.md)

Take \(W\) to be the rational span of all \(U\)-vectors through this radius. It is \(O\)-stable since \(\eta^{\pm1}\) preserve the ball. Put \(U_0=U\cap W\), of dimension \(p\le2re\). The last successive minimum of \(U_0^\#\), the dual in this subspace, is at most \(p/\lambda_1(U_0)\). In a size-reduced HKZ basis of the dual, each Gram–Schmidt length is at most this last successive minimum. Indeed among a spanning independent set of short vectors at least one projects nontrivially at every stage. Each full dual basis vector then has length at most \(\sqrt{1+(p-1)/4}\,p/\lambda_1(U_0)\). The corresponding primal coordinates of every packet through \(R_0\) have absolute value at most \(H_0=O(p^{3/2}R_0/\sqrt\lambda)\). [Banaszczyk's transference theorem](https://doi.org/10.1007/BF01445125)

Choose \(p\) independent short packets spanning \(W\). Record their coordinates and the coordinates of their \(\eta\)-images, all bounded by \(H_0\). These \(2p^2\) entries specify the seam action on \(W\) without a bound on its matrix in an arbitrary original basis. The restriction loses no point in the saturation of a chosen winning line. Block shift with wrap \(\eta\) preserves \(W^m\), so the native field does too.

To count the possible edge checks, let \(w_i\) correspond to \((u_i,v'_i,z_i)\in U_0\), and include the seam factor in the predecessor. With \(A_1\) the first row of \(A\), the first-row residual after multiplication by \(\ell_1\) is
\[
 [z_i+fu_i-\ell'v'_i-\ell_1 A_1u_i]+[-\alpha z_{i-1}-\ell_1 b(u_{i-1})_1].
\]
Each bracket separately belongs to \((Q/\delta)O\). This follows from \(v'=A'u\bmod Q\), \(z=-\alpha^{-1}b\ell_1u_1\bmod (Q/\delta)O\), and \(f=\ell H(\alpha^{-1})\bmod Q\). Multiplying their sum by \(\delta/Q\) and requiring zero in \(G=O/(\delta\ell_1)\) is exactly the original fine edge condition. It guarantees both integral reconstruction and the fine congruence. The two linear maps into \(G\) can be specified by \(2p\) group elements after choosing its ordinary Smith form. This group has order at most \(2L^e\) and at most \(e\) invariant factors. Thus the group and the common edge table together have \(O((p+e)e\log(2L))\) bits. The construction of the integrated coordinate map and its inverse on the full native field is in the linked proof.


The integer moments include the seam pair with predecessor \(\eta w_{m-1}\). Every entry on a winning path has absolute value at most \(mH_0^2\). With a recorded seam, table, and such an attained aggregate, select a bounded nonzero path as before. For a genuine graph it has the same winning cost, and its saturated class is determined by the restricted table and recorded native field action. Thus the logarithm of the number of classes needed is
\[
                         O_r\big(e^2\log(2nL)\big).                            \tag{2}
\]
This part is a counting argument. It requires one possible choice of the bounded coordinates for each graph. For any fixed \(C\), almost all the unitary source classes require \(e\ge c_{r,C}\sqrt n\) for **every** such phase chart of row height \(L\le n^C\) that preserves the class on all winners. Choose \(c_{r,C}\) small in (2), sum over the dyadic degrees, and compare with the class count above. Taking \(e=1\) also gives an exponential lower bound on the row height for the two real phases on almost all classes. More generally \(e,\log(2L)\) both polylogarithmic yield only \(\exp(\operatorname{polylog}n)\) classes for fixed exponents. These conclusions still allow algorithms on the same inputs that acquire a winner through other arithmetic information.

### Counting field-valued moments

Retain the \(O\)-module of packets to strengthen (2). Let \(W'\) be the \(E=\mathbb Q(\eta)\)-span of the packets of one winner, \(t=\dim_E W'\le2r\), and \(P=U\cap W'\). In ordinary dimension \(et\), transference gives \(et\) independent integral dual vectors \(v\) of length at most \(2et/\sqrt\lambda\). The readings
\[
  F_v(p)=\sum_{j=0}^{e-1}\langle v,\eta^{-j}p\rangle\,\eta^j
\]
are \(E\)-linear by the signed seam and integral on \(P\). Their constant coefficients jointly separate \(W'\), so choose \(t\) of them forming an \(E\)-isomorphism \(F:W'\longrightarrow E^t\). The power coefficients of every winning \(h_i=F(p_i)\) and its \(\eta\)-rotations have absolute value at most \(D=\lceil 2etR_0/\sqrt{\lambda}\rceil\).

Choose \(t\) independent winning packets. Their image matrix takes \(O_r(e\log(2D))\) bits to record. Its columns span \(L_0\subseteq L'=F(P)\subseteq O^t\) over \(O\). The determinant has absolute norm at most \((t!(eD)^t)^e\), by bounding every embedding. Thus \([O^t:L_0]\) is at most this number. Every submodule of the finite module \(O^t/L_0\) has at most \(t\) generators because localization gives a DVR and CRT combines the lists at the finitely many primes in the support. This gives at most \([O^t:L_0]^t\) intermediate lattices \(L'\). The edge table is an \(O\)-submodule of \((L')^2\) containing \(\delta\ell_1(L')^2\), by the residual above. Record \(\ell_1,\alpha\) (hence \(\delta\)), then the subgroup in this quotient. The ambient quotient has order \(|N(\delta\ell_1)|^{2t}\le(2L^e)^{2t}\). Its submodules need at most \(2t\) generators, including when \(L'\) is nonfree.


Record the \(O\)-valued sums of all products of one current or preceding \(h\)-coordinate with the complex conjugate of another, using predecessor \(\eta h_{m-1}\) at the seam. These \(O_r(1)\) entries suffice. Each physical output on an edge is \(E\)-linear in these coordinates, and its squared length is the normalized trace of its Hermitian square. Every power coefficient of an aggregate is bounded by \(meD^2\). A canonical bounded nonzero path with the recorded moments has winning grade, and its saturated class is determined by the full restricted table. The repeated packet span is stable under native \(X\), so it contains the entire field line.

Together these records take \(O_r(e\log(2nL))\) bits. Thus for almost all classes in the canonical unitary family, **every** all-winner-class-preserving presentation at every proper phase satisfies \(e\log(2nL)\ge c_r n\log n\). For each dyadic \(e\), take the largest \(L\) allowed by the reverse strict inequality. The union has size \(\exp(O_r(c_r n\log n))\), and a sufficiently small fixed \(c_r\) suffices. For \(L\le n^C\) the packet degree must be \(\Omega_{r,C}(n)\). The choice of \(W'\) can depend on a winner because this is a count of possible class descriptions.


There is an output-size consequence for the stated unpruned algorithms. In the tap search, the zero-centered local list through \(2\rho^2\lambda\) contains all multiples of a shortest local vector through that radius, hence has \(\Omega(1+\rho)\) entries. In the phase search consider its stated uniform local radius \(R_0=C e\sqrt m L^2\sqrt{\lambda}\), with a sufficient fixed \(C\). A shortest \(p_0\in\Pi\) has \(e\) independent rotations \(\eta^j p_0\) of squared length \(\lambda\). For independent uniform integers \(a_j\in[-T,T]\), the mean squared length of their linear combination is at most \(eT^2\lambda\) by zero means. Taking \(T=\lfloor R_0/\sqrt{2e\lambda}\rfloor\) shows at least \((2T+1)^e/2\) distinct zero-offset tuples in the local ball. Its logarithm is \(\Omega(e\log(2nL))\) for large \(n\). On the source classes above the uniform local enumerations therefore have \(n^{\Omega_r(n)}\) actual outputs in every eligible presentation. These states include tuples whose neighbors cannot give an affordable trajectory. Filtering before enumeration, smaller certified radii, and class-changing decoders require different arguments.

### Counting at the actual largest winning packet

The count can be made independent of the tap or row height. Choose one winner and let \(R_*\) be the largest norm of one of its site packets. In the tap presentation use \(e=1\) and \(\sqrt{\lambda}=\lambda_1(\Lambda,g)\). In the phase presentation use \(\sqrt{\lambda}=\lambda_1(\Pi)\), so \(\lambda_1(U)\ge\sqrt{\lambda}/2\). Apply the short dual readings on the \(E\)-span of the winning packets as above. Their images \(h_i\) have coefficients bounded by \(D_*=\lceil2etR_*/\sqrt{\lambda}\rceil\).

Let \(V_2\) be the \(E\)-span of the consecutive pairs \((h_i,h_{i-1})\), including \(h_{-1}=\eta h_{m-1}\). Let \(S_2\) be the actual integral edge subgroup restricted to \(V_2\). Choose \(s\le 2t\) independent attained pairs. Their \(O\)-span \(J_0\) satisfies \(J_0\subseteq S_2\subseteq V_2\cap O^{2t}\). Projecting onto \(s\) coordinates giving a nonsingular minor is injective on \(V_2\). Thus \([V_2\cap O^{2t}:J_0]\) is at most the absolute norm of the minor, bounded by \((s!(eD_*)^s)^e\). Recording the pairs and the choice of \(S_2/J_0\) costs \(O_r(e\log(2n(1+R_*/\sqrt\lambda)))\) bits by the finite-module generator bound.

Use the restricted table and the same Hermitian moments to choose a bounded nonzero representative. It is a genuine path of winning grade. Every root rotation permutes its adjacent pairs up to multiplication by \(\eta\). Hence all native field multiples have pairs in \(V_2\). Intersecting its line with the actual table gives the same lattice as intersecting it with \(S_2\). The cost of recording the full edge subgroup, including any large denominator index, disappears from this count.


Comparing with the same source family and summing over dyadic degrees yields, outside a fraction \(\exp(-\Omega_r(n\log n))\),
\[
                 e\log\big(2n(1+R_*/\sqrt\lambda)\big)\ge c_r n\log n .
\]
This holds for every winner in every presentation subject to the all-winning-line class requirement. Any one winner of smaller radius would supply the short description. At \(e\le c'_r n\) with sufficiently small \(c'_r\), the \(e\log(2n)\) term and the cost of \(\sqrt e\) in the signed-combination estimate can both be absorbed on the right. The homogeneous local ball through \(R_*\) itself then contains \(n^{\Omega_r(n)}\) distinct tuples, even if this exact winning radius is supplied. This counts the zero-offset component of the origin-centered enumeration across local alphabets. A winner may use an affine offset, and the counted tuples can fail compatibility with any affordable path.

## A tower of local congruences

Suppose \(l\) layers each have at most \(a\) tracks over \(E\), with one repeated \(O\)-lattice \(U_j\) of packets per layer carrying an \(\eta\)-invariant Euclidean metric. All layers use the same twisted cyclic shift. Allow \(b\) kinds of rules. Each constraint applies one homogeneous \(O\)-submodule test at every translated position, reading at most \(a\) packets from specified layers and lags. Each cost sums the normalized trace of one \(E\)-Hermitian quadratic form on such a window over all positions. Assume positive total cost on nonzero feasible trajectories. For one winner let \(R_j\) be its largest packet norm in layer \(j\), and \(H_*=\max_j R_j/\lambda_1(U_j)\), skipping zero-dimensional layers.

Apply the short \(E\)-linear readings separately to the winning span of each layer, using zero if that whole layer vanishes. The normalized packets have \(O_a(1)\) field coordinates with power coefficients bounded by \(O_a(eH_*+1)\). Include site membership as an additional unary constraint per layer. For each constraint window keep its subgroup only on the \(E\)-span of the attained window tuples. At most \(a^2\) independent attained tuples specify the span. A nonzero coordinate minor bounds the index of their \(O\)-span in its saturation, pricing the restricted subgroup as above. For each cost window, record its \(O_a(1)\) sums of Hermitian products. Wrapping a lag multiplies by powers of \(\eta\) and preserves the coefficient bound. Record the layer widths, window slots and lags as well. The logarithm of the number of descriptions is
\[
 O_a\big((l+b)e\log(2n(1+H_*))+(l+b)\log(2nl)\big).
\]


A bounded nonzero path with the same records has the same physical cost. For each window type, rotation permutes the window tuples up to their common seam factor \(\eta\), so the field line has the same saturation in the restricted table. This applies even if all rules, lattices and metric coefficients are selected after reading the input.

At bounded \(e,a\) and \(l+b=O(\log n)\), the class count forces \(\log(1+H_*)=\Omega(n)\) on almost every unitary unary source class if all winning lines in the **lifted trajectory lattice** must retain that class. A layer attaining \(H_*\) contains exponentially many distinct multiples of a shortest local vector through its actual winning radius. This addresses whole-packet-ball enumeration for towers with the stated translation symmetry. A redundant circuit with a noninjective physical readout needs a separate proof that its lifted saturation represents the source class. Site-dependent butterfly rules and joint optimization without local-ball listing also require separate analysis.


For an \(R\)-linear readout \(\Phi\), one can allow bounded index between the two saturated lines. Suppose every lifted winner has nonzero image and its physical saturated line has the prescribed source class. The restriction of \(\Phi\) to \(Kw\) is injective for such a winner \(w\). If \(\Phi(M\cap Kw)\) has index at most \(D\) in the physical saturation, their classes differ by an integral ideal of norm at most \(D\), up to inversion. There are at most \(D^2\zeta_K(2)\le D^2\zeta(2)^n\) such ideals, by summing squared inverse norms and comparing prime Euler factors. The logarithm of the class count increases by \(O(n+\log D)\), so the exclusions persist for \(\log D=o(n\log n)\). Here \(M\) denotes the lifted trajectory lattice. For example \((a,b)\mapsto ua+vb\) from \(R^2\) onto a nonprincipal ideal \(I=(u,v)\), \(u\ne0\), maps the first coordinate line to \(uR\), whereas the physical saturation is \(I\). The index accounts for the difference in such readouts.

